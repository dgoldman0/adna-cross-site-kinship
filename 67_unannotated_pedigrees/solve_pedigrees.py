#!/usr/bin/env python3
"""Study 67 Phase 4B — Mendelian + 22-Chr LOCO Pedigree Solver & Evidence Layer Exporter.

Integrates:
  - Phase 2A (`phase2_global41_first_degree.tsv`) & Phase 2B (`phase2_trackb43_first_degree.tsv`)
  - Phase 3 (`phase3_global41_roh_masked_review.tsv` & `phase2_trackb_haproh_summary.tsv`)
  - Phase 4A (`phase4_loco_orientation.tsv`)
  - Base `genetic-networks` release `0974284a` (`389` existing directed PC arms, `39` holds,
    `lineages.jsonl`, `trees.tsv`, `y_crosswalk.tsv`)

Enforces strict fail-closed biological and DAG integrity across the combined Study 66 + Study 67
directed pedigree graph:
  - 0 directed cycles
  - 0 nodes with > 2 parents, > 1 father, or > 1 mother
  - 0 maternal mtDNA conflicts (outside WangHofmanovaNature2025 corrupted AADR mtDNA column)
  - 0 unreviewed Y-DNA macro-clade conflicts (e.g. RTW003 E1b vs RTW012 R1b, LEO100 A-Y23655)
  - 0 contradictions against existing 389 directed arms in release 0974284a
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

FRE_MRE_KEYWORDS = (
    "ostorf", "khvalynsk", "murzikha", "deriivka", "sakhtysh", "mayaky",
    "mtwapa", "ekaterinovskiy", "yasynuvatka", "glazkovo", "shamanka",
    "ust'-ida", "ust'-belaya", "boismana", "devil's-gate", "maksimovka",
)


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def clean_branch(b: str | None) -> str:
    b = (b or "").strip()
    if not b or b.lower() in ("..", "n/a", "na", "none", "unknown", "null") or b.lower().startswith("n/a"):
        return ""
    return b.split()[0].rstrip("*'~")


def load_trees(trees_tsv: Path) -> tuple[dict[str, str], dict[str, str]]:
    y_par, mt_par = {}, {}
    with trees_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["system"] == "Y":
                y_par[r["branch"]] = r["parent"]
            elif r["system"] == "mt":
                mt_par[r["branch"]] = r["parent"]
    return y_par, mt_par


def y_lca(b1: str, b2: str, y_par: dict[str, str]) -> tuple[str, int, int]:
    c1, c2 = clean_branch(b1), clean_branch(b2)
    if not c1 or not c2 or c1 not in y_par or c2 not in y_par:
        return ("", -1, -1)
    p1 = [c1]
    while p1[-1] in y_par and len(p1) < 120:
        p1.append(y_par[p1[-1]])
    p2 = [c2]
    while p2[-1] in y_par and len(p2) < 120:
        p2.append(y_par[p2[-1]])
    s2 = set(p2)
    for i, x in enumerate(p1):
        if x in s2:
            return (x, i, p2.index(x))
    return ("", -1, -1)


def is_same_major_y_jitter(b1: str, b2: str, y_par: dict[str, str]) -> tuple[bool, str]:
    c1, c2 = clean_branch(b1), clean_branch(b2)
    if not c1 or not c2:
        return (False, "")
    anc, d1, d2 = y_lca(c1, c2, y_par)
    if anc and anc[0] == c1[0] == c2[0] and "-" in anc:
        # Both branches share a named subclade under the same major haplogroup (e.g. R-P312, R-Z645, T-CTS2214)
        return (True, f"same_subclade_auto_y_jitter(LCA={anc},d={d1}/{d2})")
    return (False, "")


def has_path(graph: dict[str, set[str]], src: str, dst: str) -> bool:
    seen = {src}
    stack = [src]
    while stack:
        cur = stack.pop()
        if cur == dst:
            return True
        for nxt in graph.get(cur, ()):
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    return False


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", required=True, type=Path)
    ap.add_argument("--profiles-tsv", required=True, type=Path)
    ap.add_argument("--queue-tsv", required=True, type=Path)
    ap.add_argument("--global41-tsv", required=True, type=Path)
    ap.add_argument("--trackb43-tsv", required=True, type=Path)
    ap.add_argument("--roh-review-tsv", required=True, type=Path)
    ap.add_argument("--loco-tsv", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    ctx = args.registry / "context" / "merged"
    y_par, _ = load_trees(ctx / "trees.tsv")

    profs: dict[str, dict[str, str]] = {}
    with args.profiles_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            profs[r["genetic_id"]] = r

    qmap: dict[tuple[str, str], dict[str, str]] = {}
    with args.queue_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qmap[(r["pair_a"], r["pair_b"])] = r

    # Base graph from release 0974284a (existing 389 directed PC arms + 39 holds)
    held_pairs: set[tuple[str, str]] = set()
    base_dir_pc: dict[tuple[str, str], str] = {}
    with (ctx / "pedigrees.jsonl").open(encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") != "arm":
                continue
            p = tuple(sorted((o["a"], o["b"])))
            if o.get("evidence") == "hold":
                held_pairs.add(p)
            elif o.get("evidence") == "parent_child" and o.get("parent", "unknown") != "unknown":
                base_dir_pc[p] = o["parent"]

    # Load ROH-masked review for global41
    roh_map: dict[tuple[str, str], dict[str, str]] = {}
    if args.roh_review_tsv.is_file():
        with args.roh_review_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                roh_map[(r["pair_a"], r["pair_b"])] = r

    # Load LOCO results
    loco_by_pair: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    with args.loco_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            p = tuple(sorted((r["pair_a"], r["pair_b"])))
            loco_by_pair[p].append(r)

    def sex_of(gid: str) -> str:
        pr = profs.get(gid, {})
        for col in ("sex_pedigree", "sex_aadr"):
            s = (pr.get(col) or "").strip().upper()
            if s in ("M", "F"):
                return s
        return "U"

    def is_corrupted_mt_pub(gid: str) -> bool:
        pub = profs.get(gid, {}).get("publication", "") or ""
        return "WangHofman" in pub or "GretzingerNature2025" in pub

    # Step 1: Unified autosomal classification across global41 + trackb43 (non-calib)
    scored_rows: list[dict] = []
    verified_pc: dict[tuple[str, str], dict] = {}
    verified_sibs: dict[tuple[str, str], dict] = {}
    anomalies: list[dict] = []

    # Also seed Study 66's 24 verified CALIB_SIB_CTRL pairs as known full siblings for triangle propagation
    for (a, b), q in qmap.items():
        if q["queue_category"] == "CALIB_SIB_CTRL":
            verified_sibs[(a, b)] = dict(
                pair_a=a, pair_b=b, source="CALIB_SIB_CTRL_S66",
                panel_a=q["panel_a"], site_a=q["site_a"],
                all_delta="", tv_delta="", all_mean_p2="", tv_mean_p2="",
            )

    seen_pairs: set[tuple[str, str]] = set()
    for fn, scope in ((args.global41_tsv, "global41"), (args.trackb43_tsv, "trackb43")):
        with fn.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["queue_category"].startswith("CALIB_"):
                    continue
                p = (r["pair_a"], r["pair_b"])
                if p in seen_pairs or p in held_pairs:
                    continue
                seen_pairs.add(p)
                q = qmap[p]
                a, b = p
                v_orig = r["autosomal_verdict"]
                roh_r = roh_map.get(p) if scope == "global41" else None
                mv = r.get("masked_verdict", "") if scope == "trackb43" else (roh_r["masked_verdict"] if roh_r else "")

                # Determine exact autosomal class
                auto_class = "OTHER_OR_UNRESOLVED"
                auto_ev = v_orig
                all_d = float(r["all_delta"]) if r["all_delta"] != "" else None
                tv_d = float(r["tv_delta"]) if r["tv_delta"] != "" else None
                m_all_d = None
                m_tv_d = None
                if scope == "trackb43" and r.get("masked_all_delta", "") != "":
                    m_all_d, m_tv_d = float(r["masked_all_delta"]), float(r["masked_tv_delta"])
                elif roh_r and roh_r.get("masked_all_delta", "") != "":
                    m_all_d, m_tv_d = float(roh_r["masked_all_delta"]), float(roh_r["masked_tv_delta"])

                # 1. Strong unmasked PC (for Track B with ROH intervals, require masked also < -2.3)
                if r["all_status"] == "conditional" and r["tv_status"] == "conditional" and all_d < -2.3 and tv_d < -2.3:
                    if m_all_d is not None and m_tv_d is not None and not (m_all_d < -2.3 and m_tv_d < -2.3):
                        auto_class = "PC_ROH_SENSITIVE_REVIEW"
                        auto_ev = f"orig({all_d:.1f}/{tv_d:.1f})_masked({m_all_d:.1f}/{m_tv_d:.1f})"
                    else:
                        auto_class = "VERIFIED_PC_GLOBAL_STRONG"
                        auto_ev = f"global_040_strong({all_d:.2f}/{tv_d:.2f})"
                # 2. ROH-masked flip to strong PC
                elif m_all_d is not None and m_tv_d is not None and m_all_d < -2.3 and m_tv_d < -2.3:
                    auto_class = "VERIFIED_PC_ROH_MASKED"
                    auto_ev = f"roh_masked_strong({m_all_d:.2f}/{m_tv_d:.2f};orig={all_d}/{tv_d})"
                # 3. TV-strong damage/bg-sensitive PC (unmasked or masked)
                elif v_orig == "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE" or mv == "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE":
                    auto_class = "VERIFIED_PC_TV_STRONG"
                    auto_ev = f"tv_strong(orig={all_d}/{tv_d};mask={m_all_d}/{m_tv_d})"
                # 4. Full siblings with IBD2 (persisting after ROH mask if tested; calibrated p2 >= 0.15 & min(adj) <= 0.80
                #    to separate true full siblings [24/24 calib p2>=0.178] from 3/4 levirate siblings & endogamous 2nd-degree kin)
                elif (v_orig == "SIBLINGS_SUPPORTED_WITH_IBD2" and mv not in ("PC_SUPPORTED_STRONG_BOTH", "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE")) or mv == "SIBLINGS_SUPPORTED_WITH_IBD2":
                    p2a = float(r["all_mean_p2"]) if r["all_mean_p2"] != "" else 0.0
                    p2t = float(r["tv_mean_p2"]) if r["tv_mean_p2"] != "" else 0.0
                    adja = float(r["adj_ratio_all"]) if r["adj_ratio_all"] != "" else 1.0
                    adjt = float(r["adj_ratio_tv"]) if r["adj_ratio_tv"] != "" else 1.0
                    if p2a >= 0.15 and p2t >= 0.15 and min(adja, adjt) <= 0.80:
                        auto_class = "VERIFIED_FULL_SIB"
                        auto_ev = f"ibd2_sib({all_d:.1f}/{tv_d:.1f},p2={r['all_mean_p2']}/{r['tv_mean_p2']},adj={adja:.3f}/{adjt:.3f})"
                    else:
                        auto_class = "ENDOGAMOUS_2ND_OR_3Q_SIB"
                        auto_ev = f"elevated_p2_high_adj({all_d:.1f}/{tv_d:.1f},p2={r['all_mean_p2']}/{r['tv_mean_p2']},adj={adja:.3f}/{adjt:.3f})"
                # 5. Dense-family hold / check_identity / weak PC resolved via HOLD_RESOLVE 22-chr LOCO
                elif ("unstable_prediction" in v_orig or "check_identity" in v_orig or v_orig in ("PC_SUPPORTED_WEAK_BOTH", "AMBIGUOUS_WEAK")) and p in loco_by_pair:
                    hrows = [x for x in loco_by_pair[p] if x["group"] == "HOLD_RESOLVE" and x["status"] == "stable_preference"
                             and int(x["all_loco_changes"]) == 0 and int(x["tv_loco_changes"]) == 0
                             and float(x["all_gap"] or 0) >= 3.0 and float(x["tv_gap"] or 0) >= 2.0]
                    pc_prefs = [x for x in hrows if any(x["preference"].startswith(k) for k in ("coparents_of_", "parent_sibs_", "half_sibs_of_", "avuncular_", "grand_mid_"))]
                    sib_prefs = [x for x in hrows if x["preference"].startswith("ab_fullsib") or x["preference"] == "all_three_full_sibs"]
                    deg2_prefs = [x for x in hrows if x["preference"].startswith(("ab_grand_", "ab_halfsib_", "ab_avunc_", "ab_2nd_"))]
                    if pc_prefs and not sib_prefs and not deg2_prefs:
                        best = max(pc_prefs, key=lambda x: float(x["tv_gap"]))
                        auto_class = "VERIFIED_PC_LOCO_RESOLVED"
                        auto_ev = f"loco_hold_pc({best['preference']}+{best['third_rel']},gap={best['all_gap']}/{best['tv_gap']})"
                    elif sib_prefs and not pc_prefs and not deg2_prefs:
                        best = max(sib_prefs, key=lambda x: float(x["tv_gap"]))
                        auto_class = "VERIFIED_FULL_SIB_LOCO"
                        auto_ev = f"loco_hold_sib({best['preference']}+{best['third_rel']},gap={best['all_gap']}/{best['tv_gap']})"
                    elif deg2_prefs and not pc_prefs and not sib_prefs:
                        best = max(deg2_prefs, key=lambda x: float(x["tv_gap"]))
                        auto_class = "NON_PC_DEG2_LOCO"
                        auto_ev = f"loco_hold_deg2({best['preference']}+{best['third_rel']},gap={best['all_gap']}/{best['tv_gap']})"
                    elif v_orig == "PC_SUPPORTED_WEAK_BOTH":
                        auto_class = "PC_LOW_TV_CAVEAT"
                        auto_ev = f"weak_both({all_d}/{tv_d})"
                elif v_orig == "NON_PC_HIGH_IBD0_NO_IBD2_DEG2_CANDIDATE":
                    auto_class = "NON_PC_DEG2_OR_DISTANT"
                    auto_ev = f"high_ibd0_no_ibd2({all_d:.1f}/{tv_d:.1f},p2={r['all_mean_p2']})"
                elif v_orig == "PC_SUPPORTED_WEAK_BOTH":
                    auto_class = "PC_LOW_TV_CAVEAT"
                    auto_ev = f"weak_both({all_d}/{tv_d})"
                elif v_orig == "SIBLING_OR_ROH_REVIEW":
                    # Separate likely 2nd-deg vs ambiguous sibling/ROH
                    p0a = float(r["all_mean_p0"]) if r["all_mean_p0"] else 0.0
                    p2a = float(r["all_mean_p2"]) if r["all_mean_p2"] else 0.0
                    if all_d is not None and all_d > 30 and p2a < 0.08 and p0a >= 0.25:
                        auto_class = "NON_PC_DEG2_OR_DISTANT"
                        auto_ev = f"deg2_like_high_p0({all_d:.1f}/{tv_d:.1f},p0={p0a:.3f},p2={p2a:.3f})"
                    else:
                        auto_class = "SIBLING_OR_ROH_UNRESOLVED"
                        auto_ev = f"sib_or_roh({all_d}/{tv_d},p0={p0a:.3f},p2={p2a:.3f})"

                # Flag upstream AADR misannotations as forensic anomalies
                if q["queue_category"] == "AADR_UNSEEN_EXPLICIT_PC" and auto_class in ("VERIFIED_FULL_SIB", "VERIFIED_FULL_SIB_LOCO", "NON_PC_DEG2_OR_DISTANT", "NON_PC_DEG2_LOCO"):
                    anomalies.append(dict(
                        pair_a=a, pair_b=b, panel=q["panel_a"], site=q["site_a"],
                        anomaly_class="AADR_EXPLICIT_PC_REFUTED_AUTOSOMAL",
                        aadr_label=q["aadr_1d_labels"],
                        details=f"{auto_class}: {auto_ev}; y={q['y_a']}/{q['y_b']}; mt={q['mt_a']}/{q['mt_b']}",
                    ))
                if q["queue_category"] == "AADR_LABELED_SIBLING" and auto_class in ("VERIFIED_PC_GLOBAL_STRONG", "VERIFIED_PC_ROH_MASKED", "VERIFIED_PC_TV_STRONG", "VERIFIED_PC_LOCO_RESOLVED", "PC_LOW_TV_CAVEAT", "NON_PC_DEG2_OR_DISTANT", "NON_PC_DEG2_LOCO"):
                    anomalies.append(dict(
                        pair_a=a, pair_b=b, panel=q["panel_a"], site=q["site_a"],
                        anomaly_class="AADR_LABELED_SIBLING_REFUTED_AUTOSOMAL",
                        aadr_label=q["aadr_1d_labels"],
                        details=f"{auto_class}: {auto_ev}; y={q['y_a']}/{q['y_b']}; mt={q['mt_a']}/{q['mt_b']}",
                    ))

                rec = dict(
                    pair_a=a, pair_b=b, panel_scope=scope,
                    queue_category=q["queue_category"],
                    panel_a=q["panel_a"], panel_b=q["panel_b"],
                    site_a=q["site_a"], site_b=q["site_b"], same_site=q["same_site"],
                    country_a=q["country_a"], pub_a=q["pub_a"],
                    sex_a=q["sex_a"], sex_b=q["sex_b"], sex_pair=q["sex_pair"],
                    y_a=q["y_a"], y_b=q["y_b"], y_compat=q["y_compat"],
                    mt_a=q["mt_a"], mt_b=q["mt_b"], mt_compat=q["mt_compat"],
                    aadr_1d_labels=q["aadr_1d_labels"],
                    raw_ov_all=r["raw_ov_all"], raw_ov_tv=r["raw_ov_tv"],
                    adj_ratio_all=r["adj_ratio_all"], adj_ratio_tv=r["adj_ratio_tv"],
                    all_delta=r["all_delta"], tv_delta=r["tv_delta"],
                    all_mean_p0=r["all_mean_p0"], all_mean_p2=r["all_mean_p2"],
                    tv_mean_p0=r["tv_mean_p0"], tv_mean_p2=r["tv_mean_p2"],
                    masked_all_delta="" if m_all_d is None else round(m_all_d, 3),
                    masked_tv_delta="" if m_tv_d is None else round(m_tv_d, 3),
                    autosomal_class=auto_class,
                    autosomal_evidence=auto_ev,
                )
                scored_rows.append(rec)

                if auto_class.startswith("VERIFIED_PC_"):
                    verified_pc[p] = rec
                elif auto_class.startswith("VERIFIED_FULL_SIB"):
                    verified_sibs[p] = dict(
                        pair_a=a, pair_b=b, source=auto_class,
                        panel_a=q["panel_a"], site_a=q["site_a"],
                        all_delta=r["all_delta"], tv_delta=r["tv_delta"],
                        all_mean_p2=r["all_mean_p2"], tv_mean_p2=r["tv_mean_p2"],
                        queue_category=q["queue_category"], aadr_1d_labels=q["aadr_1d_labels"],
                    )

    # Step 2: Check Y-DNA conflicts on all verified M x M PC pairs
    y_blocked_pairs: set[tuple[str, str]] = set()
    y_jitter_notes: dict[tuple[str, str], str] = {}
    for p, rec in sorted(verified_pc.items()):
        a, b = p
        if rec["sex_pair"] == "MM" and "conflict" in rec["y_compat"]:
            same_sub, jitter_note = is_same_major_y_jitter(rec["y_a"], rec["y_b"], y_par)
            if same_sub:
                y_jitter_notes[p] = jitter_note
                anomalies.append(dict(
                    pair_a=a, pair_b=b, panel=rec["panel_a"], site=rec["site_a"],
                    anomaly_class="AADR_AUTO_Y_SUBCLADE_JITTER",
                    aadr_label=rec["aadr_1d_labels"],
                    details=f"{rec['y_a']} vs {rec['y_b']} ({jitter_note}); {rec['autosomal_evidence']}",
                ))
            else:
                y_blocked_pairs.add(p)
                anomalies.append(dict(
                    pair_a=a, pair_b=b, panel=rec["panel_a"], site=rec["site_a"],
                    anomaly_class="Y_DNA_MACRO_CONFLICT_HOLD",
                    aadr_label=rec["aadr_1d_labels"],
                    details=f"{rec['y_a']} vs {rec['y_b']} ({rec['y_compat']}); mt={rec['mt_a']}/{rec['mt_b']}; {rec['autosomal_evidence']}",
                ))

    # Step 3: Build directed pedigree DAG seeded with Study 66's 389 existing directed PC arms
    children_of: dict[str, set[str]] = defaultdict(set)
    parents_of: dict[str, set[str]] = defaultdict(set)
    for (a, b), par in base_dir_pc.items():
        ch = b if par == a else a
        children_of[par].add(ch)
        parents_of[ch].add(par)

    # All PC pairs (base + newly verified non-Y-blocked) for triangle/chain reasoning
    all_pc_pairs: set[tuple[str, str]] = set(base_dir_pc.keys()) | (set(verified_pc.keys()) - y_blocked_pairs)
    pc_neighbors: dict[str, set[str]] = defaultdict(set)
    for a, b in all_pc_pairs:
        pc_neighbors[a].add(b)
        pc_neighbors[b].add(a)

    sib_neighbors: dict[str, set[str]] = defaultdict(set)
    for a, b in verified_sibs:
        sib_neighbors[a].add(b)
        sib_neighbors[b].add(a)

    # Collect independent direct votes (Channels A, B0-sibship, C-mtDNA-conflict, D-osteology/C14)
    direct_votes: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)  # pair -> [(parent, reason)]

    for p, rec in sorted(verified_pc.items()):
        if p in y_blocked_pairs:
            continue
        a, b = p
        q = qmap[p]

        # Channel A: 22-chr LOCO autosomal comparisons (require 0/22 LOCO changes on both all & tv, all_gap>=3, tv_gap>=2)
        loco_dirs = []
        for lr in loco_by_pair.get(p, []):
            if lr["status"] == "stable_preference" and lr["inferred_parent"]:
                if int(lr["all_loco_changes"]) == 0 and int(lr["tv_loco_changes"]) == 0:
                    ag = float(lr["all_gap"] or 0.0)
                    tg = float(lr["tv_gap"] or 0.0)
                    if ag >= 3.0 and tg >= 2.0:
                        loco_dirs.append((lr["inferred_parent"], f"loco:{lr['preference']}(+{lr['third_rel']},gap={lr['all_gap']}/{lr['tv_gap']})"))
        if loco_dirs:
            uniq_p = {x[0] for x in loco_dirs}
            if len(uniq_p) == 1:
                best_ev = "; ".join(x[1] for x in loco_dirs[:2])
                direct_votes[p].append((next(iter(uniq_p)), best_ev))
            else:
                anomalies.append(dict(
                    pair_a=a, pair_b=b, panel=rec["panel_a"], site=rec["site_a"],
                    anomaly_class="LOCO_MULTI_TRIO_DIRECTION_CONFLICT",
                    aadr_label=rec["aadr_1d_labels"],
                    details="; ".join(f"{par}:{ev}" for par, ev in loco_dirs),
                ))
                direct_votes[p].append(("CONFLICT_HOLD", "loco_internal_conflict"))

        # Channel B0: Full-sibling parent triangle (if x and y are verified full sibs and p is PC to both -> p is parent of x and y!)
        for cand_par, cand_ch in ((a, b), (b, a)):
            shared_sibs = (sib_neighbors[cand_ch] & pc_neighbors[cand_par]) - {cand_par, cand_ch}
            if shared_sibs:
                s_ex = sorted(shared_sibs)[0]
                direct_votes[p].append((cand_par, f"sibship_triangle({cand_par}_pc_to_fullsibs_{cand_ch}+{s_ex})"))

        # Channel C: Opposite-sex Mendelian mtDNA conflict -> father -> daughter
        # Strictly exclude publications with systemic mtDNA corruption (WangHofmanovaNature2025 16.3%, GretzingerNature2025 17.6%)
        if q["sex_pair"] == "FM" and q["mt_compat"] == "conflict" and not (is_corrupted_mt_pub(a) or is_corrupted_mt_pub(b)):
            father = a if sex_of(a) == "M" else b
            direct_votes[p].append((father, f"oppsex_mtdna_conflict_fd(mt={q['mt_a']}_vs_{q['mt_b']})"))

        # Channel D1: Osteological infant/child (<12 yr) vs adult (>=15 yr)
        def _f(val: str) -> float | None:
            try:
                return float(val) if val != "" else None
            except ValueError:
                return None
        amin_a, amax_a = _f(q["age_min_a"]), _f(q["age_max_a"])
        amin_b, amax_b = _f(q["age_min_b"]), _f(q["age_max_b"])
        if amax_a is not None and amax_a < 12.0 and amin_b is not None and amin_b >= 15.0:
            direct_votes[p].append((b, f"osteology_child({a}_max={amax_a:.1f}y<{b}_min={amin_b:.1f}y)"))
        elif amax_b is not None and amax_b < 12.0 and amin_a is not None and amin_a >= 15.0:
            direct_votes[p].append((a, f"osteology_child({b}_max={amax_b:.1f}y<{a}_min={amin_a:.1f}y)"))

        # Channel D2: Non-overlapping direct radiocarbon outside FRE/MRE sites
        site_low = (q["site_a"] + " " + q["site_b"]).lower()
        is_fre = any(k in site_low for k in FRE_MRE_KEYWORDS)
        if not is_fre and q["direct_c14_a"] in ("True", "1", "yes") and q["direct_c14_b"] in ("True", "1", "yes"):
            be_a, bl_a = _f(q["birth_early_a"]), _f(q["birth_late_a"])
            be_b, bl_b = _f(q["birth_early_b"]), _f(q["birth_late_b"])
            if None not in (be_a, bl_a, be_b, bl_b):
                if bl_a <= be_b - 15.0:
                    direct_votes[p].append((a, f"direct_c14_nonoverlap({a}<={bl_a:.0f}_vs_{b}>={be_b:.0f})"))
                elif bl_b <= be_a - 15.0:
                    direct_votes[p].append((b, f"direct_c14_nonoverlap({b}<={bl_b:.0f}_vs_{a}>={be_a:.0f})"))

    # Helper to test if adding (par -> ch) passes ALL biological and DAG constraints
    def check_add(par: str, ch: str) -> str:
        # 1. Maternal mtDNA conflict guard (outside systematically corrupted mtDNA publications Wang2025 & Gretzinger2025)
        if sex_of(par) == "F":
            p = tuple(sorted((par, ch)))
            if p in qmap and qmap[p]["mt_compat"] == "conflict":
                if is_corrupted_mt_pub(par) or is_corrupted_mt_pub(ch):
                    anomalies.append(dict(
                        pair_a=p[0], pair_b=p[1], panel=qmap[p]["panel_a"], site=qmap[p]["site_a"],
                        anomaly_class="CORRUPTED_PUB_MATERNAL_MTDNA_CONFLICT",
                        aadr_label=qmap[p]["aadr_1d_labels"],
                        details=f"autosomal_oriented_{par}->{ch} despite {qmap[p]['pub_a']} mt={qmap[p]['mt_a']}_vs_{qmap[p]['mt_b']}",
                    ))
                else:
                    return f"MATERNAL_MTDNA_CONFLICT({qmap[p]['mt_a']}_vs_{qmap[p]['mt_b']})"
        # 2. Cycle check
        if has_path(children_of, ch, par):
            return f"DIRECTED_CYCLE({par}->{ch})"
        # 3. Parent count & sex uniqueness
        cur_pars = parents_of[ch]
        if par not in cur_pars:
            if len(cur_pars) >= 2:
                return f"GT2_PARENTS({ch}_already_has_{sorted(cur_pars)})"
            sp = sex_of(par)
            if sp in ("M", "F"):
                same_sex_pars = [x for x in cur_pars if sex_of(x) == sp]
                if same_sex_pars:
                    return f"DUPLICATE_{sp}_PARENT({ch}_already_has_{same_sex_pars})"
        return ""

    resolved_dir: dict[tuple[str, str], tuple[str, str, str]] = {}  # pair -> (parent, tier, evidence)
    conflict_pairs: dict[tuple[str, str], str] = {}

    # Phase 3a: Apply unanimous direct votes first (preferring strongest channels; fail closed on any disagreement)
    for p in sorted(verified_pc):
        if p in y_blocked_pairs:
            continue
        votes = direct_votes.get(p, [])
        if not votes:
            continue
        if any(v[0] == "CONFLICT_HOLD" for v in votes):
            conflict_pairs[p] = "; ".join(v[1] for v in votes)
            continue
        uniq_pars = {v[0] for v in votes}
        if len(uniq_p := uniq_pars) > 1:
            detail = "; ".join(f"{par}:{ev}" for par, ev in votes)
            conflict_pairs[p] = f"MULTI_CHANNEL_CONFLICT({detail})"
            anomalies.append(dict(
                pair_a=p[0], pair_b=p[1], panel=verified_pc[p]["panel_a"], site=verified_pc[p]["site_a"],
                anomaly_class="ORIENTATION_CHANNEL_CONFLICT_HOLD",
                aadr_label=verified_pc[p]["aadr_1d_labels"],
                details=detail,
            ))
            continue
        par = next(iter(uniq_p))
        ch = p[1] if par == p[0] else p[0]
        err = check_add(par, ch)
        if err:
            conflict_pairs[p] = f"DAG_OR_BIO_GUARD({err}; votes={'; '.join(v[1] for v in votes)})"
            anomalies.append(dict(
                pair_a=p[0], pair_b=p[1], panel=verified_pc[p]["panel_a"], site=verified_pc[p]["site_a"],
                anomaly_class="ORIENTATION_DAG_OR_BIO_CONFLICT_HOLD",
                aadr_label=verified_pc[p]["aadr_1d_labels"],
                details=conflict_pairs[p],
            ))
            continue
        ev_str = "; ".join(v[1] for v in votes)
        tier = (
            "TIER1_LOCO_VERIFIED" if any(v[1].startswith("loco:") for v in votes)
            else "TIER1_SIBSHIP_TRIANGLE" if any(v[1].startswith("sibship_triangle") for v in votes)
            else "TIER1_OPPSEX_MTDNA_EXCLUSION" if any(v[1].startswith("oppsex_mtdna") for v in votes)
            else "TIER1_OSTEOLOGY_OR_C14"
        )
        children_of[par].add(ch)
        parents_of[ch].add(par)
        resolved_dir[p] = (par, tier, ev_str)

    # Phase 3b: Iterative Mendelian graph propagation until fixed point
    # Pre-index all stable grand_mid LOCO trios for anchored grandparent chains
    grand_mid_links: list[tuple[str, str, str, str]] = []  # (mid, other1, other2, ev)
    for p, lrows in loco_by_pair.items():
        for lr in lrows:
            if lr["status"] == "stable_preference" and lr["preference"].startswith("grand_mid_"):
                if int(lr["all_loco_changes"]) == 0 and int(lr["tv_loco_changes"]) == 0 and float(lr["all_gap"] or 0) >= 3.0 and float(lr["tv_gap"] or 0) >= 2.0:
                    mid = lr["preference"][len("grand_mid_"):]
                    o1 = lr["pair_b"] if mid == lr["pair_a"] else lr["pair_a"]
                    o2 = lr["third_rel"]
                    if mid in (lr["pair_a"], lr["pair_b"]) and tuple(sorted((mid, o1))) in all_pc_pairs and tuple(sorted((mid, o2))) in all_pc_pairs:
                        grand_mid_links.append((mid, o1, o2, f"grand_mid_chain({mid},gap={lr['all_gap']}/{lr['tv_gap']})"))

    for _round in range(10):
        changed = False
        for p in sorted(verified_pc):
            if p in y_blocked_pairs or p in resolved_dir or p in conflict_pairs:
                continue
            a, b = p
            prop_votes: list[tuple[str, str]] = []

            # Rule P1: Unique-parent saturation (<=1 M parent, <=1 F parent, <=2 total parents)
            for node, other in ((a, b), (b, a)):
                cur_pars = parents_of[node]
                so = sex_of(other)
                if len(cur_pars) >= 2:
                    prop_votes.append((node, f"mendelian_2parents_saturated({node}_parents={','.join(sorted(cur_pars))})"))
                elif so in ("M", "F"):
                    same_sex_pars = [x for x in cur_pars if sex_of(x) == so]
                    if same_sex_pars:
                        prop_votes.append((node, f"mendelian_unique_{so}_parent({node}_already_has_{same_sex_pars[0]})"))

            # Rule P2: Full-sibling shared-parent propagation
            for cand_par, cand_ch in ((a, b), (b, a)):
                sibs_with_par = [s for s in sib_neighbors[cand_ch] if cand_par in parents_of[s]]
                if sibs_with_par:
                    prop_votes.append((cand_par, f"mendelian_fullsib_shared_parent({cand_par}->{sibs_with_par[0]})"))

            # Rule P3: Anchored grand_mid chain
            for mid, o1, o2, gev in grand_mid_links:
                if p == tuple(sorted((mid, o2))) and o1 in parents_of[mid]:
                    prop_votes.append((mid, f"anchored_{gev}_via_{o1}->{mid}"))
                elif p == tuple(sorted((mid, o1))) and o2 in parents_of[mid]:
                    prop_votes.append((mid, f"anchored_{gev}_via_{o2}->{mid}"))

            if not prop_votes:
                continue
            uniq_p = {v[0] for v in prop_votes}
            if len(uniq_p) > 1:
                detail = "; ".join(f"{par}:{ev}" for par, ev in prop_votes)
                conflict_pairs[p] = f"PROPAGATION_CONFLICT({detail})"
                anomalies.append(dict(
                    pair_a=a, pair_b=b, panel=verified_pc[p]["panel_a"], site=verified_pc[p]["site_a"],
                    anomaly_class="PROPAGATION_CONFLICT_HOLD",
                    aadr_label=verified_pc[p]["aadr_1d_labels"],
                    details=detail,
                ))
                continue
            par = next(iter(uniq_p))
            ch = b if par == a else a
            err = check_add(par, ch)
            if err:
                conflict_pairs[p] = f"PROP_GUARD({err}; {prop_votes[0][1]})"
                anomalies.append(dict(
                    pair_a=a, pair_b=b, panel=verified_pc[p]["panel_a"], site=verified_pc[p]["site_a"],
                    anomaly_class="PROPAGATION_DAG_OR_BIO_CONFLICT_HOLD",
                    aadr_label=verified_pc[p]["aadr_1d_labels"],
                    details=conflict_pairs[p],
                ))
                continue
            children_of[par].add(ch)
            parents_of[ch].add(par)
            resolved_dir[p] = (par, "TIER1_MENDELIAN_PROPAGATION", "; ".join(v[1] for v in prop_votes[:2]))
            changed = True
        if not changed:
            break

    # Step 4: Final Global DAG & Biological Integrity Assertion across ALL (base 389 + Study 67 promoted) edges
    # Check 0 cycles, 0 >2 parents, 0 >1 M parent, 0 >1 F parent
    for ch, pars in parents_of.items():
        assert len(pars) <= 2, f"DAG invariant violated: {ch} has >2 parents {pars}"
        m_pars = [x for x in pars if sex_of(x) == "M"]
        f_pars = [x for x in pars if sex_of(x) == "F"]
        assert len(m_pars) <= 1, f"DAG invariant violated: {ch} has >1 father {m_pars}"
        assert len(f_pars) <= 1, f"DAG invariant violated: {ch} has >1 mother {f_pars}"
    # Kahn's topological cycle check
    indeg = Counter()
    nodes = set(children_of.keys()) | set(parents_of.keys())
    for u, chs in children_of.items():
        for v in chs:
            indeg[v] += 1
    q_topo = [n for n in nodes if indeg[n] == 0]
    visited = 0
    while q_topo:
        u = q_topo.pop()
        visited += 1
        for v in children_of.get(u, ()):
            indeg[v] -= 1
            if indeg[v] == 0:
                q_topo.append(v)
    assert visited == len(nodes), f"DAG invariant violated: directed cycle detected ({visited}/{len(nodes)})"

    # Step 5: Write unified outputs & canonical-registry-v1 evidence_layer.jsonl
    pc_disp_rows = []
    promoted_edges: list[tuple[str, str, str, int, str]] = []  # (a, b, parent, markers, source)
    for p, rec in sorted(verified_pc.items()):
        a, b = p
        q = qmap[p]
        if p in y_blocked_pairs:
            otier = "HOLD_Y_MACRO_CONFLICT"
            fpar, fch = "", ""
            oev = f"y_macro_conflict({rec['y_a']}_vs_{rec['y_b']})"
            action = "HOLD_FORENSIC_REVIEW"
        elif p in conflict_pairs:
            otier = "HOLD_ORIENTATION_CONFLICT"
            fpar, fch = "", ""
            oev = conflict_pairs[p]
            action = "HOLD_FORENSIC_REVIEW"
        elif p in resolved_dir:
            fpar, otier, oev = resolved_dir[p]
            fch = b if fpar == a else a
            if p in y_jitter_notes:
                oev = f"{oev}; {y_jitter_notes[p]}"
            # Strict Tier-1 promotion requires >= 5,000 TV markers or LOCO resolution
            ov_tv = int(rec["raw_ov_tv"] or 0)
            if ov_tv >= 5000 or rec["autosomal_class"] == "VERIFIED_PC_LOCO_RESOLVED":
                action = "PROMOTE_DIRECTED_PC"
                promoted_edges.append((
                    a, b, fpar, int(rec["raw_ov_all"] or 0),
                    f"Study 67 ({rec['autosomal_class']}; {otier})",
                ))
            else:
                action = "PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT"
        else:
            otier = "VERIFIED_PC_UNORIENTED"
            fpar, fch = "", ""
            oev = "no_independent_tier1_orientation_channel"
            action = "RETAIN_UNDIRECTED_VERIFIED_PC"

        pc_disp_rows.append(dict(
            pair_a=a, pair_b=b,
            panel_scope=rec["panel_scope"],
            queue_category=rec["queue_category"],
            panel_a=rec["panel_a"], panel_b=rec["panel_b"],
            site_a=rec["site_a"], country_a=rec["country_a"], pub_a=rec["pub_a"],
            sex_a=rec["sex_a"], sex_b=rec["sex_b"], sex_pair=rec["sex_pair"],
            y_a=rec["y_a"], y_b=rec["y_b"], y_compat=rec["y_compat"],
            mt_a=rec["mt_a"], mt_b=rec["mt_b"], mt_compat=rec["mt_compat"],
            aadr_1d_labels=rec["aadr_1d_labels"],
            raw_ov_all=rec["raw_ov_all"], raw_ov_tv=rec["raw_ov_tv"],
            all_delta=rec["all_delta"], tv_delta=rec["tv_delta"],
            masked_all_delta=rec["masked_all_delta"], masked_tv_delta=rec["masked_tv_delta"],
            autosomal_class=rec["autosomal_class"],
            autosomal_evidence=rec["autosomal_evidence"],
            orientation_tier=otier,
            final_parent=fpar, final_child=fch,
            orientation_evidence=oev,
            phase5_action=action,
        ))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out_dir / "study67_all_scored_first_degree.tsv", scored_rows)
    write_tsv(args.out_dir / "study67_verified_pc_disposition.tsv", pc_disp_rows)
    sib_out = [v for k, v in sorted(verified_sibs.items()) if v["source"] != "CALIB_SIB_CTRL_S66"]
    write_tsv(args.out_dir / "study67_verified_full_siblings.tsv", sib_out)
    write_tsv(
        args.out_dir / "study67_forensic_anomalies.tsv",
        anomalies,
        ["pair_a", "pair_b", "panel", "site", "anomaly_class", "aadr_label", "details"],
    )

    # Cemetery-level pedigree reconstruction summary (combining Study 67 newly promoted + unoriented PC + full sibs)
    cem: dict[tuple[str, str, str], dict] = {}
    for r in pc_disp_rows:
        key = (r["panel_a"], r["country_a"], r["site_a"])
        st = cem.setdefault(key, dict(
            primary_panel=r["panel_a"], country=r["country_a"], site=r["site_a"],
            n_promoted_directed_pc=0, n_low_tv_directed_pc=0, n_unoriented_pc=0,
            n_held_pc=0, n_verified_full_sibs=0, people=set(),
        ))
        st["people"].update((r["pair_a"], r["pair_b"]))
        if r["phase5_action"] == "PROMOTE_DIRECTED_PC":
            st["n_promoted_directed_pc"] += 1
        elif r["phase5_action"] == "PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT":
            st["n_low_tv_directed_pc"] += 1
        elif r["phase5_action"] == "RETAIN_UNDIRECTED_VERIFIED_PC":
            st["n_unoriented_pc"] += 1
        else:
            st["n_held_pc"] += 1
    for s in sib_out:
        pa = profs.get(s["pair_a"], {})
        key = (s["panel_a"], pa.get("country", ""), s["site_a"])
        st = cem.setdefault(key, dict(
            primary_panel=s["panel_a"], country=pa.get("country", ""), site=s["site_a"],
            n_promoted_directed_pc=0, n_low_tv_directed_pc=0, n_unoriented_pc=0,
            n_held_pc=0, n_verified_full_sibs=0, people=set(),
        ))
        st["n_verified_full_sibs"] += 1
        st["people"].update((s["pair_a"], s["pair_b"]))

    cem_rows = []
    for st in sorted(cem.values(), key=lambda x: (-(x["n_promoted_directed_pc"] + x["n_unoriented_pc"] + x["n_verified_full_sibs"]), x["primary_panel"], x["site"])):
        cem_rows.append(dict(
            primary_panel=st["primary_panel"], country=st["country"], site=st["site"],
            n_pedigree_people=len(st["people"]),
            n_promoted_directed_pc=st["n_promoted_directed_pc"],
            n_low_tv_directed_pc=st["n_low_tv_directed_pc"],
            n_unoriented_pc=st["n_unoriented_pc"],
            n_held_pc=st["n_held_pc"],
            n_verified_full_sibs=st["n_verified_full_sibs"],
        ))
    write_tsv(args.out_dir / "study67_cemetery_summary.tsv", cem_rows)

    # Export canonical-registry-v1 role: evidence JSONL (strict Tier-1 directed parent_child arms, 0 coordinate links)
    ev_path = args.out_dir / "evidence_layer.jsonl"
    check_ids = sorted({x for a, b, _, _, _ in promoted_edges for x in (a, b)})
    with ev_path.open("w", encoding="utf-8", newline="\n") as f:
        header = dict(
            build="GRCh37",
            kind="evidence_layer",
            map_id="grch37_1240k_std",
            min_cm="4",
            name=f"Study 67 atlas-wide unannotated & global directed parent-child pedigrees (n={len(promoted_edges)})",
            schema=1,
        )
        f.write(json.dumps(header, sort_keys=True) + "\n")
        for gid in check_ids:
            mid = profs[gid]["master_id"]
            f.write(json.dumps({"id": gid, "kind": "person_check", "master_id": mid}, sort_keys=True) + "\n")
        for a, b, par, markers, src in sorted(promoted_edges):
            arm = dict(
                a=a, b=b, copy="unknown", detection=None,
                evidence="parent_child", kind="arm",
                markers=markers, parent=par, source=src,
            )
            f.write(json.dumps(arm, sort_keys=True) + "\n")

    print("=== STUDY 67 SOLVER SUMMARY ===")
    print(f"Total scored non-control pairs: {len(scored_rows)}")
    print("Autosomal classes:", Counter(r["autosomal_class"] for r in scored_rows))
    print(f"Verified PC pairs: {len(pc_disp_rows)}")
    print("Orientation tiers:", Counter(r["orientation_tier"] for r in pc_disp_rows))
    print("Phase 5 actions  :", Counter(r["phase5_action"] for r in pc_disp_rows))
    print(f"Verified full siblings (non-calib): {len(sib_out)}")
    print(f"Forensic anomalies logged: {len(anomalies)} {Counter(a['anomaly_class'] for a in anomalies)}")
    print(f"Exported evidence_layer.jsonl: {len(check_ids)} person_check + {len(promoted_edges)} strict Tier-1 directed PC arms (DAG verified: 0 cycles, 0 >2 parents, 0 >1 M/F parent)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
