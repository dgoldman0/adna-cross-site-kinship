#!/usr/bin/env python3
"""Study 67 Phase 1 — Build Atlas-Wide Unannotated First-Degree Candidate Queue (Zero Compute).

Enumerates all non-held, non-Study-66-audited measured linked pairs and unseen AADR 1.*d
pairs across all 43 panels of genetic-networks release 0974284a, attaches exact Y/mt tree
compatibility (trees.tsv + y_crosswalk.tsv + lineages.jsonl), sex, osteological age-at-death,
and calendar bounds, plus 24 stratified Study 66 verified PC controls and 24 sibling controls.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
    y_par: dict[str, str] = {}
    mt_par: dict[str, str] = {}
    with trees_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sys_name = r["system"].strip()
            br = r["branch"].strip()
            par = r["parent"].strip()
            if sys_name == "Y":
                y_par[br] = par
            elif sys_name == "mt":
                mt_par[br] = par
    return y_par, mt_par


def ancestors(branch: str, parent_map: dict[str, str]) -> set[str]:
    out = {branch}
    cur = branch
    for _ in range(200):
        p = parent_map.get(cur)
        if not p or p in out:
            break
        out.add(p)
        cur = p
    return out


def tree_compat(b1: str, b2: str, parent_map: dict[str, str], system: str) -> str:
    c1, c2 = clean_branch(b1), clean_branch(b2)
    if not c1 or not c2:
        return "missing"
    if c1 == c2:
        return "exact"
    # Direct tree ancestry if both nodes exist in canonical tree
    in1 = c1 in parent_map
    in2 = c2 in parent_map
    if in1 and in2:
        a1 = ancestors(c1, parent_map)
        a2 = ancestors(c2, parent_map)
        if c1 in a2 or c2 in a1:
            return "nested"
        return "conflict"
    # Fallback for ISOGG/non-tree strings (e.g., Poseidon R1a1a1b1a2b3a4a2 vs R1a1a1b1a2b3a, or mt with +152)
    if system == "mt":
        s1, s2 = c1.split("+")[0], c2.split("+")[0]
        if s1 == s2:
            return "nested"
        if s1.startswith(s2) or s2.startswith(s1):
            return "nested"
        # Check tree on stripped base
        if s1 in parent_map and s2 in parent_map:
            a1, a2 = ancestors(s1, parent_map), ancestors(s2, parent_map)
            if s1 in a2 or s2 in a1:
                return "nested"
        return "conflict"
    # For Y: if both look like ISOGG paths (no '-') check prefix nesting
    if "-" not in c1 and "-" not in c2:
        if c1.startswith(c2) or c2.startswith(c1):
            return "nested"
        return "conflict"
    # Mixed YFull vs ISOGG unmapped: check major clade letter only -> unknown_mixed unless different macrohaplogroup
    if c1[0] != c2[0]:
        return "conflict_macro"
    return "unmapped_same_macro"


def load_lineages(lineages_jsonl: Path, crosswalk_tsv: Path) -> tuple[dict[str, str], dict[str, str]]:
    cw_map: dict[str, str] = {}
    if crosswalk_tsv.is_file():
        with crosswalk_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("status") == "mapped" and r.get("observation_id") and r.get("target_branch"):
                    cw_map[r["observation_id"]] = r["target_branch"]

    # Rank support: supported > reported; ignore uncertain/null
    rank = {"supported": 3, "reported": 2}
    y_best: dict[str, tuple[int, str]] = {}
    mt_best: dict[str, tuple[int, str]] = {}
    with lineages_jsonl.open(encoding="utf-8") as f:
        for line in f:
            obj = json.loads(line)
            if obj.get("kind") != "observation":
                continue
            sup = obj.get("support", "")
            rk = rank.get(sup, 0)
            if rk == 0:
                continue
            pid = obj.get("person", "")
            oid = obj.get("id", "")
            sys_name = obj.get("system", "")
            br = cw_map.get(oid) or obj.get("branch")
            br = clean_branch(br)
            if not pid or not br:
                continue
            target = y_best if sys_name == "Y" else mt_best if sys_name == "mt" else None
            if target is None:
                continue
            prev = target.get(pid)
            if prev is None or rk > prev[0] or (rk == prev[0] and len(br) > len(prev[1])):
                target[pid] = (rk, br)
    return {k: v[1] for k, v in y_best.items()}, {k: v[1] for k, v in mt_best.items()}


def parse_sex(prof: dict[str, str]) -> str:
    for col in ("sex_pedigree", "sex_aadr"):
        s = (prof.get(col) or "").strip().upper()
        if s in ("M", "F"):
            return s
    return "U"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", required=True, type=Path, help="Path to genetic-networks release dir (0974284a)")
    ap.add_argument("--profiles-tsv", required=True, type=Path, help="Study 66 unified_historical_profiles.tsv")
    ap.add_argument("--s66-disposition-tsv", required=True, type=Path, help="Study 66 module_a1_final_disposition.tsv")
    ap.add_argument("--s66-first-degree-tsv", required=True, type=Path, help="Study 66 phase2a_first_degree_global.tsv")
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    reg = args.registry
    ctx = reg / "context" / "merged"

    # Load unified profiles
    profs: dict[str, dict[str, str]] = {}
    with args.profiles_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            profs[r["genetic_id"]] = r

    # Load merged.jsonl people and links
    people: dict[str, dict] = {}
    link_segs: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with (reg / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            obj = json.loads(line)
            k = obj.get("kind")
            if k == "person":
                people[obj["id"]] = obj
            elif k == "link":
                pair = tuple(sorted((obj["a"], obj["b"])))
                link_segs[pair].append(obj)

    # Load pedigrees.jsonl arms & births
    held_pairs: set[tuple[str, str]] = set()
    dir_pc_pairs: dict[tuple[str, str], str] = {}
    arm_evidence: dict[tuple[str, str], set[str]] = defaultdict(set)
    births: dict[str, dict] = {}
    with (ctx / "pedigrees.jsonl").open(encoding="utf-8") as f:
        for line in f:
            obj = json.loads(line)
            k = obj.get("kind")
            if k == "birth":
                births[obj["person"]] = obj
            elif k == "arm":
                pair = tuple(sorted((obj["a"], obj["b"])))
                ev = obj.get("evidence", "")
                arm_evidence[pair].add(ev)
                if ev == "hold":
                    held_pairs.add(pair)
                elif ev == "parent_child" and obj.get("parent", "unknown") != "unknown":
                    dir_pc_pairs[pair] = obj["parent"]

    # Load Study 66 audited pairs and sibling controls
    s66_aud: dict[tuple[str, str], dict[str, str]] = {}
    with args.s66_disposition_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s66_aud[tuple(sorted((r["pair_a"], r["pair_b"])))] = r

    s66_sib_ctrls: list[tuple[str, str]] = []
    with args.s66_first_degree_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["pair_kind"] == "sibling_control":
                p = tuple(sorted((r["pair_a"], r["pair_b"])))
                if p not in held_pairs:
                    s66_sib_ctrls.append(p)

    # Pick 24 stratified Study 66 verified strict PC controls (diverse panels, both sexes)
    pc_ctrl_candidates = []
    for p, r in sorted(s66_aud.items()):
        if p in held_pairs:
            continue
        if r["phase3_action"] == "PROMOTE_DIRECTED_PC" and r["autosomal_tier"] == "VERIFIED_PC_GLOBAL_STRONG":
            if p in link_segs:
                pc_ctrl_candidates.append((r["primary_panel"], p))
    pc_ctrl_set: list[tuple[str, str]] = []
    panel_cap: Counter[str] = Counter()
    for pan, p in pc_ctrl_candidates:
        if panel_cap[pan] < 3:
            pc_ctrl_set.append(p)
            panel_cap[pan] += 1
            if len(pc_ctrl_set) >= 24:
                break
    for pan, p in pc_ctrl_candidates:
        if len(pc_ctrl_set) >= 24:
            break
        if p not in pc_ctrl_set:
            pc_ctrl_set.append(p)
    assert len(pc_ctrl_set) == 24, f"Expected 24 PC controls, got {len(pc_ctrl_set)}"
    assert len(s66_sib_ctrls) == 24, f"Expected 24 SIB controls, got {len(s66_sib_ctrls)}"

    # Load trees & lineages
    y_par, mt_par = load_trees(ctx / "trees.tsv")
    y_calls, mt_calls = load_lineages(ctx / "lineages.jsonl", ctx / "y_crosswalk.tsv")

    # Parse all AADR 1.*d labels across all 13,955 profiles
    m2g: dict[str, list[str]] = defaultdict(list)
    for gid, r in profs.items():
        m2g[r["master_id"]].append(gid)
        m2g[gid].append(gid)

    aadr_1d_labels: dict[tuple[str, str], set[str]] = defaultdict(set)
    for gid, r in profs.items():
        fam = (r.get("family_raw") or "").strip()
        if not fam or fam in ("..", "n/a"):
            continue
        for tok in fam.split(","):
            parts = [x.strip() for x in tok.strip().split(":")]
            if len(parts) < 3:
                continue
            rel = parts[0]
            if not rel.startswith("1."):
                continue
            ca, cb = m2g.get(parts[1], []), m2g.get(parts[2], [])
            if not ca or not cb:
                continue
            a, b = ca[0], cb[0]
            if a == b:
                continue
            pair = tuple(sorted((a, b)))
            aadr_1d_labels[pair].add(rel)

    # Identify all pairs belonging to Track B panels
    track_b_panels = {"late_medieval_early_modern_europe", "balkans_adriatic_ia"}

    # Build candidate universe:
    # 1. All non-held, non-S66, non-already-directed-PC measured links
    # 2. All non-held, non-S66, non-already-directed-PC AADR 1.*d pairs
    # 3. 24 PC_CTRL + 24 SIB_CTRL calibration anchors
    cand_pairs = (set(link_segs.keys()) | set(aadr_1d_labels.keys())) - held_pairs - set(s66_aud.keys()) - set(dir_pc_pairs.keys())
    all_pairs_tagged: dict[tuple[str, str], str] = {}
    for p in sorted(cand_pairs):
        lbls = sorted(aadr_1d_labels.get(p, ()))
        lbl_str = ";".join(lbls).lower()
        if any(w in lbl_str for w in ("mother", "father", "son", "daughter", "parent")):
            all_pairs_tagged[p] = "AADR_UNSEEN_EXPLICIT_PC"
        elif lbls and all(any(w in x.lower() for w in ("brother", "sister", "sib")) for x in lbls):
            all_pairs_tagged[p] = "AADR_LABELED_SIBLING"
        elif lbls:
            all_pairs_tagged[p] = "AADR_GENERIC_1D"
        else:
            all_pairs_tagged[p] = "UNANNOTATED_LINK"

    # Add calibration controls (if a SIB_CTRL happens to be in cand_pairs, tag it SIB_CTRL so no duplicate rows)
    for p in pc_ctrl_set:
        all_pairs_tagged[p] = "CALIB_PC_CTRL"
    for p in s66_sib_ctrls:
        all_pairs_tagged[p] = "CALIB_SIB_CTRL"

    queue_rows = []
    for a, b in sorted(all_pairs_tagged):
        pa = profs.get(a, {})
        pb = profs.get(b, {})
        if not pa or not pb:
            continue
        sex_a, sex_b = parse_sex(pa), parse_sex(pb)
        sex_pair = "".join(sorted((sex_a, sex_b)))
        ya, yb = y_calls.get(a, ""), y_calls.get(b, "")
        mta, mtb = mt_calls.get(a, ""), mt_calls.get(b, "")
        y_comp = tree_compat(ya, yb, y_par, "Y") if (sex_a == "M" and sex_b == "M") else "na_non_mm"
        mt_comp = tree_compat(mta, mtb, mt_par, "mt")
        pan_a, pan_b = pa.get("primary_panel", ""), pb.get("primary_panel", "")
        site_a, site_b = pa.get("site", ""), pb.get("site", "")
        segs = link_segs.get((a, b), [])
        tot_cm = round(sum(float(s.get("cm", 0.0) or 0.0) for s in segs), 2)
        is_tb = int(pan_a in track_b_panels or pan_b in track_b_panels)
        lbls = sorted(aadr_1d_labels.get((a, b), ()))
        queue_rows.append(dict(
            pair_a=a,
            pair_b=b,
            queue_category=all_pairs_tagged[(a, b)],
            has_measured_link=int(bool(segs)),
            n_link_segments=len(segs),
            sum_link_cm=tot_cm,
            existing_arm_types=",".join(sorted(arm_evidence.get((a, b), ()))),
            aadr_1d_labels=";".join(lbls),
            panel_a=pan_a,
            panel_b=pan_b,
            is_track_b=is_tb,
            site_a=site_a,
            site_b=site_b,
            same_site=int(site_a != "" and site_a == site_b),
            country_a=pa.get("country", ""),
            country_b=pb.get("country", ""),
            pub_a=pa.get("publication", ""),
            pub_b=pb.get("publication", ""),
            sex_a=sex_a,
            sex_b=sex_b,
            sex_pair=sex_pair,
            y_a=ya,
            y_b=yb,
            y_compat=y_comp,
            mt_a=mta,
            mt_b=mtb,
            mt_compat=mt_comp,
            age_class_a=pa.get("age_class", ""),
            age_class_b=pb.get("age_class", ""),
            age_min_a=pa.get("age_min_yr", ""),
            age_max_a=pa.get("age_max_yr", ""),
            age_min_b=pb.get("age_min_yr", ""),
            age_max_b=pb.get("age_max_yr", ""),
            birth_early_a=pa.get("birth_early", ""),
            birth_late_a=pa.get("birth_late", ""),
            birth_early_b=pb.get("birth_early", ""),
            birth_late_b=pb.get("birth_late", ""),
            direct_c14_a=pa.get("direct_c14", ""),
            direct_c14_b=pb.get("direct_c14", ""),
        ))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out_dir / "candidate_queue.tsv", queue_rows)

    # Summarize cemetery pedigree gaps (same-site non-control candidate links)
    site_stats: dict[tuple[str, str, str], dict] = {}
    for r in queue_rows:
        if r["queue_category"].startswith("CALIB_"):
            continue
        if not r["same_site"]:
            continue
        key = (r["panel_a"], r["country_a"], r["site_a"])
        st = site_stats.setdefault(key, dict(
            primary_panel=r["panel_a"], country=r["country_a"], site=r["site_a"],
            n_candidate_pairs=0, n_unannot_links=0, n_aadr_explicit_pc=0,
            n_aadr_generic_1d=0, n_aadr_sib=0, people=set(), sex_known=set(), age_known=set(),
        ))
        st["n_candidate_pairs"] += 1
        if r["queue_category"] == "UNANNOTATED_LINK":
            st["n_unannot_links"] += 1
        elif r["queue_category"] == "AADR_UNSEEN_EXPLICIT_PC":
            st["n_aadr_explicit_pc"] += 1
        elif r["queue_category"] == "AADR_GENERIC_1D":
            st["n_aadr_generic_1d"] += 1
        elif r["queue_category"] == "AADR_LABELED_SIBLING":
            st["n_aadr_sib"] += 1
        for side in ("a", "b"):
            pid = r[f"pair_{side}"]
            st["people"].add(pid)
            if r[f"sex_{side}"] in ("M", "F"):
                st["sex_known"].add(pid)
            if r[f"age_class_{side}"] not in ("", "unknown"):
                st["age_known"].add(pid)

    gap_rows = []
    for st in sorted(site_stats.values(), key=lambda x: (-x["n_candidate_pairs"], x["primary_panel"], x["site"])):
        gap_rows.append(dict(
            primary_panel=st["primary_panel"],
            country=st["country"],
            site=st["site"],
            n_candidate_pairs=st["n_candidate_pairs"],
            n_linked_people=len(st["people"]),
            n_unannot_links=st["n_unannot_links"],
            n_aadr_explicit_pc=st["n_aadr_explicit_pc"],
            n_aadr_generic_1d=st["n_aadr_generic_1d"],
            n_aadr_sib=st["n_aadr_sib"],
            n_sex_known=len(st["sex_known"]),
            n_age_known=len(st["age_known"]),
        ))
    write_tsv(args.out_dir / "cemetery_pedigree_gaps.tsv", gap_rows)

    # Provenance inputs.tsv
    inputs_rows = [
        dict(
            input_id="genetic-networks/releases/0974284a/checksums.tsv",
            public_source_accession="genetic-networks canonical-registry-v1 release 0974284a",
            sha256=sha256_file(reg / "checksums.tsv"),
            notes="Base 43-panel + 10-evidence-layer release (13,955 people, 3,856 linked pairs, 389 directed PC arms)",
        ),
        dict(
            input_id="66_historical_metadata_and_pedigrees/outputs/unified_historical_profiles.tsv",
            public_source_accession="Study 66 unified historical profiles (AADR v66.p1 + 43 panels)",
            sha256=sha256_file(args.profiles_tsv),
            notes="13,955 canonical historical/osteological/date profiles",
        ),
        dict(
            input_id="66_historical_metadata_and_pedigrees/outputs/module_a1_final_disposition.tsv",
            public_source_accession="Study 66 Module A1 audited parent-child disposition",
            sha256=sha256_file(args.s66_disposition_tsv),
            notes="452 previously audited AADR parent-child pairs (source of 24 PC calibration controls)",
        ),
    ]
    write_tsv(args.out_dir / "inputs.tsv", inputs_rows)

    cats = Counter(r["queue_category"] for r in queue_rows)
    tb_cnt = sum(r["is_track_b"] for r in queue_rows if not r["queue_category"].startswith("CALIB_"))
    print(f"Built candidate_queue.tsv: {len(queue_rows)} total rows ({len(queue_rows)-48} candidates + 48 calibration controls)")
    for k, v in sorted(cats.items()):
        print(f"  {k:28s}: {v}")
    print(f"  Track B candidate pairs     : {tb_cnt}")
    print(f"  Cemeteries in gaps table    : {len(gap_rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
