#!/usr/bin/env python3
"""Study 66 Phase 2A-Full — Comprehensive `genetic_kinship 0.2.3` Unordered-Trio Audit.

Runs unordered 152-history joint `genetic_kinship` trios using global kin-free
`cohort_role=isolated` ancestry-matched peers from the 41-panel OOF-SVD embedding across:
  1. KFJ_HOLD        : All 14 KFJ dense-family `unstable_prediction` holds
  2. NON_PC_AND_ROH  : Both `NON_PC` candidates (KFJ017xKFJ043, MGS022xMGS423) + ROH/damage
                       pairs that have genotyped 3rd relatives
  3. TIER2_COPARENT  : All 16 Tier-2 same-sex co-parent hypotheses (direct `separate_1_1` check)
  4. UNORIENTED_SS   : All 44 chained unoriented same-sex pairs (up to 3 highest-value trios each)

Also computes pairwise/implied orientation verdicts from every trio where a directed pedigree
is uniquely favored within 2 LL on both `all` and `tv` markers (`separate_1_1`,
`parent_siblings`, `branches_1_1`, `descent_1_1` with anchored 3rd relative, etc.).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import time

import numpy as np

TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def implied_edge_between(top_row: dict, a: str, b: str) -> str:
    """Return directed relation implied between focal pair (a, b) by a trio template row."""
    from genetic_network.pedigrees.families import families

    fam_map = {f.name: f for f in families()}
    f = fam_map[top_row["template"]]
    role_to_person = {"A": top_row["a"], "B": top_row["b"], "C": top_row["c"]}
    edges = {(role_to_person.get(u, u), role_to_person.get(v, v)) for u, v in f.edges}
    if (a, b) in edges:
        return f"{a}->{b}"
    if (b, a) in edges:
        return f"{b}->{a}"
    # Check full siblings (shared two parents X, Y)
    parents_of = defaultdict(set)
    for u, v in edges:
        parents_of[v].add(u)
    shared_p = parents_of[a] & parents_of[b]
    if len(shared_p) >= 2:
        return "full_siblings"
    if len(shared_p) == 1:
        return "half_siblings"
    # Check grandparent/grandchild
    for mid in parents_of[b]:
        if a in parents_of[mid]:
            return f"grand({a}->{mid}->{b})"
    for mid in parents_of[a]:
        if b in parents_of[mid]:
            return f"grand({b}->{mid}->{a})"
    return "other_or_unrel"


def build_trio_manifest(
    gid_set: set[str],
    profs: dict[str, dict[str, str]],
    p2a: dict[tuple[str, str], dict[str, str]],
    ss_rows: list[dict[str, str]],
    merged_jsonl: Path,
) -> list[dict]:
    m2g = {}
    for g, r in profs.items():
        if g in gid_set:
            m2g[r["master_id"]] = g
            m2g[g] = g

    fam_rel: dict[str, dict[str, str]] = defaultdict(dict)
    for g, r in profs.items():
        if g not in gid_set:
            continue
        for tok in r.get("family_raw", "").split(","):
            parts = tok.strip().split(":")
            if len(parts) >= 3:
                rel = parts[0].strip()
                u, v = m2g.get(parts[1].strip()), m2g.get(parts[2].strip())
                if u and v and u != v and u in gid_set and v in gid_set:
                    fam_rel[u][v] = rel
                    fam_rel[v][u] = rel

    net_adj: dict[str, set[str]] = defaultdict(set)
    with merged_jsonl.open(encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if "a" in o and "b" in o:
                u, v = o["a"], o["b"]
                if u in gid_set and v in gid_set:
                    net_adj[u].add(v)
                    net_adj[v].add(u)

    def all_nbrs(x: str) -> set[str]:
        return (set(fam_rel[x]) | net_adj[x]) - {x}

    def is_1d(u: str, v: str) -> bool:
        r = fam_rel[u].get(v, "")
        return "1.0d" in r or r.startswith("1d")

    def is_2d(u: str, v: str) -> bool:
        r = fam_rel[u].get(v, "")
        return "2.0d" in r or "2.5d" in r

    manifest: list[dict] = []
    seen_key: set[tuple[str, str, str, str, str]] = set()

    def add_trio(group: str, a: str, b: str, c: str, rationale: str) -> None:
        if a not in gid_set or b not in gid_set or c not in gid_set or len({a, b, c}) != 3:
            return
        pa, pb = sorted((a, b))
        key = (group, pa, pb, c, "")
        if key in seen_key:
            return
        seen_key.add(key)
        manifest.append(dict(group=group, pair_a=pa, pair_b=pb, third=c, rationale=rationale))

    # 1. Explicit curated trios for all 14 KFJ dense-family holds
    kfj_trios = [
        ("KFJ009.AG", "KFJ010.AG", "KFJ020.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ009.AG", "KFJ010.AG", "KFJ021.AG", "3gen_KFJ009_KFJ010_KFJ021"),
        ("KFJ009.AG", "KFJ012.AG", "KFJ020.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ012.AG", "KFJ020.AG", "KFJ009.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ009.AG", "KFJ017.AG", "KFJ020.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ017.AG", "KFJ020.AG", "KFJ009.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ009.AG", "KFJ022.AG", "KFJ020.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ020.AG", "KFJ022.AG", "KFJ009.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ009.AG", "KFJ040.AG", "KFJ020.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ020.AG", "KFJ040.AG", "KFJ009.AG", "coparents_KFJ009_KFJ020"),
        ("KFJ007.AG", "KFJ020.AG", "KFJ006.AG", "3gen_KFJ020_KFJ007_KFJ006"),
        ("KFJ007.AG", "KFJ020.AG", "KFJ011.AG", "coparents_KFJ020_KFJ011_of_KFJ007"),
        ("KFJ007.AG", "KFJ020.AG", "KFJ043.AG", "3gen_KFJ043_KFJ020_KFJ007"),
        ("KFJ017.AG", "KFJ018.AG", "KFJ009.AG", "3gen_KFJ009_KFJ017_KFJ018"),
        ("KFJ017.AG", "KFJ018.AG", "KFJ020.AG", "3gen_KFJ020_KFJ017_KFJ018"),
        ("KFJ020.AG", "KFJ037.AG", "KFJ041.AG", "coparents_KFJ020_KFJ041_of_KFJ037"),
        ("KFJ020.AG", "KFJ045.AG", "KFJ041.AG", "coparents_KFJ020_KFJ041_of_KFJ045"),
        ("KFJ013.AG", "KFJ016.AG", "KFJ023.AG", "parent_sibs_KFJ016_to_KFJ013_KFJ023"),
        ("KFJ013.AG", "KFJ016.AG", "KFJ043.AG", "3gen_KFJ043_KFJ016_KFJ013"),
        ("KFJ013.AG", "KFJ016.AG", "KFJ020.AG", "avuncular_KFJ016_KFJ020_KFJ013"),
    ]
    for a, b, c, rat in kfj_trios:
        add_trio("KFJ_HOLD", a, b, c, rat)

    # 2. Both NON_PC candidates + ROH/damage pairs with genotyped 3rd relatives
    nonpc_roh_trios = [
        ("KFJ017.AG", "KFJ043.AG", "KFJ020.AG", "NON_PC_grandmother_KFJ043_KFJ020_KFJ017"),
        ("KFJ017.AG", "KFJ043.AG", "KFJ009.AG", "NON_PC_check_with_mother_KFJ009"),
        ("MGS022.AG", "MGS423.AG", "MGS417.AG", "NON_PC_MGS022_MGS423_with_1d_MGS417"),
        ("MGS022.AG", "MGS423.AG", "MGS446.AG", "NON_PC_MGS022_MGS423_with_son_MGS446"),
        ("MGS022.AG", "MGS423.AG", "MGS223.AG", "NON_PC_MGS022_MGS423_with_sib_MGS223"),
        ("MGS022.AG", "MGS423.AG", "MGS306.AG", "NON_PC_MGS022_MGS423_with_bro_MGS306"),
        ("MGS022.AG", "MGS423.AG", "MGS171.AG", "NON_PC_MGS022_MGS423_with_mom_MGS171"),
        ("I12792.AG", "I12793.AG", "I12790.AG", "ROH_Tregunnel_with_2.5d_I12790"),
        ("I12759.AG", "I12763.AG", "I12758.AG", "ROH_PuntaDeLaPena_with_2.5d_I12758"),
        ("I17109.AG", "I8239.AG",  "I8236.AG",  "ROH_Tayopa_with_I8236"),
        ("I20224.AG", "I20225.AG", "I20258.AG", "ROH_Degirmendere_with_2d_I20258"),
        ("I20224.AG", "I20225.AG", "I20230.AG", "ROH_Degirmendere_with_2.5d_I20230"),
        ("I3718.AG",  "I5879.AG",  "I5890.AG",  "ROH_Deriivka_with_bro_I5890"),
        ("I5099.SG",  "I8793.AG",  "I8794.AG",  "ROH_Polgar_with_bro_I8794"),
    ]
    for a, b, c, rat in nonpc_roh_trios:
        add_trio("NON_PC_AND_ROH", a, b, c, rat)

    # 3. All 16 Tier-2 co-parent hypotheses (verify `separate_1_1` directly!)
    for r in ss_rows:
        if r["orientation_tier"] != "TIER2_COPARENT_HYPOTHESIS":
            continue
        a, b = r["pair_a"], r["pair_b"]
        ev = r.get("tier2_evidence", "")
        # Extract candidate co-parent ID from coparent_no_rel(<CID>_unrelated_to_...)
        cands = []
        for tok in ev.split(";"):
            tok = tok.strip()
            if tok.startswith("coparent_no_rel(") and "_unrelated_to_" in tok:
                cid = tok[len("coparent_no_rel("):].split("_unrelated_to_")[0]
                if cid in gid_set:
                    cands.append(cid)
        if not cands:
            na, nb = all_nbrs(a) - {b}, all_nbrs(b) - {a}
            cands = sorted((na ^ nb))[:2]
        for cid in cands[:2]:
            add_trio("TIER2_COPARENT", a, b, cid, f"verify_tier2_coparent_{cid}")

    # 4. All chained pairs among the 57 UNORIENTED_NEEDS_PAPER_OR_COPY same-sex pairs
    for r in ss_rows:
        if r["orientation_tier"] != "UNORIENTED_NEEDS_PAPER_OR_COPY":
            continue
        a, b = r["pair_a"], r["pair_b"]
        na, nb = all_nbrs(a) - {b}, all_nbrs(b) - {a}
        only_a = sorted(na - nb)
        only_b = sorted(nb - na)
        comm = sorted(na & nb)

        # Rank candidate 3rd relatives by diagnostic power:
        #   tier 0: only_a / only_b with 1d link (tests `separate_1_1` -> unique orientation!)
        #   tier 1: comm with 1d to BOTH (tests `parent_siblings` vs `descent_1_1` vs `branches_1_1`)
        #   tier 2: comm with 1d to one and 2d to other (tests avuncular / grandparent / half-sib!)
        #   tier 3: only_a / only_b any link (tests `separate_1_2` etc.)
        #   tier 4: comm any other link
        scored_cands: list[tuple[int, str, str]] = []
        for c in only_a:
            prio = 0 if is_1d(a, c) else 3
            scored_cands.append((prio, c, f"onlyA_{fam_rel[a].get(c, 'net')}"))
        for c in only_b:
            prio = 0 if is_1d(b, c) else 3
            scored_cands.append((prio, c, f"onlyB_{fam_rel[b].get(c, 'net')}"))
        for c in comm:
            d1a, d1b = is_1d(a, c), is_1d(b, c)
            if d1a and d1b:
                prio = 1
            elif d1a or d1b:
                prio = 2
            else:
                prio = 4
            scored_cands.append((prio, c, f"comm_A:{fam_rel[a].get(c,'net')}_B:{fam_rel[b].get(c,'net')}"))
        scored_cands.sort(key=lambda x: (x[0], x[1]))
        # Pick up to 3 diverse candidates (max 2 from same priority bucket unless needed)
        chosen = []
        for prio, c, rat in scored_cands:
            if len(chosen) >= 3:
                break
            chosen.append((c, rat))
        for c, rat in chosen:
            add_trio("UNORIENTED_SS", a, b, c, rat)

    return manifest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--embedding", required=True, type=Path)
    ap.add_argument("--profiles-tsv", required=True, type=Path)
    ap.add_argument("--phase2a-tsv", required=True, type=Path)
    ap.add_argument("--samesex-tsv", required=True, type=Path)
    ap.add_argument("--merged-jsonl", required=True, type=Path)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--k-peers", type=int, default=30)
    args = ap.parse_args()

    from genetic_kinship import fit_unordered_trio

    t0 = time.monotonic()
    with (args.bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    gid_map = {r["genetic_id"]: i for i, r in enumerate(rows)}
    gid_set = set(gid_map)

    with args.profiles_tsv.open(encoding="utf-8", newline="") as f:
        profs = {r["genetic_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    with args.phase2a_tsv.open(encoding="utf-8", newline="") as f:
        p2a = {(r["pair_a"], r["pair_b"]): r for r in csv.DictReader(f, delimiter="\t")}
    with args.samesex_tsv.open(encoding="utf-8", newline="") as f:
        ss_rows = list(csv.DictReader(f, delimiter="\t"))

    manifest = build_trio_manifest(gid_set, profs, p2a, ss_rows, args.merged_jsonl)
    print(
        f"[{time.monotonic()-t0:.1f}s] Built manifest: {len(manifest)} trios "
        f"({Counter(m['group'] for m in manifest)})",
        flush=True,
    )

    with np.load(args.embedding, allow_pickle=False) as z:
        emb = np.asarray(z["embedding"], dtype=np.float32)
        r_all = np.asarray(z["r_all"], dtype=np.float32)
        n_called = np.asarray(z["n_called"], dtype=np.int32)

    chrs, cms, bps, tv = [], [], [], []
    with (args.bundle / "markers.snp").open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chrs.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            tv.append((p[4].upper(), p[5].upper()) in TV_PAIRS)
    chrs_a = np.array(chrs, dtype=np.int32)
    cms_a = np.array(cms, dtype=np.float64)
    bps_a = np.array(bps, dtype=np.int32)
    tv_a = np.array(tv, dtype=bool)
    nsnp = len(chrs_a)

    z = np.load(args.bundle / "panel.npz", allow_pickle=False)
    packed = z["packed_mat"]
    print(f"[{time.monotonic()-t0:.1f}s] Loaded bundle & embedding; starting trios...", flush=True)

    def unpack_rows(idxs: list[int]) -> np.ndarray:
        sub = packed[idxs]
        out = np.empty((len(idxs), sub.shape[1] * 4), dtype=np.uint8)
        for k, sh in enumerate((6, 4, 2, 0)):
            out[:, k::4] = (sub >> sh) & 3
        out = out[:, :nsnp]
        return np.where(out == 2, 1, np.where(out == 0, 0, 2)).astype(np.int8)

    def select_peers(tidxs: list[int], k: int = 30) -> tuple[list[int], str]:
        tset = set(tidxs)
        centroid = emb[tidxs].mean(axis=0)
        order = np.argsort(np.sum((emb - centroid[None, :]) ** 2, axis=1))
        for tier, min_snps, min_ratio, excl_tv in (
            ("strict_200k_r91", 200_000, 0.91, True),
            ("relax_100k_r88", 100_000, 0.88, True),
            ("relax_50k_r85_alludg", 50_000, 0.85, False),
        ):
            sel: list[int] = []
            for idx in order.tolist():
                if idx in tset or int(n_called[idx]) < min_snps:
                    continue
                rr = rows[idx]
                if rr.get("cohort_role") == "connected":
                    continue
                if excl_tv and rr.get("tv_only_guard") == "1":
                    continue
                if any((not np.isfinite(r_all[idx, ti]) or r_all[idx, ti] < min_ratio) for ti in tidxs):
                    continue
                if any((not np.isfinite(r_all[idx, pi]) or r_all[idx, pi] < min_ratio) for pi in sel):
                    continue
                sel.append(idx)
                if len(sel) >= k:
                    return sel, tier
            if len(sel) >= 15:
                return sel, tier
        return sel, "fallback_lt15"

    # Cache unordered trio fits by sorted 3-tuple so identical trios never run twice
    trio_cache: dict[tuple[str, str, str], tuple[list[dict], int, str]] = {}
    out_rows: list[dict] = []

    for idx_m, item in enumerate(manifest, 1):
        a, b, c = item["pair_a"], item["pair_b"], item["third"]
        tkey = tuple(sorted((a, b, c)))
        if tkey not in trio_cache:
            tidxs = [gid_map[m] for m in tkey]
            pidxs, ptier = select_peers(tidxs, k=args.k_peers)
            G_all = unpack_rows(tidxs + pidxs)
            G_t, G_p = G_all[:3], G_all[3:]
            ones = (G_p == 1).sum(axis=0).astype(np.int32)
            zeros = (G_p == 0).sum(axis=0).astype(np.int32)
            data = dict(chrom=chrs_a, cm=cms_a, bp=bps_a, ones=ones, zeros=zeros, calls=G_t.T, tv=tv_a)
            trows, _ = fit_unordered_trio(data, list(tkey))
            trio_cache[tkey] = (trows, len(pidxs), ptier)
        trows, nrefs, ptier = trio_cache[tkey]

        row_out = dict(
            group=item["group"],
            pair_a=a,
            pair_b=b,
            third=c,
            rationale=item["rationale"],
            refs=nrefs,
            peer_tier=ptier,
        )
        for mode in ("all", "tv"):
            mr = sorted(
                [r for r in trows if r["markers"] == mode and r["log_ratio"] != "NA"],
                key=lambda r: float(r["loss"]),
            )
            if not mr:
                for k in ("sites", "peak_ll", "n_within2", "top_model", "second_loss", "implied_ab_set", "centres_within2"):
                    row_out[f"{mode}_{k}"] = ""
                continue
            w2 = [r for r in mr if float(r["loss"]) <= 2.0]
            centres = sorted({r["b"] for r in w2 if int(r["centered"]) == 1})
            implied_set = sorted({implied_edge_between(r, a, b) for r in w2})
            top = mr[0]
            sec_loss = round(float(mr[1]["loss"]), 2) if len(mr) > 1 else ""
            row_out[f"{mode}_sites"] = top["sites"]
            row_out[f"{mode}_peak_ll"] = round(float(top["log_ratio"]), 2)
            row_out[f"{mode}_n_within2"] = len(w2)
            row_out[f"{mode}_top_model"] = f"{top['b']}:{top['template']}" if int(top["centered"]) == 1 else top["template"]
            row_out[f"{mode}_second_loss"] = sec_loss
            row_out[f"{mode}_implied_ab_set"] = ",".join(implied_set)
            row_out[f"{mode}_centres_within2"] = ",".join(centres) if centres else "none"
        # Consensus implied_ab if all & tv agree on a single non-empty edge
        ia = row_out["all_implied_ab_set"]
        it = row_out["tv_implied_ab_set"]
        if ia and it and "," not in ia and ia == it:
            row_out["consensus_ab"] = ia
        elif ia and it:
            sa, st = set(ia.split(",")), set(it.split(","))
            inter = sorted(sa & st)
            row_out["consensus_ab"] = ",".join(inter) if inter else "DISAGREE"
        else:
            row_out["consensus_ab"] = "NO_DATA"
        out_rows.append(row_out)

        if idx_m % 20 == 0 or idx_m == len(manifest) or item["group"] in ("KFJ_HOLD", "NON_PC_AND_ROH"):
            print(
                f"  [{idx_m:3d}/{len(manifest)}] ({time.monotonic()-t0:5.1f}s) {item['group']:14s} "
                f"{a:10s} x {b:10s} | +{c:10s} | all={row_out['all_top_model'][:24]:24s}({row_out['all_n_within2']}) "
                f"tv={row_out['tv_top_model'][:24]:24s}({row_out['tv_n_within2']}) -> {row_out['consensus_ab']}",
                flush=True,
            )

    write_tsv(args.out_tsv, out_rows)
    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(out_rows)} trio evaluations ({len(trio_cache)} unique trios) to {args.out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
