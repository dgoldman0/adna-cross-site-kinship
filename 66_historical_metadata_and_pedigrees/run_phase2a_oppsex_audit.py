#!/usr/bin/env python3
"""Study 66 Phase 2A-Full — Comprehensive Autosomal Opposite-Sex Role-Swap Audit.

Audits ALL valid opposite-sex parent-child pairs (n=252) that have at least one
genotyped 3rd relative in the global 13,706-profile panel using
`genetic_kinship.experimental.Comparison` + 22-chromosome LOCO `assess()`.

Motivated by the discovery that AADR v66.p1 `Family relations` systematically
mislabeled `mother-son` pairs as `daughter-father`/`father-daughter` whenever
mtDNA was nested, missing (<2x), or corrupted in AADR (notably in
`WangHofmanováNature2025` and `<2x` mtDNA mothers in `Gnecchi-RusconeHofmanováNature2024`).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import time

import numpy as np

TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
NON_PC_OR_BLOCKED = {
    ("KFJ017.AG", "KFJ043.AG"),
    ("MGS022.AG", "MGS423.AG"),
    ("I1946.AG", "I1947.AG"),
    ("ldo048.SG", "ldo249.SG"),
}


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def norm_mt(m: str) -> str:
    m = (m or "").strip()
    if not m or m.lower() in ("..", "n/a", "na", "none", "unknown") or m.lower().startswith("n/a"):
        return ""
    return m.split()[0].rstrip("*'")


def mt_compat(m1: str, m2: str) -> str:
    m1, m2 = norm_mt(m1), norm_mt(m2)
    if not m1 or not m2:
        return "missing"
    if m1 == m2:
        return "exact"
    if m1.startswith(m2) or m2.startswith(m1):
        return "nested"
    return "conflict"


def oppsex_pedigrees(a: str, b: str, c: str, include_distant: bool) -> list:
    """Competing 3-person pedigrees for verified parent-child pair (a, b) with 3rd relative c."""
    from genetic_kinship.experimental import Pedigree

    peds = [
        # Co-parents: A -> B <- C (proves A -> B) vs B -> A <- C (proves B -> A)
        Pedigree(f"coparents_of_{b}", ((a, b), (c, b))),
        Pedigree(f"coparents_of_{a}", ((b, a), (c, a))),
        # Parent of full siblings: A -> {B, C} (proves A -> B) vs B -> {A, C} (proves B -> A)
        Pedigree(f"parent_sibs_{a}", ((a, b), (a, c), ("X", b), ("X", c))),
        Pedigree(f"parent_sibs_{b}", ((b, a), (b, c), ("X", a), ("X", c))),
        # Parent of half-siblings: A -> {B, C} vs B -> {A, C}
        Pedigree(f"half_sibs_of_{a}", ((a, b), (a, c))),
        Pedigree(f"half_sibs_of_{b}", ((b, a), (b, c))),
        # Full avuncular: A is parent of B and full sibling of C (proves A -> B) vs B is parent of A and full sibling of C
        Pedigree(f"avuncular_{a}_parent", (("X", a), ("Y", a), ("X", c), ("Y", c), (a, b))),
        Pedigree(f"avuncular_{b}_parent", (("X", b), ("Y", b), ("X", c), ("Y", c), (b, a))),
        # Linear grandparent-parent-child chain (direction-symmetric; identifies middle individual)
        Pedigree(f"grand_mid_{a}", ((b, a), (a, c))),
        Pedigree(f"grand_mid_{b}", ((a, b), (b, c))),
        # Null check: all three full siblings
        Pedigree("all_three_full_sibs", (("X", a), ("Y", a), ("X", b), ("Y", b), ("X", c), ("Y", c))),
    ]
    if include_distant:
        peds.extend([
            # C is 2nd-deg or 3rd-deg relative of child's OTHER parent (proves child!)
            Pedigree(f"sep_2_{b}_child", ((a, b), ("U1", b), (c, "U1"))),
            Pedigree(f"sep_2_{a}_child", ((b, a), ("U1", a), (c, "U1"))),
            Pedigree(f"sep_3_{b}_child", ((a, b), ("U1", b), ("U2", "U1"), (c, "U2"))),
            Pedigree(f"sep_3_{a}_child", ((b, a), ("U1", a), ("U2", "U1"), (c, "U2"))),
            # C is 2nd-deg relative of A (or B) via shared ancestor/descendant
            Pedigree(f"branch_1_2_{a}_parent", ((a, b), (a, "U1"), ("U1", c))),
            Pedigree(f"branch_1_2_{b}_parent", ((b, a), (b, "U1"), ("U1", c))),
            Pedigree(f"grand_1_2_{a}_mid", ((b, a), (a, "U1"), ("U1", c))),
            Pedigree(f"grand_1_2_{b}_mid", ((a, b), (b, "U1"), ("U1", c))),
            Pedigree(f"grand_2_1_{a}_mid", ((c, "U1"), ("U1", a), (a, b))),
            Pedigree(f"grand_2_1_{b}_mid", ((c, "U1"), ("U1", b), (b, a))),
        ])
    return peds


def infer_direction(a: str, b: str, status: str, pref: str) -> tuple[str, str]:
    """Return (resolved_parent, resolved_child) if `status == stable_preference` implies a unique direction."""
    if status != "stable_preference" or not pref or pref == "all_three_full_sibs":
        return ("", "")
    if pref.startswith("coparents_of_"):
        ch = pref[len("coparents_of_"):]
        par = b if ch == a else a
        return (par, ch)
    if pref.startswith("parent_sibs_"):
        par = pref[len("parent_sibs_"):]
        ch = b if par == a else a
        return (par, ch)
    if pref.startswith("half_sibs_of_"):
        par = pref[len("half_sibs_of_"):]
        ch = b if par == a else a
        return (par, ch)
    if pref.startswith("avuncular_") and pref.endswith("_parent"):
        par = pref[len("avuncular_"):-len("_parent")]
        ch = b if par == a else a
        return (par, ch)
    if pref.startswith("sep_2_") and pref.endswith("_child"):
        ch = pref[len("sep_2_"):-len("_child")]
        par = b if ch == a else a
        return (par, ch)
    if pref.startswith("sep_3_") and pref.endswith("_child"):
        ch = pref[len("sep_3_"):-len("_child")]
        par = b if ch == a else a
        return (par, ch)
    if pref.startswith("branch_1_2_") and pref.endswith("_parent"):
        par = pref[len("branch_1_2_"):-len("_parent")]
        ch = b if par == a else a
        return (par, ch)
    return ("", "")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--embedding", required=True, type=Path)
    ap.add_argument("--audit-tsv", required=True, type=Path)
    ap.add_argument("--profiles-tsv", required=True, type=Path)
    ap.add_argument("--pedigrees-jsonl", type=Path, default=None)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--k-peers", type=int, default=30)
    ap.add_argument("--limit", type=int, default=0, help="Pilot cap on number of comparisons (0 = all)")
    args = ap.parse_args()

    from genetic_kinship.experimental import Comparison
    from genetic_kinship.reporting import assess

    t0 = time.monotonic()
    with (args.bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        panel_rows = list(csv.DictReader(f, delimiter="\t"))
    gid_map = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}

    with args.profiles_tsv.open(encoding="utf-8", newline="") as f:
        profs = {r["genetic_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    with args.audit_tsv.open(encoding="utf-8", newline="") as f:
        aud = list(csv.DictReader(f, delimiter="\t"))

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

    def unpack_rows(idxs: list[int]) -> np.ndarray:
        sub = packed[idxs]
        out = np.empty((len(idxs), sub.shape[1] * 4), dtype=np.uint8)
        for k, sh in enumerate((6, 4, 2, 0)):
            out[:, k::4] = (sub >> sh) & 3
        out = out[:, :nsnp]
        return np.where(out == 2, 1, np.where(out == 0, 0, 2)).astype(np.int8)

    def select_peers(tidxs: list[int], k: int = 30) -> list[int]:
        tset = set(tidxs)
        centroid = emb[tidxs].mean(axis=0)
        order = np.argsort(np.sum((emb - centroid[None, :]) ** 2, axis=1))
        for min_snps, min_ratio, excl_tv in ((200_000, 0.91, True), (100_000, 0.88, True), (50_000, 0.85, False)):
            sel = []
            for idx in order.tolist():
                if idx in tset or int(n_called[idx]) < min_snps:
                    continue
                rr = panel_rows[idx]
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
                    return sel
            if len(sel) >= 15:
                return sel
        return sel

    # Build AADR + optional genetic-networks neighbor maps restricted to genotyped panel IDs
    m2g: dict[str, list[str]] = defaultdict(list)
    for gid, p in profs.items():
        if gid in gid_map:
            m2g[p["master_id"]].append(gid)
            m2g[gid].append(gid)

    aadr_1d: dict[str, set[str]] = defaultdict(set)
    aadr_2d: dict[str, set[str]] = defaultdict(set)
    for gid, p in profs.items():
        if gid not in gid_map:
            continue
        fr = p.get("family_raw", "")
        if not fr or fr in ("..", "n/a"):
            continue
        for tok in re.split(r"[,;]+", fr):
            tok = tok.strip()
            if ":" not in tok:
                continue
            for part in tok.split(":")[1:]:
                for og in m2g.get(part.strip(), []):
                    if og == gid:
                        continue
                    if tok.startswith("1.0d"):
                        aadr_1d[gid].add(og)
                        aadr_1d[og].add(gid)
                    elif tok.startswith(("1.5d", "2.0d", "2.5d", "3.0d")):
                        aadr_2d[gid].add(og)
                        aadr_2d[og].add(gid)

    gn_arms: dict[str, set[str]] = defaultdict(set)
    if args.pedigrees_jsonl and args.pedigrees_jsonl.exists():
        with args.pedigrees_jsonl.open(encoding="utf-8") as f:
            for line in f:
                d = json.loads(line)
                if d.get("kind") == "arm":
                    u, v = d["a"], d["b"]
                    if u in gid_map and v in gid_map:
                        gn_arms[u].add(v)
                        gn_arms[v].add(u)

    # Assemble opposite-sex audit jobs
    jobs: list[tuple[str, str, str, str, str, str, str, str, bool]] = []
    # tuple: (priority_group, pair_a, pair_b, third, aadr_eff_par, aadr_eff_ch, mt_status, pub, include_distant)
    for r in aud:
        a, b = sorted((r["pair_a"], r["pair_b"]))
        if (a, b) in NON_PC_OR_BLOCKED:
            continue
        sa, sb = profs[a]["sex_aadr"], profs[b]["sex_aadr"]
        if {sa, sb} != {"F", "M"}:
            continue
        if a not in gid_map or b not in gid_map:
            continue

        pub = r["publication"]
        mc = mt_compat(profs[a]["mt_branch"], profs[b]["mt_branch"])
        ep, ec = r["effective_parent"], r["effective_child"]
        aadr_dir = "M->F" if profs[ep]["sex_aadr"] == "M" else "F->M"

        if "WangHofman" in pub:
            pgrp = "WANG_MF" if aadr_dir == "M->F" else "WANG_FM"
            max_thirds = 3
        elif "Gnecchi" in pub and ((aadr_dir == "M->F" and mc != "conflict") or mc == "missing"):
            pgrp = "GNECCHI_PRIORITY"
            max_thirds = 3
        elif (aadr_dir == "M->F" and mc in ("exact", "nested", "missing")) or (aadr_dir == "F->M" and mc in ("conflict", "missing")):
            pgrp = "OTHER_PRIORITY"
            max_thirds = 3
        else:
            pgrp = "GLOBAL_SANITY"
            max_thirds = 1

        # Rank candidate 3rd relatives:
        # tier 0: 1st-degree to BOTH a and b (sibling of child -> instant parent_sibs proof; or rare inbred)
        # tier 1: 1st-degree to a or b AND unrelated/2nd-deg to the other (co-parent or uncle/aunt or grandparent!)
        # tier 2: 2nd/3rd-degree or genetic-networks arm to a or b
        shared_1d = sorted((aadr_1d[a] & aadr_1d[b]) - {a, b}, key=lambda x: -int(n_called[gid_map[x]]))
        one_1d = sorted(((aadr_1d[a] | aadr_1d[b]) - (aadr_1d[a] & aadr_1d[b])) - {a, b}, key=lambda x: -int(n_called[gid_map[x]]))
        # Prefer one 1d relative of a and one 1d relative of b when picking up to max_thirds
        only_1d_a = [x for x in one_1d if x in aadr_1d[a]]
        only_1d_b = [x for x in one_1d if x in aadr_1d[b]]
        interleaved_1d = []
        for i in range(max(len(only_1d_a), len(only_1d_b))):
            if i < len(only_1d_a):
                interleaved_1d.append(only_1d_a[i])
            if i < len(only_1d_b):
                interleaved_1d.append(only_1d_b[i])

        dist_cands = sorted(
            ((aadr_2d[a] | aadr_2d[b] | gn_arms[a] | gn_arms[b]) - {a, b}) - set(shared_1d) - set(one_1d),
            key=lambda x: (0 if (x in (aadr_2d[a] & aadr_2d[b]) or x in (gn_arms[a] & gn_arms[b])) else 1, -int(n_called[gid_map[x]])),
        )

        ranked = [(c, False) for c in shared_1d] + [(c, False) for c in interleaved_1d] + [(c, True) for c in dist_cands]
        # For priority groups where 1d neighbors might include only a parent/child (giving symmetric grand_mid), also keep 1 distant candidate if needed
        chosen = ranked[:max_thirds]
        for c, is_dist in chosen:
            jobs.append((pgrp, a, b, c, ep, ec, mc, pub, is_dist))

    # Order priority groups first so pilot/progress sees Wang & Gnecchi immediately
    prio_order = {"WANG_MF": 0, "GNECCHI_PRIORITY": 1, "OTHER_PRIORITY": 2, "WANG_FM": 3, "GLOBAL_SANITY": 4}
    jobs.sort(key=lambda j: (prio_order[j[0]], j[1], j[2], j[3]))
    if args.limit > 0:
        jobs = jobs[: args.limit]

    print(f"Loaded panel={len(panel_rows)}, oppsex comparison jobs={len(jobs)} in {time.monotonic() - t0:.1f}s", flush=True)

    out_rows = []
    t_run = time.monotonic()
    for k, (pgrp, a, b, c, ep, ec, mc, pub, is_dist) in enumerate(jobs, 1):
        people = (a, b, c)
        tidxs = [gid_map[m] for m in people]
        pidxs = select_peers(tidxs, k=args.k_peers)
        G_all = unpack_rows(tidxs + pidxs)
        G_t, G_p = G_all[:3], G_all[3:]
        ones = (G_p == 1).sum(axis=0).astype(np.int32)
        zeros = (G_p == 0).sum(axis=0).astype(np.int32)
        data = dict(
            people=people, marker_stage="unspaced",
            chrom=chrs_a, cm=cms_a, bp=bps_a, ones=ones, zeros=zeros, calls=G_t.T, tv=tv_a,
        )
        peds = oppsex_pedigrees(a, b, c, include_distant=is_dist)
        comp = Comparison(people, peds)
        fits, _ = comp.fit(data)
        rep = assess(fits)
        res_par, res_ch = infer_direction(a, b, rep.status, rep.preference or "")
        match_aadr = "NA"
        if res_par:
            match_aadr = "MATCHES_AADR" if res_par == ep else "INVERTS_AADR"

        row = dict(
            priority_group=pgrp,
            pair_a=a, pair_b=b, third=c,
            sex_a=profs[a]["sex_aadr"], sex_b=profs[b]["sex_aadr"], sex_c=profs[c]["sex_aadr"],
            aadr_eff_parent=ep, aadr_eff_child=ec,
            mt_a=profs[a]["mt_branch"], mt_b=profs[b]["mt_branch"], mt_compat=mc,
            publication=pub,
            model_set="extended_distant" if is_dist else "first_degree_core",
            refs=len(pidxs),
            status=rep.status, preference=rep.preference or "",
            resolved_parent=res_par, resolved_child=res_ch,
            vs_aadr_direction=match_aadr,
            all_status=rep.all.status, all_leaders=",".join(rep.all.leaders),
            all_gap="" if rep.all.gap is None else round(float(rep.all.gap), 2),
            all_loco_changes=len(rep.all.changes),
            tv_status=rep.tv.status, tv_leaders=",".join(rep.tv.leaders),
            tv_gap="" if rep.tv.gap is None else round(float(rep.tv.gap), 2),
            tv_loco_changes=len(rep.tv.changes),
        )
        out_rows.append(row)
        if k % 25 == 0 or k == len(jobs) or match_aadr == "INVERTS_AADR":
            elapsed = time.monotonic() - t_run
            rate = k / max(elapsed, 1e-6)
            eta = (len(jobs) - k) / max(rate, 1e-6)
            print(
                f"  [{k:3d}/{len(jobs)}] ({elapsed:5.1f}s, ETA {eta:5.1f}s) {pgrp:16s} {a}x{b}(+{c}) -> "
                f"{rep.status}:{rep.preference or '-'} ({row['all_gap']}/{row['tv_gap']}) {match_aadr}",
                flush=True,
            )

    write_tsv(args.out_tsv, out_rows)
    print(f"Wrote {len(out_rows)} rows to {args.out_tsv} in {time.monotonic() - t0:.1f}s total", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
