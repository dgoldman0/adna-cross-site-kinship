#!/usr/bin/env python3
"""Study 66 Phase 2A-Full — Targeted Unconfounded 22-Chr LOCO Verification Checks.

Closes all residual edge cases uncovered by the 423-trio opposite-sex role-swap audit:
  1. 4-person Avar levirate pedigree test for MGS323 / MGS413 / MGS289 / MGS478 (+ MGS410 check).
  2. Unconfounded re-evaluation of every `sep_2` / `sep_3` / `branch_1_2` orientation call
     (explicitly including `c_unrelated` and `parent_3rd_deg` null/alternative models so a
     distant or unrelated 3rd sample cannot spuriously force `sep_3_*_child`), including the
     3 negative controls (KUP022xKUP024+A1822, LEO071xLEO113+LEO022, I17109xI8239+I8236).
  3. Additional 1st/2nd-degree 3rd-relative checks for priority unresolved pairs
     (MGS067xMGS253, MGS069xMGS126, MGS110xMGS115, MGS156xMGS439, LEO086xLEO106,
      RKC021xRKF088, KUP017xKUP019, I20224xI20225, RKC034xRKC045, MGS017xMGS365).
"""
from __future__ import annotations

import argparse
import csv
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


def unconfounded_pedigrees(a: str, b: str, c: str) -> list:
    """Complete 3-person pedigree set including `c_unrelated` and `parent_3rd_deg` guards."""
    from genetic_kinship.experimental import Pedigree

    return [
        # 1st-degree core
        Pedigree(f"coparents_of_{b}", ((a, b), (c, b))),
        Pedigree(f"coparents_of_{a}", ((b, a), (c, a))),
        Pedigree(f"parent_sibs_{a}", ((a, b), (a, c), ("X", b), ("X", c))),
        Pedigree(f"parent_sibs_{b}", ((b, a), (b, c), ("X", a), ("X", c))),
        Pedigree(f"half_sibs_of_{a}", ((a, b), (a, c))),
        Pedigree(f"half_sibs_of_{b}", ((b, a), (b, c))),
        Pedigree(f"avuncular_{a}_parent", (("X", a), ("Y", a), ("X", c), ("Y", c), (a, b))),
        Pedigree(f"avuncular_{b}_parent", (("X", b), ("Y", b), ("X", c), ("Y", c), (b, a))),
        Pedigree(f"grand_mid_{a}", ((b, a), (a, c))),
        Pedigree(f"grand_mid_{b}", ((a, b), (b, c))),
        # Separate-side 2nd and 3rd degree to child's OTHER parent
        Pedigree(f"sep_2_{b}_child", ((a, b), ("U1", b), (c, "U1"))),
        Pedigree(f"sep_2_{a}_child", ((b, a), ("U1", a), (c, "U1"))),
        Pedigree(f"sep_3_{b}_child", ((a, b), ("U1", b), ("U2", "U1"), (c, "U2"))),
        Pedigree(f"sep_3_{a}_child", ((b, a), ("U1", a), ("U2", "U1"), (c, "U2"))),
        # 2nd-degree on parent side
        Pedigree(f"branch_1_2_{a}_parent", ((a, b), (a, "U1"), ("U1", c))),
        Pedigree(f"branch_1_2_{b}_parent", ((b, a), (b, "U1"), ("U1", c))),
        Pedigree(f"grand_1_2_{a}_mid", ((b, a), (a, "U1"), ("U1", c))),
        Pedigree(f"grand_1_2_{b}_mid", ((a, b), (b, "U1"), ("U1", c))),
        Pedigree(f"grand_2_1_{a}_mid", ((c, "U1"), ("U1", a), (a, b))),
        Pedigree(f"grand_2_1_{b}_mid", ((c, "U1"), ("U1", b), (b, a))),
        # 3rd-degree on parent side (guards against spurious sep_3_child!)
        Pedigree(f"parent_3rd_{a}_parent", ((a, b), ("G1", a), ("G1", "U1"), ("U1", "U2"), ("U2", c))),
        Pedigree(f"parent_3rd_{b}_parent", ((b, a), ("G1", b), ("G1", "U1"), ("U1", "U2"), ("U2", c))),
        # Unrelated 3rd individual (guards against spurious sep_3_child on distant/unrel c!)
        Pedigree("c_unrelated", ((a, b),)),
    ]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--embedding", required=True, type=Path)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--k-peers", type=int, default=30)
    args = ap.parse_args()

    from genetic_kinship.experimental import Comparison, Pedigree
    from genetic_kinship.reporting import assess

    t0 = time.monotonic()
    with (args.bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        panel_rows = list(csv.DictReader(f, delimiter="\t"))
    gid_map = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}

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

    jobs: list[tuple[str, str, tuple[str, ...], list]] = []

    # 1. 4-person Avar levirate test: MGS323 (M), MGS413 (F), MGS289 (F), MGS478 (M)
    jobs.append((
        "LEVIRATE_4P", "MGS323_413_289_478",
        ("MGS323.AG", "MGS413.AG", "MGS289.AG", "MGS478.AG"),
        [
            # Levirate: MGS323 + MGS413 -> MGS289; BRO (full brother of MGS323) + MGS413 -> MGS478
            Pedigree("levirate_323dad289_uncle478_mom413", (
                ("GF", "MGS323.AG"), ("GM", "MGS323.AG"),
                ("GF", "BRO"), ("GM", "BRO"),
                ("MGS323.AG", "MGS289.AG"), ("MGS413.AG", "MGS289.AG"),
                ("BRO", "MGS478.AG"), ("MGS413.AG", "MGS478.AG"),
            )),
            # Half-brother levirate: MGS323 & BRO are half-brothers (via MGS414/MGS324)
            Pedigree("half_levirate_323dad289_halfuncle478", (
                ("GF", "MGS323.AG"), ("GF", "BRO"),
                ("MGS323.AG", "MGS289.AG"), ("MGS413.AG", "MGS289.AG"),
                ("BRO", "MGS478.AG"), ("MGS413.AG", "MGS478.AG"),
            )),
            # Full siblings under MGS323 + MGS413
            Pedigree("full_sibs_323_413_to_289_478", (
                ("MGS323.AG", "MGS289.AG"), ("MGS413.AG", "MGS289.AG"),
                ("MGS323.AG", "MGS478.AG"), ("MGS413.AG", "MGS478.AG"),
            )),
            # Maternal half-sibs: MGS413 -> {MGS289, MGS478}, MGS323 unrelated to MGS478
            Pedigree("maternal_halfsibs_323_unrel_478", (
                ("MGS323.AG", "MGS289.AG"), ("MGS413.AG", "MGS289.AG"),
                ("MGS413.AG", "MGS478.AG"),
            )),
            # Reverse (AADR-inverted avuncular): MGS413 -> {MGS289, MGS478} full sibs, MGS289 -> MGS323
            Pedigree("reverse_289mom323_uncle478", (
                ("MGS413.AG", "MGS289.AG"), ("MGS413.AG", "MGS478.AG"),
                ("U", "MGS289.AG"), ("U", "MGS478.AG"),
                ("MGS289.AG", "MGS323.AG"),
            )),
        ],
    ))

    # 2. Check if MGS410 is the sampled father/brother in the levirate trio
    for c in ("MGS410.AG", "MGS325.AG", "MGS414.AG", "MGS324.AG"):
        if c in gid_map:
            jobs.append((
                "LEVIRATE_CHECK", f"MGS413_MGS478_{c}",
                ("MGS413.AG", "MGS478.AG", c),
                unconfounded_pedigrees("MGS413.AG", "MGS478.AG", c),
            ))

    # 3. Unconfounded re-tests (with c_unrelated + parent_3rd_deg guards)
    retest_trios = [
        # Negative controls (must NOT give false sep_3!)
        ("NEG_CTRL", "KUP022.AG", "KUP024.AG", "A1822.AG"),
        ("NEG_CTRL", "LEO071.AG", "LEO113.AG", "LEO022.AG"),
        ("NEG_CTRL", "I17109.AG", "I8239.AG", "I8236.AG"),
        # Same-sex sep_3 / branch_1_2 checks
        ("SS_RECHECK", "KUP017.AG", "KUP019.AG", "KUP018.AG"),
        ("SS_RECHECK", "KUP017.AG", "KUP019.AG", "KUP009.AG"),
        ("SS_RECHECK", "RKC021.AG", "RKF088.AG", "RKC012.AG"),
        ("SS_RECHECK", "RKC021.AG", "RKF088.AG", "RKF128.AG"),
        ("SS_RECHECK", "RKC021.AG", "RKF088.AG", "RKC008.AG"),
        ("SS_RECHECK", "RKC021.AG", "RKF088.AG", "RKC018.AG"),
        ("SS_RECHECK", "RKC018.AG", "RKC021.AG", "RKC009.AG"),
        ("SS_RECHECK", "I8455.AG", "I8744.AG.TW", "I8454.AG"),
        ("SS_RECHECK", "TAQ005.AG", "TAQ018.AG", "TAQ015.AG"),
        ("SS_RECHECK", "I20224.AG", "I20225.AG", "I20258.AG"),
        # Opposite-sex sep/half_sibs/unresolved checks
        ("OPP_RECHECK", "LEO086.AG", "LEO106.AG", "LEO096.AG"),
        ("OPP_RECHECK", "LEO086.AG", "LEO106.AG", "LEO139.AG"),
        ("OPP_RECHECK", "LEO086.AG", "LEO106.AG", "LEO122.AG"),
        ("OPP_RECHECK", "LEO086.AG", "LEO106.AG", "LEO036.AG"),
        ("OPP_RECHECK", "MGS156.AG", "MGS439.AG", "MGS124.AG"),
        ("OPP_RECHECK", "MGS156.AG", "MGS439.AG", "MGS123.AG"),
        ("OPP_RECHECK", "MGS156.AG", "MGS439.AG", "MGS134.AG"),
        ("OPP_RECHECK", "MGS110.AG", "MGS115.AG", "MGS162.AG"),
        ("OPP_RECHECK", "MGS110.AG", "MGS115.AG", "MGS167.AG"),
        ("OPP_RECHECK", "RKC034.AG", "RKC045.AG", "RKC038.AG"),
        ("OPP_RECHECK", "RKC034.AG", "RKC045.AG", "RKC040.AG"),
        ("OPP_RECHECK", "MGS067.AG", "MGS253.AG", "MGS036.AG"),
        ("OPP_RECHECK", "MGS067.AG", "MGS253.AG", "MGS353.AG"),
        ("OPP_RECHECK", "MGS067.AG", "MGS253.AG", "MGS245.AG"),
        ("OPP_RECHECK", "MGS067.AG", "MGS253.AG", "MGS307.AG"),
        ("OPP_RECHECK", "MGS069.AG", "MGS126.AG", "MGS068.AG"),
        ("OPP_RECHECK", "MGS017.AG", "MGS365.AG", "MGS385.AG"),
        ("OPP_RECHECK", "MGS010.AG", "MGS165.AG", "MGS012.AG"),
        ("OPP_RECHECK", "MGS010.AG", "MGS165.AG", "MGS030.AG"),
        ("OPP_RECHECK", "MGS010.AG", "MGS165.AG", "MGS029.AG"),
        ("OPP_RECHECK", "MGS289.AG", "MGS413.AG", "MGS323.AG"),
        ("OPP_RECHECK", "MGS289.AG", "MGS413.AG", "MGS478.AG"),
    ]
    for grp, a, b, c in retest_trios:
        if all(x in gid_map for x in (a, b, c)):
            jobs.append((grp, f"{a}_{b}_{c}", (a, b, c), unconfounded_pedigrees(a, b, c)))
        else:
            missing = [x for x in (a, b, c) if x not in gid_map]
            print(f"  SKIP {grp} {a}x{b}(+{c}): not in panel: {missing}", flush=True)

    print(f"Running {len(jobs)} targeted unconfounded checks...", flush=True)
    out_rows = []
    for k, (grp, label, people, peds) in enumerate(jobs, 1):
        tidxs = [gid_map[m] for m in people]
        pidxs = select_peers(tidxs, k=args.k_peers)
        G_all = unpack_rows(tidxs + pidxs)
        G_t, G_p = G_all[: len(people)], G_all[len(people) :]
        ones = (G_p == 1).sum(axis=0).astype(np.int32)
        zeros = (G_p == 0).sum(axis=0).astype(np.int32)
        data = dict(
            people=people, marker_stage="unspaced",
            chrom=chrs_a, cm=cms_a, bp=bps_a, ones=ones, zeros=zeros, calls=G_t.T, tv=tv_a,
        )
        comp = Comparison(people, peds)
        fits, _ = comp.fit(data)
        rep = assess(fits)
        row = dict(
            group=grp, label=label, people=",".join(people), refs=len(pidxs),
            status=rep.status, preference=rep.preference or "",
            all_status=rep.all.status, all_leaders=",".join(rep.all.leaders),
            all_gap="" if rep.all.gap is None else round(float(rep.all.gap), 2),
            all_loco_changes=len(rep.all.changes),
            tv_status=rep.tv.status, tv_leaders=",".join(rep.tv.leaders),
            tv_gap="" if rep.tv.gap is None else round(float(rep.tv.gap), 2),
            tv_loco_changes=len(rep.tv.changes),
        )
        out_rows.append(row)
        print(
            f"  [{k:2d}/{len(jobs)}] {grp:14s} {label:32s} -> {rep.status:20s} "
            f"pref={rep.preference or '-':34s} all={row['all_leaders']}({row['all_gap']},L={row['all_loco_changes']}) "
            f"tv={row['tv_leaders']}({row['tv_gap']},L={row['tv_loco_changes']})",
            flush=True,
        )

    write_tsv(args.out_tsv, out_rows)
    print(f"Done in {time.monotonic() - t0:.1f}s -> {args.out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
