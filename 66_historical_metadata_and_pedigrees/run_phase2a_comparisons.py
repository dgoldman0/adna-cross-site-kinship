#!/usr/bin/env python3
"""Study 66 Phase 2A-Full — Explicit `genetic_kinship.experimental.Comparison` + 22-Chr LOCO Audit.

Tests explicit pedigrees (including `avuncular` full-sibling uncle/aunt models absent from
the standard 70 unordered trio templates) with 22-chromosome LOCO `assess()` stability across:
  1. All 14 KFJ dense-family holds + KFJ017xKFJ043 (22-chr LOCO check)
  2. 4-person explicit pedigree resolution of MGS022 x MGS423 (grandmother vs father-daughter)
  3. 15 avuncular / sibling-hit chained same-sex orientation trios
  4. Local Ganj Dareh pairwise mismatch audit for I1946.AG x I1947.AG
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


def avuncular_pedigrees(a: str, b: str, c: str) -> list:
    """Compare explicit 3-person pedigrees for parent-child pair (a, b) with 3rd relative c."""
    from genetic_kinship.experimental import Pedigree

    return [
        # B is parent of A; B and C are full siblings (C is A's full uncle/aunt) -> B -> A
        Pedigree(f"avuncular_{b}_parent", (("X", b), ("Y", b), ("X", c), ("Y", c), (b, a))),
        # A is parent of B; A and C are full siblings (C is B's full uncle/aunt) -> A -> B
        Pedigree(f"avuncular_{a}_parent", (("X", a), ("Y", a), ("X", c), ("Y", c), (a, b))),
        # B is parent of full siblings A and C -> B -> A, B -> C
        Pedigree(f"parent_sibs_{b}", ((b, a), (b, c), ("X", a), ("X", c))),
        # A is parent of full siblings B and C -> A -> B, A -> C
        Pedigree(f"parent_sibs_{a}", ((a, b), (a, c), ("X", b), ("X", c))),
        # Unrelated co-parents: A -> B <- C
        Pedigree(f"coparents_of_{b}", ((a, b), (c, b))),
        # Unrelated co-parents: B -> A <- C
        Pedigree(f"coparents_of_{a}", ((b, a), (c, a))),
        # Grandparent-parent-child through B: A -> B -> C (symmetric to C -> B -> A)
        Pedigree(f"grand_mid_{b}", ((a, b), (b, c))),
        # Grandparent-parent-child through A: B -> A -> C (symmetric to C -> A -> B)
        Pedigree(f"grand_mid_{a}", ((b, a), (a, c))),
        # Half-siblings via B: B -> A, B -> C
        Pedigree(f"half_sibs_of_{b}", ((b, a), (b, c))),
        # Half-siblings via A: A -> B, A -> C
        Pedigree(f"half_sibs_of_{a}", ((a, b), (a, c))),
        # All three full siblings (null/check)
        Pedigree("all_three_full_sibs", (("X", a), ("Y", a), ("X", b), ("Y", b), ("X", c), ("Y", c))),
    ]


def kfj_coparent_pedigrees(p1: str, p2: str, ch: str) -> list:
    """Explicit comparison for KFJ trio (p1, p2, ch) testing parent-child vs siblings/2nd-deg."""
    from genetic_kinship.experimental import Pedigree

    return [
        Pedigree("coparents_to_child", ((p1, ch), (p2, ch))),
        Pedigree("p1_parent_p2_uncle", ((p1, ch), ("X", ch), ("G1", "X"), ("G2", "X"), ("G1", p2), ("G2", p2))),
        Pedigree("p1_parent_p2_halfuncle", ((p1, ch), ("X", ch), ("G1", "X"), ("G1", p2))),
        Pedigree("p2_parent_p1_uncle", ((p2, ch), ("X", ch), ("G1", "X"), ("G2", "X"), ("G1", p1), ("G2", p1))),
        Pedigree("grand_p1_p2_ch", ((p1, p2), (p2, ch))),
        Pedigree("grand_p2_p1_ch", ((p2, p1), (p1, ch))),
        Pedigree("p1_parent_full_sibs", ((p1, p2), (p1, ch), ("X", p2), ("X", ch))),
        Pedigree("p2_parent_full_sibs", ((p2, p1), (p2, ch), ("X", p1), ("X", ch))),
        Pedigree("all_three_full_sibs", (("X", p1), ("Y", p1), ("X", p2), ("Y", p2), ("X", ch), ("Y", ch))),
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
        rows = list(csv.DictReader(f, delimiter="\t"))
    gid_map = {r["genetic_id"]: i for i, r in enumerate(rows)}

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
                    return sel
            if len(sel) >= 15:
                return sel
        return sel

    # Build comparison jobs: (group, label, people_tuple, pedigrees_list)
    jobs: list[tuple[str, str, tuple[str, ...], list]] = []

    # 1. KFJ 14 holds + KFJ017xKFJ043 (22-chr LOCO)
    for ch in ("KFJ010.AG", "KFJ012.AG", "KFJ017.AG", "KFJ022.AG", "KFJ040.AG"):
        jobs.append(("KFJ_LOCO", f"KFJ009_KFJ020_{ch}", ("KFJ009.AG", "KFJ020.AG", ch),
                     kfj_coparent_pedigrees("KFJ009.AG", "KFJ020.AG", ch)))
    for ch in ("KFJ037.AG", "KFJ045.AG"):
        jobs.append(("KFJ_LOCO", f"KFJ020_KFJ041_{ch}", ("KFJ020.AG", "KFJ041.AG", ch),
                     kfj_coparent_pedigrees("KFJ020.AG", "KFJ041.AG", ch)))
    jobs.append(("KFJ_LOCO", "KFJ020_KFJ011_KFJ007", ("KFJ020.AG", "KFJ011.AG", "KFJ007.AG"),
                 kfj_coparent_pedigrees("KFJ020.AG", "KFJ011.AG", "KFJ007.AG")))
    jobs.append(("KFJ_LOCO", "KFJ013_KFJ016_KFJ023", ("KFJ013.AG", "KFJ016.AG", "KFJ023.AG"),
                 avuncular_pedigrees("KFJ013.AG", "KFJ016.AG", "KFJ023.AG")))
    jobs.append(("KFJ_LOCO", "KFJ017_KFJ018_KFJ020", ("KFJ017.AG", "KFJ018.AG", "KFJ020.AG"),
                 avuncular_pedigrees("KFJ017.AG", "KFJ018.AG", "KFJ020.AG")))
    jobs.append(("KFJ_LOCO", "KFJ017_KFJ043_KFJ020", ("KFJ017.AG", "KFJ043.AG", "KFJ020.AG"),
                 [
                     Pedigree("grand_KFJ043_020_017", (("KFJ043.AG", "KFJ020.AG"), ("KFJ020.AG", "KFJ017.AG"))),
                     Pedigree("half_sibs_of_020", (("KFJ020.AG", "KFJ043.AG"), ("KFJ020.AG", "KFJ017.AG"))),
                     Pedigree("coparents_of_020", (("KFJ043.AG", "KFJ020.AG"), ("KFJ017.AG", "KFJ020.AG"))),
                     Pedigree("parent_sibs_043", (("KFJ043.AG", "KFJ020.AG"), ("KFJ043.AG", "KFJ017.AG"), ("X", "KFJ020.AG"), ("X", "KFJ017.AG"))),
                     Pedigree("parent_sibs_017", (("KFJ017.AG", "KFJ020.AG"), ("KFJ017.AG", "KFJ043.AG"), ("X", "KFJ020.AG"), ("X", "KFJ043.AG"))),
                 ]))

    # 2. MGS022 x MGS423 4-person explicit pedigree tests
    jobs.append(("MGS_NONPC", "MGS423_417_022_171", ("MGS423.AG", "MGS417.AG", "MGS022.AG", "MGS171.AG"), [
        Pedigree("gma_423_417_022_mom171", (("MGS423.AG", "MGS417.AG"), ("MGS417.AG", "MGS022.AG"), ("MGS171.AG", "MGS022.AG"))),
        Pedigree("aadr_022_to_423_to_417", (("MGS171.AG", "MGS022.AG"), ("MGS022.AG", "MGS423.AG"), ("MGS423.AG", "MGS417.AG"))),
        Pedigree("aadr_022_to_423_and_417_half", (("MGS171.AG", "MGS022.AG"), ("MGS022.AG", "MGS423.AG"), ("MGS022.AG", "MGS417.AG"))),
        Pedigree("aadr_022_to_423_and_417_full", (("MGS171.AG", "MGS022.AG"), ("MGS022.AG", "MGS423.AG"), ("MGS022.AG", "MGS417.AG"), ("U", "MGS423.AG"), ("U", "MGS417.AG"))),
        Pedigree("423_417_sibs_417_to_022", (("U1", "MGS423.AG"), ("U2", "MGS423.AG"), ("U1", "MGS417.AG"), ("U2", "MGS417.AG"), ("MGS417.AG", "MGS022.AG"), ("MGS171.AG", "MGS022.AG"))),
    ]))
    jobs.append(("MGS_NONPC", "MGS423_417_022_306", ("MGS423.AG", "MGS417.AG", "MGS022.AG", "MGS306.AG"), [
        Pedigree("gma_423_417_to_bros022_306", (("MGS423.AG", "MGS417.AG"), ("MGS417.AG", "MGS022.AG"), ("MGS417.AG", "MGS306.AG"), ("M", "MGS022.AG"), ("M", "MGS306.AG"))),
        Pedigree("aunt_423_sib417_to_bros022_306", (("U1", "MGS423.AG"), ("U2", "MGS423.AG"), ("U1", "MGS417.AG"), ("U2", "MGS417.AG"), ("MGS417.AG", "MGS022.AG"), ("MGS417.AG", "MGS306.AG"), ("M", "MGS022.AG"), ("M", "MGS306.AG"))),
        Pedigree("aadr_022_to_423_and_417", (("U1", "MGS022.AG"), ("U2", "MGS022.AG"), ("U1", "MGS306.AG"), ("U2", "MGS306.AG"), ("MGS022.AG", "MGS423.AG"), ("MGS022.AG", "MGS417.AG"))),
        Pedigree("423_is_bro_of_022_306", (("MGS417.AG", "MGS022.AG"), ("MGS417.AG", "MGS306.AG"), ("MGS417.AG", "MGS423.AG"), ("M", "MGS022.AG"), ("M", "MGS306.AG"), ("M", "MGS423.AG"))),
    ]))

    # 3. Explicit avuncular / sibling-hit same-sex orientation trios
    avunc_targets = [
        ("I13872.AG", "I13873.AG", "I13875.AG"),
        ("I14617.AG", "I14619.AG", "I14065.AG"),
        ("I16536.AG", "I16546.AG", "I16553.AG"),
        ("RKF210.AG", "RKF213.AG", "RKF029.AG"),
        ("RKF210.AG", "RKF213.AG", "RKF031.AG"),
        ("SED018.AG", "SED020.AG", "SED021.AG"),
        ("RKF172.AG", "RKF175.AG", "RKF087.AG"),
        ("I3718.AG",  "I5879.AG",  "I5890.AG"),
        ("HNJ014.AG", "HNJ016.AG", "HNJ011.AG"),
        ("CL102.AG",  "CL87.AG",   "CL83.AG"),
        ("CL102.AG",  "CL87.AG",   "CL84.AG"),
        ("I1799.AG",  "I3262.AG",  "I1992.AG"),
        ("I24518.AG", "I24531.AG", "I24579.AG"),
        ("I24518.AG", "I24531.AG", "I24581.AG"),
        ("I24531.AG", "I24581.AG", "I24518.AG"),
        ("I24252.AG", "I24526.AG", "I24253.AG"),
        ("ROU002.AG", "ROU003.AG", "ROU004.AG"),
        ("I11588.AG", "I20638.AG", "I20649.AG"),
        ("RKF050.AG", "RKF175.AG", "RKF172.AG"),
    ]
    for a, b, c in avunc_targets:
        jobs.append(("AVUNC_SS", f"{a}_{b}_{c}", (a, b, c), avuncular_pedigrees(a, b, c)))

    # 4. 22-chr LOCO checks for all 16 Tier-2 co-parent hypotheses + strict UNORIENTED_SS trios
    tier2_coparents = [
        ("I10000.AG", "I6554.AG", "I6292.AG"),
        ("I11158.AG", "I14193.AG", "I7198.SG"),
        ("I14065.AG", "I16216.AG", "I14066.AG"),
        ("I16551.AG", "I29888.TW", "I16560.AG"),
        ("I18658.AG", "I21825.AG", "I21826.AG"),
        ("I3950.SG", "I6714.SG", "I3388.SG"),
        ("RISE1160.SG", "RISE1168.SG", "RISE1159.SG"),
        ("RKC007.AG", "RKC008.AG", "RKC021.AG"),
        ("RKC009.AG", "RKC018.AG", "RKC007.AG"),
        ("RKC013.AG", "RKC029.AG", "RKC011.AG"),
        ("RKC019.AG", "RKC023.AG", "RKF142.AG"),
        ("RKF012.AG", "RKF013.AG", "RKF017.AG"),
        ("RKF014.AG", "RKF140.AG", "RKC028.AG"),
        ("RKF060.AG", "RKF193.AG", "RKF078.AG"),
        ("RKF148.AG", "RKF182.AG", "RKF185.AG"),
        ("b2b-1.AG.SG", "b7-1.AG.SG", "b25-1.AG.SG"),
    ]
    for a, b, c in tier2_coparents:
        jobs.append(("TIER2_LOCO", f"{a}_{b}_{c}", (a, b, c), avuncular_pedigrees(a, b, c)))

    strict_ss = [
        ("RKF012.AG", "RKF042.AG", "RKF144.AG"),
        ("RKF012.AG", "RKF100.AG", "RKF140.AG"),
        ("RKF060.AG", "RKF076.AG", "RKF178.AG"),
        ("RKF076.AG", "RKF186.AG", "RKF060.AG"),
        ("RKC033.AG", "RKC042.AG", "RKC030.AG"),
        ("RKF089.AG", "RKF093.AG", "RKF230.AG"),
        ("LEU009.AG", "LEU011.AG", "LEU008.AG"),
        ("I6403.AG", "I6406.AG", "I0122.AG"),
        ("Aes12.AG", "Aes24.AG", "Aes19.AG"),
        ("C3426.AG", "C3428.AG", "C5171.AG"),
        ("EAS001.SG", "EAS002.SG", "EAS003.SG"),
        ("I20224.AG", "I20225.AG", "I20258.AG"),
        ("I14599.AG", "I16009.AG", "I17339.AG"),
        ("KUP017.AG", "KUP019.AG", "KUP018.AG"),
        ("RKF113.AG", "RKF116.AG", "RKF053.AG"),
        ("RKC021.AG", "RKF088.AG", "RKC012.AG"),
        ("RKF110.AG", "RKF126.AG", "RKF053.AG"),
        ("SZ13.AG", "SZ7.AG", "SZ22.AG"),
    ]
    for a, b, c in strict_ss:
        # Include 2- and 3-step separate/branches hypotheses alongside 1-step avuncular set
        peds = avuncular_pedigrees(a, b, c) + [
            Pedigree(f"sep_2_{b}_child", ((a, b), ("U1", b), (c, "U1"))),
            Pedigree(f"sep_2_{a}_child", ((b, a), ("U1", a), (c, "U1"))),
            Pedigree(f"sep_3_{b}_child", ((a, b), ("U1", b), ("U2", "U1"), (c, "U2"))),
            Pedigree(f"sep_3_{a}_child", ((b, a), ("U1", a), ("U2", "U1"), (c, "U2"))),
            Pedigree(f"branch_1_2_{b}_parent", ((b, a), (b, "U1"), ("U1", c))),
            Pedigree(f"branch_1_2_{a}_parent", ((a, b), (a, "U1"), ("U1", c))),
            Pedigree(f"grand_1_2_{b}_mid", ((a, b), (b, "U1"), ("U1", c))),
            Pedigree(f"grand_1_2_{a}_mid", ((b, a), (a, "U1"), ("U1", c))),
            Pedigree(f"grand_2_1_{b}_mid", ((c, "U1"), ("U1", b), (b, a))),
            Pedigree(f"grand_2_1_{a}_mid", ((c, "U1"), ("U1", a), (a, b))),
        ]
        jobs.append(("SS_LOCO", f"{a}_{b}_{c}", (a, b, c), peds))

    out_rows = []
    for k, (grp, label, people, peds) in enumerate(jobs, 1):
        tidxs = [gid_map[m] for m in people]
        pidxs = select_peers(tidxs, k=args.k_peers)
        G_all = unpack_rows(tidxs + pidxs)
        G_t, G_p = G_all[:len(people)], G_all[len(people):]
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
            all_retained=",".join(rep.all.retained),
            all_gap="" if rep.all.gap is None else round(float(rep.all.gap), 2),
            all_loco_changes=len(rep.all.changes),
            tv_status=rep.tv.status, tv_leaders=",".join(rep.tv.leaders),
            tv_retained=",".join(rep.tv.retained),
            tv_gap="" if rep.tv.gap is None else round(float(rep.tv.gap), 2),
            tv_loco_changes=len(rep.tv.changes),
        )
        out_rows.append(row)
        print(
            f"  [{k:2d}/{len(jobs)}] ({time.monotonic()-t0:4.1f}s) {grp:9s} {label:28s} | "
            f"{rep.status:18s} pref={row['preference']:26s} | "
            f"all={row['all_leaders'][:24]}(gap={row['all_gap']},loco={row['all_loco_changes']}) "
            f"tv={row['tv_leaders'][:24]}(gap={row['tv_gap']},loco={row['tv_loco_changes']})",
            flush=True,
        )

    write_tsv(args.out_tsv, out_rows)

    # 4. Local Ganj Dareh pairwise mismatch audit for I1946.AG x I1947.AG
    gd_ids = [r["genetic_id"] for r in rows if "GanjDareh" in r.get("group", "") or "Ganj Dareh" in r.get("site", "")]
    if gd_ids:
        print(f"\n=== LOCAL GANJ DAREH AUDIT ({len(gd_ids)} profiles in panel.tsv) ===", flush=True)
        gd_idx = [gid_map[g] for g in gd_ids]
        G_gd = unpack_rows(gd_idx)
        for i in range(len(gd_ids)):
            for j in range(i + 1, len(gd_ids)):
                ga, gb = G_gd[i], G_gd[j]
                ok = (ga != 2) & (gb != 2)
                ok_t = ok & tv_a
                if ok.sum() < 5000:
                    continue
                mm_a = float((ga[ok] != gb[ok]).mean())
                mm_t = float((ga[ok_t] != gb[ok_t]).mean()) if ok_t.sum() else 0.0
                if "I1946" in (gd_ids[i], gd_ids[j]) or "I1947" in (gd_ids[i], gd_ids[j]):
                    print(f"  {gd_ids[i]:10s} x {gd_ids[j]:10s} | ov={int(ok.sum()):6,d} mm_all={mm_a:.5f} mm_tv={mm_t:.5f}", flush=True)
        # Also print unrelated median among non-(I1946,I1947) Ganj Dareh pairs
        unrel_a, unrel_t = [], []
        for i in range(len(gd_ids)):
            for j in range(i + 1, len(gd_ids)):
                if {gd_ids[i], gd_ids[j]} == {"I1946.AG", "I1947.AG"}:
                    continue
                ga, gb = G_gd[i], G_gd[j]
                ok = (ga != 2) & (gb != 2)
                ok_t = ok & tv_a
                if ok.sum() >= 20000:
                    unrel_a.append(float((ga[ok] != gb[ok]).mean()))
                    unrel_t.append(float((ga[ok_t] != gb[ok_t]).mean()))
        if unrel_a:
            i46, i47 = gd_ids.index("I1946.AG"), gd_ids.index("I1947.AG")
            ok = (G_gd[i46] != 2) & (G_gd[i47] != 2)
            ok_t = ok & tv_a
            m46_a = float((G_gd[i46][ok] != G_gd[i47][ok]).mean())
            m46_t = float((G_gd[i46][ok_t] != G_gd[i47][ok_t]).mean())
            med_a, med_t = float(np.median(unrel_a)), float(np.median(unrel_t))
            print(
                f"  Ganj Dareh unrelated median (n={len(unrel_a)} pairs): all={med_a:.5f}, tv={med_t:.5f} | "
                f"I1946xI1947 local ratio: all={m46_a/med_a:.4f}, tv={m46_t/med_t:.4f}",
                flush=True,
            )

    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(out_rows)} comparisons to {args.out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
