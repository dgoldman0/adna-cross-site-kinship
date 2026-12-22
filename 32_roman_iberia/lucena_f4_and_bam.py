#!/usr/bin/env python3
"""Part 2 & Part 3 of Study 32 (32_roman_iberia):
  - Part 2: Lucena (Cortijo Coracho Basilica, 400-540 CE, 13 family-pruned burials) Eastern
    Mediterranean f4 benchmark against Iberia_IA (n=19), WestAnatolia_Roman_Byzantine (n=24),
    and Imperial Italy (4 Levant-shifted vs 3 Anatolia/Caucasus-shifted), with 5 cM weighted
    block jackknife, transversions, leave-one-individual-out omissions, and release-version sensitivity.
  - Part 3: Forensic ENA BAM vs. released genotype audit on I36197 (ERR18053091) across all
    1,233,013 1240k SNPs using pysam pileup.
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import time
from pathlib import Path
import numpy as np
import pysam

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

LUCENA_13 = [
    "I37208", "I35899", "I35944", "I35945", "I35947", "I35949",
    "I36197", "I36199", "I37212", "I37213", "I37253", "I37254", "I37255",
]
LUCENA_EXPANDED_3 = {"I36197", "I37212", "I37213"}
LUCENA_EXACT_4 = {"I35899", "I35945", "I35947", "I35949"}
# 18 Spain_IA individuals present in AADR v66.p1 (I27836 from earlier releases is absent from AADR v66.p1)
IBERIA_IA = sorted([
    "I12561", "I12640", "I12641", "I12877", "I12878", "I12879", "I19722", "I19987",
    "I19989", "I19990", "I19991", "I2469", "I3320", "I3321", "I3322",
    "I3323", "I3327", "I4556",
])
WEST_ANATOLIA = sorted([
    "I10546", "I14833", "I14839", "I14842", "I14843", "I19539", "I20141", "I20142",
    "I20144", "I20145", "I20146", "I20147", "I20187", "I20259", "I20260", "I20261",
    "I20265", "I20266", "I20320", "I20574", "I8366", "I8370", "I8371", "I8373",
])
ITALY_OLEVANT = ["R1547", "R1550", "R42", "R70"]
ITALY_OANAT = ["R1551", "R67", "R68"]
TRANSVERSIONS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def block_jackknife_f4(p1, p2, p3, p4, block_ids, mask=None):
    valid = np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p3) & np.isfinite(p4)
    if mask is not None:
        valid &= mask
    n = int(valid.sum())
    vals = (p1[valid].astype(np.float64) - p2[valid].astype(np.float64)) * (
        p3[valid].astype(np.float64) - p4[valid].astype(np.float64)
    )
    blks = block_ids[valid]
    u_blks, inv = np.unique(blks, return_inverse=True)
    B = len(u_blks)
    m_b = np.bincount(inv).astype(np.float64)
    s_b = np.bincount(inv, weights=vals)
    S = float(s_b.sum())
    M = float(m_b.sum())
    est = S / M
    theta_minus = (S - s_b) / (M - m_b)
    h_b = M / m_b
    pseudo = h_b * est - (h_b - 1.0) * theta_minus
    theta_j = B * est - np.sum((1.0 - m_b / M) * theta_minus)
    var = float(np.sum((pseudo - theta_j) ** 2 / (h_b - 1.0)) / B)
    se = float(np.sqrt(max(var, 1e-30)))
    return est, se, est / se, n, B


def group_mean_freq(mat_rows: np.ndarray) -> np.ndarray:
    ok = mat_rows != 3
    cnt = ok.sum(axis=0).astype(np.float64) * 2.0
    val = np.where(ok, mat_rows, 0).sum(axis=0).astype(np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(cnt > 0, val / cnt, np.nan)


def audit_i36197_bam(carrion_dir: Path, i36197_geno_1240k: np.ndarray, snp_lines: list[tuple[str, int, str, str]]) -> None:
    """Directly audit I36197.bam (ERR18053091) against Roman_Visigoth_Iberia.geno across all 1240k autosomal SNPs.
    Streams until_eof=True in one pass so no .bai index is required."""
    t0 = time.time()
    bam_path = carrion_dir / "I36197.bam"
    # Build per-chrom SNP map (0-based BAM coords) for autosomal 1..22
    pos_maps: dict[str, dict[int, tuple[int, str, str, int]]] = {}
    n_aut_total = 0
    n_released_called = 0
    for idx, (c, bp, a1, a2) in enumerate(snp_lines):
        if c.isdigit() and 1 <= int(c) <= 22:
            g = int(i36197_geno_1240k[idx])
            n_aut_total += 1
            if g != 3:
                n_released_called += 1
            pos_maps.setdefault(c, {})[bp - 1] = (idx, a1, a2, g)

    any_obs: dict[str, set[int]] = {c: set() for c in pos_maps}
    hq_bases: dict[str, dict[int, set[str]]] = {c: {} for c in pos_maps}
    all_bases: dict[str, dict[int, set[str]]] = {c: {} for c in pos_maps}

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        ref_to_chr = {}
        for ref in bam.references:
            c_norm = ref[3:] if ref.startswith("chr") else ref
            if c_norm in pos_maps:
                ref_to_chr[ref] = c_norm
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
                continue
            c = ref_to_chr.get(read.reference_name)
            if c is None:
                continue
            seq = read.query_sequence
            quals = read.query_qualities
            if seq is None or quals is None:
                continue
            pmap = pos_maps[c]
            aobs = any_obs[c]
            ab = all_bases[c]
            hb = hq_bases[c]
            hq_map = read.mapping_quality >= 30
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos in pmap:
                    base = seq[qpos].upper()
                    if base not in ("A", "C", "G", "T"):
                        continue
                    aobs.add(rpos)
                    ab.setdefault(rpos, set()).add(base)
                    if hq_map and quals[qpos] >= 30:
                        hb.setdefault(rpos, set()).add(base)

    n_bam_any_depth = 0
    n_released_zero_bam_depth = 0
    n_hq_tv_single_obs = 0
    n_hq_tv_agree = 0
    n_hq_tv_discord = 0
    n_hq_tv_discord_lowq_match = 0

    for c, pmap in pos_maps.items():
        aobs = any_obs[c]
        ab = all_bases[c]
        hb = hq_bases[c]
        n_bam_any_depth += len(aobs)
        for rpos, (_idx, a1, a2, g) in pmap.items():
            if g != 3 and rpos not in aobs:
                n_released_zero_bam_depth += 1
            if g in (0, 2) and (a1, a2) in TRANSVERSIONS:
                hq = hb.get(rpos)
                if hq and len(hq) == 1:
                    obs = next(iter(hq))
                    if obs in (a1, a2):
                        n_hq_tv_single_obs += 1
                        rel_base = a1 if g == 2 else a2
                        if obs == rel_base:
                            n_hq_tv_agree += 1
                        else:
                            n_hq_tv_discord += 1
                            if rel_base in ab.get(rpos, set()):
                                n_hq_tv_discord_lowq_match += 1

    rows = [
        dict(metric="autosomal_1240k_sites", value=n_aut_total, note="GRCh37 autosomal positions in Roman_Visigoth_Iberia.snp"),
        dict(metric="released_called_autosomal", value=n_released_called, note="Non-missing calls in Roman_Visigoth_Iberia.geno for I36197"),
        dict(metric="bam_any_aligned_base", value=n_bam_any_depth, note="Positions with >=1 aligned A/C/G/T base in ERR18053091 (I36197.bam)"),
        dict(metric="released_with_zero_bam_depth", value=n_released_zero_bam_depth, note="Released I36197 genotype calls with 0 aligned bases in ERR18053091"),
        dict(metric="hq_tv_single_allele_obs", value=n_hq_tv_single_obs, note="Unopposed MAPQ>=30 & BQ>=30 transversion observations matching ref/alt"),
        dict(metric="hq_tv_agree_with_release", value=n_hq_tv_agree, note=f"Agreement rate = {100.0*n_hq_tv_agree/max(1,n_hq_tv_single_obs):.2f}%"),
        dict(metric="hq_tv_discord_with_release", value=n_hq_tv_discord, note="High-quality transversion mismatches against released genotype"),
        dict(metric="hq_tv_discord_present_in_lowq", value=n_hq_tv_discord_lowq_match, note="Discordances where released base appears in unfiltered reads"),
        dict(metric="hq_tv_discord_unexplained", value=n_hq_tv_discord - n_hq_tv_discord_lowq_match, note="Discordances absent from all aligned reads in ERR18053091"),
    ]
    with (OUT / "i36197_bam_audit.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["metric", "value", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"I36197 BAM audit complete in {time.time()-t0:.1f}s: released={n_released_called:,}, bam_any={n_bam_any_depth:,}, zero_depth_released={n_released_zero_bam_depth:,}, hq_tv_agree={n_hq_tv_agree:,}/{n_hq_tv_single_obs:,} ({100.0*n_hq_tv_agree/max(1,n_hq_tv_single_obs):.2f}%)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    args = ap.parse_args()

    t0 = time.time()
    # 1. Load 1,233,013 Carrión 1240k SNP definitions (autosomal 1..22 = 1,150,639 SNPs)
    c_snps = []
    c_chr_l, c_cm_l, c_tv_l = [], [], []
    with (args.carrion_dir / "Roman_Visigoth_Iberia.snp").open() as f:
        for line in f:
            p = line.split()
            c_snps.append((p[1], int(p[3]), p[4], p[5]))
            c_chr_l.append(int(p[1]))
            c_cm_l.append(float(p[2]) * 100.0)  # Morgan -> cM
            c_tv_l.append((p[4], p[5]) in TRANSVERSIONS)
    c_chr = np.array(c_chr_l, dtype=np.int8)
    c_cm = np.array(c_cm_l, dtype=np.float64)
    c_tv = np.array(c_tv_l, dtype=bool)
    aut_mask = (c_chr >= 1) & (c_chr <= 22)

    # Decode Lucena 13 individuals from Roman_Visigoth_Iberia.geno
    c_ind = [l.split()[0].removesuffix("_enhanced") for l in (args.carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_c_ind = len(c_ind)
    rlen_c = max(48, (n_c_ind + 3) // 4)
    raw = np.fromfile(args.carrion_dir / "Roman_Visigoth_Iberia.geno", dtype=np.uint8)
    mat_c = raw[rlen_c:].reshape(len(c_snps), rlen_c)

    luc_idx = [c_ind.index(m) for m in LUCENA_13]
    sel = np.array(luc_idx, dtype=np.int64)
    b_idx = sel // 4
    b_shf = (6 - 2 * (sel % 4)).astype(np.uint8)
    luc_full_1240k = np.empty((len(LUCENA_13), len(c_snps)), dtype=np.uint8)
    for s0 in range(0, len(c_snps), 65536):
        s1 = min(len(c_snps), s0 + 65536)
        sub = mat_c[s0:s1][:, b_idx]
        luc_full_1240k[:, s0:s1] = ((sub >> b_shf[None, :]) & 3).T

    # Run Part 3: Forensic I36197 BAM audit
    audit_i36197_bam(args.carrion_dir, luc_full_1240k[LUCENA_13.index("I36197")], c_snps)

    # 2. Stream AADR 2M reference individuals (Iberia_IA, WestAnatolia, Italy_oLevant, Italy_oAnat) onto exact 1240k autosomal grid
    pos_2m = {}
    n_2m = 0
    with (args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp").open() as f:
        for i, line in enumerate(f):
            p = line.split()
            pos_2m[(p[1], int(p[3]), p[4], p[5])] = i
            n_2m += 1
    aut_1240_idx = np.where(aut_mask)[0]
    mapped_1240, mapped_2m = [], []
    for i in aut_1240_idx:
        j = pos_2m.get(c_snps[i])
        if j is not None:
            mapped_1240.append(i); mapped_2m.append(j)
    mapped_1240 = np.array(mapped_1240, dtype=np.int64)
    mapped_2m = np.array(mapped_2m, dtype=np.int64)

    want_mids = set(IBERIA_IA) | set(WEST_ANATOLIA) | set(ITALY_OLEVANT) | set(ITALY_OANAT)
    aadr_ind = {l.split()[0]: idx for idx, l in enumerate((args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind").open()) if l.strip()}
    best_aadr = {}
    with (args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno").open(encoding="utf-8-sig", errors="replace") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        cols = rdr.fieldnames
        c_gid, c_mid, c_snps_col, c_ass = cols[0], cols[2], cols[26], cols[47]
        for r in rdr:
            mid = r[c_mid].strip()
            gid = r[c_gid].strip()
            if mid not in want_mids or gid not in aadr_ind or "pass" not in r[c_ass].lower():
                continue
            try:
                sn = int(float(r[c_snps_col]))
            except Exception:
                continue
            prev = best_aadr.get(mid)
            if prev is None or sn > prev[0]:
                best_aadr[mid] = (sn, aadr_ind[gid], gid)
    assert len(best_aadr) == len(want_mids), f"Missing AADR ref IDs: {want_mids - set(best_aadr)}"

    # Stream 2M.geno.zst
    ridx_to_mid = {v[1]: m for m, v in best_aadr.items()}
    aadr_g = {}
    proc = subprocess.Popen(["zstd", "-dc", str(args.aadr_dir / "2M.geno.zst")], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    n_ind_hdr, n_snp_hdr = int(hdr[1]), int(hdr[2])
    rlen_2m = (n_snp_hdr + 3) // 4
    ubuf = np.empty(rlen_2m * 4, dtype=np.uint8)
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen_2m)
        m = ridx_to_mid.get(i)
        if m is not None:
            b = np.frombuffer(buf, dtype=np.uint8)
            ubuf[0::4] = (b >> 6) & 3
            ubuf[1::4] = (b >> 4) & 3
            ubuf[2::4] = (b >> 2) & 3
            ubuf[3::4] = b & 3
            aadr_g[m] = ubuf[mapped_2m].copy()
    proc.stdout.close()
    assert proc.wait() == 0

    luc_mat = luc_full_1240k[:, mapped_1240]
    luc_by_id = {m: luc_mat[i] for i, m in enumerate(LUCENA_13)}
    chr_g = c_chr[mapped_1240]
    cm_g = c_cm[mapped_1240]
    tv_g = c_tv[mapped_1240]
    block_ids = chr_g.astype(np.int64) * 10000 + np.floor(cm_g / 5.0).astype(np.int64)

    # Split sorted Iberia_IA alternately into A and B for broad Western Anatolia contrast
    ib_a = [IBERIA_IA[i] for i in range(0, len(IBERIA_IA), 2)]
    ib_b = [IBERIA_IA[i] for i in range(1, len(IBERIA_IA), 2)]
    p_ib = group_mean_freq(np.stack([aadr_g[m] for m in IBERIA_IA]))
    p_ib_a = group_mean_freq(np.stack([aadr_g[m] for m in ib_a]))
    p_ib_b = group_mean_freq(np.stack([aadr_g[m] for m in ib_b]))
    p_wanat = group_mean_freq(np.stack([aadr_g[m] for m in WEST_ANATOLIA]))
    p_olev = group_mean_freq(np.stack([aadr_g[m] for m in ITALY_OLEVANT]))
    p_oanat = group_mean_freq(np.stack([aadr_g[m] for m in ITALY_OANAT]))

    def eval_both(luc_ids: list[str], p_ol=p_olev, p_oa=p_oanat):
        p_luc = group_mean_freq(np.stack([luc_by_id[m] for m in luc_ids]))
        # Narrow: f4(Lucena, Iberia_IA; Italy_oLevant, Italy_oAnat)
        n_all = block_jackknife_f4(p_luc, p_ib, p_ol, p_oa, block_ids, None)
        n_tv = block_jackknife_f4(p_luc, p_ib, p_ol, p_oa, block_ids, tv_g)
        # Broad: average of f4(Lucena, Iberia_IA_A; WestAnatolia, Iberia_IA_B) and reversal of A/B
        # Compute per-SNP averaged product cleanly for exact jackknife!
        v1 = (p_luc - p_ib_a) * (p_wanat - p_ib_b)
        v2 = (p_luc - p_ib_b) * (p_wanat - p_ib_a)
        def broad_jk(mask=None):
            ok = np.isfinite(v1) & np.isfinite(v2)
            if mask is not None:
                ok &= mask
            vals = 0.5 * (v1[ok] + v2[ok]).astype(np.float64)
            blks = block_ids[ok]
            u_b, inv = np.unique(blks, return_inverse=True)
            B = len(u_b)
            m_b = np.bincount(inv).astype(np.float64)
            s_b = np.bincount(inv, weights=vals)
            S, M = float(s_b.sum()), float(m_b.sum())
            est = S / M
            th_m = (S - s_b) / (M - m_b)
            h_b = M / m_b
            ps = h_b * est - (h_b - 1.0) * th_m
            tj = B * est - np.sum((1.0 - m_b / M) * th_m)
            se = float(np.sqrt(max(float(np.sum((ps - tj) ** 2 / (h_b - 1.0)) / B), 1e-30)))
            return est, se, est / se, int(ok.sum()), B
        b_all = broad_jk(None)
        b_tv = broad_jk(tv_g)
        return n_all, n_tv, b_all, b_tv

    # Core contrasts & version sensitivity
    ver_rows = []
    contrast_rows = []
    for label, ids in [
        ("all_13_selected", LUCENA_13),
        ("omit_3_expanded_ge2x", [m for m in LUCENA_13 if m not in LUCENA_EXPANDED_3]),
        ("exact_4_pub_eq_rel", [m for m in LUCENA_13 if m in LUCENA_EXACT_4]),
        ("omit_familyA_rep_I35949", [m for m in LUCENA_13 if m != "I35949"]),
    ]:
        na, nt, ba, bt = eval_both(ids)
        ver_rows.append(dict(
            subset=label, n_lucena=len(ids),
            narrow_f4_all=f"{na[0]:.6f}", narrow_se_all=f"{na[1]:.6f}", narrow_z_all=f"{na[2]:.3f}", narrow_n_all=na[3],
            narrow_f4_tv=f"{nt[0]:.6f}", narrow_z_tv=f"{nt[2]:.3f}", narrow_n_tv=nt[3],
            broad_f4_all=f"{ba[0]:.6f}", broad_se_all=f"{ba[1]:.6f}", broad_z_all=f"{ba[2]:.3f}", broad_n_all=ba[3],
            broad_f4_tv=f"{bt[0]:.6f}", broad_z_tv=f"{bt[2]:.3f}", broad_n_tv=bt[3],
        ))
        if label == "all_13_selected":
            for cname, mset, res in [
                ("Imperial_Italy_oLevant_vs_oAnatCauc", "all", na),
                ("Imperial_Italy_oLevant_vs_oAnatCauc", "tv", nt),
                ("WestAnatolia_vs_Iberia_IA", "all", ba),
                ("WestAnatolia_vs_Iberia_IA", "tv", bt),
            ]:
                ci_lo = res[0] - 1.96 * res[1]
                ci_hi = res[0] + 1.96 * res[1]
                contrast_rows.append(dict(
                    comparison=cname, markers=mset, positions=res[3], blocks=res[4],
                    f4=f"{res[0]:.6f}", se=f"{res[1]:.6f}", ci95_low=f"{ci_lo:.6f}", ci95_high=f"{ci_hi:.6f}", z=f"{res[2]:.3f}",
                ))

    # Leave-one-individual-out omissions (all 13 Lucena + all 7 Imperial Italians)
    omit_rows = []
    for drop_m in LUCENA_13:
        na, nt, ba, bt = eval_both([m for m in LUCENA_13 if m != drop_m])
        omit_rows.append(dict(
            dropped_group="Lucena", dropped_id=drop_m,
            narrow_z_all=f"{na[2]:.3f}", narrow_z_tv=f"{nt[2]:.3f}",
            broad_z_all=f"{ba[2]:.3f}", broad_z_tv=f"{bt[2]:.3f}",
        ))
    for drop_m in ITALY_OLEVANT:
        p_ol_loo = group_mean_freq(np.stack([aadr_g[m] for m in ITALY_OLEVANT if m != drop_m]))
        na, nt, _, _ = eval_both(LUCENA_13, p_ol=p_ol_loo, p_oa=p_oanat)
        omit_rows.append(dict(
            dropped_group="Italy_oLevant", dropped_id=drop_m,
            narrow_z_all=f"{na[2]:.3f}", narrow_z_tv=f"{nt[2]:.3f}", broad_z_all="NA", broad_z_tv="NA",
        ))
    for drop_m in ITALY_OANAT:
        p_oa_loo = group_mean_freq(np.stack([aadr_g[m] for m in ITALY_OANAT if m != drop_m]))
        na, nt, _, _ = eval_both(LUCENA_13, p_ol=p_olev, p_oa=p_oa_loo)
        omit_rows.append(dict(
            dropped_group="Italy_oAnatCauc", dropped_id=drop_m,
            narrow_z_all=f"{na[2]:.3f}", narrow_z_tv=f"{nt[2]:.3f}", broad_z_all="NA", broad_z_tv="NA",
        ))

    for fname, rows in [
        ("lucena_f4_contrasts.tsv", contrast_rows),
        ("lucena_f4_version_sensitivity.tsv", ver_rows),
        ("lucena_f4_omissions.tsv", omit_rows),
    ]:
        with (OUT / fname).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    print(f"Lucena f4 benchmark complete in {time.time()-t0:.1f}s:")
    for r in contrast_rows:
        print(f"  {r['comparison']:36s} ({r['markers']:3s}): n={r['positions']:>7d} f4={r['f4']} Z={r['z']}")


if __name__ == "__main__":
    main()
