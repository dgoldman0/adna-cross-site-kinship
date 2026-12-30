"""Prepare zero-leakage GLIMPSE2 reference panels, Module 1 genomes/reads, and Module 2 thinned pileups."""

import ctypes as ct
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from common import (
    BASE,
    BASE_ERR,
    BCF,
    CHROMS,
    GL,
    HAP,
    HERE,
    M1_COMM_SIZE,
    M1_N,
    M1_PROVINCES,
    M2_STRATA,
    MODERN,
    OUT,
    PREP,
    ROOT,
    SEED,
    TV_PAIRS,
    W,
    donor_splits,
    read_tsv,
    save_tsv,
    sha256_file,
    thin_reads,
)


def compile_sim(so_path):
    cmd = ["g++", "-O3", "-std=c++17", "-shared", "-fPIC", str(HERE / "sim_segs.cpp"), "-o", str(so_path)]
    subprocess.run(cmd, check=True)
    lib = ct.CDLL(str(so_path))
    lib.simulate_chrom.argtypes = [
        ct.c_uint64,
        ct.c_double,
        ct.c_int,
        ct.c_void_p,
        ct.c_void_p,
        ct.c_void_p,
        ct.c_void_p,
        ct.c_void_p,
        ct.c_void_p,
    ]
    lib.simulate_chrom.restype = ct.c_int
    return lib


def write_ref_bcf(path, c, p, r, a, names, g_sub):
    vcf = path.with_suffix(".vcf")
    head = (
        f"##fileformat=VCFv4.2\n##contig=<ID={c}>\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Chromosome count">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(names)
        + "\n"
    )
    enc = np.array([b"0|0\t", b"0|1\t", b"1|0\t", b"1|1\t"])
    strings = enc[2 * g_sub[:, :, 0] + g_sub[:, :, 1]]
    ac = g_sub.sum((1, 2))
    an = 2 * g_sub.shape[1]
    with vcf.open("w") as f:
        f.write(head)
        for pos, ref, alt, cnt, row in zip(p, r, a, ac, strings):
            f.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tAC={cnt};AN={an}\tGT\t{row.tobytes().decode()[:-1]}\n")
    subprocess.run([str(BCF), "view", "--no-version", "-Ob", "-o", str(path), str(vcf)], check=True)
    subprocess.run([str(BCF), "index", "-f", str(path)], check=True)
    vcf.unlink()


def study73_exclusions():
    rows = read_tsv(BASE / "73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv")
    by_chr = {c: [] for c in CHROMS}
    for r in rows:
        c = int(r["chrom"])
        if c in by_chr and r["primary_class"] in ("deep_ooa_or_pre_lgm", "structural_or_pericentromeric"):
            by_chr[c].append((int(r["bp_start"]), int(r["bp_end"])))
    return by_chr


def load_m2_metadata():
    arch = read_tsv(BASE / "83_imputed_regional_affinity/outputs/archive.tsv")
    roster = json.loads((PREP / "roster.json").read_text())
    by_mid = {}
    for r in roster:
        by_mid.setdefault(r["mid"].casefold(), []).append(r)
    selected = []
    for row in arch:
        if row["status"] != "retained":
            continue
        sid = row["sample"]
        if sid not in M2_STRATA:
            continue
        pile = ROOT / row["source"] / "pileups" / f"{sid}.npz"
        assert pile.is_file(), f"Missing pileup {pile}"
        r = by_mid[sid.casefold()][0]
        assert not r["hold"]
        selected.append(
            {
                "sample": sid,
                "stratum": M2_STRATA[sid],
                "source": row["source"],
                "component": row["component"],
                "site": r["site"],
                "panel": r["panel"],
                "lo": r["lo"],
                "hi": r["hi"],
                "reported_gp99": float(row["reported_gp99"]),
                "pile_path": pile,
                "pile_sha256": sha256_file(pile),
            }
        )
    selected.sort(key=lambda x: (x["stratum"], x["sample"]))
    assert len(selected) == 15
    assert len({x["component"] for x in selected}) == 15
    return selected


def shuffle_within_community(rc, ac, rng):
    """Permute (r, a) read pairs independently across the 8 people within each community and site."""
    n_comm = rc.shape[0] // M1_COMM_SIZE
    r_sh = rc.reshape(n_comm, M1_COMM_SIZE, -1).copy()
    a_sh = ac.reshape(n_comm, M1_COMM_SIZE, -1).copy()
    for c_idx in range(n_comm):
        order = np.argsort(rng.random((M1_COMM_SIZE, r_sh.shape[2])), axis=0)
        cols = np.arange(r_sh.shape[2])[None, :]
        r_sh[c_idx] = r_sh[c_idx][order, cols]
        a_sh[c_idx] = a_sh[c_idx][order, cols]
    r_out = r_sh.reshape(rc.shape)
    a_out = a_sh.reshape(ac.shape)
    assert np.array_equal(r_out.reshape(n_comm, M1_COMM_SIZE, -1).sum(1), rc.reshape(n_comm, M1_COMM_SIZE, -1).sum(1))
    assert np.array_equal(a_out.reshape(n_comm, M1_COMM_SIZE, -1).sum(1), ac.reshape(n_comm, M1_COMM_SIZE, -1).sum(1))
    return r_out, a_out


def shuffle_single_within_community(x1, rng):
    """Permute single-allele calls {-1, 0, 1} across the 8 people within each community & site."""
    n_comm = x1.shape[0] // M1_COMM_SIZE
    y = x1.reshape(n_comm, M1_COMM_SIZE, -1).copy()
    for c_idx in range(n_comm):
        order = np.argsort(rng.random((M1_COMM_SIZE, y.shape[2])), axis=0)
        cols = np.arange(y.shape[2])[None, :]
        y[c_idx] = y[c_idx][order, cols]
    out = y.reshape(x1.shape)
    assert np.array_equal((out >= 0).reshape(n_comm, M1_COMM_SIZE, -1).sum(1), (x1 >= 0).reshape(n_comm, M1_COMM_SIZE, -1).sum(1))
    assert np.array_equal((out == 1).reshape(n_comm, M1_COMM_SIZE, -1).sum(1), (x1 == 1).reshape(n_comm, M1_COMM_SIZE, -1).sum(1))
    return out


def prepare_chrom(c, splits, excl, lib, m2_samples, pilot=False):
    import h5py
    folder = W / f"chr{c}"
    folder.mkdir(parents=True, exist_ok=True)
    names = splits["names"]
    with h5py.File(HAP / f"chr{c}.hdf5") as h:
        ids = dict(zip(h["samples"][:].astype(str), range(len(h["samples"]))))
        p = h["variants/POS"][:]
        g = h["calldata/GT"][:][:, [ids[x] for x in names]]
        r = h["variants/REF"][:].astype(str).ravel()
        a = h["variants/ALT"][:, 0].astype(str)
        cm = h["variants/MAP"][:].astype(float) * 100.0

    m = (np.char.str_len(r) == 1) & (np.char.str_len(a) == 1) & (r != a)
    m &= (g.min((1, 2)) >= 0) & (g.max((1, 2)) <= 1)
    for key in ("m1_include", "m1_omit", "m2_include"):
        sub = g[:, splits[key]]
        m &= sub.min((1, 2)) < sub.max((1, 2))
    if pilot:
        m &= (p >= 25_000_000) & (p < 35_000_000)

    idx = np.flatnonzero(m)
    p, r, a, cm, g = p[m], r[m], a[m], cm[m], g[m]
    assert (np.diff(p) > 0).all() and len(p) > 500
    assert (np.diff(cm) >= 0).all()

    tv = np.isin(np.char.add(r, a), TV_PAIRS)
    active = (cm >= cm[0] + 0.5) & (cm <= cm[-1] - 0.5)
    for lo, hi in excl[c]:
        active &= (p < lo) | (p > hi)
    freq = g.mean((1, 2)).astype(np.float32)
    m1_inc_f = g[:, splits["m1_include"]].mean((1, 2)).astype(np.float32)
    m1_om_f = g[:, splits["m1_omit"]].mean((1, 2)).astype(np.float32)
    m2_inc_f = g[:, splits["m2_include"]].mean((1, 2)).astype(np.float32)

    # Write GLIMPSE2 reference BCFs (m1_omit == m2_omit)
    write_ref_bcf(folder / "m1_include.bcf", c, p, r, a, names[splits["m1_include"]], g[:, splits["m1_include"]])
    write_ref_bcf(folder / "omit.bcf", c, p, r, a, names[splits["m1_omit"]], g[:, splits["m1_omit"]])
    write_ref_bcf(folder / "m2_include.bcf", c, p, r, a, names[splits["m2_include"]], g[:, splits["m2_include"]])

    # Save exact phased reference donor arrays for D_ref computation (TVs only to keep small)
    tv_idx = np.flatnonzero(tv & active)
    ref_g_m1_inc = g[tv_idx][:, splits["m1_include"]].astype(np.int8)
    ref_g_omit = g[tv_idx][:, splits["m1_omit"]].astype(np.int8)

    # Write reusable input VCF header & core prefix lines
    head = (
        f"##fileformat=VCFv4.2\n##contig=<ID={c}>\n"
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred genotype likelihoods">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tancient\n"
    )
    (folder / "head.txt").write_text(head)
    (folder / "core.txt").write_text("".join(f"{c}\t{x}\t.\t{y}\t{z}\t.\tPASS\t.\tPL\t\n" for x, y, z in zip(p, r, a)))

    # --- Module 1: 200-gen segment simulation from strictly disjoint 91 eval founders ---
    rng_sim = np.random.default_rng([SEED, 1, c])
    eval_south = splits["eval_south"]
    eval_north = splits["eval_north"]
    eval_all = np.r_[eval_south, eval_north]  # 91 donors -> 182 founder haplotypes
    south_local = np.arange(len(eval_south), dtype=np.int32)
    north_local = np.arange(len(eval_south), len(eval_all), dtype=np.int32)

    init_haps = np.empty((M1_PROVINCES, 80, 2), dtype=np.int32)
    for prov in range(M1_PROVINCES):
        s_pick = rng_sim.choice(south_local, size=30, replace=False)
        n_pick = rng_sim.choice(north_local, size=50, replace=False)
        donors80 = rng_sim.permutation(np.r_[s_pick, n_pick])
        assert len(set(donors80.tolist())) == 80
        init_haps[prov, :, 0] = 2 * donors80
        init_haps[prov, :, 1] = 2 * donors80 + 1

    # founder_haps: (182, n_snps) int8
    f_gt = g[:, eval_all, :].transpose(1, 2, 0).reshape(2 * len(eval_all), len(p)).astype(np.int8)
    f_gt = np.ascontiguousarray(f_gt)
    u_morgan = np.ascontiguousarray((cm - cm[0]) / 100.0, dtype=np.float64)
    length_m = float(u_morgan[-1])
    out_gt = np.empty((M1_N, 2, len(p)), dtype=np.int8)
    xo_total = ct.c_int64(0)
    gametes = ct.c_int64(0)
    retries = lib.simulate_chrom(
        int(rng_sim.integers(1, 2**62)),
        length_m,
        len(p),
        u_morgan.ctypes.data,
        init_haps.ctypes.data,
        f_gt.ctypes.data,
        out_gt.ctypes.data,
        ct.byref(xo_total),
        ct.byref(gametes),
    )
    mean_xo = xo_total.value / max(1, gametes.value)
    assert abs(mean_xo - length_m) < max(0.05, 0.15 * length_m), (c, mean_xo, length_m)

    # Check zero duplicate diploid genotypes on this chromosome
    dos_true = out_gt[:, 0, :] + out_gt[:, 1, :]
    if not pilot:
        assert len({row.tobytes() for row in dos_true}) == M1_N

    # Generate nested diploid reads: 4.0x -> 2.0x -> 1.0x -> 0.5x + 1-allele (at 1.0x covered sites)
    rng_rd = np.random.default_rng([SEED, 2, c])
    d4 = rng_rd.poisson(4.0, size=(M1_N, len(p))).astype(np.int16)
    p_alt = np.where(dos_true == 0, BASE_ERR, np.where(dos_true == 1, 0.5, 1.0 - BASE_ERR))
    a4 = rng_rd.binomial(d4, p_alt).astype(np.int16)
    r4 = (d4 - a4).astype(np.int16)

    r2, a2 = thin_reads(r4, a4, 0.5, rng_rd)
    r1, a1 = thin_reads(r2, a2, 0.5, rng_rd)
    r05, a05 = thin_reads(r1, a1, 0.5, rng_rd)

    # 1-allele pseudohaploid baseline at sites with thinned 1.0x depth >= 1
    d1 = r1 + a1
    pick_copy = rng_rd.integers(2, size=(M1_N, len(p)), dtype=np.int8)
    raw_a = np.where(pick_copy == 0, out_gt[:, 0, :], out_gt[:, 1, :])
    err_flip = (rng_rd.random((M1_N, len(p))) < BASE_ERR).astype(np.int8)
    x1 = np.where(d1 >= 1, raw_a ^ err_flip, -1).astype(np.int8)

    # Within-community site-shuffled null at 1-allele and 2.0x
    rng_sh = np.random.default_rng([SEED, 3, c])
    x1_shuf = shuffle_single_within_community(x1, rng_sh)
    r2_shuf, a2_shuf = shuffle_within_community(r2, a2, rng_sh)

    np.savez(
        folder / "grid.npz",
        p=p,
        r=r,
        a=a,
        cm=cm,
        idx=idx,
        tv=tv,
        active=active,
        tv_idx=tv_idx,
        freq=freq,
        m1_inc_f=m1_inc_f,
        m1_om_f=m1_om_f,
        m2_inc_f=m2_inc_f,
        ref_g_m1_inc=ref_g_m1_inc,
        ref_g_omit=ref_g_omit,
    )
    np.savez(
        folder / "m1_data.npz",
        gt_true=out_gt,
        r4=r4,
        a4=a4,
        r2=r2,
        a2=a2,
        r1=r1,
        a1=a1,
        r05=r05,
        a05=a05,
        x1=x1,
        x1_shuf=x1_shuf,
        r2_shuf=r2_shuf,
        a2_shuf=a2_shuf,
    )
    m1_stat = (
        c,
        len(p),
        int((tv & active).sum()),
        round(length_m, 4),
        round(mean_xo, 4),
        retries,
        round(float((r4 + a4).mean()), 4),
        round(float((r2 + a2).mean()), 4),
        round(float((r1 + a1).mean()), 4),
        round(float((r05 + a05).mean()), 4),
        round(float((x1 >= 0).mean()), 4),
    )

    # Return raw M2 counts on this chrom (we compute exact chr19-22 mean depth across all 4 chroms before thinning)
    m2_rc = np.empty((len(m2_samples), len(p)), dtype=np.int16)
    m2_ac = np.empty((len(m2_samples), len(p)), dtype=np.int16)
    for si, rec in enumerate(m2_samples):
        with np.load(rec["pile_path"]) as z:
            rc_full = z[f"rc_{c}"][idx]
            ac_full = z[f"ac_{c}"][idx]
        m2_rc[si] = np.clip(rc_full, 0, 32767).astype(np.int16)
        m2_ac[si] = np.clip(ac_full, 0, 32767).astype(np.int16)
    return m1_stat, m2_rc, m2_ac


def main():
    pilot = "--pilot" in sys.argv[1:]
    chroms = (22,) if pilot else CHROMS
    W.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)

    # Log and verify exact toolkit/library versions
    import adaptive_kinship
    import genetic_kinship
    import genetic_network
    print(
        "toolkit versions:",
        adaptive_kinship.__version__,
        genetic_kinship.__version__,
        genetic_network.__version__,
        flush=True,
    )
    assert (
        adaptive_kinship.__version__,
        genetic_kinship.__version__,
        genetic_network.__version__,
    ) == ("0.5.0", "0.2.6", "0.9.0")

    splits = donor_splits()
    excl = study73_exclusions()
    m2_samples = load_m2_metadata()
    lib = compile_sim(W / "sim_segs.so")

    m1_stats = []
    m2_raw = {}
    for c in chroms:
        st, rc, ac = prepare_chrom(c, splits, excl, lib, m2_samples, pilot=pilot)
        m1_stats.append(st)
        m2_raw[c] = (rc, ac)
        print("prepared chr", st, flush=True)

    # Compute exact chr19-22 (or pilot chr22) mean depth per M2 sample and apply nested thinning
    n_sites_tot = sum(m2_raw[c][0].shape[1] for c in chroms)
    full_dp = np.zeros(len(m2_samples), dtype=np.float64)
    for c in chroms:
        rc, ac = m2_raw[c]
        full_dp += (rc.astype(np.int64) + ac.astype(np.int64)).sum(1)
    full_mean = full_dp / n_sites_tot
    assert (full_mean >= 1.8).all(), full_mean

    m2_summary = []
    for c in chroms:
        rng_m2 = np.random.default_rng([SEED, 4, c])
        rc_full, ac_full = m2_raw[c]
        ns = rc_full.shape[1]
        r2 = np.empty_like(rc_full)
        a2 = np.empty_like(ac_full)
        r1 = np.empty_like(rc_full)
        a1 = np.empty_like(ac_full)
        r05 = np.empty_like(rc_full)
        a05 = np.empty_like(ac_full)
        x1 = np.full((len(m2_samples), ns), -1, dtype=np.int8)
        for si in range(len(m2_samples)):
            q2 = min(1.0, 2.0 / full_mean[si])
            r2[si], a2[si] = thin_reads(rc_full[si], ac_full[si], q2, rng_m2)
            r1[si], a1[si] = thin_reads(r2[si], a2[si], 0.5, rng_m2)
            r05[si], a05[si] = thin_reads(r1[si], a1[si], 0.5, rng_m2)
            # Draw 1 random observed read at every site where thinned 1.0x depth >= 1
            d1 = r1[si].astype(np.int32) + a1[si].astype(np.int32)
            has = d1 >= 1
            p_a = np.where(has, a1[si] / np.maximum(1, d1), 0.0)
            draw = (rng_m2.random(ns) < p_a).astype(np.int8)
            x1[si] = np.where(has, draw, -1).astype(np.int8)
        np.savez(
            W / f"chr{c}" / "m2_data.npz",
            r_full=rc_full,
            a_full=ac_full,
            r2=r2,
            a2=a2,
            r1=r1,
            a1=a1,
            r05=r05,
            a05=a05,
            x1=x1,
        )

    for si, rec in enumerate(m2_samples):
        dp_full = sum((m2_raw[c][0][si].astype(np.int64) + m2_raw[c][1][si].astype(np.int64)).sum() for c in chroms) / n_sites_tot
        dp2 = sum((np.load(W / f"chr{c}" / "m2_data.npz")["r2"][si].astype(np.int64) + np.load(W / f"chr{c}" / "m2_data.npz")["a2"][si].astype(np.int64)).sum() for c in chroms) / n_sites_tot
        dp1 = sum((np.load(W / f"chr{c}" / "m2_data.npz")["r1"][si].astype(np.int64) + np.load(W / f"chr{c}" / "m2_data.npz")["a1"][si].astype(np.int64)).sum() for c in chroms) / n_sites_tot
        dp05 = sum((np.load(W / f"chr{c}" / "m2_data.npz")["r05"][si].astype(np.int64) + np.load(W / f"chr{c}" / "m2_data.npz")["a05"][si].astype(np.int64)).sum() for c in chroms) / n_sites_tot
        c1 = sum((np.load(W / f"chr{c}" / "m2_data.npz")["x1"][si] >= 0).sum() for c in chroms) / n_sites_tot
        m2_summary.append((
            si,
            rec["sample"],
            rec["stratum"],
            rec["panel"],
            rec["component"],
            rec["lo"],
            rec["hi"],
            round(rec["reported_gp99"], 4),
            round(dp_full, 4),
            round(dp2, 4),
            round(dp1, 4),
            round(dp05, 4),
            round(c1, 4),
            rec["site"],
        ))

    if not pilot:
        save_tsv(
            "m1_prep",
            "chr snps active_tv map_morgan mean_xo retries dp_4x dp_2x dp_1x dp_05x call_1allele",
            m1_stats,
        )
        save_tsv(
            "m2_samples",
            "idx sample stratum panel component lo hi reported_gp99 dp_full dp_2x dp_1x dp_05x call_1allele site",
            m2_summary,
        )
        inputs = [
            ("84_diploid_phase_gate/DESIGN.md", "Repository", sha256_file(HERE / "DESIGN.md")),
            ("84_diploid_phase_gate/sim_segs.cpp", "Repository", sha256_file(HERE / "sim_segs.cpp")),
            ("81_mesoscale_pattern_affinity/outputs/donors.tsv", "Repository", sha256_file(BASE / "81_mesoscale_pattern_affinity/outputs/donors.tsv")),
            ("73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv", "Repository", sha256_file(BASE / "73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv")),
            ("83_imputed_regional_affinity/outputs/archive.tsv", "Repository", sha256_file(BASE / "83_imputed_regional_affinity/outputs/archive.tsv")),
            ("modern.npz", "Study76_prepared", sha256_file(MODERN)),
            ("roster.json", "Study78_prepared", sha256_file(PREP / "roster.json")),
            ("GLIMPSE2_phase_avx512", "ComputeHost", sha256_file(GL)),
        ]
        for rec in m2_samples:
            inputs.append((f"{rec['source']}/pileups/{rec['sample']}.npz", "ArchivePileup", rec["pile_sha256"]))
        save_tsv("inputs", "input source sha256", inputs)
    print("prepare complete; M2 samples:", len(m2_summary), flush=True)


if __name__ == "__main__":
    main()
