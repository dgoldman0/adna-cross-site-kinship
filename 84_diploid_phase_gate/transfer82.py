"""Transfer measured real-GLIMPSE2 error & shrinkage models into Study 82's 768-network 200-gen corridor benchmark."""

import argparse
import hashlib
import json
import multiprocessing as mp
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from common import BASE, M1_DEPTHS, M1_PANELS, OUT, ROOT, W, read_tsv, save_tsv

# Reuse Study 81 & Study 82 frozen simulation, evidence, and bootstrap estimators read-only
sys.path.insert(0, str(BASE / "82_linked_pattern_affinity"))
sys.path.insert(0, str(BASE / "81_mesoscale_pattern_affinity"))
sys.path.insert(0, str(BASE / "80_ancient_population_paths"))
sys.path.insert(0, str(BASE / "78_ancestry_through_turnover"))

import estimate as est
from evidence import layout, membership
from panel import SEED as SEED82
from simulate82 import COLS, FIRST, ORDER, STOP, Panel

START = 6000
EXTRA = [("changing", "sites"), ("pairs", "sites"), ("changing", "shuffled"), ("changing", "phase_control"), ("changing", "pairs")]

# Global state for forked workers
PANEL82 = None
SPECS = None
POS_CM = None
CHROM_STARTS = None
OUT_WORK = None
G_F = None
G_Y = None
G_P = None
G_CAL = None
G_W = None


def build_specs(model_json):
    """Build ordered list of Study 82 transfer views: true_phase + Track A + Track B."""
    specs = [{"name": "true_phase", "track": "truth", "depth": "true", "panel": "truth",
              "conf": np.eye(3), "eps_pt": 0.0, "rho_sw": 0.0, "gamma_extra": 1.0, "sigma_extra": 0.0}]
    for track in ("geno_switch", "geno_switch_shrink"):
        for d in M1_DEPTHS:
            for p in M1_PANELS:
                key = f"{d}_{p}"
                m = model_json[key]
                specs.append({
                    "name": f"{track}_{d}_{p}",
                    "track": track,
                    "depth": d,
                    "panel": p,
                    "conf": np.array(m["conf_3x3"], dtype=np.float64),
                    "eps_pt": float(m["eps_pt"]),
                    "rho_sw": float(m["rho_sw"]),
                    "gamma_extra": 1.0 if track == "geno_switch" else float(m["gamma_extra"]),
                    "sigma_extra": 0.0 if track == "geno_switch" else float(m["sigma_extra"]),
                })
    return specs


def perturb_diploid_genome(x, conf_3x3, eps_pt, rho_sw, rng):
    """Apply measured (C_3x3, eps_pt, rho_sw) to Study 82 phased diploid matrix x (448, 2, 2801)."""
    if eps_pt == 0.0 and rho_sw == 0.0 and np.allclose(conf_3x3, np.eye(3)):
        return x.copy()
    n_ind, _, n_s = x.shape
    g_true = x[:, 0, :] + x[:, 1, :]
    u = rng.random((n_ind, n_s))
    cdf = np.cumsum(conf_3x3, axis=1)
    g_hat = np.empty_like(g_true)
    for g0 in (0, 1, 2):
        mask = g_true == g0
        ug = u[mask]
        g_hat[mask] = (ug >= cdf[g0, 0]).astype(np.int8) + (ug >= cdf[g0, 1]).astype(np.int8)

    out = np.zeros_like(x)
    out[:, 0, :][g_hat == 2] = 1
    out[:, 1, :][g_hat == 2] = 1
    keep_het = (g_hat == 1) & (g_true == 1)
    out[:, 0, :][keep_het] = x[:, 0, :][keep_het]
    out[:, 1, :][keep_het] = x[:, 1, :][keep_het]
    fp_het = (g_hat == 1) & (g_true != 1)
    rbit = rng.integers(2, size=int(fp_het.sum()), dtype=np.int8)
    out[:, 0, :][fp_het] = rbit
    out[:, 1, :][fp_het] = 1 - rbit

    # Continuous-time Markov phase-switch process restarted cleanly on each chromosome
    d_cm = np.diff(POS_CM)
    p_sw = 0.5 * (1.0 - np.exp(-2.0 * rho_sw * np.maximum(d_cm, 0.0)))
    # Restart independently across chromosome boundaries
    for s0 in CHROM_STARTS[1:]:
        p_sw[s0 - 1] = 0.5
    steps = (rng.random((n_ind, n_s - 1)) < p_sw[None, :]).astype(np.int8)
    parity = np.zeros((n_ind, n_s), dtype=np.int8)
    parity[:, 1:] = np.cumsum(steps, axis=1) & 1
    pt = (rng.random((n_ind, n_s)) < eps_pt).astype(np.int8)
    flip = (parity ^ pt).astype(bool)
    a0 = np.where(flip, out[:, 1, :], out[:, 0, :])
    a1 = np.where(flip, out[:, 0, :], out[:, 1, :])
    out[:, 0, :] = a0
    out[:, 1, :] = a1
    return out


def features_with_shrink(panel, x, pc, ids, nodes, seed, gamma_extra, sigma_extra, rng_sh):
    """Exact Study 82 Panel.features with optional Track B extra donor-LD shrinkage on mode==0 covariances."""
    from evidence import basic

    a = x.mean(1)
    values = a[ids]
    valid = values >= 0
    num = valid.sum(1)
    means = (np.where(valid, values, 0).sum(1) / np.maximum(1, num) - panel.center) / panel.scale
    means[num == 0] = np.nan

    def mask(ix):
        avail = num[:, ix] / ids.shape[1]
        d = basic(avail, nodes)
        return [d[1], d[2], basic(avail.mean(1, keepdims=True), nodes)[0]]

    base = mask(panel.panel) + basic(means[:, panel.p["bg"]], nodes)[:3]
    base += basic(pc[ids].mean(1), nodes)[:2]
    for ix, total in [(panel.focus, panel.panel), (panel.atlas, panel.reg)]:
        if ix is panel.atlas:
            base.extend(mask(total))
        base += basic(means[:, ix], nodes)[:3] + basic(means[:, total], nodes)[2:3]

    data = x[ids].reshape(28, -1, panel.size)[:, :, panel.keep]
    data = np.ascontiguousarray(data.transpose(0, 2, 1))
    flip = np.flatnonzero(panel.p["flip"]) * 3 + 2
    q = data[:, flip]
    data[:, flip] = np.where(q < 0, -1, 1 - q)

    for mode in (0, 1, 2):
        raw = panel.raw(data, mode, seed + mode)
        if mode == 0 and (gamma_extra < 0.999999 or sigma_extra > 1e-12):
            cov = raw[:, 0, :]
            sup = raw[:, 1, :] > 0
            mu = cov.mean(0, keepdims=True)
            # Study 82 joint.cpp encodes alleles as +/-1 -> exact 4x factor vs 0/1 covariance
            noise = rng_sh.normal(0.0, 4.0 * sigma_extra, size=cov.shape).astype(np.float32) if sigma_extra > 0 else 0.0
            raw[:, 0, :] = np.where(sup, mu + gamma_extra * (cov - mu) + noise, 0.0).astype(np.float32)
        products, _ = panel.summarize(raw, nodes, False)
        base.extend(products)
    features = np.stack(base, -1).astype("f")
    assert features.shape == (5, 2, 4, 4, sum(k for _, k in COLS)) and np.isfinite(features).all()
    return features


def sim_one_seed(seed):
    dest, retries = PANEL82.genomes(seed, 12, START + FIRST)
    nodes, truth, province, left, right = layout(82000 + seed, 12)
    ids = membership(left, right, 8)
    # Extract true phased diploids at the 100-gen gap (dest[2])
    x_true = np.unpackbits(dest[2], axis=-1, count=PANEL82.size, bitorder="little")
    x_true = x_true.reshape(-1, 2, PANEL82.size).view("i1")

    # Reuse identical perturbed genome for Track A and Track B of the same (depth, panel)
    perturbed = {}
    pcs = {}
    feats = []
    for sp in SPECS:
        dp_key = (sp["depth"], sp["panel"])
        if dp_key not in perturbed:
            rng_p = np.random.default_rng([84082, seed, list(M1_DEPTHS).index(sp["depth"]) if sp["depth"] in M1_DEPTHS else 99,
                                           0 if sp["panel"] == "include" else (1 if sp["panel"] == "omit" else 2)])
            xp = perturb_diploid_genome(x_true, sp["conf"], sp["eps_pt"], sp["rho_sw"], rng_p)
            perturbed[dp_key] = xp
            pcs[dp_key] = (PANEL82.project(xp) - PANEL82.pc0) / PANEL82.sd
        rng_sh = np.random.default_rng([84083, seed, SPECS.index(sp)])
        f = features_with_shrink(
            PANEL82,
            perturbed[dp_key],
            pcs[dp_key],
            ids,
            nodes,
            SEED82 + 211 * seed,
            sp["gamma_extra"],
            sp["sigma_extra"],
            rng_sh,
        )
        feats.append(f)

    arr = np.stack(feats)
    out_file = OUT_WORK / f"sample_{seed}.npz"
    np.savez(out_file, features=arr, truth=truth, province=province)
    return seed, retries, hashlib.sha256(arr.tobytes()).hexdigest()


def evaluate_one_view(idx):
    """Fit ridge logistic models, calibrate <= 5% false-corridor cutoffs, and bootstrap contrasts for one view."""
    view_name = SPECS[idx]["name"]
    x, y, prov = G_F[:, idx], G_Y, G_P
    est.cal_draws = G_CAL
    est.weights = G_W
    records = defaultdict(list)
    use_models = ("sites", "blocks", "pairs", "fixed", "changing", "shuffled", "phase_control")
    values = defaultdict(dict)
    for method in use_models:
        keys = est.MODELS[method]
        score, beta, ncols = est.fit(x, y, keys)
        records["scores"].append([100, view_name, method, ncols, est.digest(beta), est.digest(score)])
        for level in ("edge", "corridor"):
            if level == "edge":
                s, labels = score, y
            else:
                s = np.minimum(score[:, :, 0, :, :, None], score[:, :, 1, :, None, :])
                labels = y[:, :, 0, :, :, None] & y[:, :, 1, :, None, :]
            max_false = np.where(labels[est.TRAIN:FIRST], -np.inf, s[est.TRAIN:FIRST]).reshape(est.CAL, -1).max(1)
            cutoff = np.sort(max_false)[est.K - 1]
            cuts = np.partition(max_false[G_CAL], est.K - 1, axis=1)[:, est.K - 1]
            prefix = [100, view_name, "transfer"]
            sl = slice(FIRST, STOP)
            hit, rank = est.performance(prefix, level, method, s[sl], labels[sl], prov[sl], cutoff, records, START + FIRST)
            values[level][method] = est.uncertainty(s[sl], labels[sl], cuts, hit, rank)

    for level, models in values.items():
        for a, b in EXTRA:
            if b not in models:
                continue
            hits, rank, boot, fixed, rank_boot = [u - v for u, v in zip(models[a], models[b])]
            records["contrasts"].append([
                100, view_name, "transfer", level, a, b,
                int((hits > 0).sum()), int((hits < 0).sum()),
                est.rate(hits.mean()), *est.intervals(boot), *est.intervals(fixed),
                est.rate(rank.mean()), *est.intervals(rank_boot),
            ])
    return dict(records)


def compute_decision(out_dir):
    """Evaluate pre-registered Study 84 GO / NO-GO gate rules automatically."""
    contrasts = read_tsv(Path(out_dir) / "transfer_contrasts.tsv")
    limits = read_tsv(Path(out_dir) / "transfer_limits.tsv")
    dst = read_tsv(Path(out_dir) / "m1_dst_shrinkage.tsv")
    m2 = read_tsv(Path(out_dir) / "m2_calibration.tsv")
    m1_stab = read_tsv(Path(out_dir) / "m1_panel_stability.tsv")

    lim_map = {(r["view"], r["target"], r["method"]): float(r["rate"]) for r in limits}
    con_map = {(r["view"], r["target"], r["method"], r["baseline"]): r for r in contrasts}
    dst_map = {(r["depth"], r["panel"], int(r["shuffled"])): r for r in dst}
    m1s_map = {r["depth"]: float(r["inc_omit_dhet_conc"]) for r in m1_stab}
    m2_map = {(r["stratum"], r["depth"]): float(r["inc_omit_dhet_conc"]) for r in m2}

    rows = []
    any_go = False
    for d in ("0.5x", "1.0x", "2.0x", "4.0x"):
        # Criterion 1: corridor survival (>= +5 pp, lower 95% > 0, false rate <= 5%) on Track B under BOTH panels
        c1_ok = True
        gains, lows = [], []
        for p in M1_PANELS:
            v = f"geno_switch_shrink_{d}_{p}"
            rec = con_map[(v, "corridor", "changing", "sites")]
            g = float(rec["gain"])
            lo = float(rec["low"])
            err_c = lim_map[(v, "corridor", "changing")]
            err_s = lim_map[(v, "corridor", "sites")]
            gains.append(g)
            lows.append(lo)
            if not (g >= 0.05 and lo > 0.0 and err_c <= 0.05 and err_s <= 0.05):
                c1_ok = False

        # Criterion 2: M1 direct D_st r >= 0.50 and beta_signal >= 0.35 under BOTH panels
        c2_ok = True
        rs, bs = [], []
        for p in M1_PANELS:
            rec = dst_map[(d, p, 0)]
            rv, bv = float(rec["r_centered"]), float(rec["beta_signal"])
            rs.append(rv)
            bs.append(bv)
            if not (rv >= 0.50 and bv >= 0.35):
                c2_ok = False

        # Criterion 3: M2 real ancient calibration (only defined for <= 2.0x; for 4.0x use full)
        m2_d = "full" if d == "4.0x" else d
        m2_all = m2_map[("all", m2_d)]
        m2_pre = m2_map[("prehistoric_we", m2_d)]
        m2_non = m2_map[("non_eur_steppe", m2_d)]
        m1_st = m1s_map[d]
        gap = m1_st - m2_all
        c3_ok = (m2_all >= 0.75) and (m2_pre >= 0.70) and (m2_non >= 0.70) and (gap <= 0.10)

        tier_go = (d != "4.0x") and c1_ok and c2_ok and c3_ok
        if tier_go:
            any_go = True
        rows.append((
            d,
            round(min(gains), 5), round(min(lows), 5), int(c1_ok),
            round(min(rs), 5), round(min(bs), 5), int(c2_ok),
            round(m1_st, 5), round(m2_all, 5), round(m2_pre, 5), round(m2_non, 5), round(gap, 5), int(c3_ok),
            "GO" if tier_go else ("DIAGNOSTIC_4X" if d == "4.0x" else "NO_GO"),
        ))
    rows.append(("OVERALL_GATE", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "GO" if any_go else "NO_GO"))
    save_tsv(
        "decision",
        "depth min_corridor_gain min_gain_low c1_pass min_dst_r min_beta_sig c2_pass m1_inc_omit m2_all m2_prehist m2_noneur m1_minus_m2 c3_pass verdict",
        rows,
        out_dir,
    )
    print("GATE VERDICT:", "GO" if any_go else "NO_GO", flush=True)


def main():
    global PANEL82, SPECS, POS_CM, CHROM_STARTS, OUT_WORK, G_F, G_Y, G_P, G_CAL, G_W
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--work-dir", default=str(W / "transfer82"))
    ap.add_argument("--source82", default=str(ROOT / "work/linked82/source"))
    args = ap.parse_args()
    assert 1 <= args.workers <= 16

    t0 = time.monotonic()
    out_dir = Path(args.out_dir)
    OUT_WORK = Path(args.work_dir)
    OUT_WORK.mkdir(parents=True, exist_ok=True)
    model_json = json.loads((out_dir / "m1_error_model.json").read_text())
    SPECS = build_specs(model_json)

    src82 = Path(args.source82)
    # Compile linked.so into OUT_WORK if not already present in src82
    if not (src82 / "linked.so").exists():
        import subprocess
        cmd = [
            "g++", "-O3", "-shared", "-fPIC",
            str(BASE / "81_mesoscale_pattern_affinity/regions.cpp"),
            str(BASE / "82_linked_pattern_affinity/joint.cpp"),
            "-o", str(OUT_WORK / "linked.so"),
        ]
        subprocess.run(cmd, check=True)
        # Copy symlink to panel.npz
        p_link = OUT_WORK / "panel.npz"
        if not p_link.exists():
            p_link.symlink_to(src82 / "panel.npz")
        panel_root = OUT_WORK
    else:
        panel_root = src82

    PANEL82 = Panel(panel_root)
    # pos in panel.npz is cumulative Morgans -> convert to cM
    POS_CM = PANEL82.p["pos"].astype(np.float64) * 100.0
    chroms = PANEL82.p["chrom"]
    CHROM_STARTS = [int(np.flatnonzero(chroms == c)[0]) for c in range(1, 23)]

    print(f"Simulating {STOP} Study-82 networks across {len(SPECS)} transfer views on {args.workers} workers...", flush=True)
    hashes = []
    with mp.get_context("fork").Pool(args.workers) as pool:
        for row in pool.imap(sim_one_seed, range(START, START + STOP)):
            hashes.append(row)
            if len(hashes) % 384 == 0:
                print(f"networks {len(hashes)}/{STOP} elapsed={time.monotonic()-t0:.1f}s", flush=True)

    # Load simulated networks directly in seed order and evaluate each transfer view
    feats_all = []
    truth_all = []
    prov_all = []
    for seed in range(START, START + STOP):
        with np.load(OUT_WORK / f"sample_{seed}.npz") as z:
            feats_all.append(z["features"])
            truth_all.append(z["truth"])
            prov_all.append(z["province"])
    G_F = np.stack(feats_all)  # (1920, n_views, 5, 2, 4, 4, n_cols)
    G_Y = np.stack(truth_all)
    G_P = np.stack(prov_all)
    G_CAL, G_W = est.prepare_boot()

    tables = defaultdict(list)
    with mp.get_context("fork").Pool(min(args.workers, len(SPECS))) as pool:
        for parts in pool.imap(evaluate_one_view, range(len(SPECS))):
            for k, records in parts.items():
                tables[k].extend(records)

    for name, rows in tables.items():
        if name in ("performance", "limits", "contrasts", "scores"):
            save_tsv(f"transfer_{name}", est.HEAD[name], rows, out_dir)
    save_tsv("transfer_hashes", "seed retries features_sha256", hashes, out_dir)

    # Compute overall hash of transfer outputs for determinism check
    compute_decision(out_dir)
    print(f"Transfer complete in {time.monotonic()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
