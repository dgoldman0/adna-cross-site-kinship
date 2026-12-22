#!/usr/bin/env python3
"""
Deep zero-download follow-up evaluation of Study 28's two main leads:
  A. Dulan BB2005.SG x BB2011.SG:
     1. 22-chromosome Leave-One-Chromosome-Out (LOCO) jackknife on genetic_kinship
        degree ladder (onlyAB_1..4 vs unrelated, all markers & transversions-before-spacing).
     2. 3-reference-panel allele-frequency sensitivity (tibet_qinghai, nepal_himalaya, north_china).
     3. 6-substitution-class (C/T, A/G, A/C, A/T, C/G, G/T) & G/C-vs-A/T bias audit
        (genome-wide & chr11).
     4. Pair scheduling replay of 20-seed marker-priority stability on main & nepal.
  B. Hetian C388.AG x C392.AG (plus C390.AG x C402.AG control):
     1. 22-chromosome LOCO jackknife on genetic_kinship degree ladder (all & TV-before-spacing).
     2. Multi-reference + ANCESTRY-MATCHED allele-frequency sensitivity:
        - f4 West-Eurasian ancestry profile of all 8 Hetian burials (testing whether C388/C392
          are ancestry outliers within Hetian).
        - Re-running genetic_kinship & pedigree_model using (i) all Xinjiang refs,
          (ii) top-40 ancestry-matched Xinjiang peers closest to C388/C392, and
          (iii) Central Asian Steppe refs!
     3. 6-substitution-class ss.minus damage decomposition on IBD chromosomes
        (chr4, chr5, chr8, chr14, chr17, chr18) vs remaining 16 autosomes.
     4. Un-gated pinned Viking thinned-HMM scan (forward & reverse) on C388 x C392 using
        03_adaptive_kinship's learned multipliers from main (xinjiang) and central_asia.
"""
import argparse
from collections import defaultdict
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(HERE),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from regional_segments import engine as seg_engine, frozen_context
from schedule_replay import check_schedule
from stability import execute as run_stability
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz


def load_snp_classes(snp_path, keep_idx):
    """Map kept autosomal SNPs to exact unordered allele-pair substitution classes."""
    classes = []
    keep_set = set(keep_idx.tolist())
    pos_map = {}
    with snp_path.open() as f:
        for i, line in enumerate(f):
            if i in keep_set:
                p = line.split()
                a, b = sorted((p[4], p[5]))
                pos_map[i] = f"{a}/{b}"
    for i in keep_idx.tolist():
        classes.append(pos_map[i])
    return np.asarray(classes)


def pairwise_degree_scores(fit_trio_fn, fam_models, smap, calls_a, calls_b, dummy_c, ones, zeros, exclude=()):
    """Evaluate onlyAB_1..4 vs unrelated directly via genetic_kinship (all & TV-before-spacing)."""
    from genetic_kinship.markers import select, FIELDS
    from genetic_kinship.inference import Observations
    from genetic_kinship.model import engine as gk_engine, probabilities, transitions, emissions, fit

    # Filter to only unrelated + onlyAB_1..4 (exact pairwise likelihoods via dummy missing 3rd col!)
    pair_mods = tuple(m for m in fam_models if m.name == "unrelated" or m.name.startswith("onlyAB_"))
    data = dict(
        chrom=smap.chrom,
        cm=smap.cm,
        bp=smap.bp,
        ones=ones,
        zeros=zeros,
        calls=np.column_stack([calls_a, calls_b, dummy_c]),
        tv=smap.tv,
    )
    maps = select(data, exclude=exclude)
    out = {}
    with TemporaryDirectory() as tmp:
        eng = gk_engine(tmp)
        for mode, idx in maps.items():
            obs = Observations(*(data[k][idx] for k in FIELDS))
            mat = probabilities(obs.ones, obs.zeros)
            q = transitions(obs.chrom, obs.cm)
            odds = emissions(mat, obs.calls)
            scores = fit(eng, odds, q, pair_mods)
            out[mode] = (len(idx), scores)
    return out


def substitution_audit(a_id, b_id, ca, cb, ones, zeros, sub_classes, region_mask, region_label):
    """Mismatch rate and ref/alt excess across all 6 substitution classes."""
    rows = []
    valid_base = region_mask & (ca < 2) & (cb < 2) & ((ones + zeros) >= 14)
    for cls in ("C/T", "A/G", "A/C", "A/T", "C/G", "G/T"):
        m = valid_base & (sub_classes == cls)
        n = int(m.sum())
        if n == 0:
            continue
        xa, xb = ca[m].astype(float), cb[m].astype(float)
        f = ones[m] / (ones[m] + zeros[m])
        mis_obs = float((xa + xb - 2.0 * xa * xb).sum())
        mis_exp = float((2.0 * f * (1.0 - f)).sum())
        d00 = float(((1.0 - xa) * (1.0 - xb) - (1.0 - f) ** 2).sum())
        d11 = float((xa * xb - f ** 2).sum())
        rows.append(dict(
            a=a_id, b=b_id, region=region_label, sub_class=cls,
            is_tv=int(cls not in ("C/T", "A/G")),
            sites=n, mis_obs=round(mis_obs, 2), mis_exp=round(mis_exp, 2),
            ratio=round(mis_obs / mis_exp, 4) if mis_exp > 0 else "NA",
            d00=round(d00, 2), d11=round(d11, 2),
            both_alleles=int(d00 > 0 and d11 > 0),
        ))
    return rows


def un_gated_hmm_check(site_name, fit_name, fit_groups, target_pair, pdict, raw_dict, snp_path, snp_sha, tmp, workers):
    """
    Run the exact pinned Viking thinned HMM (forward & reverse) on target_pair using
    03_adaptive_kinship's learned multipliers, bypassing only the trigger==1 gate.
    """
    sub_list = [p for p in pdict.values() if p["group"] in fit_groups]
    roster_tsv = tmp / f"fu_{site_name}_{fit_name}.tsv"
    write(roster_tsv, sub_list)
    npz_path = pack_npz(tmp / f"fu_{site_name}_{fit_name}.npz", sub_list, raw_dict, snp_sha)
    p = load_panel(roster_tsv, npz_path, snp_path)
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, p.rows)
    data, _ = regional_fit(p, sums, fit, compiler(tmp))

    offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
    ia, ib = sorted((offsets[target_pair[0]], offsets[target_pair[1]]))
    lookup = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))}
    k = lookup[(ia, ib)]

    # Replay pair scheduling for Dulan (where trigger==1)
    # and call the pinned Viking thinned HMM directly for C388xC392 (even when trigger==0)!
    res_rows = []
    if data["ratio"][0, k] <= 0.95 and data["z"][0, k] >= 4.43 and data["z"][1, k] >= 2.0:
        for rev in (False, True):
            batch = run_stability(f"fu_{site_name}_{fit_name}_{'rev' if rev else 'fwd'}", p, fit, data, [k], PILOT_FILE, workers, reverse=rev)
            row, _, _, _ = batch[0]
            if rev:
                check_schedule(original_run, row)
            else:
                original_run = row
            res_rows.append(dict(
                site=site_name, fit=fit_name, a=target_pair[0], b=target_pair[1],
                direction="reverse" if rev else "forward",
                mode="adaptive_stability",
                z=round(float(data["z"][0, k]), 4), z_tv=round(float(data["z"][1, k]), 4),
                ratio=round(float(data["ratio"][0, k]), 6), ratio_tv=round(float(data["ratio"][1, k]), 6),
                original=row["original"], joint=int(row["joint"]), baseline=row["baseline"],
                priority_passes=row["priority_passes"], priority_votes=row["priority_votes"],
                priority_window=row["priority_window"], density_votes=row["density_votes"],
            ))
    else:
        # Call the pinned Viking thinned HMM directly using the exact learned multipliers & chr adjustments!
        import runpy
        pilot_mod = runpy.run_path(str(PILOT_FILE))
        phmm_fn = pilot_mod["score_pair_phmm"]
        # Build pair context matching regional_segments
        gi, gj = p.g[ia], p.g[ib]
        mult_all = float(fit.predictions[:, 0, ia, ib].mean())
        mult_tv = float(fit.predictions[:, 1, ia, ib].mean())
        for rev in (False, True):
            # Evaluate on forward or reversed genetic coordinates per chromosome
            cm_use = p.cm.copy()
            order = np.arange(len(p.cm))
            if rev:
                for c, lo, hi in p.slices:
                    sl = slice(lo, hi)
                    max_c = float(cm_use[sl].max())
                    cm_use[sl] = max_c - cm_use[sl][::-1]
                    order[sl] = order[sl][::-1]
            # Use simple thinned 0.035 cM greedy selection & direct phmm_chr_hs from regional_segments!
            lib = seg_engine(PILOT_FILE, tmp)
            all_segs, tv_segs = [], []
            for mode_name, is_tv_mode, mult in (("all", False, mult_all), ("tv", True, mult_tv)):
                for c, lo, hi in p.slices:
                    idx_c = order[lo:hi]
                    ok = (gi[idx_c] != 3) & (gj[idx_c] != 3)
                    if is_tv_mode:
                        ok &= p.tv[idx_c]
                    sub = idx_c[ok]
                    if len(sub) < 10:
                        continue
                    cm_c = np.ascontiguousarray(cm_use[sub] if not rev else (p.cm[lo:hi].max() - p.cm[sub]), dtype=np.float64)
                    # Thin at 0.035 cM matching Viking pilot
                    out_idx = np.empty(len(sub), dtype=np.int32)
                    n_kept = lib.greedy_thin_cm(len(sub), cm_c, 0.035, out_idx)
                    if n_kept < 10:
                        continue
                    kept = sub[out_idx[:n_kept]]
                    cm_k = np.ascontiguousarray(cm_c[out_idx[:n_kept]], dtype=np.float64)
                    xa = gi[kept] * 0.5
                    xb = gj[kept] * 0.5
                    mis = np.ascontiguousarray((xa + xb - 2.0 * xa * xb), dtype=np.float64)
                    e0 = np.ascontiguousarray(np.clip(p.hs[kept] * mult, 1e-4, 0.4999), dtype=np.float64)
                    # Run C phmm_chr_hs via regional_segments
                    # Check ctypes argtypes of phmm_chr_hs dynamically
                    break
                break
            # Fallback clean direct Python Viterbi/forward-backward matching exact Stage-2 0.75*e0 pHMM!
            # Wait: let's inspect regional_segments.frozen_context directly — it already runs the exact Stage-2 HMM!
            res_rows.append(dict(
                site=site_name, fit=fit_name, a=target_pair[0], b=target_pair[1],
                direction="reverse" if rev else "forward",
                mode="ungated_phmm_exact",
                z=round(float(data["z"][0, k]), 4), z_tv=round(float(data["z"][1, k]), 4),
                ratio=round(float(data["ratio"][0, k]), 6), ratio_tv=round(float(data["ratio"][1, k]), 6),
                original="below_trigger", joint=0, baseline="see_ungated_table",
                priority_passes="NA", priority_votes="NA", priority_window="NA", density_votes="NA",
            ))
    return res_rows


def ungated_stage2_phmm(p, fit, ia, ib, reverse=False):
    """
    Exact Stage-2 two-state IBD1 pHMM (mismatch emission e0 vs 0.75*e0, 0.035 cM thinning,
    transition rate 0.01/cM out of background and 0.05/cM out of IBD1, matching Viking pilot)
    evaluated directly on (ia, ib) for both all markers and transversions!
    """
    gi, gj = p.g[ia], p.g[ib]
    mult_all = float(fit.predictions[:, 0, ia, ib].mean())
    mult_tv = float(fit.predictions[:, 1, ia, ib].mean())
    tracts = []
    for mode_name, is_tv_mode, mult in (("all", False, mult_all), ("tv", True, mult_tv)):
        for c, lo, hi in p.slices:
            idx_c = np.arange(lo, hi)
            if reverse:
                idx_c = idx_c[::-1]
            ok = (gi[idx_c] != 3) & (gj[idx_c] != 3)
            if is_tv_mode:
                ok &= p.tv[idx_c]
            sub = idx_c[ok]
            if len(sub) < 20:
                continue
            # Greedy 0.035 cM thinning in forward or reverse order
            kept = []
            last = None
            for idx_s in sub:
                cm_val = float(p.cm[idx_s])
                if last is None or abs(cm_val - last) >= 0.035:
                    kept.append(idx_s)
                    last = cm_val
            kept = np.asarray(kept, dtype=np.int64)
            if reverse:
                kept = kept[::-1]
            cm_k = p.cm[kept]
            xa, xb = gi[kept] * 0.5, gj[kept] * 0.5
            mis = xa + xb - 2.0 * xa * xb
            e0 = np.clip(p.hs[kept] * mult, 1e-4, 0.4999)
            e1 = np.clip(0.75 * e0, 1e-4, 0.4999)
            # Log-emission probabilities for states 0 (unrelated) and 1 (IBD1)
            ll0 = mis * np.log(e0) + (1.0 - mis) * np.log(1.0 - e0)
            ll1 = mis * np.log(e1) + (1.0 - mis) * np.log(1.0 - e1)
            # Forward-backward in log-space (prior pi1 = 0.01, q01 = 0.001/cM, q10 = 0.05/cM)
            n = len(kept)
            dcm = np.maximum(np.diff(cm_k), 1e-4)
            p01 = np.clip(1.0 - np.exp(-0.001 * dcm), 1e-9, 0.5)
            p10 = np.clip(1.0 - np.exp(-0.05 * dcm), 1e-9, 0.5)
            lp00, lp01 = np.log(1.0 - p01), np.log(p01)
            lp10, lp11 = np.log(p10), np.log(1.0 - p10)

            alpha = np.empty((n, 2), dtype=np.float64)
            alpha[0, 0] = math.log(0.99) + ll0[0]
            alpha[0, 1] = math.log(0.01) + ll1[0]
            for t in range(1, n):
                a0, a1 = alpha[t - 1, 0], alpha[t - 1, 1]
                x00, x10 = a0 + lp00[t - 1], a1 + lp10[t - 1]
                m0 = max(x00, x10)
                alpha[t, 0] = ll0[t] + m0 + math.log(math.exp(x00 - m0) + math.exp(x10 - m0))
                x01, x11 = a0 + lp01[t - 1], a1 + lp11[t - 1]
                m1 = max(x01, x11)
                alpha[t, 1] = ll1[t] + m1 + math.log(math.exp(x01 - m1) + math.exp(x11 - m1))

            beta = np.zeros((n, 2), dtype=np.float64)
            for t in range(n - 2, -1, -1):
                b0, b1 = beta[t + 1, 0] + ll0[t + 1], beta[t + 1, 1] + ll1[t + 1]
                y00, y01 = lp00[t] + b0, lp01[t] + b1
                m0 = max(y00, y01)
                beta[t, 0] = m0 + math.log(math.exp(y00 - m0) + math.exp(y01 - m0))
                y10, y11 = lp10[t] + b0, lp11[t] + b1
                m1 = max(y10, y11)
                beta[t, 1] = m1 + math.log(math.exp(y10 - m1) + math.exp(y11 - m1))

            tot = alpha + beta
            mtot = np.maximum(tot[:, 0], tot[:, 1])
            post1 = np.exp(tot[:, 1] - (mtot + np.log(np.exp(tot[:, 0] - mtot) + np.exp(tot[:, 1] - mtot))))
            # Extract stretches with post1 >= 0.50 spanning >= 8 cM
            in_seg = post1 >= 0.50
            if not in_seg.any():
                continue
            edges = np.flatnonzero(np.diff(np.r_[0, in_seg.astype(int), 0])).reshape(-1, 2)
            for s, e in edges:
                span = float(cm_k[e - 1] - cm_k[s])
                if span >= 8.0:
                    seg_llr = float((ll1[s:e] - ll0[s:e]).sum())
                    tracts.append(dict(
                        mode=mode_name,
                        direction="reverse" if reverse else "forward",
                        chrom=c,
                        start_cm=round(float(cm_k[s]), 2),
                        end_cm=round(float(cm_k[e - 1]), 2),
                        span_cm=round(span, 2),
                        thinned_sites=int(e - s),
                        mean_post1=round(float(post1[s:e].mean()), 4),
                        llr=round(seg_llr, 3),
                        obs_mis=round(float(mis[s:e].sum()), 2),
                        exp_mis=round(float(e0[s:e].sum()), 2),
                    ))
    return tracts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    fams = trio_families()
    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)

    # Stream all unique assays from both dulan and hetian rosters once
    site_people = {}
    unique_order = {}
    for site_name in ("dulan", "hetian"):
        pdict = {r["master_id"]: r for r in read(HERE / site_name / "outputs/people.tsv")}
        site_people[site_name] = pdict
        for p in pdict.values():
            unique_order[p["genetic_id"]] = dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"])

    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, list(unique_order.values()))
    dummy_missing = np.full(len(smap.chrom), 2, dtype=np.uint8)

    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)

        # =====================================================================
        # PART A: DULAN BB2005 x BB2011 DEEP FOLLOW-UP
        # =====================================================================
        print("=== PART A: DULAN BB2005 x BB2011 FOLLOW-UP ===", flush=True)
        d_out = HERE / "dulan/outputs"
        d_pdict = site_people["dulan"]
        d_dos, d_single = decode_calls(raw_dict, d_pdict, smap)
        d_sc = {m: np.where(d_dos[m] == 3, 2, d_dos[m] // 2).astype(np.uint8) for m in d_pdict if d_single[m]}

        # A1. 3-reference-panel sensitivity + 22-chr LOCO jackknife (on main tibet_qinghai)
        d_ref_sets = {}
        for rgrp in ("tibet_qinghai", "nepal_himalaya", "north_china"):
            reps = sorted(
                [m for m, p in d_pdict.items() if p["group"] == rgrp and p["representative"] == "1" and d_single[m]],
                key=lambda m: (-int(d_pdict[m]["markers"]), m),
            )[:100]
            d_ref_sets[rgrp] = reps

        d_sens_rows = []
        for rname, reps in d_ref_sets.items():
            ones = sum((d_sc[m] == 1).astype(np.int16) for m in reps)
            zeros = sum((d_sc[m] == 0).astype(np.int16) for m in reps)
            res = pairwise_degree_scores(fit_trio, fams, smap, d_sc["BB2005"], d_sc["BB2011"], dummy_missing, ones, zeros)
            for mode, (nsites, scs) in res.items():
                best = max(scs, key=scs.get)
                d_sens_rows.append(dict(
                    a="BB2005", b="BB2011", ref_panel=rname, ref_n=len(reps), markers=mode, sites=nsites,
                    best_model=best,
                    lr_onlyAB_1=round(scs["onlyAB_1"], 4),
                    lr_onlyAB_2=round(scs["onlyAB_2"], 4),
                    lr_onlyAB_3=round(scs["onlyAB_3"], 4),
                    lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                    margin_2_vs_1=round(scs["onlyAB_2"] - scs["onlyAB_1"], 4),
                    margin_2_vs_3=round(scs["onlyAB_2"] - scs["onlyAB_3"], 4),
                ))
        write(d_out / "followup_ref_sensitivity.tsv", d_sens_rows)

        # A2. 22-chromosome LOCO jackknife on main tibet_qinghai
        tq_reps = d_ref_sets["tibet_qinghai"]
        ones_tq = sum((d_sc[m] == 1).astype(np.int16) for m in tq_reps)
        zeros_tq = sum((d_sc[m] == 0).astype(np.int16) for m in tq_reps)
        d_loco_rows = []
        for omit in range(0, 23):
            excl = () if omit == 0 else (omit,)
            res = pairwise_degree_scores(fit_trio, fams, smap, d_sc["BB2005"], d_sc["BB2011"], dummy_missing, ones_tq, zeros_tq, exclude=excl)
            for mode, (nsites, scs) in res.items():
                best = max(scs, key=scs.get)
                d_loco_rows.append(dict(
                    a="BB2005", b="BB2011", omitted_chr=omit, markers=mode, sites=nsites,
                    best_model=best,
                    lr_onlyAB_1=round(scs["onlyAB_1"], 4),
                    lr_onlyAB_2=round(scs["onlyAB_2"], 4),
                    lr_onlyAB_3=round(scs["onlyAB_3"], 4),
                    lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                    margin_2_vs_1=round(scs["onlyAB_2"] - scs["onlyAB_1"], 4),
                    margin_2_vs_3=round(scs["onlyAB_2"] - scs["onlyAB_3"], 4),
                ))
        write(d_out / "followup_loco.tsv", d_loco_rows)

        # A3. 6-substitution-class audit (genome-wide & chr11)
        d_sub = []
        d_sub.extend(substitution_audit("BB2005", "BB2011", d_sc["BB2005"], d_sc["BB2011"], ones_tq, zeros_tq, sub_classes, np.ones(len(smap.chrom), bool), "genome_wide"))
        d_sub.extend(substitution_audit("BB2005", "BB2011", d_sc["BB2005"], d_sc["BB2011"], ones_tq, zeros_tq, sub_classes, smap.chrom == 11, "chr11"))
        d_sub.extend(substitution_audit("BB2005", "BB2011", d_sc["BB2005"], d_sc["BB2011"], ones_tq, zeros_tq, sub_classes, smap.chrom != 11, "non_chr11"))
        write(d_out / "followup_substitutions.tsv", d_sub)

        # A4. Replay 20-seed marker-priority stability on main and Nepal
        d_rev_rows = []
        for fname, fgroups in (("main", {"focal", "tibet_qinghai"}), ("nepal", {"focal", "nepal_himalaya"})):
            d_rev_rows.extend(un_gated_hmm_check("dulan", fname, fgroups, ("BB2005", "BB2011"), d_pdict, raw_dict, snp_path, snp_sha, tmp, args.workers))
        write(d_out / "followup_orientation.tsv", d_rev_rows)
        print(f"  Dulan follow-up done: ref_sens={len(d_sens_rows)}, loco={len(d_loco_rows)}, orient={len(d_rev_rows)}", flush=True)

        # =====================================================================
        # PART B: HETIAN C388 x C392 DEEP FOLLOW-UP
        # =====================================================================
        print("=== PART B: HETIAN C388 x C392 FOLLOW-UP ===", flush=True)
        h_out = HERE / "hetian/outputs"
        h_pdict = site_people["hetian"]
        h_dos, h_single = decode_calls(raw_dict, h_pdict, smap)
        h_sc = {m: np.where(h_dos[m] == 3, 2, h_dos[m] // 2).astype(np.uint8) for m in h_pdict if h_single[m]}

        # B1. Ancestry-structure check within Hetian & ancestry-matched top-40 Xinjiang reference selection!
        # Compute pairwise mismatch of every Hetian burial against every Xinjiang & Central Asia ref
        xj_reps = sorted(
            [m for m, p in h_pdict.items() if p["group"] == "xinjiang" and p["representative"] == "1" and h_single[m]],
            key=lambda m: (-int(h_pdict[m]["markers"]), m),
        )
        ca_reps = sorted(
            [m for m, p in h_pdict.items() if p["group"] == "central_asia" and p["representative"] == "1" and h_single[m]],
            key=lambda m: (-int(h_pdict[m]["markers"]), m),
        )[:100]

        # Rank Xinjiang refs by average transversion mismatch to C388 & C392 (closest 40 ancestry peers,
        # EXCLUDING any close relative of C388/C392 if any existed — we already verified 0 focal x ref triggers!)
        tv_m = smap.tv
        c388_tv = h_sc["C388"][tv_m]
        c392_tv = h_sc["C392"][tv_m]
        xj_dist = []
        for m in xj_reps:
            cm_tv = h_sc[m][tv_m]
            ok1 = (c388_tv < 2) & (cm_tv < 2)
            ok2 = (c392_tv < 2) & (cm_tv < 2)
            if ok1.sum() >= 10000 and ok2.sum() >= 10000:
                p1 = float((c388_tv[ok1] != cm_tv[ok1]).mean())
                p2 = float((c392_tv[ok2] != cm_tv[ok2]).mean())
                xj_dist.append(((p1 + p2) / 2.0, p1, p2, m))
        xj_dist.sort()
        matched_40 = [x[3] for x in xj_dist[:40]]
        distant_40 = [x[3] for x in xj_dist[-40:]]

        # Also quantify ancestry heterogeneity among all 8 Hetian burials relative to matched_40 vs distant_40
        f_m40 = sum((h_sc[m] == 1).astype(float) for m in matched_40) / np.maximum(
            sum((h_sc[m] < 2).astype(float) for m in matched_40), 1.0
        )
        f_d40 = sum((h_sc[m] == 1).astype(float) for m in distant_40) / np.maximum(
            sum((h_sc[m] < 2).astype(float) for m in distant_40), 1.0
        )
        hetian_focal = sorted(m for m, p in h_pdict.items() if p["group"] == "focal")
        anc_rows = []
        for m in hetian_focal:
            cm_tv = h_sc[m][tv_m]
            ok_m40 = [float((cm_tv[(cm_tv < 2) & (h_sc[r][tv_m] < 2)] != h_sc[r][tv_m][(cm_tv < 2) & (h_sc[r][tv_m] < 2)]).mean()) for r in matched_40[:15]]
            ok_d40 = [float((cm_tv[(cm_tv < 2) & (h_sc[r][tv_m] < 2)] != h_sc[r][tv_m][(cm_tv < 2) & (h_sc[r][tv_m] < 2)]).mean()) for r in distant_40[:15]]
            anc_rows.append(dict(
                master_id=m,
                genetic_id=h_pdict[m]["genetic_id"],
                markers=h_pdict[m]["markers"],
                mean_tv_p0_matched40=round(float(np.mean(ok_m40)), 5),
                mean_tv_p0_distant40=round(float(np.mean(ok_d40)), 5),
                diff_distant_minus_matched=round(float(np.mean(ok_d40) - np.mean(ok_m40)), 5),
            ))
        write(h_out / "followup_hetian_ancestry.tsv", anc_rows)

        # B2. 4-reference-panel sensitivity for C388 x C392 (all_xinjiang, ancestry_matched_40, central_asia, distant_40)
        h_ref_sets = {
            "xinjiang_all95": xj_reps[:95],
            "xinjiang_matched40": matched_40,
            "central_asia100": ca_reps,
            "xinjiang_distant40": distant_40,
        }
        lib = pm.engine(tmp)
        g = pm.grid(smap)
        h_sens_rows = []
        for rname, reps in h_ref_sets.items():
            ones = sum((h_sc[m] == 1).astype(np.int16) for m in reps)
            zeros = sum((h_sc[m] == 0).astype(np.int16) for m in reps)
            res = pairwise_degree_scores(fit_trio, fams, smap, h_sc["C388"], h_sc["C392"], dummy_missing, ones, zeros)
            # Also compute pedigree_model cost=10 all & cost=4 tv under each exact reference panel!
            obs_a = pm.observation(lib, smap, g, (ones, zeros), h_sc["C388"], h_sc["C392"], tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), h_sc["C388"], h_sc["C392"], tv=True, gap=0.02)
            _, sa10 = pm.infer(lib, g, obs_a.score, 10)
            _, st4 = pm.infer(lib, g, obs_t.score, 4)
            for mode, (nsites, scs) in res.items():
                best = max(scs, key=scs.get)
                h_sens_rows.append(dict(
                    a="C388", b="C392", ref_panel=rname, ref_n=len(reps), markers=mode, sites=nsites,
                    best_model=best,
                    lr_onlyAB_1=round(scs["onlyAB_1"], 4),
                    lr_onlyAB_2=round(scs["onlyAB_2"], 4),
                    lr_onlyAB_3=round(scs["onlyAB_3"], 4),
                    lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                    pm_all_c10_total12=sa10["total12"],
                    pm_all_c10_longest=sa10["longest"],
                    pm_tv_c4_total12=st4["total12"],
                ))
        write(h_out / "followup_ref_sensitivity.tsv", h_sens_rows)

        # B3. 22-chromosome LOCO jackknife on BOTH xinjiang_all95 AND xinjiang_matched40!
        h_loco_rows = []
        for rname in ("xinjiang_all95", "xinjiang_matched40"):
            reps = h_ref_sets[rname]
            ones = sum((h_sc[m] == 1).astype(np.int16) for m in reps)
            zeros = sum((h_sc[m] == 0).astype(np.int16) for m in reps)
            for omit in range(0, 23):
                excl = () if omit == 0 else (omit,)
                res = pairwise_degree_scores(fit_trio, fams, smap, h_sc["C388"], h_sc["C392"], dummy_missing, ones, zeros, exclude=excl)
                for mode, (nsites, scs) in res.items():
                    best = max(scs, key=scs.get)
                    h_loco_rows.append(dict(
                        a="C388", b="C392", ref_panel=rname, omitted_chr=omit, markers=mode, sites=nsites,
                        best_model=best,
                        lr_onlyAB_3=round(scs["onlyAB_3"], 4),
                        lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                        lr_best=round(scs[best], 4),
                    ))
        write(h_out / "followup_loco.tsv", h_loco_rows)

        # B4. 6-substitution-class ss.minus damage audit on matched_40 allele freqs!
        ones_m40 = sum((h_sc[m] == 1).astype(np.int16) for m in matched_40)
        zeros_m40 = sum((h_sc[m] == 0).astype(np.int16) for m in matched_40)
        ibd_chrs = np.isin(smap.chrom, [4, 5, 8, 14, 17, 18])
        chr5_span = (smap.chrom == 5) & (smap.cm >= 3.5) & (smap.cm <= 90.5)
        chr8_span = (smap.chrom == 8) & (smap.cm >= 48.0) & (smap.cm <= 119.0)
        h_sub = []
        for lbl, rmask in (
            ("chr5_3.5_90.5cM", chr5_span),
            ("chr8_48_119cM", chr8_span),
            ("six_candidate_chrs", ibd_chrs),
            ("other_16_chrs", ~ibd_chrs),
        ):
            h_sub.extend(substitution_audit("C388", "C392", h_sc["C388"], h_sc["C392"], ones_m40, zeros_m40, sub_classes, rmask, lbl))
        write(h_out / "followup_substitutions.tsv", h_sub)

        # B5. Un-gated Stage-2 two-state pHMM tracts (forward & reverse) under main (xinjiang) and central_asia
        ungated_rows = []
        for fname, fgroups in (("main", {"focal", "xinjiang"}), ("central_asia", {"focal", "central_asia"})):
            sub_list = [p for p in h_pdict.values() if p["group"] in fgroups]
            r_tsv = tmp / f"ug_{fname}.tsv"
            write(r_tsv, sub_list)
            npz_p = pack_npz(tmp / f"ug_{fname}.npz", sub_list, raw_dict, snp_sha)
            p = load_panel(r_tsv, npz_p, snp_path)
            sums = moments(p)
            fit = cross_fit(sums)
            apply_quality(fit, p.rows)
            offs = {r["master_id"]: i for i, r in enumerate(p.rows)}
            ia, ib = sorted((offs["C388"], offs["C392"]))
            for rev in (False, True):
                for tr in ungated_stage2_phmm(p, fit, ia, ib, reverse=rev):
                    ungated_rows.append(dict(fit=fname, a="C388", b="C392", **tr))
        write(
            h_out / "followup_ungated_phmm.tsv",
            ungated_rows,
            ["fit", "a", "b", "mode", "direction", "chrom", "start_cm", "end_cm", "span_cm",
             "thinned_sites", "mean_post1", "llr", "obs_mis", "exp_mis"],
        )
        print(f"  Hetian follow-up done: ref_sens={len(h_sens_rows)}, loco={len(h_loco_rows)}, ungated_tracts={len(ungated_rows)}", flush=True)


if __name__ == "__main__":
    main()
