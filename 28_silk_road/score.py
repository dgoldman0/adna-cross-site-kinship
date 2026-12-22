#!/usr/bin/env python3
"""
Compute-host scorer for Study 28 (Silk Road: Dulan and Hetian).
Runs strictly on public AADR v66.p1 files using the full two-repository toolkit:
  1. 22-autosome identity/duplicate audit.
  2. 03_adaptive_kinship cross-fitted adaptive screen, regional fit, 20-seed
     marker-priority stability, and window-level ref/alt allele balance across
     multiple independent reference panels.
  3. 03_adaptive_kinship pedigree_model single-allele IBD intervals (all, ts, tv)
     and 31-model diploid Mendelian gene-dropping simulation (8,192 runs/model).
  4. genetic-network-discovery genetic_kinship.fit_trio (all 70 trio histories,
     unspaced 0.05 cM all-marker and transversion-first maps) testing every
     third within-site burial alongside focal candidate pairs and controls.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(HERE),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, pair_key, require
from prepare import stream_aadr
from adaptive import REASONS, apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from stability import RUN_FIELDS, execute
import pedigree_model as pm

SCALE = np.array([200.0, 200.0, 6.0, 40.0])

SITE_FITS = {
    "dulan": [
        ("main", {"focal", "tibet_qinghai"}),
        ("nepal", {"focal", "nepal_himalaya"}),
        ("north_china", {"focal", "north_china"}),
    ],
    "hetian": [
        ("main", {"focal", "xinjiang"}),
        ("central_asia", {"focal", "central_asia"}),
    ],
}

PRE_REGISTERED_TARGETS = {
    "dulan": [("BB2005", "BB2011")],
    "hetian": [("C388", "C392"), ("C390", "C402")],
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def verify_inputs(archive):
    for r in read(OUT / "inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            p = archive / r["input_id"]
            require(p.stat().st_size == int(r["size_bytes"]), "Size mismatch " + r["input_id"])
            require(digest(p) == r["sha256"], "SHA-256 mismatch " + r["input_id"])
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")


def pack_npz(path, rows_list, raw_dict, snp_sha):
    assays = [r["genetic_id"] for r in rows_list]
    np.savez(
        path,
        genetic_id=np.asarray(assays),
        packed_mat=np.stack([raw_dict[g] for g in assays]),
        snp_sha256=snp_sha,
    )
    return path


def load_autosomal_map(snp_path):
    chrom, bp, cm, tv, idx = [], [], [], [], []
    with snp_path.open() as f:
        for i, line in enumerate(f):
            _, c, morgans, pos, a, b = line.split()
            c, pos = int(c), int(float(pos))
            if (
                not 1 <= c <= 22
                or (c == 6 and 25_000_000 <= pos <= 35_000_000)
                or (c == 8 and 7_000_000 <= pos <= 13_000_000)
                or a not in "ACGT"
                or b not in "ACGT"
                or a == b
            ):
                continue
            idx.append(i)
            chrom.append(c)
            bp.append(pos)
            cm.append(float(morgans) * 100.0)
            tv.append(a + b not in ("AG", "GA", "CT", "TC"))
    idx = np.asarray(idx, dtype=np.int64)
    chrom = np.asarray(chrom, dtype=np.int32)
    bp = np.asarray(bp, dtype=np.int32)
    cm = np.asarray(cm, dtype=np.float64)
    tv = np.asarray(tv, dtype=bool)
    order = np.lexsort((bp, chrom))
    idx, chrom, bp, cm, tv = idx[order], chrom[order], bp[order], cm[order], tv[order]
    dup = (np.diff(chrom) == 0) & (np.diff(bp) == 0)
    keep = ~(np.r_[dup, False] | np.r_[False, dup])
    return SimpleNamespace(idx=idx[keep], chrom=chrom[keep], bp=bp[keep], cm=cm[keep], tv=tv[keep])


def decode_calls(raw_dict, people_dict, smap):
    """Decode to uint8 dosage {0, 1, 2, 3=missing}; flag diploid-called assays."""
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    dosage = {}
    is_single = {}
    for m, p in people_dict.items():
        arr = lut[raw_dict[p["genetic_id"]]].ravel()[smap.idx]
        dosage[m] = arr
        is_single[m] = not bool(np.any(arr == 1))
    return dosage, is_single


def check_identity(site_name, people_dict, dosage, smap, site_out):
    """22-autosome pairwise identity audit matching Study 20 criteria."""
    keys = list(people_dict)
    n = len(keys)
    fam = np.array([people_dict[k]["family"] for k in keys])
    grp = np.array([people_dict[k]["group"] for k in keys])
    ii, jj = np.triu_indices(n, 1)
    different = fam[ii] != fam[jj]

    ratios, centers = [], []
    for c in range(1, 23):
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        d = np.zeros((n, n), dtype=np.float64)
        ov = np.zeros((n, n), dtype=np.float64)
        for start in range(lo, hi, 16384):
            stop = min(start + 16384, hi)
            x = np.stack([dosage[k][start:stop] for k in keys])
            m = (x != 3).astype(np.float32)
            g = np.where(x != 3, x * 0.5, 0.0).astype(np.float32)
            ov += m @ m.T
            d += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(ov[ii, jj] > 0, d[ii, jj] / ov[ii, jj], np.nan)
        center = float(np.nanmedian(rate[different]))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        ratios.append(rate / center)

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan)
    high = np.full(len(ii), np.nan)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
    hold = (observed < 22) | (high <= 0.65)

    rows = []
    held_pairs = set()
    for idx_p, (a_i, b_i) in enumerate(zip(ii, jj)):
        a, b = keys[a_i], keys[b_i]
        is_focal = grp[a_i] == "focal" and grp[b_i] == "focal"
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add(tuple(sorted((a, b))))
        if is_focal or flag:
            rows.append(dict(
                a=a,
                b=b,
                group_a=grp[a_i],
                group_b=grp[b_i],
                autosomes=int(observed[idx_p]),
                minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
                maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
                status="hold" if flag else "usable",
            ))
    write(site_out / "identity.tsv", rows, ["a", "b", "group_a", "group_b", "autosomes", "minimum", "maximum", "status"])
    write(site_out / "identity_centers.tsv", centers)
    return held_pairs


def window_audit(panel, fit, data, k, window_str):
    """Exact observed/expected mismatch + both-allele excess inside a consensus window."""
    chrom_s, lo_s, hi_s = window_str.split(":")
    c, lo, hi = int(chrom_s), float(lo_s), float(hi_s)
    i, j = int(data["i"][k]), int(data["j"][k])
    mask = (panel.chrom == c) & (panel.cm >= lo) & (panel.cm <= hi)
    gi, gj = panel.g[i, mask], panel.g[j, mask]
    hs = panel.hs[mask]
    tv = panel.tv[mask]
    bp = panel.bp[mask]
    ok = (gi != 3) & (gj != 3)
    xa = gi[ok] * 0.5
    xb = gj[ok] * 0.5
    mis_all = float((xa + xb - 2.0 * xa * xb).sum())
    # Use mean learned multiplier across rotations
    mult_all = float(fit.predictions[:, 0, i, j].mean())
    mult_tv = float(fit.predictions[:, 1, i, j].mean())
    exp_all = float(hs[ok].sum()) * mult_all
    r00_obs = float(((1.0 - xa) * (1.0 - xb)).sum())
    r11_obs = float((xa * xb).sum())
    # Expected ref/alt homozygote matches under panel allele frequencies
    freq = panel.freq[mask][ok]
    r00_exp = float(((1.0 - freq) ** 2).sum())
    r11_exp = float((freq ** 2).sum())

    ok_tv = ok & tv
    xat, xbt = gi[ok_tv] * 0.5, gj[ok_tv] * 0.5
    mis_tv = float((xat + xbt - 2.0 * xat * xbt).sum())
    exp_tv = float(hs[ok_tv].sum()) * mult_tv
    return dict(
        a=panel.rows[i]["master_id"],
        b=panel.rows[j]["master_id"],
        window=window_str,
        start_bp=int(bp[ok].min()) if ok.any() else 0,
        end_bp=int(bp[ok].max()) if ok.any() else 0,
        all_sites=int(ok.sum()),
        all_observed=round(mis_all, 4),
        all_expected=round(exp_all, 4),
        all_ratio=round(mis_all / exp_all, 4) if exp_all > 0 else "NA",
        tv_sites=int(ok_tv.sum()),
        tv_observed=round(mis_tv, 4),
        tv_expected=round(exp_tv, 4),
        tv_ratio=round(mis_tv / exp_tv, 4) if exp_tv > 0 else "NA",
        r00_excess=round(r00_obs - r00_exp, 2),
        r11_excess=round(r11_obs - r11_exp, 2),
        both_alleles_excess=int(r00_obs > r00_exp and r11_obs > r11_exp),
    )


def run_adaptive_fit(site_name, fit_name, fit_groups, people_dict, rels, held_pairs, raw_dict, snp_path, snp_sha, tmp, workers, site_out):
    sub_list = [p for p in people_dict.values() if p["group"] in fit_groups]
    sub_masters = {p["master_id"] for p in sub_list}
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in rels if r["a"] in sub_masters and r["b"] in sub_masters}

    roster_tsv = tmp / f"{site_name}_{fit_name}_roster.tsv"
    write(roster_tsv, sub_list)
    npz_path = pack_npz(tmp / f"{site_name}_{fit_name}.npz", sub_list, raw_dict, snp_sha)
    p = load_panel(roster_tsv, npz_path, snp_path)
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, p.rows)

    # Apply identity holds
    offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
    for a, b in held_pairs:
        if a in offsets and b in offsets:
            ia, ib = offsets[a], offsets[b]
            fit.reason[ia, ib] = fit.reason[ib, ia] = 6

    write(
        site_out / f"{fit_name}_fit.tsv",
        [dict(fit=fit_name, people=len(p.rows), floor=p.floor, sites=len(p.hs), tv=int(p.tv.sum()), **q) for q in fit.quality],
    )

    data, _ = regional_fit(p, sums, fit, compiler(tmp))
    lookup = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))}

    # Decide which pairs to evaluate with 20-seed marker-priority stability:
    # 1. ALL focal x focal pairs
    # 2. ALL documented AADR positive controls in this fit
    # 3. ANY focal x ref pair that passed adaptive trigger (ratio<=0.95, z>=4.43, z_tv>=2.0)
    focal_set = {r["master_id"] for r in p.rows if r["group"] == "focal"}
    target_indices = []
    target_roles = {}
    for (i, j), k in lookup.items():
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        pk = tuple(sorted((ma, mb)))
        is_foc_pair = (ma in focal_set) and (mb in focal_set)
        is_ctrl = pk in rel_map
        is_foc_ref_trig = ((ma in focal_set) ^ (mb in focal_set)) and (
            data["ratio"][0, k] <= 0.95 and data["z"][0, k] >= 4.43 and data["z"][1, k] >= 2.0
        )
        if is_foc_pair or is_ctrl or is_foc_ref_trig:
            target_indices.append(k)
            target_roles[k] = (
                "focal_control" if (is_foc_pair and is_ctrl)
                else "focal" if is_foc_pair
                else "ref_control" if is_ctrl
                else "focal_x_ref_trigger"
            )

    batch = execute(f"{site_name}_{fit_name}", p, fit, data, target_indices, PILOT_FILE, workers)
    scored = {}
    windows = []
    draws = []
    for k, (row, repeats, _, _) in zip(target_indices, batch, strict=True):
        i, j = int(data["i"][k]), int(data["j"][k])
        require((row["id1"], row["id2"]) == (p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]), "Stability order mismatch")
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        pk = tuple(sorted((ma, mb)))
        # Compute empirical genome-wide rank among all scored pairs in this fit
        z_val = float(data["z"][0, k])
        zt_val = float(data["z"][1, k])
        r_val = float(data["ratio"][0, k])
        rt_val = float(data["ratio"][1, k])
        rank_z = int(1 + (data["z"][0] > z_val).sum())
        def as_int_or_na(v):
            return "NA" if str(v) in ("NA", "", "-") else int(v)

        p_votes = as_int_or_na(row["priority_votes"])
        p_passes = as_int_or_na(row["priority_passes"])
        d_votes = as_int_or_na(row["density_votes"])
        d_passes = as_int_or_na(row["density_passes"])
        scored[pk] = dict(
            a=pk[0],
            b=pk[1],
            pair_role=target_roles[k],
            recorded=rel_map.get(pk, "-"),
            status="scored",
            overlap=int(fit.overlap[0, i, j]),
            tv=int(fit.overlap[1, i, j]),
            ratio=round(r_val, 6),
            ratio_tv=round(rt_val, 6),
            z=round(z_val, 4),
            z_tv=round(zt_val, 4),
            rank_z=rank_z,
            total_scored_pairs=len(data["i"]),
            trigger=int(row["trigger"]),
            original=row["original"],
            joint=int(row["joint"]),
            baseline=row["baseline"],
            priority_passes=p_passes,
            priority_votes=p_votes,
            priority_window=row["priority_window"],
            density_passes=d_passes,
            density_votes=d_votes,
            density_window=row["density_window"],
            evidence=row["evidence"],
        )
        pwin = row["priority_window"]
        if pwin not in ("-", "NA", "") and (
            (isinstance(p_votes, int) and p_votes >= 6)
            or pk in [tuple(sorted(x)) for x in PRE_REGISTERED_TARGETS[site_name]]
        ):
            wrec = window_audit(p, fit, data, k, pwin)
            wrec["pair_role"] = target_roles[k]
            wrec["priority_votes"] = p_votes
            windows.append(wrec)
        if target_roles[k] in ("focal", "focal_control"):
            draws.extend(repeats)

    # Also include any withheld focal or control pair so denominator is exact
    all_rows = list(scored.values())
    reasons_ext = REASONS + ("identity_hold",)
    for ma, mb in combinations(sorted(sub_masters), 2):
        pk = (ma, mb)
        if pk in scored:
            continue
        is_foc = (ma in focal_set) and (mb in focal_set)
        is_ctrl = pk in rel_map
        if is_foc or is_ctrl:
            i, j = offsets[ma], offsets[mb]
            st = reasons_ext[int(fit.reason[i, j])]
            all_rows.append(dict(
                a=ma, b=mb,
                pair_role=("focal_control" if (is_foc and is_ctrl) else "focal" if is_foc else "ref_control"),
                recorded=rel_map.get(pk, "-"),
                status=st,
                overlap=int(fit.overlap[0, i, j]),
                tv=int(fit.overlap[1, i, j]),
                ratio="NA", ratio_tv="NA", z="NA", z_tv="NA", rank_z="NA",
                total_scored_pairs=len(data["i"]),
                trigger="NA", original="NA", joint="NA", baseline="NA",
                priority_passes="NA", priority_votes="NA", priority_window="NA",
                density_passes="NA", density_votes="NA", density_window="NA", evidence="NA",
            ))

    all_rows.sort(key=lambda r: (
        0 if r["pair_role"].startswith("focal") else 1,
        -(float(r["z"]) if r["z"] != "NA" else -999.0),
        r["a"], r["b"]
    ))
    write(site_out / f"{fit_name}_pairs.tsv", all_rows)
    if windows:
        write(site_out / f"{fit_name}_windows.tsv", windows)
    else:
        write(
            site_out / f"{fit_name}_windows.tsv",
            [],
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "pair_role", "priority_votes"],
        )
    if draws:
        write(site_out / f"{fit_name}_draws.tsv", draws, RUN_FIELDS)
    log(f"  {site_name}/{fit_name}: {len(p.rows)} people, {len(data['i'])} scored pairs, {len(target_indices)} stability-evaluated, {len(windows)} window audits")
    return all_rows


def run_pedigree_and_trios(site_name, people_dict, dosage, is_single, smap, target_pairs, builder, tmp, workers, site_out):
    """Run 03_adaptive_kinship/pedigree_model.py (31 models) + genetic-network-discovery fit_trio (70 models)."""
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    # Build strictly pseudo-haploid outside-family reference bank (main reference group, capped at 100 reps)
    main_ref_group = "tibet_qinghai" if site_name == "dulan" else "xinjiang"
    ref_candidates = [
        p for p in people_dict.values()
        if p["group"] == main_ref_group and p["representative"] == "1" and is_single[p["master_id"]]
    ]
    ref_candidates.sort(key=lambda p: (-int(p["markers"]), p["master_id"]))
    ref_reps = ref_candidates[:100]
    require(len(ref_reps) >= 14, f"Too few single-allele outside references for {site_name}: {len(ref_reps)}")
    ref_ids = [p["master_id"] for p in ref_reps]

    # Single-allele calls encoded {0, 1, 2=missing}
    single_calls = {}
    for m, p in people_dict.items():
        if p["group"] == "focal" or m in ref_ids:
            require(is_single[m], f"Diploid call in single-allele set: {m}")
            arr = dosage[m]
            single_calls[m] = np.where(arr == 3, 2, arr // 2).astype(np.uint8)

    # Compute allele counts across outside references
    ones = np.zeros(len(smap.chrom), dtype=np.int16)
    zeros = np.zeros(len(smap.chrom), dtype=np.int16)
    for m in ref_ids:
        c = single_calls[m]
        ones += (c == 1)
        zeros += (c == 0)

    # 1. Pairwise IBD intervals (all, ts, tv) & 31-model simulation via pedigree_model.py
    lib = pm.engine(tmp)
    g = pm.grid(smap)
    ts_map = SimpleNamespace(tv=~smap.tv, chrom=smap.chrom, cm=smap.cm)

    # Build empirical background profiles from unrelated pairs among top 24 outside reference representatives
    bg_reps = ref_ids[:24]
    bg_scores, bg_paths = [], []
    for a, b in combinations(bg_reps, 2):
        # Exclude a and b from allele counts
        oa = ones - (single_calls[a] == 1) - (single_calls[b] == 1)
        za = zeros - (single_calls[a] == 0) - (single_calls[b] == 0)
        obs_bg = pm.observation(lib, smap, g, (oa, za), single_calls[a], single_calls[b], tv=False, gap=0.02)
        path_bg, _ = pm.infer(lib, g, obs_bg.score)
        bg_scores.append(obs_bg.score)
        bg_paths.append(path_bg)
    backgrounds = np.stack(bg_scores)
    proxy = np.stack(bg_paths)

    measures_rows = []
    segments_rows = []
    model_rows = []
    check_rows = []

    all_models = list(pm.models())
    for a, b in target_pairs:
        # Focal individuals are outside main_ref_group, so ones/zeros already exclude them
        obs_all = pm.observation(lib, smap, g, (ones, zeros), single_calls[a], single_calls[b], tv=False, gap=0.02)
        obs_ts = pm.observation(lib, ts_map, g, (ones, zeros), single_calls[a], single_calls[b], tv=True, gap=0.02)
        obs_tv = pm.observation(lib, smap, g, (ones, zeros), single_calls[a], single_calls[b], tv=True, gap=0.02)
        for mode, obs in (("all", obs_all), ("ts", obs_ts), ("tv", obs_tv)):
            path, stats = pm.infer(lib, g, obs.score)
            parts = list(pm.segments(g, path))
            measures_rows.append(dict(
                a=a, b=b, mode=mode, refs=len(ref_ids), markers=len(obs.idx),
                segments=len(parts), **stats
            ))
            for seg_num, (ch, lo, hi, start, stop) in enumerate(parts, 1):
                left, right = np.searchsorted(g.bins, (start, stop))
                segments_rows.append(dict(
                    a=a, b=b, mode=mode, segment=seg_num, chrom=ch,
                    start_cm=lo, end_cm=hi,
                    first_bp=int(smap.bp[left]) if left < len(smap.bp) else 0,
                    last_bp=int(smap.bp[right - 1]) if right > 0 else 0,
                    markers=int(obs.counts[start:stop].sum()),
                ))

        # 31-model diploid Mendelian simulation on single-allele observations (all markers)
        banks = np.empty((1, 3, pm.SIZE, g.size), dtype=np.float32)
        for st in range(3):
            banks[0, st] = pm.profiles(obs_all, st, 0.0, pm.SEED + st)

        obs_path, obs_stats = pm.infer(lib, g, obs_all.score)
        obs_vec = np.sqrt(np.asarray([obs_stats[k] for k in pm.FIELDS]) / SCALE)[None, :]

        def eval_model(job):
            idx_m, mod = job
            res, truth = pm.simulate(lib, g, banks, backgrounds, proxy, mod, pm.SEED + 100 + idx_m, single_only=True)
            # Transmission check (< 6 SE)
            exp = np.array(pm.theoretical(mod))
            actual = truth / g.size
            mean = actual.mean(axis=0)
            se = actual.std(axis=0, ddof=1) / np.sqrt(len(actual))
            require(not np.any(np.abs(mean - exp) > 6 * se + 1e-8), f"Transmission check failed: {mod[0]}")
            vals = res[:, 0, :] * np.array([0.5, 0.5, 1.0, 0.5])
            vecs = np.sqrt(vals / SCALE)
            tree = cKDTree(vecs)
            # Calibration distances via leave-self-out k=65 (self is index 0)
            cal_d = tree.query(vecs, k=[65], workers=1)[0].ravel()
            cal_d.sort()
            obs_d = float(tree.query(obs_vec, k=[64], workers=1)[0].ravel()[0])
            tail_p = float((len(cal_d) + 1 - np.searchsorted(cal_d, obs_d, side="left")) / (len(cal_d) + 1))
            return (
                dict(
                    a=a, b=b, model=mod[0],
                    expected_ibd1=round(float(exp[0]), 6),
                    expected_ibd2=round(float(exp[1]), 6),
                    sim_med_total8=round(float(np.median(vals[:, 0])), 2),
                    sim_med_total12=round(float(np.median(vals[:, 1])), 2),
                    sim_med_n12=round(float(np.median(vals[:, 2])), 2),
                    sim_med_longest=round(float(np.median(vals[:, 3])), 2),
                    obs_total8=obs_stats["total8"],
                    obs_total12=obs_stats["total12"],
                    obs_n12=obs_stats["n12"],
                    obs_longest=obs_stats["longest"],
                    tail_p=round(tail_p, 6),
                ),
                dict(
                    a=a, b=b, model=mod[0],
                    exp1=round(float(exp[0]), 6), obs1=round(float(mean[0]), 6), se1=round(float(se[0]), 6),
                    exp2=round(float(exp[1]), 6), obs2=round(float(mean[1]), 6), se2=round(float(se[1]), 6),
                ),
            )

        with ThreadPoolExecutor(max_workers=min(workers, 12)) as pool:
            pair_results = list(pool.map(eval_model, enumerate(all_models)))
        pair_mods = sorted([x[0] for x in pair_results], key=lambda r: -r["tail_p"])
        model_rows.extend(pair_mods)
        check_rows.extend([x[1] for x in pair_results])
        top3 = [(r["model"], r["tail_p"]) for r in pair_mods[:3]]
        log(f"  {site_name} pedigree_model {a}x{b}: obs={obs_stats} | top3={top3}")

    write(site_out / "pedigree_measures.tsv", measures_rows)
    write(
        site_out / "pedigree_segments.tsv",
        segments_rows,
        ["a", "b", "mode", "segment", "chrom", "start_cm", "end_cm", "first_bp", "last_bp", "markers"],
    )
    write(site_out / "pedigree_models.tsv", model_rows)
    write(site_out / "pedigree_transmission_checks.tsv", check_rows)

    # 2. Joint 3-person pedigree tests via genetic-network-discovery genetic_kinship.fit_trio
    fams = trio_families()
    focal_ids = sorted(m for m, p in people_dict.items() if p["group"] == "focal")
    trio_summary = []
    for a, b in target_pairs:
        for third in focal_ids:
            if third in (a, b):
                continue
            data = dict(
                chrom=smap.chrom,
                cm=smap.cm,
                bp=smap.bp,
                ones=ones,
                zeros=zeros,
                calls=np.column_stack([single_calls[a], single_calls[b], single_calls[third]]),
                tv=smap.tv,
            )
            rows_t, audit_t = fit_trio(data, models=fams)
            for mode in ("all", "tv"):
                jrows = [r for r in rows_t if r["markers"] == mode and r["view"] == "joint" and r["log_ratio"] != "NA"]
                if not jrows:
                    continue
                best_row = max(jrows, key=lambda r: float(r["log_ratio"]))
                only_ab = [r for r in jrows if r["model"].startswith("onlyAB")]
                best_ab = max(only_ab, key=lambda r: float(r["log_ratio"])) if only_ab else None
                conn = [r for r in jrows if not r["model"].startswith(("unrelated", "onlyAB", "onlyAC", "onlyBC"))]
                best_conn = max(conn, key=lambda r: float(r["log_ratio"])) if conn else None
                gain_conn = (
                    round(float(best_conn["log_ratio"]) - float(best_ab["log_ratio"]), 4)
                    if (best_conn and best_ab)
                    else "NA"
                )
                trio_summary.append(dict(
                    a=a, b=b, third=third, markers=mode,
                    sites=best_row["sites"], ab=best_row["ab"], bc=best_row["bc"], ac=best_row["ac"],
                    best_model=best_row["model"],
                    best_log_ratio=round(float(best_row["log_ratio"]), 4),
                    best_onlyAB_model=best_ab["model"] if best_ab else "NA",
                    best_onlyAB_lr=round(float(best_ab["log_ratio"]), 4) if best_ab else "NA",
                    best_connected_model=best_conn["model"] if best_conn else "NA",
                    best_connected_lr=round(float(best_conn["log_ratio"]), 4) if best_conn else "NA",
                    connected_minus_onlyAB=gain_conn,
                    third_improves_ge2=int(isinstance(gain_conn, float) and gain_conn >= 2.0),
                    all_sites_map=audit_t["all_sites"],
                    tv_sites_map=audit_t["tv_sites"],
                ))
    write(site_out / "trios.tsv", trio_summary)
    log(f"  {site_name} fit_trio complete: {len(trio_summary)} trio-mode summaries")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--workers", type=int, choices=range(1, 17), default=12)
    args = ap.parse_args()

    require(__debug__, "Run Python in normal mode so assertions are active")
    verify_inputs(args.archive)
    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)

    # Load both site rosters and stream all unique individuals in ONE pass over 2M.geno.zst
    site_people = {}
    site_rels = {}
    unique_order = {}
    for site_name in ("dulan", "hetian"):
        sout = HERE / site_name / "outputs"
        pdict = {r["master_id"]: r for r in read(sout / "people.tsv")}
        rels = read(sout / "relationships.tsv")
        site_people[site_name] = pdict
        site_rels[site_name] = rels
        for p in pdict.values():
            unique_order[p["genetic_id"]] = dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"])

    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)

    log(f"Streaming {len(unique_order)} unique assays from 2M.geno.zst...")
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, list(unique_order.values()))
    smap = load_autosomal_map(snp_path)
    log(f"Loaded autosomal map: {len(smap.chrom):,} markers ({int(smap.tv.sum()):,} TV)")

    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)
        for site_name in ("dulan", "hetian"):
            log(f"=== Running site: {site_name} ===")
            sout = HERE / site_name / "outputs"
            pdict = site_people[site_name]
            rels = site_rels[site_name]
            dosage, is_single = decode_calls(raw_dict, pdict, smap)

            held = check_identity(site_name, pdict, dosage, smap, sout)
            log(f"  {site_name} identity holds: {len(held)}")

            extra_targets = set(tuple(sorted(x)) for x in PRE_REGISTERED_TARGETS[site_name])
            for fit_name, fit_groups in SITE_FITS[site_name]:
                rows_f = run_adaptive_fit(
                    site_name, fit_name, fit_groups, pdict, rels, held, raw_dict, snp_path, snp_sha, tmp, args.workers, sout
                )
                for r in rows_f:
                    if r["pair_role"] == "focal" and r["status"] == "scored":
                        pv = int(r["priority_votes"]) if str(r["priority_votes"]) not in ("NA", "-", "") else 0
                        if float(r["z"]) >= 3.5 or pv >= 6:
                            extra_targets.add((r["a"], r["b"]))
                # Collect control recovery summary
                def is_repro_seg(r):
                    return (
                        r["status"] == "scored"
                        and str(r["joint"]) == "1"
                        and str(r["priority_votes"]) not in ("NA", "-", "")
                        and int(r["priority_votes"]) >= 11
                    )

                ctrls = [r for r in rows_f if r["pair_role"].endswith("control")]
                ctrls_scored = [r for r in ctrls if r["status"] == "scored"]
                ctrls_trig = [r for r in ctrls_scored if str(r["trigger"]) == "1"]
                ctrls_seg = [r for r in ctrls_scored if is_repro_seg(r)]
                focal_rows = [r for r in rows_f if r["pair_role"].startswith("focal")]
                focal_trig = [r for r in focal_rows if r["status"] == "scored" and str(r["trigger"]) == "1"]
                focal_seg = [r for r in focal_rows if is_repro_seg(r)]
                summary_rows.append(dict(
                    site=site_name,
                    fit=fit_name,
                    focal_pairs=len(focal_rows),
                    focal_triggered=len(focal_trig),
                    focal_reproducible_segments=len(focal_seg),
                    controls_total=len(ctrls),
                    controls_scored=len(ctrls_scored),
                    controls_triggered=len(ctrls_trig),
                    controls_reproducible_segments=len(ctrls_seg),
                ))

            run_pedigree_and_trios(
                site_name, pdict, dosage, is_single, smap, sorted(extra_targets), args.builder, tmp, args.workers, sout
            )

    write(OUT / "summary.tsv", summary_rows)
    log("ALL DONE!")


if __name__ == "__main__":
    main()
