#!/usr/bin/env python3
"""Study 67 Phase 2B / Phase 3 — Official hapROH + `adaptive_kinship 0.4.0 --roh` Replay.

Stages (keeping hapROH/hapsburg venv isolated from adaptive_kinship 0.4.0):
  --stage haproh : Unpack target genomes from a packed panel.npz onto the polarity-checked
                   1000G 1240K grid, run official hapROH (Ringbauer et al. 2021) using a
                   controlled worker pool, and write summary, segment, and `--roh` interval TSVs.
  --stage review : Replay `adaptive_kinship 0.4.0 first-degree --roh` using cached global
                   moments & cross-fit on targeted ambiguous/ROH-review pairs and write a
                   paired `original` vs `masked` comparison TSV.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def classify_verdict(delta_a: float, delta_t: float, dha: float, dht: float, dea: float, det: float,
                     p2a: float, p2t: float, bg: float, max_chr_t: float) -> str:
    if delta_a < -2.3 and delta_t < -2.3:
        return "PC_SUPPORTED_STRONG_BOTH"
    if delta_t < -2.3 and (delta_a < 0 or dha < 0 or dea < 0):
        return "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE"
    if delta_a < 0 and delta_t < 0:
        return "PC_SUPPORTED_WEAK_BOTH"
    if (dha < 0 or dea < 0) and (dht < 0 or det < 0) and p2a < 0.08 and max_chr_t < 10.0:
        return "PC_COMPATIBLE_UNDER_BG_COMPRESSION" if bg < 0.92 else "PC_COMPATIBLE_SENSITIVITY_FLIP"
    if delta_a > 10 and delta_t > 10 and p2a >= 0.10 and p2t >= 0.10:
        return "SIBLINGS_SUPPORTED_WITH_IBD2"
    if delta_a > 10 and delta_t > 10 and p2a < 0.10 and max_chr_t >= 10.0:
        return "NON_PC_HIGH_IBD0_NO_IBD2_DEG2_CANDIDATE"
    if delta_a > 2.3 or delta_t > 2.3:
        return "SIBLING_OR_ROH_REVIEW"
    return "AMBIGUOUS_WEAK"


def select_global41_roh_pairs(fdr_tsv: Path) -> list[dict[str, str]]:
    with fdr_tsv.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    selected = []
    for r in rows:
        if r["queue_category"].startswith("CALIB_"):
            continue
        if r["all_status"] != "conditional" or r["tv_status"] != "conditional":
            continue
        if int(r["raw_ov_all"]) < 25000:
            continue
        v = r["autosomal_verdict"]
        p0a = float(r["all_mean_p0"])
        adj_a = float(r["adj_ratio_all"]) if r["adj_ratio_all"] else 1.0
        adj_t = float(r["adj_ratio_tv"]) if r["adj_ratio_tv"] else 1.0
        take = False
        if v in ("AMBIGUOUS_WEAK", "PC_SUPPORTED_WEAK_BOTH", "PC_COMPATIBLE_SENSITIVITY_FLIP", "PC_COMPATIBLE_UNDER_BG_COMPRESSION"):
            take = True
        elif v == "SIBLING_OR_ROH_REVIEW" and r["queue_category"] != "AADR_LABELED_SIBLING":
            if (p0a < 0.18 and min(adj_a, adj_t) <= 0.84) or r["queue_category"] == "AADR_UNSEEN_EXPLICIT_PC" or (
                r["queue_category"] == "AADR_GENERIC_1D" and p0a < 0.22
            ):
                take = True
        elif r["queue_category"] == "AADR_UNSEEN_EXPLICIT_PC" and v == "SIBLINGS_SUPPORTED_WITH_IBD2":
            take = True
        if take:
            selected.append(r)
    return selected


def select_trackb_pairs(queue_tsv: Path) -> list[dict[str, str]]:
    with queue_tsv.open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["is_track_b"] == "1"]


def _run_one_haproh(task: tuple[str, str, str, str, str, int]) -> tuple[str, float]:
    gid, es_str, h5_prefix, meta_path, roh_out_str, chr_workers = task
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

    t1 = time.monotonic()
    csv_path = Path(roh_out_str) / f"{gid}_roh_full.csv"
    if not csv_path.exists():
        hapsb_ind(
            iid=gid, chs=range(1, 23), path_targets=es_str,
            h5_path1000g=h5_prefix, meta_path_ref=meta_path,
            folder_out=roh_out_str, prefix_out="",
            e_model="haploid", p_model="Eigenstrat",
            readcounts=False, delete=False, output=False, save=True,
            logfile=False, combine=True, processes=chr_workers,
        )
    return gid, round(time.monotonic() - t1, 1)


def stage_haproh(args: argparse.Namespace) -> int:
    import h5py
    import pandas as pd

    t0 = time.monotonic()
    if args.mode == "trackb":
        pairs = select_trackb_pairs(args.queue_tsv)
        pfx = "phase2_trackb"
    else:
        pairs = select_global41_roh_pairs(args.fdr_tsv)
        pfx = "phase3_global41"

    targets = sorted({x for r in pairs for x in (r["pair_a"], r["pair_b"])})
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    print(f"[0.0s] hapROH mode={args.mode}: {len(pairs)} pairs -> {len(targets)} unique genomes", flush=True)

    # Load markers.snp
    chrs, cms, bps, a1s, a2s = [], [], [], [], []
    with (args.bundle / "markers.snp").open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chrs.append(int(p[1]))
            cms.append(float(p[2]))
            bps.append(int(p[3]))
            a1s.append(p[4].upper())
            a2s.append(p[5].upper())
    chrs_a = np.array(chrs, dtype=np.int16)
    cms_a = np.array(cms, dtype=np.float64)
    bps_a = np.array(bps, dtype=np.int32)
    a1s_a = np.array(a1s)
    a2s_a = np.array(a2s)
    snp_map = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(chrs_a, bps_a))}
    chr_bounds = {
        c: (float(cms_a[chrs_a == c].min() * 100.0), float(cms_a[chrs_a == c].max() * 100.0))
        for c in range(1, 23)
    }

    z = np.load(args.bundle / "panel.npz", allow_pickle=False)
    gids = list(z["genetic_id"])
    gset = set(gids)
    targets = [t for t in targets if t in gset]
    tidx = [gids.index(t) for t in targets]
    packed = z["packed_mat"][tidx]
    nsnp = len(chrs_a)
    unp = np.empty((len(targets), packed.shape[1] * 4), dtype=np.uint8)
    for k, sh in enumerate((6, 4, 2, 0)):
        unp[:, k::4] = (packed >> sh) & 3
    geno = unp[:, :nsnp]

    ch_l, cm_l, bp_l, rf_l, al_l = [], [], [], [], []
    cols = [[] for _ in targets]
    matched = 0
    for ch in range(1, 23):
        with h5py.File(str(args.haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = np.char.upper(np.asarray(hf["variants/REF"][:]).astype(str))
            alt = np.char.upper(np.asarray(hf["variants/ALT"][:]).astype(str))
            if ref.ndim > 1:
                ref = ref[:, 0]
            if alt.ndim > 1:
                alt = alt[:, 0]
        n = len(pos)
        ch_l.append(np.full(n, ch, dtype=np.int16))
        cm_l.append(vmap.astype(np.float64))
        bp_l.append(pos.astype(np.int32))
        rf_l.append(ref)
        al_l.append(alt)

        idx_a = np.array([snp_map.get((ch, int(p)), -1) for p in pos], dtype=np.int64)
        ok = idx_a >= 0
        sa1 = np.where(ok, a1s_a[np.maximum(idx_a, 0)], "")
        sa2 = np.where(ok, a2s_a[np.maximum(idx_a, 0)], "")
        direct = ok & (sa1 == ref) & (sa2 == alt)
        flipped = ok & (sa1 == alt) & (sa2 == ref)
        matched += int((direct | flipped).sum())
        for j in range(len(targets)):
            g_out = np.full(n, 3, dtype=np.uint8)
            g_out[direct] = geno[j, idx_a[direct]]
            rf = geno[j, idx_a[flipped]]
            g_out[flipped] = np.where(rf == 2, 0, np.where(rf == 0, 2, rf)).astype(np.uint8)
            cols[j].append(g_out)

    es = args.work_dir / f"{pfx}_haproh_es"
    gmat = np.vstack([np.concatenate(c) for c in cols])
    c_all, m_all, b_all, r_all, a_all = map(np.concatenate, (ch_l, cm_l, bp_l, rf_l, al_l))
    with es.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for nm in targets:
            f.write(f"{nm}\tU\tStudy67\n")
    with es.with_suffix(".snp").open("w", encoding="utf-8") as f:
        for i in range(len(c_all)):
            f.write(f"rs_{int(c_all[i])}_{int(b_all[i])}\t{int(c_all[i])}\t{float(m_all[i]):.6f}\t{int(b_all[i])}\t{r_all[i]}\t{a_all[i]}\n")
    rlen = max(48, int(np.ceil(len(targets) * 2 / 8)))
    hdr = f"GENO    {len(targets)} {len(c_all)} 0 0".encode("ascii")
    hdr += b"\x00" * (rlen - len(hdr))
    mt = gmat.T
    bits = np.zeros((len(c_all), rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * len(targets):2] = (mt >> 1) & 1
    bits[:, 1:2 * len(targets):2] = mt & 1
    with es.with_suffix(".geno").open("wb") as f:
        f.write(hdr)
        f.write(np.packbits(bits, axis=1).tobytes())
    print(f"[{time.monotonic()-t0:.1f}s] Wrote EIGENSTRAT ({len(targets)} x {len(c_all):,}, {matched:,} polarity-matched)", flush=True)

    roh_out = args.work_dir / f"{pfx}_haproh_out"
    roh_out.mkdir(exist_ok=True)
    h5_prefix = str(args.haproh_ref / "chr")
    meta_path = str(args.haproh_ref / "meta_df_all.csv")

    elapsed_map: dict[str, float] = {}
    tasks = [(gid, str(es), h5_prefix, meta_path, str(roh_out), args.chr_workers) for gid in targets]
    if args.parallel_genomes <= 1:
        for k, task in enumerate(tasks, 1):
            gid, el = _run_one_haproh(task)
            elapsed_map[gid] = el
            if k % 10 == 0 or k == len(tasks):
                print(f"  [{time.monotonic()-t0:.1f}s] hapROH {k}/{len(tasks)} done (last={gid} {el}s)", flush=True)
    else:
        # Note: hapsb_ind uses internal multiprocessing when processes>1; keep chr_workers=1 inside ProcessPoolExecutor!
        tasks_flat = [(gid, str(es), h5_prefix, meta_path, str(roh_out), 1) for gid in targets]
        with ProcessPoolExecutor(max_workers=args.parallel_genomes) as ex:
            futs = [ex.submit(_run_one_haproh, t) for t in tasks_flat]
            done = 0
            for fut in as_completed(futs):
                gid, el = fut.result()
                elapsed_map[gid] = el
                done += 1
                if done % 10 == 0 or done == len(tasks_flat):
                    print(f"  [{time.monotonic()-t0:.1f}s] hapROH {done}/{len(tasks_flat)} done (last={gid} {el}s)", flush=True)

    summ_rows, seg_rows, ak_roh_rows = [], [], []
    for j, gid in enumerate(targets):
        n_called = int((gmat[j] != 3).sum())
        csv_path = roh_out / f"{gid}_roh_full.csv"
        df = pd.read_csv(csv_path) if csv_path.exists() else pd.DataFrame()
        lens = df["lengthM"].values.astype(float) * 100.0 if len(df) else np.array([], dtype=float)
        m4, m8, m12, m20 = lens >= 4.0, lens >= 8.0, lens >= 12.0, lens >= 20.0
        summ_rows.append(dict(
            genetic_id=gid,
            n_1240k_called=n_called,
            n_roh_ge4=int(m4.sum()),
            sum_roh_ge4_cm=round(float(lens[m4].sum()), 2) if m4.any() else 0.0,
            n_roh_ge8=int(m8.sum()),
            sum_roh_ge8_cm=round(float(lens[m8].sum()), 2) if m8.any() else 0.0,
            n_roh_ge12=int(m12.sum()),
            sum_roh_ge12_cm=round(float(lens[m12].sum()), 2) if m12.any() else 0.0,
            n_roh_ge20=int(m20.sum()),
            sum_roh_ge20_cm=round(float(lens[m20].sum()), 2) if m20.any() else 0.0,
            max_roh_cm=round(float(lens[m4].max()), 2) if m4.any() else 0.0,
            elapsed_s=elapsed_map.get(gid, 0.0),
        ))
        if len(df):
            s_col = "StartPosGRCh37" if "StartPosGRCh37" in df.columns else "Start"
            e_col = "EndPosGRCh37" if "EndPosGRCh37" in df.columns else "End"
            for _, r in df.iterrows():
                lcm = float(r["lengthM"]) * 100.0
                if lcm < 4.0:
                    continue
                ch = int(r["ch"])
                lo_b, hi_b = chr_bounds[ch]
                s_cm = max(lo_b, min(hi_b - 0.01, float(r["StartM"]) * 100.0))
                e_cm = max(s_cm + 0.01, min(hi_b, float(r["EndM"]) * 100.0))
                seg_rows.append(dict(
                    genetic_id=gid, chrom=ch,
                    start_bp=int(r[s_col]), end_bp=int(r[e_col]),
                    start_cm=round(s_cm, 4), end_cm=round(e_cm, 4),
                    len_cm=round(lcm, 2), n_snps=int(r["length"]),
                ))
                ak_roh_rows.append(dict(
                    genetic_id=gid, chrom=ch,
                    start_cm=round(s_cm, 4), end_cm=round(e_cm, 4),
                ))

    write_tsv(args.out_dir / f"{pfx}_haproh_summary.tsv", summ_rows)
    write_tsv(
        args.out_dir / f"{pfx}_haproh_segments.tsv",
        seg_rows,
        ["genetic_id", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "len_cm", "n_snps"],
    )
    write_tsv(
        args.out_dir / f"{pfx}_roh_intervals.tsv",
        ak_roh_rows,
        ["genetic_id", "chrom", "start_cm", "end_cm"],
    )
    hi = [r for r in summ_rows if float(r["sum_roh_ge4_cm"]) >= 50.0]
    print(f"[{time.monotonic()-t0:.1f}s] hapROH DONE: {len(summ_rows)} genomes, {len(seg_rows)} >=4cM blocks, {len(hi)} genomes with >=50 cM ROH", flush=True)
    return 0


def stage_review(args: argparse.Namespace) -> int:
    from adaptive_kinship import (
        adaptive,
        first_degree as model,
        first_degree_review as fdr,
        gpu,
        panels,
        regional,
        segment,
        stability,
    )

    t0 = time.monotonic()
    roh_path = args.out_dir / "phase3_global41_roh_intervals.tsv"
    haproh_sum = {}
    with (args.out_dir / "phase3_global41_haproh_summary.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            haproh_sum[r["genetic_id"]] = r

    selected = select_global41_roh_pairs(args.fdr_tsv)
    pair_meta = {(r["pair_a"], r["pair_b"]): r for r in selected}

    p = panels.load_panel(args.bundle / "panel.tsv", args.bundle / "panel.npz", args.bundle / "markers.snp")
    idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    pairs = fdr.requested(p, sorted(pair_meta))
    regions = fdr.masks(p, roh_path)
    grid = model.grid(p)

    with gpu.counter(args.count_backend, args.gpu_memory_mib) as device:
        sums = panels.moments(p, args.moments, counter=device)
        result = adaptive.cross_fit(sums, cache=args.fit_cache, panel_key=p.fingerprint())
        adaptive.apply_quality(result, p.rows)
        valid = [pair for pair in pairs if result.reason[pair] == 0]
        with TemporaryDirectory() as rtmp:
            data, _ = regional.regional_fit(
                p, sums, result, regional.compiler(rtmp),
                pairs=valid, batch_size=65536, counter=device,
            )
    del sums

    sum_rows: dict[tuple[str, str, str, str], dict] = {}
    sens_map: dict[tuple[str, str, str, str, str], float] = {}
    chr_map: dict[tuple[str, str, str, str], list[tuple[int, float]]] = defaultdict(list)
    prof_acc = defaultdict(lambda: [0, 0.0, 0.0, 0.0])

    def write(name: str, row: dict) -> None:
        ana = row.get("analysis", "")
        if ana not in ("original", "masked"):
            return
        if name == "summary":
            sum_rows[(row["id1"], row["id2"], ana, row["mode"])] = row
        elif name == "sensitivity":
            if row["setting"] in ("high", "error2"):
                sens_map[(row["id1"], row["id2"], ana, row["mode"], row["setting"])] = float(row["delta"])
        elif name == "chromosomes":
            chr_map[(row["id1"], row["id2"], ana, row["mode"])].append((int(row["chrom"]), float(row["delta"])))
        elif name == "profile" and row["evidence"] == "observed":
            acc = prof_acc[(row["id1"], row["id2"], ana, row["mode"])]
            acc[0] += 1
            acc[1] += float(row["p0"])
            acc[2] += float(row["p1"])
            acc[3] += float(row["p2"])

    with TemporaryDirectory() as htmp:
        engines = segment.compile_hmm(htmp), stability.compile_priority(htmp), model.compile_model(htmp)
        calls, _, _ = adaptive.inspect_pairs(p, result, htmp, valid)
        backgrounds = {}
        for k, (pair, call) in enumerate(zip(valid, calls)):
            if call["call"] != "check_identity":
                backgrounds[pair] = fdr.regional_background(p, result, data, engines[0], k, pair)
        for pair in pairs:
            row = adaptive.pair_metrics(p, result, *pair)
            fdr.review_pair(write, p, pair, row, engines, grid, regions, True, backgrounds.get(pair))

    out_rows = []
    for a, b in sorted(pair_meta):
        meta = pair_meta[(a, b)]
        ia, ib = idx[a], idx[b]
        id1, id2 = (a, b) if ia < ib else (b, a)
        ha, hb = haproh_sum[a], haproh_sum[b]
        bg = float(meta["bg_all"]) if meta.get("bg_all") else 1.0
        row_out = dict(
            pair_a=a, pair_b=b,
            queue_category=meta["queue_category"],
            panel_a=meta["panel_a"], site_a=meta["site_a"],
            aadr_1d_labels=meta["aadr_1d_labels"],
            orig_verdict_pre=meta["autosomal_verdict"],
            roh_ge4_a_cm=ha["sum_roh_ge4_cm"], roh_ge4_b_cm=hb["sum_roh_ge4_cm"],
            roh_max_a_cm=ha["max_roh_cm"], roh_max_b_cm=hb["max_roh_cm"],
        )
        for ana in ("original", "masked"):
            for mode in ("all", "tv"):
                sr = sum_rows.get((id1, id2, ana, mode))
                pfx = f"{ana}_{mode}"
                if not sr:
                    row_out[f"{pfx}_status"] = "no_roh_intervals" if ana == "masked" else "missing"
                    for k in ("removed", "markers", "delta", "favored", "strength", "high_delta", "err2_delta", "mean_p0", "mean_p2", "max_chr_delta"):
                        row_out[f"{pfx}_{k}"] = ""
                elif sr["status"] != "conditional":
                    row_out[f"{pfx}_status"] = sr["status"]
                    row_out[f"{pfx}_removed"] = sr.get("removed", "")
                    for k in ("markers", "delta", "favored", "strength", "high_delta", "err2_delta", "mean_p0", "mean_p2", "max_chr_delta"):
                        row_out[f"{pfx}_{k}"] = ""
                else:
                    acc = prof_acc[(id1, id2, ana, mode)]
                    nbin = max(acc[0], 1)
                    chrs = chr_map[(id1, id2, ana, mode)]
                    row_out[f"{pfx}_status"] = sr["status"]
                    row_out[f"{pfx}_removed"] = sr["removed"]
                    row_out[f"{pfx}_markers"] = sr["markers"]
                    row_out[f"{pfx}_delta"] = round(float(sr["delta"]), 3)
                    row_out[f"{pfx}_favored"] = sr["favored"]
                    row_out[f"{pfx}_strength"] = sr["strength"]
                    row_out[f"{pfx}_high_delta"] = round(sens_map.get((id1, id2, ana, mode, "high"), 0.0), 3)
                    row_out[f"{pfx}_err2_delta"] = round(sens_map.get((id1, id2, ana, mode, "error2"), 0.0), 3)
                    row_out[f"{pfx}_mean_p0"] = round(acc[1] / nbin, 4)
                    row_out[f"{pfx}_mean_p2"] = round(acc[3] / nbin, 4)
                    row_out[f"{pfx}_max_chr_delta"] = round(max((d for _, d in chrs), default=0.0), 3)
            if row_out[f"{ana}_all_status"] == "conditional" and row_out[f"{ana}_tv_status"] == "conditional":
                row_out[f"{ana}_verdict"] = classify_verdict(
                    float(row_out[f"{ana}_all_delta"]), float(row_out[f"{ana}_tv_delta"]),
                    float(row_out[f"{ana}_all_high_delta"]), float(row_out[f"{ana}_tv_high_delta"]),
                    float(row_out[f"{ana}_all_err2_delta"]), float(row_out[f"{ana}_tv_err2_delta"]),
                    float(row_out[f"{ana}_all_mean_p2"]), float(row_out[f"{ana}_tv_mean_p2"]),
                    bg, float(row_out[f"{ana}_tv_max_chr_delta"]),
                )
            else:
                row_out[f"{ana}_verdict"] = f"NON_CONDITIONAL({row_out[f'{ana}_all_status']}/{row_out[f'{ana}_tv_status']})"
        out_rows.append(row_out)

    write_tsv(args.out_dir / "phase3_global41_roh_masked_review.tsv", out_rows)
    print(f"[{time.monotonic()-t0:.1f}s] ROH-masked review DONE: wrote {len(out_rows)} rows", flush=True)
    flips = [r for r in out_rows if r["masked_verdict"] == "PC_SUPPORTED_STRONG_BOTH" and r["original_verdict"] != "PC_SUPPORTED_STRONG_BOTH"]
    print(f"  Flipped to PC_SUPPORTED_STRONG_BOTH under ROH masking: {len(flips)}", flush=True)
    for r in flips:
        print(
            f"    FLIP: {r['pair_a']} x {r['pair_b']} ({r['site_a'][:28]}) | "
            f"ROH=({r['roh_ge4_a_cm']},{r['roh_ge4_b_cm']})cM | "
            f"orig=({r['original_all_delta']}/{r['original_tv_delta']}) -> mask=({r['masked_all_delta']}/{r['masked_tv_delta']})",
            flush=True,
        )
    print("  Masked verdicts:", Counter(r["masked_verdict"] for r in out_rows), flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=("haproh", "review"))
    ap.add_argument("--mode", default="global41", choices=("global41", "trackb"))
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--queue-tsv", type=Path, default=None)
    ap.add_argument("--fdr-tsv", type=Path, default=None)
    ap.add_argument("--work-dir", type=Path, default=None)
    ap.add_argument("--haproh-ref", type=Path, default=None)
    ap.add_argument("--moments", type=Path, default=None)
    ap.add_argument("--fit-cache", type=Path, default=None)
    ap.add_argument("--parallel-genomes", type=int, default=8)
    ap.add_argument("--chr-workers", type=int, default=1)
    ap.add_argument("--count-backend", default="rocm", choices=("numpy", "cuda", "rocm"))
    ap.add_argument("--gpu-memory-mib", type=int, default=512)
    args = ap.parse_args()
    if args.stage == "haproh":
        assert args.work_dir is not None and args.haproh_ref is not None
        return stage_haproh(args)
    assert args.fdr_tsv is not None
    return stage_review(args)


if __name__ == "__main__":
    raise SystemExit(main())
