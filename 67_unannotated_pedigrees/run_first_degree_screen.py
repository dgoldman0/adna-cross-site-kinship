#!/usr/bin/env python3
"""Study 67 Phase 2 — Atlas-Wide `Adaptive Kinship 0.4.0` Global First-Degree Screen.

Two clean scopes (zero temporary multi-GB disk caches written):
  --scope global41 : Reuses existing read-only 41-panel global moments & fit caches
                     (13,706 profiles), records global pair_metrics across all in-panel
                     candidate pairs, and runs full `first_degree_review` on every
                     close-kin candidate (adj_ratio_all/tv <= 0.87, reason != 0,
                     AADR 1.*d, or calibration control).
  --scope trackb43 : Runs full 43-panel (13,948 profiles) in-RAM ROCm moments + cross_fit
                     (zero disk cache written) on all Track B candidate pairs plus
                     8 calibration controls, optionally with `--roh` for simultaneous
                     original + ROH-masked review.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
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


def classify_verdict(row_out: dict, prefix: str = "") -> str:
    st_a = row_out[f"{prefix}all_status"]
    st_t = row_out[f"{prefix}tv_status"]
    if st_a != "conditional" or st_t != "conditional":
        return f"NON_CONDITIONAL({st_a}/{st_t})"
    da, dt = float(row_out[f"{prefix}all_delta"]), float(row_out[f"{prefix}tv_delta"])
    dha, dht = float(row_out[f"{prefix}all_high_delta"]), float(row_out[f"{prefix}tv_high_delta"])
    dea, det = float(row_out[f"{prefix}all_err2_delta"]), float(row_out[f"{prefix}tv_err2_delta"])
    p2a, p2t = float(row_out[f"{prefix}all_mean_p2"]), float(row_out[f"{prefix}tv_mean_p2"])
    bg = float(row_out["bg_all"]) if row_out.get("bg_all", "") != "" else 1.0
    max_chr_t = float(row_out[f"{prefix}tv_max_chr_delta"])
    if da < -2.3 and dt < -2.3:
        return "PC_SUPPORTED_STRONG_BOTH"
    if dt < -2.3 and (da < 0 or dha < 0 or dea < 0):
        return "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE"
    if da < 0 and dt < 0:
        return "PC_SUPPORTED_WEAK_BOTH"
    if (dha < 0 or dea < 0) and (dht < 0 or det < 0) and p2a < 0.08 and max_chr_t < 10.0:
        return "PC_COMPATIBLE_UNDER_BG_COMPRESSION" if bg < 0.92 else "PC_COMPATIBLE_SENSITIVITY_FLIP"
    if da > 10 and dt > 10 and p2a >= 0.10 and p2t >= 0.10:
        return "SIBLINGS_SUPPORTED_WITH_IBD2"
    if da > 10 and dt > 10 and p2a < 0.10 and max_chr_t >= 10.0:
        return "NON_PC_HIGH_IBD0_NO_IBD2_DEG2_CANDIDATE"
    if da > 2.3 or dt > 2.3:
        return "SIBLING_OR_ROH_REVIEW"
    return "AMBIGUOUS_WEAK"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scope", required=True, choices=("global41", "trackb43"))
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--queue-tsv", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--moments", type=Path, default=None)
    ap.add_argument("--fit-cache", type=Path, default=None)
    ap.add_argument("--roh", type=Path, default=None)
    ap.add_argument("--close-ratio-max", type=float, default=0.87)
    ap.add_argument("--count-backend", default="rocm", choices=("numpy", "cuda", "rocm"))
    ap.add_argument("--gpu-memory-mib", type=int, default=512)
    ap.add_argument("--pair-batch-size", type=int, default=65536)
    args = ap.parse_args()

    from adaptive_kinship import (
        IMPLEMENTATION,
        __version__,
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
    print(f"[0.0s] scope={args.scope} adaptive_kinship {__version__} ({IMPLEMENTATION[:12]}...)", flush=True)
    p = panels.load_panel(args.bundle / "panel.tsv", args.bundle / "panel.npz", args.bundle / "markers.snp")
    idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    print(f"[{time.monotonic()-t0:.1f}s] Loaded panel: N={len(p.rows)}, sites={len(p.hs)}, tv={int(p.tv.sum())}", flush=True)

    with args.queue_tsv.open(encoding="utf-8", newline="") as f:
        qrows = list(csv.DictReader(f, delimiter="\t"))

    # Select rows belonging to this scope
    scope_rows: list[dict[str, str]] = []
    missing_rows: list[dict[str, str]] = []
    if args.scope == "global41":
        for r in qrows:
            if r["is_track_b"] == "1":
                continue
            if r["pair_a"] in idx and r["pair_b"] in idx:
                scope_rows.append(r)
            else:
                missing_rows.append(r)
    else:
        # trackb43: all Track B candidate pairs + 4 PC_CTRL + 4 SIB_CTRL calibration anchors
        pc_c, sib_c = 0, 0
        for r in qrows:
            take = False
            if r["is_track_b"] == "1":
                take = True
            elif r["queue_category"] == "CALIB_PC_CTRL" and pc_c < 4:
                take = True
                pc_c += 1
            elif r["queue_category"] == "CALIB_SIB_CTRL" and sib_c < 4:
                take = True
                sib_c += 1
            if take:
                if r["pair_a"] in idx and r["pair_b"] in idx:
                    scope_rows.append(r)
                else:
                    missing_rows.append(r)

    print(f"[{time.monotonic()-t0:.1f}s] Scope rows={len(scope_rows)}, unmapped_from_bundle={len(missing_rows)}", flush=True)

    with gpu.counter(args.count_backend, args.gpu_memory_mib) as device:
        tm = time.monotonic()
        sums = panels.moments(p, args.moments, counter=device)
        print(f"[{time.monotonic()-t0:.1f}s] Moments ready in {time.monotonic()-tm:.1f}s", flush=True)

        tf = time.monotonic()
        result = adaptive.cross_fit(sums, cache=args.fit_cache, panel_key=p.fingerprint())
        adaptive.apply_quality(result, p.rows)
        print(
            f"[{time.monotonic()-t0:.1f}s] cross_fit ready in {time.monotonic()-tf:.1f}s "
            f"(leaves={[q['leaves'] for q in result.quality[::2]]})",
            flush=True,
        )

        # Compute global pair metrics for EVERY pair in scope_rows
        metrics_rows = []
        nominated_pairs: list[tuple[str, str]] = []
        nom_reason_map: dict[tuple[str, str], str] = {}
        raw_stats: dict[tuple[str, str], dict] = {}
        qrow_by_pair: dict[tuple[str, str], dict[str, str]] = {}

        for r in scope_rows:
            a, b = r["pair_a"], r["pair_b"]
            qrow_by_pair[(a, b)] = r
            ia, ib = idx[a], idx[b]
            i, j = (ia, ib) if ia < ib else (ib, ia)
            id1, id2 = p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]
            ov_a = float(sums[:, 0, 0, i, j].sum())
            mm_a = float(sums[:, 0, 1, i, j].sum())
            ov_t = float(sums[:, 1, 0, i, j].sum())
            mm_t = float(sums[:, 1, 1, i, j].sum())
            m = adaptive.pair_metrics(p, result, i, j)
            ptp_a = float(np.ptp(result.predictions[:, 0, i, j]))
            ptp_t = float(np.ptp(result.predictions[:, 1, i, j]))
            adj_a = float(m["adjusted"]) if m.get("adjusted") not in (None, "NA") else None
            adj_t = float(m["adjusted_tv"]) if m.get("adjusted_tv") not in (None, "NA") else None
            rs_code = int(result.reason[(i, j)])
            rs_name = adaptive.REASONS[rs_code]

            rs = {
                "raw_ov_all": int(round(ov_a)),
                "raw_mm_rate_all": round(mm_a / ov_a, 5) if ov_a > 0 else "",
                "raw_ov_tv": int(round(ov_t)),
                "raw_mm_rate_tv": round(mm_t / ov_t, 5) if ov_t > 0 else "",
                "bg_all": round(float(m["background"]), 5) if m.get("background") not in (None, "NA") else "",
                "bg_tv": round(float(m["background_tv"]), 5) if m.get("background_tv") not in (None, "NA") else "",
                "bg_ptp_all": round(ptp_a, 5),
                "bg_ptp_tv": round(ptp_t, 5),
                "adj_ratio_all": round(adj_a, 5) if adj_a is not None else "",
                "adj_ratio_tv": round(adj_t, 5) if adj_t is not None else "",
                "z_all": round(float(m["z"]), 3) if m.get("z") not in (None, "NA") else "",
                "z_tv": round(float(m["z_tv"]), 3) if m.get("z_tv") not in (None, "NA") else "",
                "fit_reason": rs_name,
                "screen_status": m.get("status", ""),
            }
            raw_stats[(id1, id2)] = rs

            cat = r["queue_category"]
            reasons = []
            if args.scope == "trackb43":
                reasons.append("trackb_all")
            if cat.startswith("CALIB_"):
                reasons.append("calib_ctrl")
            if cat in ("AADR_UNSEEN_EXPLICIT_PC", "AADR_GENERIC_1D", "AADR_LABELED_SIBLING"):
                reasons.append("aadr_1d")
            if adj_a is not None and adj_a <= args.close_ratio_max:
                reasons.append("adj_all_le_thr")
            if adj_t is not None and adj_t <= args.close_ratio_max:
                reasons.append("adj_tv_le_thr")
            if rs_code != 0:
                reasons.append(f"fit_hold_{rs_name}")

            nominated = int(bool(reasons))
            if nominated:
                nominated_pairs.append((a, b))
                nom_reason_map[(a, b)] = ";".join(reasons)

            metrics_rows.append(dict(
                pair_a=a, pair_b=b, queue_category=cat,
                panel_a=r["panel_a"], panel_b=r["panel_b"],
                site_a=r["site_a"], same_site=r["same_site"],
                sex_pair=r["sex_pair"], y_compat=r["y_compat"], mt_compat=r["mt_compat"],
                aadr_1d_labels=r["aadr_1d_labels"],
                nominated_for_fdr=nominated,
                nomination_reason=";".join(reasons),
                **rs,
            ))

        args.out_dir.mkdir(parents=True, exist_ok=True)
        write_tsv(args.out_dir / f"phase2_{args.scope}_all_metrics.tsv", metrics_rows)
        if missing_rows:
            write_tsv(args.out_dir / f"phase2_{args.scope}_unmapped.tsv", missing_rows)

        pair_idx_list = fdr.requested(p, sorted(nominated_pairs))
        valid = [pair for pair in pair_idx_list if result.reason[pair] == 0]
        print(
            f"[{time.monotonic()-t0:.1f}s] Nominated {len(pair_idx_list)}/{len(scope_rows)} pairs for first_degree_review "
            f"(valid={len(valid)}, holds={Counter(adaptive.REASONS[int(result.reason[pair])] for pair in pair_idx_list if result.reason[pair] != 0)})",
            flush=True,
        )

        tr = time.monotonic()
        if valid:
            with TemporaryDirectory() as rtmp:
                data, _ = regional.regional_fit(
                    p, sums, result, regional.compiler(rtmp),
                    pairs=valid, batch_size=args.pair_batch_size, counter=device,
                )
        else:
            data = None
        print(f"[{time.monotonic()-t0:.1f}s] Regional correction ready in {time.monotonic()-tr:.1f}s", flush=True)

    del sums

    regions = fdr.masks(p, args.roh)
    grid = model.grid(p)
    has_roh = args.roh is not None

    sum_by_pair: dict[tuple[str, str, str], dict[str, dict]] = defaultdict(dict)
    sens_map: dict[tuple[str, str, str, str, str], float] = {}
    chr_map: dict[tuple[str, str, str, str], list[tuple[int, float]]] = defaultdict(list)
    prof_acc: dict[tuple[str, str, str, str], list] = defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0, 0])

    def write(name: str, row: dict) -> None:
        ana = row.get("analysis", "")
        if ana not in ("original", "masked"):
            return
        if name == "summary":
            sum_by_pair[(row["id1"], row["id2"], ana)][row["mode"]] = row
        elif name == "sensitivity":
            if row["setting"] in ("low", "high", "error1", "error2"):
                sens_map[(row["id1"], row["id2"], ana, row["mode"], row["setting"])] = float(row["delta"])
        elif name == "chromosomes":
            chr_map[(row["id1"], row["id2"], ana, row["mode"])].append((int(row["chrom"]), float(row["delta"])))
        elif name == "profile" and row["evidence"] == "observed":
            acc = prof_acc[(row["id1"], row["id2"], ana, row["mode"])]
            p0, p1, p2 = float(row["p0"]), float(row["p1"]), float(row["p2"])
            acc[0] += 1
            acc[1] += p0
            acc[2] += p1
            acc[3] += p2
            if p0 > 0.5:
                acc[4] += 1
            if p2 > 0.5:
                acc[5] += 1

    th = time.monotonic()
    with TemporaryDirectory() as htmp:
        engines = segment.compile_hmm(htmp), stability.compile_priority(htmp), model.compile_model(htmp)
        backgrounds = {}
        if valid:
            calls, _, _ = adaptive.inspect_pairs(p, result, htmp, valid)
            for k, (pair, call) in enumerate(zip(valid, calls)):
                if call["call"] != "check_identity":
                    backgrounds[pair] = fdr.regional_background(p, result, data, engines[0], k, pair)
                else:
                    a, b = p.rows[pair[0]]["genetic_id"], p.rows[pair[1]]["genetic_id"]
                    raw_stats[(a, b)]["screen_status"] = "check_identity"
        for k, pair in enumerate(pair_idx_list, 1):
            row = adaptive.pair_metrics(p, result, *pair)
            fdr.review_pair(write, p, pair, row, engines, grid, regions, has_roh, backgrounds.get(pair))
            if k % 250 == 0 or k == len(pair_idx_list):
                print(f"  [{time.monotonic()-t0:.1f}s] reviewed {k}/{len(pair_idx_list)} pairs", flush=True)
    print(f"[{time.monotonic()-t0:.1f}s] First-degree HMM review finished in {time.monotonic()-th:.1f}s", flush=True)

    def agg_mode(id1: str, id2: str, ana: str, mode: str, srow: dict | None, pfx: str = "") -> dict:
        if not srow:
            status = "no_roh_intervals" if ana == "masked" else "missing"
            srow = {}
        else:
            status = srow.get("status", "missing")
        if status != "conditional":
            return {
                f"{pfx}{mode}_status": status, f"{pfx}{mode}_markers": srow.get("markers", ""),
                f"{pfx}{mode}_delta": "", f"{pfx}{mode}_favored": "", f"{pfx}{mode}_strength": "",
                f"{pfx}{mode}_low_delta": "", f"{pfx}{mode}_high_delta": "",
                f"{pfx}{mode}_err1_delta": "", f"{pfx}{mode}_err2_delta": "",
                f"{pfx}{mode}_loco_min": "", f"{pfx}{mode}_loco_max": "",
                f"{pfx}{mode}_draws_pc": "", f"{pfx}{mode}_draws_sib": "",
                f"{pfx}{mode}_draw_min": "", f"{pfx}{mode}_draw_max": "",
                f"{pfx}{mode}_mean_p0": "", f"{pfx}{mode}_mean_p1": "", f"{pfx}{mode}_mean_p2": "",
                f"{pfx}{mode}_frac_p0_gt50": "", f"{pfx}{mode}_frac_p2_gt50": "",
                f"{pfx}{mode}_n_chr_sib_gt23": "", f"{pfx}{mode}_max_chr_delta": "",
            }
        acc = prof_acc[(id1, id2, ana, mode)]
        nbin = max(acc[0], 1)
        chrs = chr_map[(id1, id2, ana, mode)]
        return {
            f"{pfx}{mode}_status": status,
            f"{pfx}{mode}_markers": srow["markers"],
            f"{pfx}{mode}_delta": round(float(srow["delta"]), 3),
            f"{pfx}{mode}_favored": srow["favored"],
            f"{pfx}{mode}_strength": srow["strength"],
            f"{pfx}{mode}_low_delta": round(sens_map.get((id1, id2, ana, mode, "low"), 0.0), 3),
            f"{pfx}{mode}_high_delta": round(sens_map.get((id1, id2, ana, mode, "high"), 0.0), 3),
            f"{pfx}{mode}_err1_delta": round(sens_map.get((id1, id2, ana, mode, "error1"), 0.0), 3),
            f"{pfx}{mode}_err2_delta": round(sens_map.get((id1, id2, ana, mode, "error2"), 0.0), 3),
            f"{pfx}{mode}_loco_min": round(float(srow["loco_min"]), 3),
            f"{pfx}{mode}_loco_max": round(float(srow["loco_max"]), 3),
            f"{pfx}{mode}_draws_pc": srow["draws_pc"],
            f"{pfx}{mode}_draws_sib": srow["draws_sib"],
            f"{pfx}{mode}_draw_min": round(float(srow["draw_min"]), 3),
            f"{pfx}{mode}_draw_max": round(float(srow["draw_max"]), 3),
            f"{pfx}{mode}_mean_p0": round(acc[1] / nbin, 4),
            f"{pfx}{mode}_mean_p1": round(acc[2] / nbin, 4),
            f"{pfx}{mode}_mean_p2": round(acc[3] / nbin, 4),
            f"{pfx}{mode}_frac_p0_gt50": round(acc[4] / nbin, 4),
            f"{pfx}{mode}_frac_p2_gt50": round(acc[5] / nbin, 4),
            f"{pfx}{mode}_n_chr_sib_gt23": sum(1 for _, d in chrs if d > 2.3),
            f"{pfx}{mode}_max_chr_delta": round(max((d for _, d in chrs), default=0.0), 3),
        }

    out_rows = []
    for a, b in sorted(nominated_pairs):
        r = qrow_by_pair[(a, b)]
        ia, ib = idx[a], idx[b]
        id1, id2 = (a, b) if ia < ib else (b, a)
        rs = raw_stats[(id1, id2)]
        sa = sum_by_pair[(id1, id2, "original")].get("all")
        st = sum_by_pair[(id1, id2, "original")].get("tv")
        row_out = {
            "pair_a": a, "pair_b": b,
            "queue_category": r["queue_category"],
            "nomination_reason": nom_reason_map[(a, b)],
            "panel_scope": args.scope,
            "panel_n": len(p.rows),
            "panel_a": r["panel_a"], "panel_b": r["panel_b"],
            "site_a": r["site_a"], "site_b": r["site_b"], "same_site": r["same_site"],
            "country_a": r["country_a"], "pub_a": r["pub_a"],
            "sex_a": r["sex_a"], "sex_b": r["sex_b"], "sex_pair": r["sex_pair"],
            "y_compat": r["y_compat"], "mt_compat": r["mt_compat"],
            "aadr_1d_labels": r["aadr_1d_labels"],
            **rs,
            **agg_mode(id1, id2, "original", "all", sa),
            **agg_mode(id1, id2, "original", "tv", st),
        }
        row_out["autosomal_verdict"] = classify_verdict(row_out)
        if has_roh:
            msa = sum_by_pair[(id1, id2, "masked")].get("all")
            mst = sum_by_pair[(id1, id2, "masked")].get("tv")
            row_out.update(agg_mode(id1, id2, "masked", "all", msa, pfx="masked_"))
            row_out.update(agg_mode(id1, id2, "masked", "tv", mst, pfx="masked_"))
            row_out["masked_verdict"] = classify_verdict(row_out, prefix="masked_") if (msa and mst) else "NO_ROH_MASK"
        out_rows.append(row_out)

    out_path = args.out_dir / f"phase2_{args.scope}_first_degree.tsv"
    write_tsv(out_path, out_rows)
    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(out_rows)} rows to {out_path}", flush=True)
    for cat in sorted({r["queue_category"] for r in out_rows}):
        cnts = Counter(r["autosomal_verdict"] for r in out_rows if r["queue_category"] == cat)
        print(f"  [{cat}] {dict(cnts)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
