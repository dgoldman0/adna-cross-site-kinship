#!/usr/bin/env python3
"""Study 66 Phase 2A — Full-Panel Global Autosomal First-Degree Audit (`adaptive_kinship 0.4.0`).

Runs `adaptive_kinship.first_degree_review` on the full 13,706-profile public 41-panel
bundle with no panel-membership slicing, scoring all 452 audited AADR parent-child pairs
plus 24 known full-sibling controls (476 pairs total). Supports optional `--moments` and
`--fit-cache` reuse and optional verification against an official `adaptive-kinship
first-degree` CLI `summary.tsv`.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np


def select_nominations(
    panel_id_set: set[str],
    audit_tsv: Path,
    profiles_tsv: Path,
) -> tuple[dict[tuple[str, str], tuple[str, str]], dict[str, dict[str, str]]]:
    with audit_tsv.open(encoding="utf-8", newline="") as f:
        aud_rows = list(csv.DictReader(f, delimiter="\t"))
    pc_pairs: dict[tuple[str, str], tuple[str, str]] = {}
    for r in aud_rows:
        pair = tuple(sorted((r["pair_a"], r["pair_b"])))
        pc_pairs[pair] = ("audited_pc", r["audit_bucket"])

    with profiles_tsv.open(encoding="utf-8", newline="") as f:
        profs = {r["genetic_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    m2g: dict[str, list[str]] = defaultdict(list)
    for gid, r in profs.items():
        m2g[r["master_id"]].append(gid)
        m2g[gid].append(gid)

    sib_controls: dict[tuple[str, str], tuple[str, str]] = {}
    site_sib_count: Counter[str] = Counter()
    for gid, r in profs.items():
        if gid not in panel_id_set:
            continue
        fam = r.get("family_raw", "")
        if not fam or fam in ("..", "n/a"):
            continue
        for tok in fam.split(","):
            parts = tok.strip().split(":")
            if len(parts) < 3:
                continue
            rel = parts[0].strip()
            if not (rel.startswith("1.0d") and any(w in rel for w in ("brothers", "sisters", "siblings"))):
                continue
            a_cands, b_cands = m2g.get(parts[1].strip(), []), m2g.get(parts[2].strip(), [])
            if not a_cands or not b_cands:
                continue
            a, b = a_cands[0], b_cands[0]
            if a == b or a not in panel_id_set or b not in panel_id_set:
                continue
            pair = tuple(sorted((a, b)))
            if pair in pc_pairs or pair in sib_controls:
                continue
            site = r.get("site", "")
            if site_sib_count[site] >= 3:
                continue
            sib_controls[pair] = ("sibling_control", rel)
            site_sib_count[site] += 1
            if len(sib_controls) >= 24:
                break
        if len(sib_controls) >= 24:
            break

    all_pair_meta = dict(pc_pairs)
    all_pair_meta.update(sib_controls)
    return all_pair_meta, profs


def classify_verdict(row_out: dict) -> str:
    st_a, st_t = row_out["all_status"], row_out["tv_status"]
    if st_a != "conditional" or st_t != "conditional":
        return f"NON_CONDITIONAL({st_a}/{st_t})"
    da, dt = float(row_out["all_delta"]), float(row_out["tv_delta"])
    dha, dht = float(row_out["all_high_delta"]), float(row_out["tv_high_delta"])
    dea, det = float(row_out["all_err2_delta"]), float(row_out["tv_err2_delta"])
    p2a, p2t = float(row_out["all_mean_p2"]), float(row_out["tv_mean_p2"])
    bg = float(row_out["bg_all"]) if row_out["bg_all"] != "" else 1.0
    max_chr_t = float(row_out["tv_max_chr_delta"])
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


def verify_against_cli_summary(sum_by_pair: dict, cli_summary_tsv: Path) -> None:
    cli_map: dict[tuple[str, str, str], dict] = {}
    with cli_summary_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["analysis"] == "original":
                cli_map[(r["id1"], r["id2"], r["mode"])] = r
    checked = 0
    for (id1, id2), modes in sum_by_pair.items():
        for mode, row in modes.items():
            key = (id1, id2, mode)
            if key not in cli_map:
                raise AssertionError(f"Missing CLI summary row for {key}")
            c = cli_map[key]
            assert row["status"] == c["status"], f"Status mismatch for {key}: {row['status']} vs {c['status']}"
            if row["status"] == "conditional":
                assert int(row["markers"]) == int(c["markers"]), f"Markers mismatch for {key}"
                assert abs(float(row["delta"]) - float(c["delta"])) <= 1e-6, (
                    f"Delta mismatch for {key}: {row['delta']} vs {c['delta']}"
                )
                assert row["favored"] == c["favored"], f"Favored mismatch for {key}"
                assert int(row["draws_pc"]) == int(c["draws_pc"]), f"draws_pc mismatch for {key}"
                assert int(row["draws_sib"]) == int(c["draws_sib"]), f"draws_sib mismatch for {key}"
            checked += 1
    assert checked == len(cli_map), f"Checked {checked} rows vs {len(cli_map)} in CLI summary"
    print(f"CLI cross-check PASSED: exact match across all {checked} (pair, mode) rows vs {cli_summary_tsv.name}", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--audit-tsv", required=True, type=Path)
    ap.add_argument("--profiles-tsv", required=True, type=Path)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--moments", type=Path, default=None)
    ap.add_argument("--fit-cache", type=Path, default=None)
    ap.add_argument("--roh", type=Path, default=None)
    ap.add_argument("--count-backend", default="rocm", choices=("numpy", "cuda", "rocm"))
    ap.add_argument("--gpu-memory-mib", type=int, default=512)
    ap.add_argument("--pair-batch-size", type=int, default=65536)
    ap.add_argument("--verify-cli-summary", type=Path, default=None)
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
    print(f"[0.0s] adaptive_kinship {__version__} ({IMPLEMENTATION[:12]}...)", flush=True)
    p = panels.load_panel(args.bundle / "panel.tsv", args.bundle / "panel.npz", args.bundle / "markers.snp")
    idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    print(f"[{time.monotonic()-t0:.1f}s] Loaded full global panel: N={len(p.rows)}, sites={len(p.hs)}, tv={int(p.tv.sum())}", flush=True)

    all_pair_meta, profs = select_nominations(set(idx), args.audit_tsv, args.profiles_tsv)
    pair_idx_list = fdr.requested(p, sorted(all_pair_meta))
    regions = fdr.masks(p, args.roh)
    grid = model.grid(p)
    print(
        f"[{time.monotonic()-t0:.1f}s] Nominated {len(pair_idx_list)} pairs "
        f"({sum(1 for v in all_pair_meta.values() if v[0] == 'audited_pc')} audited_pc + "
        f"{sum(1 for v in all_pair_meta.values() if v[0] == 'sibling_control')} sibling_control)",
        flush=True,
    )

    with gpu.counter(args.count_backend, args.gpu_memory_mib) as device:
        tm = time.monotonic()
        sums = panels.moments(p, args.moments, counter=device)
        print(f"[{time.monotonic()-t0:.1f}s] Moments ready in {time.monotonic()-tm:.1f}s", flush=True)

        tf = time.monotonic()
        result = adaptive.cross_fit(sums, cache=args.fit_cache, panel_key=p.fingerprint())
        adaptive.apply_quality(result, p.rows)
        print(
            f"[{time.monotonic()-t0:.1f}s] Global cross_fit ready in {time.monotonic()-tf:.1f}s "
            f"(leaves={[q['leaves'] for q in result.quality[::2]]})",
            flush=True,
        )

        valid = [pair for pair in pair_idx_list if result.reason[pair] == 0]
        print(
            f"[{time.monotonic()-t0:.1f}s] Scorable pairs: {len(valid)}/{len(pair_idx_list)} "
            f"(holds={Counter(adaptive.REASONS[int(result.reason[pair])] for pair in pair_idx_list if result.reason[pair] != 0)})",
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

    raw_stats: dict[tuple[str, str], dict] = {}
    for i, j in pair_idx_list:
        a, b = p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]
        ov_a = float(sums[:, 0, 0, i, j].sum())
        mm_a = float(sums[:, 0, 1, i, j].sum())
        ov_t = float(sums[:, 1, 0, i, j].sum())
        mm_t = float(sums[:, 1, 1, i, j].sum())
        m = adaptive.pair_metrics(p, result, i, j)
        ptp_a = float(np.ptp(result.predictions[:, 0, i, j]))
        ptp_t = float(np.ptp(result.predictions[:, 1, i, j]))
        raw_stats[(a, b)] = {
            "raw_ov_all": int(round(ov_a)),
            "raw_mm_rate_all": round(mm_a / ov_a, 5) if ov_a > 0 else "",
            "raw_ov_tv": int(round(ov_t)),
            "raw_mm_rate_tv": round(mm_t / ov_t, 5) if ov_t > 0 else "",
            "bg_all": round(float(m["background"]), 5) if m.get("background") not in (None, "NA") else "",
            "bg_tv": round(float(m["background_tv"]), 5) if m.get("background_tv") not in (None, "NA") else "",
            "bg_ptp_all": round(ptp_a, 5),
            "bg_ptp_tv": round(ptp_t, 5),
            "adj_ratio_all": round(float(m["adjusted"]), 5) if m.get("adjusted") not in (None, "NA") else "",
            "adj_ratio_tv": round(float(m["adjusted_tv"]), 5) if m.get("adjusted_tv") not in (None, "NA") else "",
            "z_all": round(float(m["z"]), 3) if m.get("z") not in (None, "NA") else "",
            "z_tv": round(float(m["z_tv"]), 3) if m.get("z_tv") not in (None, "NA") else "",
            "screen_status": m.get("status", ""),
        }
    del sums

    sum_by_pair: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    sens_map: dict[tuple[str, str, str, str], float] = {}
    chr_map: dict[tuple[str, str, str], list[tuple[int, float]]] = defaultdict(list)
    prof_acc: dict[tuple[str, str, str], list] = defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0, 0])

    def write(name: str, row: dict) -> None:
        if name == "summary" and row.get("analysis") == "original":
            sum_by_pair[(row["id1"], row["id2"])][row["mode"]] = row
        elif name == "sensitivity" and row.get("analysis") == "original":
            if row["setting"] in ("low", "high", "error1", "error2"):
                sens_map[(row["id1"], row["id2"], row["mode"], row["setting"])] = float(row["delta"])
        elif name == "chromosomes" and row.get("analysis") == "original":
            chr_map[(row["id1"], row["id2"], row["mode"])].append((int(row["chrom"]), float(row["delta"])))
        elif name == "profile" and row.get("analysis") == "original":
            if row["evidence"] == "observed":
                acc = prof_acc[(row["id1"], row["id2"], row["mode"])]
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
        for pair in pair_idx_list:
            row = adaptive.pair_metrics(p, result, *pair)
            fdr.review_pair(write, p, pair, row, engines, grid, regions, args.roh is not None, backgrounds.get(pair))
    print(f"[{time.monotonic()-t0:.1f}s] First-degree HMM review finished in {time.monotonic()-th:.1f}s", flush=True)

    if args.verify_cli_summary is not None:
        verify_against_cli_summary(sum_by_pair, args.verify_cli_summary)

    out_rows = []
    for a, b in sorted(all_pair_meta):
        kind, label = all_pair_meta[(a, b)]
        i, j = idx[a], idx[b]
        id1, id2 = (a, b) if i < j else (b, a)
        rs = raw_stats[(id1, id2)]
        sa = sum_by_pair[(id1, id2)].get("all", {})
        st = sum_by_pair[(id1, id2)].get("tv", {})

        def agg_mode(mode: str, srow: dict) -> dict:
            status = srow.get("status", "missing")
            if status != "conditional":
                return {
                    f"{mode}_status": status, f"{mode}_markers": srow.get("markers", ""),
                    f"{mode}_delta": "", f"{mode}_favored": "", f"{mode}_strength": "",
                    f"{mode}_low_delta": "", f"{mode}_high_delta": "",
                    f"{mode}_err1_delta": "", f"{mode}_err2_delta": "",
                    f"{mode}_loco_min": "", f"{mode}_loco_max": "",
                    f"{mode}_draws_pc": "", f"{mode}_draws_sib": "",
                    f"{mode}_draw_min": "", f"{mode}_draw_max": "",
                    f"{mode}_mean_p0": "", f"{mode}_mean_p1": "", f"{mode}_mean_p2": "",
                    f"{mode}_frac_p0_gt50": "", f"{mode}_frac_p2_gt50": "",
                    f"{mode}_n_chr_sib_gt23": "", f"{mode}_max_chr_delta": "",
                }
            acc = prof_acc[(id1, id2, mode)]
            nbin = max(acc[0], 1)
            chrs = chr_map[(id1, id2, mode)]
            return {
                f"{mode}_status": status,
                f"{mode}_markers": srow["markers"],
                f"{mode}_delta": round(float(srow["delta"]), 3),
                f"{mode}_favored": srow["favored"],
                f"{mode}_strength": srow["strength"],
                f"{mode}_low_delta": round(sens_map.get((id1, id2, mode, "low"), 0.0), 3),
                f"{mode}_high_delta": round(sens_map.get((id1, id2, mode, "high"), 0.0), 3),
                f"{mode}_err1_delta": round(sens_map.get((id1, id2, mode, "error1"), 0.0), 3),
                f"{mode}_err2_delta": round(sens_map.get((id1, id2, mode, "error2"), 0.0), 3),
                f"{mode}_loco_min": round(float(srow["loco_min"]), 3),
                f"{mode}_loco_max": round(float(srow["loco_max"]), 3),
                f"{mode}_draws_pc": srow["draws_pc"],
                f"{mode}_draws_sib": srow["draws_sib"],
                f"{mode}_draw_min": round(float(srow["draw_min"]), 3),
                f"{mode}_draw_max": round(float(srow["draw_max"]), 3),
                f"{mode}_mean_p0": round(acc[1] / nbin, 4),
                f"{mode}_mean_p1": round(acc[2] / nbin, 4),
                f"{mode}_mean_p2": round(acc[3] / nbin, 4),
                f"{mode}_frac_p0_gt50": round(acc[4] / nbin, 4),
                f"{mode}_frac_p2_gt50": round(acc[5] / nbin, 4),
                f"{mode}_n_chr_sib_gt23": sum(1 for _, d in chrs if d > 2.3),
                f"{mode}_max_chr_delta": round(max((d for _, d in chrs), default=0.0), 3),
            }

        row_out = {
            "pair_a": a, "pair_b": b,
            "pair_kind": kind, "audit_or_rel_label": label,
            "panel_scope": "global_41panel",
            "panel_n": len(p.rows),
            "site": profs.get(a, {}).get("site", ""),
            "primary_panel_a": profs.get(a, {}).get("primary_panel", ""),
            "primary_panel_b": profs.get(b, {}).get("primary_panel", ""),
            **rs,
            **agg_mode("all", sa),
            **agg_mode("tv", st),
        }
        row_out["autosomal_verdict"] = classify_verdict(row_out)
        out_rows.append(row_out)

    assert len(out_rows) == len(all_pair_meta), f"Scored {len(out_rows)} != {len(all_pair_meta)}"
    out_rows.sort(key=lambda r: (r["pair_kind"], r["pair_a"], r["pair_b"]))
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(out_rows)} rows to {args.out_tsv}", flush=True)
    print("Verdicts (audited_pc):", Counter(r["autosomal_verdict"] for r in out_rows if r["pair_kind"] == "audited_pc"))
    print("Verdicts (sibling_control):", Counter(r["autosomal_verdict"] for r in out_rows if r["pair_kind"] == "sibling_control"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
