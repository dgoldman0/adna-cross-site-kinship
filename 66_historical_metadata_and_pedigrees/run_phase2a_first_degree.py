#!/usr/bin/env python3
"""Study 66 Phase 2A — Macro-Regional Autosomal First-Degree Audit (`adaptive_kinship 0.3.0` ROCm).

Slices the 13,706-profile public 41-panel bundle into 9 ancestry-matched macro-regions
(N = 262..2,850 per slice; <=7 GiB RAM and ~5-45 s each on ROCm), keeping every pair
inside its natural regional background while avoiding O(N^2) global hierarchy-learning cost.
Scores all 452 audited parent-child pairs plus 24 known full-sibling controls and writes
one unified per-pair summary TSV (`phase2a_first_degree_results.tsv`).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np

# Ordered macro-regional slices (each <= ~2,900 profiles)
MACRO_REGIONS: list[tuple[str, set[str]]] = [
    (
        "carpathian_steppe_ea",
        {
            "carpathian_migration", "jewish", "steppe_altai",
            "east_asia_plains_ne_jp_kr", "xiongnu_mongolia", "xinjiang",
            "iron_age_kazakhstan", "kazakh_elite_nomads", "dulan",
        },
    ),
    (
        "siberia_east_asia",
        {"siberia_far_east", "east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "xiongnu_mongolia"},
    ),
    (
        "central_europe_steppe_ba",
        {"central_europe_steppe_ba", "central_europe_neolithic_ca", "pontic_volga_steppe_ba", "sarmatian_wielbark"},
    ),
    (
        "nw_europe_viking",
        {"medieval_nw_europe", "iron_age_nw_europe", "viking_scandinavia", "jewish"},
    ),
    (
        "mediterranean_ne_caucasus",
        {
            "roman_italy", "punic_greek_med", "aegean_anatolia_ba", "middle_east",
            "lake_sevan", "medieval_mediterranean", "roman_anatolia", "roman_balkans",
            "south_caucasus", "roman_iberia", "mediterranean", "jewish",
        },
    ),
    ("americas", {"americas"}),
    ("south_asia_bmac", {"south_asia_himalayas", "central_asia_bmac_steppe"}),
    ("pacific_oceania", {"pacific", "oceania_isea", "oceania_australia_ext", "mainland_se_asia"}),
    ("africa_swahili", {"swahili_coast", "sub_saharan_africa", "nubia_kulubnarti", "maghreb_canaries"}),
]

# Preferred macro-region by primary_panel
PRIMARY_TO_REGION = {
    "carpathian_migration": "carpathian_steppe_ea",
    "jewish": "carpathian_steppe_ea",
    "steppe_altai": "carpathian_steppe_ea",
    "xiongnu_mongolia": "carpathian_steppe_ea",
    "xinjiang": "carpathian_steppe_ea",
    "iron_age_kazakhstan": "carpathian_steppe_ea",
    "kazakh_elite_nomads": "carpathian_steppe_ea",
    "dulan": "carpathian_steppe_ea",
    "siberia_far_east": "siberia_east_asia",
    "east_asia_tibet_sw": "siberia_east_asia",
    "east_asia_plains_ne_jp_kr": "siberia_east_asia",
    "central_europe_steppe_ba": "central_europe_steppe_ba",
    "central_europe_neolithic_ca": "central_europe_steppe_ba",
    "pontic_volga_steppe_ba": "central_europe_steppe_ba",
    "sarmatian_wielbark": "central_europe_steppe_ba",
    "medieval_nw_europe": "nw_europe_viking",
    "iron_age_nw_europe": "nw_europe_viking",
    "viking_scandinavia": "nw_europe_viking",
    "roman_italy": "mediterranean_ne_caucasus",
    "punic_greek_med": "mediterranean_ne_caucasus",
    "aegean_anatolia_ba": "mediterranean_ne_caucasus",
    "middle_east": "mediterranean_ne_caucasus",
    "lake_sevan": "mediterranean_ne_caucasus",
    "medieval_mediterranean": "mediterranean_ne_caucasus",
    "roman_anatolia": "mediterranean_ne_caucasus",
    "roman_balkans": "mediterranean_ne_caucasus",
    "south_caucasus": "mediterranean_ne_caucasus",
    "roman_iberia": "mediterranean_ne_caucasus",
    "mediterranean": "mediterranean_ne_caucasus",
    "americas": "americas",
    "south_asia_himalayas": "south_asia_bmac",
    "central_asia_bmac_steppe": "south_asia_bmac",
    "pacific": "pacific_oceania",
    "oceania_isea": "pacific_oceania",
    "oceania_australia_ext": "pacific_oceania",
    "mainland_se_asia": "pacific_oceania",
    "swahili_coast": "africa_swahili",
    "sub_saharan_africa": "africa_swahili",
    "nubia_kulubnarti": "africa_swahili",
    "maghreb_canaries": "africa_swahili",
}


def run_slice(
    reg_name: str,
    reg_panels: set[str],
    reg_pairs: list[tuple[str, str]],
    all_pair_meta: dict[tuple[str, str], tuple[str, str]],
    profs: dict[str, dict[str, str]],
    full_rows: list[dict[str, str]],
    fieldnames: list[str],
    full_gid: np.ndarray,
    full_mat: np.ndarray,
    snp_sha256,
    snp_path: Path,
    count_backend: str,
    gpu_memory_mib: int,
    t0: float,
) -> list[dict]:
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

    needed_ids = {x for pair in reg_pairs for x in pair}
    keep_idx = [
        i for i, r in enumerate(full_rows)
        if r["genetic_id"] in needed_ids or any(p in reg_panels for p in r["owning_panel"].split(","))
    ]
    sub_rows = [full_rows[i] for i in keep_idx]

    with TemporaryDirectory() as slice_tmp:
        stmp = Path(slice_tmp)
        with (stmp / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(sub_rows)
        save_kw = {"genetic_id": full_gid[keep_idx], "packed_mat": full_mat[keep_idx]}
        if snp_sha256 is not None:
            save_kw["snp_sha256"] = snp_sha256
        np.savez(stmp / "panel.npz", **save_kw)

        ts = time.monotonic()
        p = panels.load_panel(stmp / "panel.tsv", stmp / "panel.npz", snp_path)
        idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        pair_idx_list = sorted((min(idx[a], idx[b]), max(idx[a], idx[b])) for a, b in reg_pairs)

        grid = model.grid(p)
        with gpu.counter(count_backend, gpu_memory_mib) as device:
            sums = panels.moments(p, cache=None, counter=device)
            result = adaptive.cross_fit(sums)
            adaptive.apply_quality(result, p.rows)
            valid = [pair for pair in pair_idx_list if result.reason[pair] == 0]
            if valid:
                with TemporaryDirectory() as rtmp:
                    data, _ = regional.regional_fit(
                        p, sums, result, regional.compiler(rtmp),
                        pairs=valid, batch_size=65536, counter=device,
                    )
            else:
                data = None

        raw_stats = {}
        for i, j in pair_idx_list:
            a, b = p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]
            ov_a = float(sums[:, 0, 0, i, j].sum())
            mm_a = float(sums[:, 0, 1, i, j].sum())
            ov_t = float(sums[:, 1, 0, i, j].sum())
            mm_t = float(sums[:, 1, 1, i, j].sum())
            m = adaptive.pair_metrics(p, result, i, j)
            raw_stats[(a, b)] = {
                "raw_ov_all": int(round(ov_a)),
                "raw_mm_rate_all": round(mm_a / ov_a, 5) if ov_a > 0 else "",
                "raw_ov_tv": int(round(ov_t)),
                "raw_mm_rate_tv": round(mm_t / ov_t, 5) if ov_t > 0 else "",
                "bg_all": round(float(m["background"]), 5) if m.get("background") not in (None, "NA") else "",
                "bg_tv": round(float(m["background_tv"]), 5) if m.get("background_tv") not in (None, "NA") else "",
                "adj_ratio_all": round(float(m["adjusted"]), 5) if m.get("adjusted") not in (None, "NA") else "",
                "adj_ratio_tv": round(float(m["adjusted_tv"]), 5) if m.get("adjusted_tv") not in (None, "NA") else "",
                "z_all": round(float(m["z"]), 3) if m.get("z") not in (None, "NA") else "",
                "z_tv": round(float(m["z_tv"]), 3) if m.get("z_tv") not in (None, "NA") else "",
                "screen_status": m.get("status", ""),
            }
        del sums

        # Run first_degree_review HMM into in-memory dicts (no huge profile.tsv disk churn)
        sum_by_pair = defaultdict(dict)
        sens_map = {}
        chr_map = defaultdict(list)
        prof_acc = defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0, 0])  # n, sum_p0, sum_p1, sum_p2, n_p0_gt50, n_p2_gt50

        def write(name: str, row: dict) -> None:
            if name == "summary":
                sum_by_pair[(row["id1"], row["id2"])][row["mode"]] = row
            elif name == "sensitivity":
                if row["setting"] in ("low", "high", "error1", "error2"):
                    sens_map[(row["id1"], row["id2"], row["mode"], row["setting"])] = float(row["delta"])
            elif name == "chromosomes":
                chr_map[(row["id1"], row["id2"], row["mode"])].append((int(row["chrom"]), float(row["delta"])))
            elif name == "profile":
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

        regions = {r["genetic_id"]: [] for r in p.rows}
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
                fdr.review_pair(write, p, pair, row, engines, grid, regions, False, backgrounds.get(pair))

        print(
            f"[{time.monotonic()-t0:.1f}s] Slice {reg_name:26s}: N={len(p.rows):4d}, "
            f"pairs={len(reg_pairs):3d} ({len(valid)} valid) in {time.monotonic()-ts:.1f}s",
            flush=True,
        )

        out_rows = []
        for a, b in sorted(reg_pairs):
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
                        f"{mode}_high_delta": "", f"{mode}_err2_delta": "",
                        f"{mode}_loco_min": "", f"{mode}_loco_max": "",
                        f"{mode}_draws_pc": "", f"{mode}_draws_sib": "",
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
                    f"{mode}_high_delta": round(sens_map.get((id1, id2, mode, "high"), 0.0), 3),
                    f"{mode}_err2_delta": round(sens_map.get((id1, id2, mode, "error2"), 0.0), 3),
                    f"{mode}_loco_min": round(float(srow["loco_min"]), 3),
                    f"{mode}_loco_max": round(float(srow["loco_max"]), 3),
                    f"{mode}_draws_pc": srow["draws_pc"],
                    f"{mode}_draws_sib": srow["draws_sib"],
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
                "macro_region": reg_name,
                "slice_n": len(p.rows),
                "site": profs.get(a, {}).get("site", ""),
                "primary_panel": profs.get(a, {}).get("primary_panel", ""),
                **rs,
                **agg_mode("all", sa),
                **agg_mode("tv", st),
            }
            st_a, st_t = row_out["all_status"], row_out["tv_status"]
            if st_a != "conditional" or st_t != "conditional":
                verdict = f"NON_CONDITIONAL({st_a}/{st_t})"
            else:
                da, dt = float(row_out["all_delta"]), float(row_out["tv_delta"])
                dha, dht = float(row_out["all_high_delta"]), float(row_out["tv_high_delta"])
                dea, det = float(row_out["all_err2_delta"]), float(row_out["tv_err2_delta"])
                p2a, p2t = float(row_out["all_mean_p2"]), float(row_out["tv_mean_p2"])
                bg = float(row_out["bg_all"]) if row_out["bg_all"] != "" else 1.0
                max_chr_t = float(row_out["tv_max_chr_delta"])
                if da < -2.3 and dt < -2.3:
                    verdict = "PC_SUPPORTED_STRONG_BOTH"
                elif dt < -2.3 and (da < 0 or dha < 0 or dea < 0):
                    verdict = "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE"
                elif da < 0 and dt < 0:
                    verdict = "PC_SUPPORTED_WEAK_BOTH"
                elif (dha < 0 or dea < 0) and (dht < 0 or det < 0) and p2a < 0.08 and max_chr_t < 10.0:
                    verdict = "PC_COMPATIBLE_UNDER_BG_COMPRESSION" if bg < 0.92 else "PC_COMPATIBLE_SENSITIVITY_FLIP"
                elif da > 10 and dt > 10 and p2a >= 0.10 and p2t >= 0.10:
                    verdict = "SIBLINGS_SUPPORTED_WITH_IBD2"
                elif da > 10 and dt > 10 and p2a < 0.10 and max_chr_t >= 10.0:
                    verdict = "NON_PC_HIGH_IBD0_NO_IBD2_DEG2_CANDIDATE"
                elif da > 2.3 or dt > 2.3:
                    verdict = "SIBLING_OR_ROH_REVIEW"
                else:
                    verdict = "AMBIGUOUS_WEAK"
            row_out["autosomal_verdict"] = verdict
            out_rows.append(row_out)
        return out_rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--audit-tsv", required=True, type=Path)
    ap.add_argument("--profiles-tsv", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--count-backend", default="rocm", choices=("numpy", "cuda", "rocm"))
    ap.add_argument("--gpu-memory-mib", type=int, default=512)
    args = ap.parse_args()

    t0 = time.monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    with (args.bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fieldnames = list(rd.fieldnames or [])
        full_rows = list(rd)
    panel_id_set = {r["genetic_id"] for r in full_rows}

    with args.audit_tsv.open(encoding="utf-8", newline="") as f:
        aud_rows = list(csv.DictReader(f, delimiter="\t"))
    pc_pairs = {}
    for r in aud_rows:
        pair = tuple(sorted((r["pair_a"], r["pair_b"])))
        pc_pairs[pair] = ("audited_pc", r["audit_bucket"])

    with args.profiles_tsv.open(encoding="utf-8", newline="") as f:
        profs = {r["genetic_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    m2g = defaultdict(list)
    for gid, r in profs.items():
        m2g[r["master_id"]].append(gid)
        m2g[gid].append(gid)

    sib_controls = {}
    site_sib_count = Counter()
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

    # Assign each pair to its preferred macro-region
    by_region: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for a, b in sorted(all_pair_meta):
        pa = profs.get(a, {}).get("primary_panel", "")
        pb = profs.get(b, {}).get("primary_panel", "")
        reg = PRIMARY_TO_REGION.get(pa) or PRIMARY_TO_REGION.get(pb) or "carpathian_steppe_ea"
        # If one endpoint is jewish and the other is a specific European/Med panel, follow the specific panel
        if pa == "jewish" and pb in PRIMARY_TO_REGION and pb != "jewish":
            reg = PRIMARY_TO_REGION[pb]
        by_region[reg].append((a, b))

    print(f"[{time.monotonic()-t0:.1f}s] Loading packed archive once for slicing...", flush=True)
    z = np.load(args.bundle / "panel.npz")
    full_gid = z["genetic_id"]
    full_mat = z["packed_mat"]
    snp_sha256 = z["snp_sha256"] if "snp_sha256" in z else None

    all_out = []
    for reg_name, reg_panels in MACRO_REGIONS:
        rpairs = by_region.get(reg_name, [])
        if not rpairs:
            continue
        all_out.extend(
            run_slice(
                reg_name, reg_panels, rpairs, all_pair_meta, profs,
                full_rows, fieldnames, full_gid, full_mat, snp_sha256,
                args.bundle / "markers.snp", args.count_backend, args.gpu_memory_mib, t0,
            )
        )

    assert len(all_out) == len(all_pair_meta), f"Scored {len(all_out)} != {len(all_pair_meta)}"
    all_out.sort(key=lambda r: (r["pair_kind"], r["pair_a"], r["pair_b"]))
    out_tsv = args.out_dir / "phase2a_first_degree_results.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_out[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(all_out)

    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(all_out)} rows to {out_tsv}", flush=True)
    print("Verdicts (audited_pc):", Counter(r["autosomal_verdict"] for r in all_out if r["pair_kind"] == "audited_pc"))
    print("Verdicts (sibling_control):", Counter(r["autosomal_verdict"] for r in all_out if r["pair_kind"] == "sibling_control"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
