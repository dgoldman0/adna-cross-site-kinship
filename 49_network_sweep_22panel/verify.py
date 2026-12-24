#!/usr/bin/env python3
"""Standalone regression and provenance verifier for Study 49 (49_network_sweep_22panel)."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

RELEASE = "d9ddd37cd2a9c5d9e5466706c9f0d8bbc1c789629c45fbaa80bf65ef146f8d9c"


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, help="Optional path to genetic-networks repo to verify input SHA-256s")
    args = ap.parse_args()

    # 1. Registry inputs and release pin
    reg_in = load_tsv(OUT / "registry_inputs.tsv")
    require(len(reg_in) == 5, f"Expected 5 registry inputs, got {len(reg_in)}")
    if args.registry is not None:
        rel_dir = args.registry / "releases" / RELEASE
        for r in reg_in:
            p = rel_dir / r["input_id"]
            require(p.exists(), f"Missing registry file {p}")
            require(file_sha256(p) == r["sha256"], f"SHA-256 mismatch on {r['input_id']}")

    aadr_in = load_tsv(OUT / "aadr_inputs.tsv")
    require(len(aadr_in) == 4, f"Expected 4 AADR inputs, got {len(aadr_in)}")

    # 2. Graph summary & lineage sweep counts
    gs = load_tsv(OUT / "graph_summary.tsv")[0]
    require(gs["release"] == RELEASE, "Release mismatch in graph_summary.tsv")
    require(int(gs["panels"]) == 22, "Expected 22 panels")
    require(int(gs["historical_people"]) == 6463, "Expected 6463 historical people")
    require(int(gs["historical_roots"]) == 6163, "Expected 6163 roots")
    require(int(gs["linked_pairs"]) == 2152 and int(gs["measured_segments"]) == 4755, "Unexpected link counts")
    require(int(gs["reviewed_holds"]) == 32, "Expected 32 reviewed holds")
    require(int(gs["projected_Y_people"]) == 2258 and int(gs["projected_mt_people"]) == 3730, "Unexpected projection counts")
    require(int(gs["xpanel_180yr_exact_Y"]) == 1955 and int(gs["xpanel_180yr_exact_mt"]) == 3820, "Unexpected exact lineage counts")
    require(int(gs["xpanel_180yr_dual_exact"]) == 12, "Expected 12 dual-exact lineage pairs")

    lin_rows = load_tsv(OUT / "lineage_exact_180yr.tsv")
    require(len(lin_rows) == 5775, f"Expected 5775 exact lineage rows, got {len(lin_rows)}")
    require(all("oof_ratio_all" in r for r in lin_rows), "Missing autosomal reconciliation columns on lineage_exact_180yr.tsv")
    c2031_rows = [r for r in lin_rows if {r["a"], r["b"]} == {"C2031.AG", "M15-1.SG"}]
    require(len(c2031_rows) == 2 and all(r["dual_exact_y_mt"] == "1" for r in c2031_rows), "Missing dual-exact C2031 x M15-1")

    # 3. Cross-panel duplicate guard & built-in calibration
    dups = load_tsv(OUT / "cross_panel_identity.tsv")
    require(len(dups) == 0, f"Expected 0 cross-panel duplicate flags, got {len(dups)}")
    centers = load_tsv(OUT / "identity_centers.tsv")
    require(len(centers) == 22, f"Expected 22 chromosome centers, got {len(centers)}")

    cal = load_tsv(OUT / "control_calibration.tsv")[0]
    require(int(cal["aadr_people"]) == 6273 and int(cal["total_pairs"]) == 19672128, "Unexpected AADR matrix dimensions")
    require(int(cal["within_panel_links_scorable"]) == 2115, "Unexpected scorable link count")
    require(int(cal["recovered_r96_z5_ztv25"]) >= 2020 and int(cal["recovered_r97_z4_ztv20"]) >= 2030, "Control calibration regression")

    # 4. Triggers & Stage-2 nearest-30-peer validation
    trigs = load_tsv(OUT / "cross_panel_triggers.tsv")
    require(len(trigs) == 252, f"Expected 252 triggers, got {len(trigs)}")
    val = load_tsv(OUT / "cross_panel_validated.tsv")
    require(len(val) == 51, f"Expected 51 Stage-2 validated rows, got {len(val)}")
    by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in val}

    # Check the 3 iron_age_kazakhstan x steppe_altai seam bridges
    for pk, min_zn, min_gktv in (
        (("BRE025.AG", "I0563.AG"), 15, 70.0),
        (("BRE024.AG", "I0562.AG"), 10, 75.0),
        (("BSB002.AG", "MJ-56.SG"), 6, 50.0),
    ):
        r = by_pair[pk]
        require(r["involves_new_panel"] == "1", f"Expected involves_new_panel=1 for {pk}")
        require(int(r["zero_null_tracts"]) >= min_zn and float(r["gk_tv_llr"]) >= min_gktv, f"Regression on {pk}")
        require(r["loco_all_same"] == "22" and r["loco_tv_same"] == "22", f"LOCO regression on {pk}")

    # Check diachronic Uralic ancestral haplotype bridge I19121 x I33844
    ur = by_pair[("I19121.AG", "I33844.TW")]
    require(float(ur["pm_all_c10_total12"]) >= 70.0 and float(ur["pm_tv_c6_total12"]) >= 70.0 and int(ur["zero_null_tracts"]) >= 1,
            "Unexpected Uralic I19121 x I33844 result")

    # Check zero cross-panel biological links for SB604.SG, maghreb_canaries, nubia_kulubnarti
    sb_val = [r for r in val if "SB604.SG" in (r["a"], r["b"])]
    require(all(int(r["zero_null_tracts"]) == 0 and float(r["common_4way_longest_cm"]) == 0.0 for r in sb_val),
            "Unexpected SB604.SG biological hit")
    mc_nk_val = [r for r in val if any(p in (r["panels_a"] + "," + r["panels_b"]) for p in ("maghreb_canaries", "nubia_kulubnarti"))]
    require(all(int(r["zero_null_tracts"]) == 0 and float(r["common_4way_longest_cm"]) == 0.0 for r in mc_nk_val),
            "Unexpected maghreb_canaries / nubia_kulubnarti biological hit")

    # Check Study 46 Steppe bridges replicate cleanly
    c2042 = by_pair[("C2042.AG", "I6263.AG")]
    require(float(c2042["gk_tv_llr"]) >= 25.0 and int(c2042["zero_null_tracts"]) >= 5 and c2042["loco_tv_same"] == "22",
            "Regression on Study 46 C2042 x I6263")
    akb = by_pair[("AKB001.AG", "C4255.AG.SG")]
    require(float(akb["common_4way_longest_cm"]) >= 20.0 and float(akb["gk_tv_llr"]) >= 15.0 and akb["loco_tv_same"] == "22",
            "Regression on Study 46 AKB001 x C4255")

    # Check companion tables & figures
    sb_top = load_tsv(OUT / "sb604_top_cross_panel.tsv")
    require(len(sb_top) >= 15 and sb_top[0]["b"] == "LP123_8.TW", "Unexpected sb604_top_cross_panel.tsv")
    require(len(load_tsv(OUT / "cross_panel_tracts.tsv")) == 563, "Unexpected tract count")
    require(len(load_tsv(OUT / "cross_panel_trios.tsv")) == 36, "Unexpected trio count")
    for ext in ("png", "pdf"):
        fp = FIG / f"study49_network_sweep_22panel.{ext}"
        require(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print(
        f"Study 49 PASS: release={RELEASE[:8]} (22 panels, 6,463 people, 19.67M AADR pairs, "
        f"0 cross-panel dups, {cal['recovered_r96_z5_ztv25']}/{cal['within_panel_links_scorable']} controls, "
        f"51 Stage-2 leads verified)."
    )


if __name__ == "__main__":
    main()
