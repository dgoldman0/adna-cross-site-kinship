#!/usr/bin/env python3
"""Part B3 of Study 53 (53_network_sweep_27panel):
Assemble tracked outputs/cross_panel_validated.tsv, outputs/cross_panel_tracts.tsv,
and outputs/bundle_inputs.tsv from the merged Stage-2 validation outputs.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage2-dir", type=Path, default=HERE / "work_stage2_merged")
    args = ap.parse_args()
    s2 = args.stage2_dir.resolve()

    known: dict[tuple[str, str], str] = {}
    for label, p in [
        ("Study51_sarmatian_wielbark_seam", ROOT / "51_poseidon_steppe_danube/sarmatian_wielbark/outputs/seam_bridges.tsv"),
        ("Study51_kazakh_elite_nomads_seam", ROOT / "51_poseidon_steppe_danube/kazakh_elite_nomads/outputs/seam_bridges.tsv"),
        ("Study49_22panel_sweep", ROOT / "49_network_sweep_22panel/outputs/cross_panel_validated.tsv"),
        ("Study48_steppe_altai_seam", ROOT / "48_steppe_altai/outputs/seam_bridges.tsv"),
    ]:
        if p.exists():
            with p.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    known.setdefault(tuple(sorted((r["a"], r["b"]))), label)

    triggers = {
        tuple(sorted((r["a"], r["b"]))): r
        for r in csv.DictReader((OUT / "cross_panel_triggers.tsv").open(encoding="utf-8"), delimiter="\t")
    }
    targets = {
        tuple(sorted((r["a"], r["b"]))): r["reason"]
        for r in csv.DictReader((s2 / "stage2_targets.tsv").open(encoding="utf-8"), delimiter="\t")
    }

    val_rows = []
    with (s2 / "validation_summary.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pk = tuple(sorted((r["a"], r["b"])))
            trig = triggers.get(pk, {})
            reason = targets.get(pk, "")
            prior = known.get(pk, "none")

            if prior != "none":
                if pk == tuple(sorted(("I19121.AG", "I33844.TW"))):
                    cls = "known_diachronic_uralic_haplotype"
                elif pk == tuple(sorted(("C4255.AG.SG", "SHI008"))):
                    cls = "known_steppe_localized_chr1_audit"
                else:
                    cls = "known_validated_cross_panel_bridge"
            elif "Bot17.SG" in pk:
                cls = "ancestry_polynesian_botocudo_0cm_ibd"
            elif any(x.startswith("Sumidouro") or x == "Yaghan890.SG" for x in pk):
                cls = "diachronic_drift_americas_0cm_ibd"
            elif "maghreb_canaries" in reason:
                cls = "diachronic_ancient_maghreb_0cm_ibd"
            else:
                cls = "unrelated_background_0cm_ibd"

            val_rows.append(dict(
                a=r["a"], b=r["b"],
                panels_a=trig.get("panels_a", ".."),
                panels_b=trig.get("panels_b", ".."),
                km=trig.get("km", ""),
                min_birth_gap_yr=trig.get("min_birth_gap_yr", ""),
                reason=reason,
                prior_record=prior,
                classification=cls,
                peers_selected=r["peers_selected"],
                ov_all=r["ov_all"],
                ov_tv=r["ov_tv"],
                n_tracts_4way=r["n_tracts_4way"],
                longest_4way_cm=r["longest_4way_cm"],
                total_4way_cm=r["total_4way_cm"],
                total_4way_12cm=r["total_4way_12cm"],
                zero_null_tracts_all=r["zero_null_tracts_all"],
                zero_null_tracts_tv=r["zero_null_tracts_tv"],
                genome_sub_median=r["genome_sub_median"],
                genome_sub_both6=r["genome_sub_both6"],
                common_4way_sub_both6=r["common_4way_sub_both6"],
                pm_all_total12=r["pm_all_total12"],
                pm_all_max=r["pm_all_max"],
                pm_tv_total12=r["pm_tv_total12"],
                pm_tv_max=r["pm_tv_max"],
                gk_all_sites=r["gk_all_sites"],
                gk_best_all=r["gk_best_all"],
                gk_llr_all=r["gk_llr_all"],
                gk_tv_sites=r["gk_tv_sites"],
                gk_best_tv=r["gk_best_tv"],
                gk_llr_tv=r["gk_llr_tv"],
                loco_all=r["loco_all"],
                loco_tv=r["loco_tv"],
            ))

    val_rows.sort(key=lambda r: (
        r["prior_record"] == "none",
        -float(r["total_4way_cm"]),
        -float(r["pm_tv_total12"]),
        -float(r["gk_llr_all"]),
        r["a"], r["b"],
    ))
    write_tsv(OUT / "cross_panel_validated.tsv", val_rows)

    tracts = list(csv.DictReader((s2 / "tracts.tsv").open(encoding="utf-8"), delimiter="\t"))
    tracts.sort(key=lambda r: (-float(r["length_cm"]), r["a"], r["b"], int(r["chrom"])))
    write_tsv(OUT / "cross_panel_tracts.tsv", tracts)

    # Save bundle + prescreen provenance summary
    b_rows = []
    for r in csv.DictReader((s2 / "merge_manifest.tsv").open(encoding="utf-8"), delimiter="\t"):
        b_rows.append(dict(source="merge_manifest", key=f"{r['kind']}:{r['bundle']}", value=f"rows={r['rows']} sha256={r['sha256']}"))
    for r in csv.DictReader((s2 / "prescreen_manifest.tsv").open(encoding="utf-8"), delimiter="\t"):
        b_rows.append(dict(source="prescreen_manifest", key=r["key"], value=r["value"]))
    write_tsv(OUT / "bundle_inputs.tsv", b_rows, ["source", "key", "value"])

    from collections import Counter
    cc = Counter(r["classification"] for r in val_rows)
    print(f"Finalized {len(val_rows)} validated rows, {len(tracts)} 4-way tracts: {dict(cc)}")


if __name__ == "__main__":
    main()
