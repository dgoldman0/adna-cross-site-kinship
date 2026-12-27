#!/usr/bin/env python3
"""Combine Study 66 Track B1 AADR Late Medieval/Early Modern Europe candidates
with passing Track B2 ENA BAM genotypes (BPDOM01.AG, win001.SG, win002.SG) in
Study 64's exact candidate/control-edge schema."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-candidates", type=Path, required=True)
    ap.add_argument("--aadr-fam", type=Path, required=True)
    ap.add_argument("--b2-manifest", type=Path, required=True)
    ap.add_argument("--b2-qc", type=Path, required=True)
    ap.add_argument("--out-candidates", type=Path, required=True)
    ap.add_argument("--out-fam", type=Path, required=True)
    ap.add_argument("--out-b2-excluded", type=Path, required=True)
    args = ap.parse_args()

    with args.aadr_candidates.open("r", encoding="utf-8", newline="") as f:
        aadr_cands = list(csv.DictReader(f, delimiter="\t"))
    for r in aadr_cands:
        r["source_dataset"] = "AADR_v66.p1"

    manifest = {sp["genetic_id"]: sp for sp in json.loads(args.b2_manifest.read_text(encoding="utf-8"))}
    with args.b2_qc.open("r", encoding="utf-8", newline="") as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))

    b2_cands: list[dict[str, str]] = []
    b2_excl: list[dict[str, str]] = []
    for qr in qc_rows:
        gid = qr["genetic_id"]
        sp = manifest[gid]
        if qr["disposition"] != "ADMITTED_AUTOSOMAL":
            b2_excl.append(dict(
                genetic_id=gid, master_id=sp["master_id"], country=sp["country"], site=sp["site"],
                mean_ce=sp["mean_ce"], snps_1240k=qr["aut_snps_called"],
                assessment="Pass", publication=sp["publication"],
                reason=qr["disposition"].lower(),
                detail=f"project={sp['project_acc']};run={sp['run_acc']};y={qr['yfull_branch']};mt={qr['mt_haplogroup']}",
            ))
            continue
        is_udg_m = qr["udg_inferred"] == "minus"
        b2_cands.append(dict(
            aadr_row_idx="",
            genetic_id=gid,
            master_id=sp["master_id"],
            skeletal_code=sp["skeletal_code"],
            aadr_group=sp["aadr_group"],
            country=sp["country"],
            site=sp["site"],
            locality=sp["locality"],
            lat=sp["lat"],
            lon=sp["lon"],
            date=sp["date"],
            early=sp["early"],
            late=sp["late"],
            mean_ce=sp["mean_ce"],
            direct=sp.get("direct", "0"),
            sex=qr["mol_sex"] if qr["mol_sex"] in ("M", "F") else sp["expected_sex"],
            assay=sp["assay"],
            udg="minus" if is_udg_m else sp["udg"],
            tv_only_guard="1" if is_udg_m else sp.get("tv_only_guard", "1"),
            snps_1240k=qr["aut_snps_called"],
            y=qr["yfull_branch"] or "..",
            y_isogg="",
            mt=qr["mt_haplogroup"] or "..",
            damage=qr["ct_5p"],
            assessment="Pass",
            warnings="..",
            family_labels="2nd:win001:win002" if gid in ("win001.SG", "win002.SG") else "..",
            qc_flags=f"track_b2_bam;{sp['attribution_tier']};" + ("udg_minus_tv_only" if is_udg_m else "udg_treated"),
            publication=sp["publication"],
            doi=sp["doi"],
            accession=f"ena:{sp['project_acc']}/{sp['run_acc']}",
            source_dataset=sp["project_acc"],
        ))

    overlap = {r["genetic_id"] for r in aadr_cands} & {r["genetic_id"] for r in b2_cands}
    if overlap:
        raise RuntimeError(f"Unexpected genetic_id collision: {sorted(overlap)}")

    comb = aadr_cands + b2_cands
    comb_fields = list(b2_cands[0].keys())
    args.out_candidates.parent.mkdir(parents=True, exist_ok=True)
    with args.out_candidates.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, comb_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(comb)

    exc_fields = [
        "genetic_id", "master_id", "country", "site", "mean_ce", "snps_1240k",
        "assessment", "publication", "reason", "detail",
    ]
    with args.out_b2_excluded.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, exc_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(b2_excl)

    # Combine AADR Family relations + documented Winstrup positive control
    gid_by_id = {r["genetic_id"]: r for r in comb}
    fams: dict[tuple[str, str], dict[str, str]] = {}
    with args.aadr_fam.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fams[(r["a"], r["b"])] = r
    if "win001.SG" in gid_by_id and "win002.SG" in gid_by_id:
        ra, rb = gid_by_id["win001.SG"], gid_by_id["win002.SG"]
        fams[("win001.SG", "win002.SG")] = dict(
            a="win001.SG", b="win002.SG", master_a="win001", master_b="win002",
            site_a=ra["site"], site_b=rb["site"], country_a=ra["country"], country_b=rb["country"],
            aadr_relation="2.0d_grandfather_grandson", raw_token="Krzewinska2021_2024:win001:win002",
        )

    ff = ["a", "b", "master_a", "master_b", "site_a", "site_b", "country_a", "country_b", "aadr_relation", "raw_token"]
    with args.out_fam.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ff, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows([fams[k] for k in sorted(fams)])

    print(f"Combined late_medieval_early_modern_europe: {len(comb)} candidates (AADR={len(aadr_cands)}, TrackB2={len(b2_cands)}, TrackB2_excl={len(b2_excl)}), {len(fams)} control edges.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
