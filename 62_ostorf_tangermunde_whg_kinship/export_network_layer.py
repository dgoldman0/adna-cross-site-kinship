#!/usr/bin/env python3
"""Export Study 62 diploid Ostorf-Tangermunde evidence layer (`outputs/evidence_layer.jsonl`)
and canonical 21-column supplemental mtDNA recovery table (`outputs/supplemental_lineages.tsv`)
for `genetic-networks` (`canonical-registry-v1`, `map_id = grch37_1240k_std`).

Measured links include all density-filtered (`>= 220 SNPs/cM`) diploid `ancIBD v0.8`
tracts `>= 8 cM` across the three high-coverage pairs (`OST002.AG x OST003.AG`,
`OST003.AG x TGM009.AG`, `OST002.AG x TGM009.AG`). Low-coverage `OST001.AG`
(`aut_GP99 = 26.6%`, below the 70% imputation floor) stays outside the measured graph,
while her BAM-recovered mtDNA (`H1`, `ERR10693379`, `5.7x`, `94.4% >= 2x`) attaches via
`outputs/supplemental_lineages.tsv` alongside her blank archive placeholder.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
MOD_B = OUT / "module_b"

SAMPLE_TO_GID = {
    "OST001": "OST001.AG",
    "OST002": "OST002.AG",
    "OST003": "OST003.AG",
    "TGM009": "TGM009.AG",
}

PAIR_SPECS: list[tuple[str, str, str, str, str, int]] = [
    (
        "OST002 x OST003", "OST002.AG", "OST003.AG",
        "study62/ostorf_within_site",
        "Study 62 diploid GLIMPSE2/ancIBD Ostorf within-site kinship (497.25 cM >=8 cM across 26 tracts, 427.52 cM >=12 cM, max 34.63 cM, 0.0 cM IBD2; 16/25 phased WHG, 0 EEF; raw-BAM >=2x TV IBS0 9.88%->4.30%, R_tv 0.79->0.61; diploid posterior 4th-deg 0.738 / 3rd 0.261; ENA ERR10693165 alias-swap guard 99.18% raw TV vs OST002.AG)",
        478950,
    ),
    (
        "OST003 x TGM009", "OST003.AG", "TGM009.AG",
        "study62/ostorf_tangermunde",
        "Study 62 diploid GLIMPSE2/ancIBD Ostorf x Tangermunde bridge (125.2 km, Posth 2023 x Rivollat 2020; 142.88 cM >=8 cM across 10 tracts on 9 autosomes, 80.06 cM >=12 cM, max 29.10 cM chr2, 0/30,531 GP99 OH; 9/10 tracts = 92.2% phased WHG, 0 EEF; raw-BAM >=2x TV IBS0 9.76%->4.29%, R_tv 0.80->0.59; supersedes Study 61 bridged chr11 span; diploid posterior 5th-6th deg [6th 0.487, 5th 0.317]; 0.0 cM >=16 cM in 7/7 high-cov WHG controls; TGM009 mt refined to basal J1c* ancestral at OST003 13934/12358/12895)",
        462602,
    ),
    (
        "OST002 x TGM009", "OST002.AG", "TGM009.AG",
        "study62/ostorf_tangermunde",
        "Study 62 diploid GLIMPSE2/ancIBD newly recovered Ostorf x Tangermunde bridge (125.2 km, Posth 2023 x Rivollat 2020; 116.24 cM >=8 cM across 9 tracts on 8 autosomes, 74.17 cM >=12 cM, max 19.31 cM chr6; 5/9 phased WHG, 0 EEF; raw-BAM >=2x TV IBS0 10.33%->4.03%, R_tv 0.82->0.57; two independent 3-way chr7 overlaps with OST003 at 80.4-85.7 and 136.9-146.4 cM; diploid posterior 5th-6th deg [6th 0.498, 5th 0.271]; 0.0 cM >=16 cM in 7/7 high-cov WHG controls)",
        486263,
    ),
]

SUPP_COLUMNS = [
    "genetic_id", "master_id", "system", "assay", "method", "branch",
    "tree", "version", "resolution", "support", "flags",
    "source_accession", "source_run", "source_sha256",
    "build", "orientation", "supporting_ref", "conflicting_ref",
    "missing_ref", "callable_ref", "qc_tier",
]


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True,
                    help="Path to genetic-networks release directory (e.g. current)")
    ap.add_argument("--out-evidence", type=Path, default=OUT / "evidence_layer.jsonl")
    ap.add_argument("--out-supplemental", type=Path, default=OUT / "supplemental_lineages.tsv")
    args = ap.parse_args()

    people: dict[str, dict] = {}
    for ln in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(ln)
        if r.get("kind") == "person":
            people[r["id"]] = r

    mem = {
        r["id"]: r
        for r in csv.DictReader((args.registry / "membership.tsv").open(encoding="utf-8"), delimiter="\t")
    }
    holds: set[tuple[str, str]] = set()
    for ln in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(ln)
        if r.get("kind") == "arm" and r.get("evidence") == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    with (MOD_B / "stage3_ibd_tracts.tsv").open(encoding="utf-8", newline="") as f:
        ibd_rows = list(csv.DictReader(f, delimiter="\t"))

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 62 diploid GLIMPSE2/ancIBD (>=8 cM) Ostorf-Tangermunde WHG Late Neolithic kinship network",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    arm_rows: list[dict] = []
    seen_spans: set[tuple] = set()

    for pair_key, a_raw, b_raw, ref_prefix, arm_src, markers in PAIR_SPECS:
        a, b = sorted((a_raw, b_raw))
        assert (a, b) not in holds, f"Held pair {(a, b)}"
        for who in (a, b):
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            cur_map = mem[who].get("map_id", "")
            assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
            touched_people.add(who)

        tracts = [
            r for r in ibd_rows
            if r["pair"] == pair_key
            and r["engine"] == "ancIBD_v0.8"
            and float(r["len_cm"]) >= 8.0
            and float(r["snps_per_cm"]) >= 220.0
        ]
        tracts.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"])))
        assert tracts, f"No qualifying >=8 cM tracts for {pair_key}"

        for idx, r in enumerate(tracts, 1):
            ch = int(r["chrom"])
            sbp, ebp = int(r["start_bp"]), int(r["end_bp"])
            scm, ecm = norm_cm(r["start_cm"]), norm_cm(r["end_cm"])
            assert 1 <= ch <= 22 and 0 < sbp < ebp and float(scm) < float(ecm)
            assert float(ecm) - float(scm) >= 8.0 - 1e-6
            k = (a, b, ch, sbp, ebp, scm, ecm)
            assert k not in seen_spans, f"Duplicate span {k}"
            seen_spans.add(k)
            link_rows.append(dict(
                kind="link", a=a, b=b,
                span=[ch, sbp, ebp, scm, ecm],
                ref=f"{ref_prefix}/{a}_{b}_c{ch}_t{idx}",
            ))

        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence="screen_segment", copy="unknown",
            markers=markers, parent="unknown", detection=None, source=arm_src,
        ))

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows.sort(key=lambda r: (r["a"], r["b"]))
    records = [header, *check_rows, *link_rows, *arm_rows]
    args.out_evidence.parent.mkdir(parents=True, exist_ok=True)
    args.out_evidence.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")

    # Export canonical 21-column supplemental mtDNA table for blank-archive OST001.AG (H1)
    mt_path = MOD_B / "stage3_mt_haplogrep3.tsv"
    mt_sha = hashlib.sha256(mt_path.read_bytes()).hexdigest()
    mt_rows = {
        r["sample_id"]: r
        for r in csv.DictReader(mt_path.open(encoding="utf-8", newline=""), delimiter="\t")
    }
    ost1_mt = mt_rows["OST001"]
    assert ost1_mt["hg3_haplogroup"] == "H1"
    ost1_p = people["OST001.AG"]
    assert ost1_p["master_id"] == "OST001" and ost1_p["assay"] == "1240k"
    n_tot = int(ost1_mt["n_polys"])
    rem_items = [x for x in ost1_mt["remaining_polys"].split(")") if x.strip()]
    n_rem = len(rem_items)
    n_found = n_tot - n_rem
    n_not_found = len([x for x in ost1_mt["not_found_polys"].split() if x.strip()])
    assert n_found == 6 and n_rem == 4 and n_not_found == 0

    supp_rows = [
        dict(
            genetic_id="OST001.AG",
            master_id="OST001",
            system="mt",
            assay=ost1_p["assay"],
            method="markers",
            branch=ost1_mt["hg3_haplogroup"],
            tree="PhyloTree",
            version="17.3",
            resolution="NUMT-masked BAM consensus (HaploGrep 3 phylotree-rcrs@17.3)",
            support="reported",
            flags="[]",
            source_accession="PRJEB51862 doi:10.1038/s41586-023-05726-0 (Study 62 stage3_mt_haplogrep3.tsv)",
            source_run="ERR10693379",
            source_sha256=mt_sha,
            build="rCRS",
            orientation="forward",
            supporting_ref=f"stage3_mt_haplogrep3.tsv:OST001:found_polys({n_found})",
            conflicting_ref=f"stage3_mt_haplogrep3.tsv:OST001:remaining_polys({n_rem})",
            missing_ref=f"stage3_mt_haplogrep3.tsv:OST001:not_found_polys({n_not_found})",
            callable_ref=(
                f"stage3_mt_haplogrep3.tsv:OST001:pct_ge2x={ost1_mt['mt_cov_ge2_pct']}%;"
                f"reads={ost1_mt['mt_reads']};cov={ost1_mt['mt_mean_depth']}x;qual={ost1_mt['hg3_quality']}"
            ),
            qc_tier="MODERATE",
        )
    ]
    with args.out_supplemental.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SUPP_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(supp_rows)

    n_pairs = len({(r["a"], r["b"]) for r in link_rows})
    print(
        f"Wrote {args.out_evidence}: {len(check_rows)} person_check, {len(link_rows)} links "
        f"across {n_pairs} pairs, {len(arm_rows)} arms"
    )
    print(f"Wrote {args.out_supplemental}: {len(supp_rows)} supplemental mtDNA row (OST001.AG -> H1)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
