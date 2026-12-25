#!/usr/bin/env python3
"""Tag Poseidon 2025_SkourtaniotiJia_SCaucasus bundle metadata and combine with unowned
AADR v66.p1 South Caucasus (Georgia/Azerbaijan/Armenia) candidates + control edges."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--poseidon-bundle", type=Path, required=True)
    ap.add_argument("--poseidon-relations", type=Path, required=True)
    ap.add_argument("--aadr-candidates", type=Path, required=True)
    ap.add_argument("--aadr-fam", type=Path, required=True)
    ap.add_argument("--out-candidates", type=Path, required=True)
    ap.add_argument("--out-fam", type=Path, required=True)
    args = ap.parse_args()

    p_panel = args.poseidon_bundle / "panel.tsv"
    with p_panel.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    fields = list(rows[0].keys())
    for col in ("owning_panel", "source_bundle"):
        if col not in fields:
            fields.append(col)
    for r in rows:
        r["owning_panel"] = "south_caucasus"
        r["source_bundle"] = "s64_04_scauc_poseidon"
        if not r.get("tv_only_guard"):
            r["tv_only_guard"] = "1"
    with p_panel.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    with args.aadr_candidates.open("r", encoding="utf-8", newline="") as f:
        aadr_cands = list(csv.DictReader(f, delimiter="\t"))
    for r in aadr_cands:
        r["source_dataset"] = "AADR_v66.p1"

    pos_cands: list[dict[str, str]] = []
    for r in rows:
        try:
            e = int(round(float(r["early"])))
            l = int(round(float(r["late"])))
            m = int(round(float(r["mean_ce"])))
        except (TypeError, ValueError):
            e, l, m = -2000, 500, -750
        if e > l:
            e, l = l, e
        if m < e or m > l:
            e, l = min(e, m), max(l, m)
        is_c14 = "c14" in (r.get("date_type") or "").lower()
        dtype = "1" if is_c14 else "0"
        cal_pfx = "cal" if is_c14 else ""
        if e < 0 and l < 0:
            dstr = f"{abs(e)}-{abs(l)} {cal_pfx}BCE"
        elif e >= 0 and l >= 0:
            dstr = f"{e}-{l} {cal_pfx}CE"
        else:
            dstr = f"{abs(e)} {cal_pfx}BCE-{l} {cal_pfx}CE"
        loc = f"{r['site']} ({r['location']})" if r.get("location") else r["site"]
        qc = r.get("qc_flags", "")
        # Package-scope any Poseidon master_id that collides with AADR globally (NAT002 = China/Japan in AADR)
        mid = r["master_id"]
        if mid == "NAT002":
            mid = r["genetic_id"]
        pos_cands.append(dict(
            aadr_row_idx="",
            genetic_id=r["genetic_id"],
            master_id=mid,
            skeletal_code=r.get("skeletal_code", ""),
            aadr_group=r.get("group", ""),
            country=r.get("country", ""),
            site=r.get("site", ""),
            locality=loc,
            lat=r.get("lat", ""),
            lon=r.get("lon", ""),
            date=dstr,
            early=str(e),
            late=str(l),
            mean_ce=str(m),
            direct=dtype,
            sex=r.get("sex", "U"),
            assay=r.get("assay", "1240K"),
            udg=r.get("library_type") or r.get("udg", "minus"),
            tv_only_guard=r.get("tv_only_guard", "1"),
            snps_1240k=str(int(float(r.get("snps_1240k") or 0))),
            y=r.get("y", ".."),
            y_isogg="",
            mt=r.get("mt", ".."),
            damage="",
            assessment="Pass",
            warnings=r.get("contam_summary", "") if "contam" in qc else "..",
            family_labels="",
            qc_flags=qc,
            publication=r.get("publication", "SkourtaniotiJiaCell2025"),
            doi="10.1016/j.cell.2025.07.013",
            accession=r.get("accessions", "PRJEB89747"),
            source_dataset="2025_SkourtaniotiJia_SCaucasus",
        ))

    overlap = {r["genetic_id"] for r in aadr_cands} & {r["genetic_id"] for r in pos_cands}
    if overlap:
        raise RuntimeError(f"Unexpected genetic_id collision between AADR and Poseidon: {sorted(overlap)[:10]}")

    comb = aadr_cands + pos_cands
    comb_fields = list(pos_cands[0].keys())
    args.out_candidates.parent.mkdir(parents=True, exist_ok=True)
    with args.out_candidates.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, comb_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(comb)
    print(f"Combined 04_south_caucasus candidates: {len(comb)} (AADR={len(aadr_cands)}, Poseidon={len(pos_cands)})")

    mid_to_gid = {r["master_id"]: r["genetic_id"] for r in comb}
    gid_by_id = {r["genetic_id"]: r for r in comb}
    fams: dict[tuple[str, str], dict[str, str]] = {}
    with args.aadr_fam.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fams[(r["a"], r["b"])] = r
    with args.poseidon_relations.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a = r["a"] if r["a"] in gid_by_id else mid_to_gid.get(r["a"])
            b = r["b"] if r["b"] in gid_by_id else mid_to_gid.get(r["b"])
            if a and b and a != b:
                ga, gb = sorted((a, b))
                if (ga, gb) not in fams:
                    ra, rb = gid_by_id[ga], gid_by_id[gb]
                    fams[(ga, gb)] = dict(
                        a=ga, b=gb, master_a=ra["master_id"], master_b=rb["master_id"],
                        site_a=ra["site"], site_b=rb["site"], country_a=ra["country"], country_b=rb["country"],
                        aadr_relation=f"poseidon:{r['degree']}", raw_token=f"{r['reported_from']}:{r['reported_to']}",
                    )
    ff = ["a", "b", "master_a", "master_b", "site_a", "site_b", "country_a", "country_b", "aadr_relation", "raw_token"]
    with args.out_fam.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ff, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows([fams[k] for k in sorted(fams)])
    print(f"Combined 04_south_caucasus control edges: {len(fams)}")


if __name__ == "__main__":
    main()
