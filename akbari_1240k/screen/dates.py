"""Audit dates after selection. This code has no access to screening or model weights."""
import argparse
from pathlib import Path
import sys
from collect import HERE, check, pair, read, sha, write

sys.path.insert(0, str(HERE.parent))
from roster import sheet

CARRION = "b5e72b0450c1369665f8e90a4dcc806e32e27d2c2820fa0161d735e24f723511"


def compare(out, registry, workbook):
    source = HERE.parent / "outputs"
    inputs = [r for r in read(out / "inputs.tsv") if r["name"] != "mmc3.xlsx"]
    pins = {r["name"]: r["sha256"] for r in inputs}
    profile = registry / "releases" / pins["checksums.tsv"] / "context/merged/historical_profiles.tsv"
    check(sha(profile) == pins["historical_profiles.tsv"] and sha(workbook) == CARRION,
          "Unexpected date sources")
    inputs.append(dict(name="mmc3.xlsx", source="doi:10.1016/j.cell.2026.09.052 Table S1A",
                       bytes=workbook.stat().st_size, sha256=CARRION))
    capture = {"akbari4:" + r["genetic_id"]: r for r in read(source / "capture.tsv")}
    previous = {r["genetic_id"]: r for r in read(profile)}
    # Use only exact assay matches with complete concordance. These stay out of the joint fit.
    controls = [r for r in read(source / "identity_review.tsv") if r["identifier_match"] == "exact"]
    check(len(controls) == 35 and all(r["mismatches"] == "0" and r["other_panel"] == "roman_iberia"
                                      for r in controls), "Date audit denominator")
    names = {r["other"] for r in controls}
    data = [r for r in sheet(workbook, 1) if r.get("A") in names]
    index = {r["A"]: r for r in data}
    check(len(data) == len(index) == len(names) == 35, "Unmatched Carrión dates")
    records = []
    for r in controls:
        name = r["other"]
        a, b = capture[r["capture"]], index[name]
        early, late, middle, bp = (float(b[k]) for k in "FGHI")
        date = 1950 - int(a["mean_bp"])
        check(a["genetic_id"] == name and early <= middle <= late and middle == 1950 - bp and
              float(previous[name]["mean_ce"]) == middle, "Date or assay mismatch")
        records.append(dict(assay=name, joint=r["joint"], mismatches=r["mismatches"],
                            akbari_mean_bp=a["mean_bp"], akbari_mean_ce=date, carrion_date=b["E"].strip(),
                            carrion_early_ce=early, carrion_late_ce=late, carrion_midpoint_ce=middle,
                            carrion_mean_bp=bp, mean_gap_years=abs(date - middle),
                            outside_interval=int(not early <= date <= late)))
    write(out / "date_controls.tsv", records)
    review = []
    for r in read(out / "validation.tsv"):
        if r["reason"] not in {"historical", "focus_historical"}:
            continue
        new, prior = sorted(pair(r), key=lambda g: g not in capture)
        a, b = capture[new], previous[prior]
        method = b["date_method"].strip()
        # A site with directly dated burials need not have a measurement for this person.
        if method.startswith("Direct:"):
            kind = "individual"
        elif "relative" in method.lower():
            kind = "relative"
        elif method.lower().startswith("context"):
            kind = "context"
        else:
            kind = "unknown"
        review.append(dict(capture=new, historical=prior, capture_mean_bp=a["mean_bp"],
                           historical_mean_bp=1950-float(b["mean_ce"]), mean_gap_years=r["mean_gap_years"],
                           historical_date=b["date_raw"], historical_method=method, method_scope=kind,
                           registry_direct_c14=b["direct_c14"], historical_publication=b["publication"],
                           historical_doi=b["doi"], numerical_pass=r["numerical_pass"]))
    write(out / "date_review.tsv", sorted(review, key=lambda r: (r["capture"], r["historical"])))
    write(out / "inputs.tsv", inputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--carrion", type=Path, required=True)
    args = parser.parse_args()
    compare(args.out, args.registry, args.carrion)
