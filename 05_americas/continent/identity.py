"""Audit repeated identities against the original roster and verify the replacement assay."""
import subprocess
from zipfile import ZipFile

import numpy as np

from cohorts import AUDIT, CLEAN, OUT, REPEATS, WORK, check_roster, read
from assemble import prepare, require, write
from publications import check_sources
from scan import apply_quality, cross_fit, load_panel, moments, profile


def select(record, ids, entries):
    m = record["master_id"]
    if m in REPEATS:
        return None
    if m != "I9054":
        return record
    combined = entries[record["genetic_id"]]
    gid = "I9054_alt.AG"
    require(set(combined[45].split(",")) == {"JBT014.A0101", "JBT015.A0101"}, combined[45])
    for assay, code in ((gid, "MPI 21"), ("I9055.AG", "MPI 22")):
        r = entries[assay]
        require(r[3].startswith(code) and r[4] == "tooth" and r[47] == "PROVISIONAL_PASS" and
                int(r[26]) >= 15000 and r[22] == "1", assay)
    # Ferraz Data S1A. Historical BCE dates with no year zero.
    start, end = (1950 - bp - 1 for bp in (2314, 2126))
    return dict(record, genetic_id=gid, source_row=ids.index(gid), start_year=start, end_year=end,
                mean_year=(start+end)/2)


def checks():
    check_sources()
    with ZipFile(WORK / "ferraz3_ESM.xlsx") as z:
        entries = {r["D"].split(".")[0]: r for r in prepare.sheet(z, 1) if "D" in r}
    for m, burial in (("JBT013", "110"), ("JBT019", "102"), ("JBT014", "111/112A"), ("JBT015", "111/112B")):
        require(f"Burial {burial} " in entries[m]["E"], m)
    require(entries["JBT014"]["F"] == "MAMS-28363" and entries["JBT014"]["R"] == "rel.014.015" and
            entries["JBT015"]["F"] == "MAMS-28365" and entries["JBT015"]["H"] == "2314-2126", "S1A")
    text = subprocess.check_output(["pdftotext", "-layout", WORK / "fernandes.pdf", "-"], text=True)
    require("PDI008 and PDI010) were duplicates of PI-420a and PI-51" in " ".join(text.split()), "SI4")


def low_ratios(fit, ids):
    eligible = np.triu((fit.overlap[0] >= 3000) & (fit.overlap[1] >= 600), 1)
    return {frozenset((ids[i], ids[j])) for i, j in zip(*np.where(eligible & (fit.ratio[0] < .62)))}


def verify_corrected(snp):
    panel = load_panel(CLEAN / "all.tsv", CLEAN / "all.npz", snp)
    ids = [r["master_id"] for r in panel.rows]
    require(ids == [r["master_id"] for r in read("people", OUT)], "Corrected order")
    root = CLEAN / "all"
    cache = root / (panel.fingerprint() + ".moments.npz")
    with np.load(cache, allow_pickle=False) as data:
        require(str(data["key"]) == panel.fingerprint(), "Corrected moments")
        fit = cross_fit(data["moments"])
    low = low_ratios(fit, ids)
    require(not low, f"Review remaining low ratios {low}")
    apply_quality(fit, panel.rows)
    with np.load(root / "measurements.npz", allow_pickle=False) as data:
        require(np.array_equal(data["reason"], fit.reason) and np.array_equal(data["overlap"], fit.overlap),
                "Corrected pair eligibility")


def audit(snp):
    """Check the initial background before collapsing aliases. No segment outcome enters selection."""
    checks()
    check_roster(AUDIT, initial=True)
    people = {p["master_id"]: p for p in read("people", AUDIT)}
    panel = load_panel(WORK / "all.tsv", WORK / "all.npz", snp)
    require(list(people) == [r["master_id"] for r in panel.rows], "Initial order")
    home = WORK / "all"
    home.mkdir(exist_ok=True)
    sums = moments(panel, home / (panel.fingerprint() + ".moments.npz"))
    fit = cross_fit(sums)
    ids = list(people)
    low = low_ratios(fit, ids)
    require(low == {frozenset(pair) for pair in REPEATS.items()}, "Review initial identities")
    records = []
    codes = {"I9056": "Burial 102", "I9057": "Burial 110", "PI-51": "PI-51", "I9054": "JBT014"}
    for a, b in [*REPEATS.items(), ("I9054", "I9055")]:
        p, q = people[a], people[b]
        i, j = ids.index(a), ids.index(b)
        require(codes[a] in p["skeletal_code"] and p["locality"] == q["locality"], a)
        if a in REPEATS:
            require(float(fit.ratio[1, i, j]) < .62 and int(p["snps"]) < int(q["snps"]), a)
        ratios = profile(panel, fit, i, j)
        records.append(dict(action="merge_ids" if a in REPEATS else "separate_assays",
                            a=a, b=b, exclude=p["genetic_id"], keep=q["genetic_id"],
                            replacement="none" if a in REPEATS else "I9054_alt.AG",
                            skeletal_a=p["skeletal_code"], skeletal_b=q["skeletal_code"],
                            sex_a=p["sex"], sex_b=q["sex"], mt_a=p["mt"], mt_b=q["mt"], y_a=p["y"], y_b=q["y"],
                            markers_a=p["snps"], markers_b=q["snps"],
                            source="Fernandes SI4" if a == "PI-51" else "Ferraz Data S1A",
                            overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                            ratio=f"{fit.ratio[0, i, j]:.6f}", ratio_tv=f"{fit.ratio[1, i, j]:.6f}",
                            ratios=",".join("NA" if x is None else f"{x:.6f}" for x in ratios)))
    OUT.mkdir(exist_ok=True)
    write(OUT / "identity.tsv", records)
    print("Verified three repeated identities and one combined assay", flush=True)
