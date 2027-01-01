"""Check the calendar supplement against the archived surface and historical profiles."""
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROFILES = HERE.parent / "outputs/unified_historical_profiles.tsv"
SURFACE = HERE.parents[1] / "64_global_coverage_expansion/05_east_asia_tibet_sw/outputs/people.tsv"
# Calibrated BP from Wang et al. Table 1. The signed BCE labels in the archive
# agree within one year. Keep those exact labels and the study's age assumption.
WANG = {"XingyiM2.SG": (3828, 3581), "XingyiM3.AG": (3811, 3573),
        "XingyiM5.AG": (3811, 3573), "XingyiM19.SG": (3822, 3571)}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path, expected):
    require(sha256(path.read_bytes()).hexdigest() == expected, path.name)
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def check():
    profiles = {r["genetic_id"]: r for r in read(PROFILES,
                "a7b1c5de1bff27390e68eb55c69acc557569811e2158fe3a9c3defc177e633f6")}
    panel = {r["genetic_id"]: r for r in read(SURFACE,
             "c7e7b243bb63e73f2f908daf217430e19a4de28083269edae06aefa320a57ec2")}
    for who, (early, late) in WANG.items():
        p, r = profiles[who], panel[who]
        require(p["date_raw"] == r["date"] and p["date_raw"].endswith(" calBCE")
                and p["skeletal_code"] == r["skeletal_code"] == p["master_id"]
                and float(r["mean_ce"]) == float(p["mean_ce"]) > 0
                and "aadr_calbce_typo_repaired_from_bp" in r["qc_flags"]
                and int(p["birth_early"]) == int(r["early"]) - 100
                and int(p["birth_late"]) == int(r["late"]), who)
        raw = tuple(-int(y) for y in p["date_raw"].split()[0].split("-"))
        require(all(abs(a + b - 1950) <= 1 for a,b in zip(raw, (early,late), strict=True)), who)
        yield who, *raw, 0, 100, "Wang et al. 2025 Table 1, 10.1126/science.adq9792, archive BCE endpoints"
    p = profiles["QLSZ2.AG"]
    require(p["skeletal_code"] == panel["QLSZ2.AG"]["skeletal_code"] == "QLSZ2"
            and p["date_raw"] == "450-200 BCE" and p["direct_c14"] == "no"
            and (p["age_min_yr"], p["age_max_yr"]) == ("30.0", "35.0"), "QLSZ2")
    yield ("QLSZ2.AG", 1950-1693, 1950-1420, 30, 35,
           "Bai et al. 2024 Table S1 row 38, 10.1016/j.cub.2024.04.068, QLSZ2 direct 1670+/-30 BP")
    p = profiles["ukr161.TW"]
    require(p["master_id"] == "ukr161" and "Skeleton 55 " in p["skeletal_code"]
            and "Beta-445802" in p["date_raw"] and "6650" in p["date_raw"], "Burial 55")
    yield ("ukr161.TW", -5209, -5005, 0, 100,
           "Sensitivity only, Mattila et al. 2023 Data 1 row 57, 10.1038/s42003-023-05131-3, "
           "Beta-445802, assumed 500 yr reservoir correction, retain profile age convention")


def output():
    lines = ["person\tkind\tearly\tlate\tage_min\tage_max\tsource"]
    for person, early, late, low, high, source in check():
        lines.append(f"{person}\tburial\t{early}\t{late}\t{low}\t{high}\t{source}")
    return ("\n".join(lines)+"\n").encode()


if __name__ == "__main__":
    expected = output()
    require(expected == (HERE / "outputs/calendar.tsv").read_bytes(), "Calendar supplement changed")
    print("Six calendar comparisons verified.", sha256(expected).hexdigest())
