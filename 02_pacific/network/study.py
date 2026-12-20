"""Public inputs, output contracts and metadata shared by the Mariana Islands study."""
import csv
from hashlib import sha256
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
PILOT = ROOT.parent/"outputs"
ADAPT = ROOT.parent/"adaptive"/"outputs"
OLD = ADAPT/"marianas"
OUT = ROOT/"outputs"
MODES = ("all", "ts", "tv")
GUAM = ("I24575.AG", "I24607.AG")
SAIPAN = ("I24591.AG", "I24592.AG")
CASES = {GUAM: "marianas", SAIPAN: "pedigree"}
LEAD = ("I24500.AG", "I24575.AG")
BUILDER = "19d26cbef83d5f78c41d077c21509c993d71fb00"
CODE = "eabc6028d10a5244abadcacde1d49977a9269b2411e91700555613b5d426c86b"
SUPPLEMENT = "2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip"


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, records):
    rows = list(records)
    if not rows:
        raise ValueError(f"Empty table {path.name}")
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pair(a, b):
    return (a, b) if a < b else (b, a)


def key(row):
    return pair(row["id1"], row["id2"])


def members():
    recorded = read(OLD/"members.tsv")
    roster = {r["genetic_id"]: r for r in read(PILOT/"pooled/roster.tsv")}
    fields = ("master_id", "skeletal_code", "sex", "locality", "mt_haplo", "y_haplo",
              "date_ce", "full_date", "aadr_family_rel", "assessment")
    result = {}
    for r in recorded:
        who = r["person"]
        p = roster[who]
        require(p["role"] == "PRIMARY" and p["period"] == "late" and p["damage"] == "0"
                and p["source"] == "AADR" and p["snps_1240k"] == r["markers"]
                and who == p["master_id"]+".AG"
                and p["assessment"] in ("Pass", "PROVISIONAL_PASS"), who)
        result[who] = dict(person=who, island=r["island"], family=int(r["family"]),
                           representative=int(r["representative"]), markers=int(r["markers"]),
                           **{k: p[k] for k in fields})
    require(len(recorded) == len(result) == 120, "Incorrect cohort size")
    for field in ("master_id", "skeletal_code"):
        require(len({r[field] for r in result.values()}) == 120, f"Repeated {field}")
    return result


def annotations(people):
    records = {}
    for who, p in people.items():
        for item in p["aadr_family_rel"].split(","):
            label, *ids = item.split(":")
            if not ids:
                continue
            a, b = q = pair(*(k+".AG" for k in ids))
            require(who in q and a != b, item)
            if a in people and b in people:
                require(records.setdefault(q, label) == label, item)
    controls = {key(r) for r in read(PILOT/"pooled/controls.tsv")
                if r["control"] == "AADR" and {r["id1"], r["id2"]} <= people.keys()}
    require(len(records) == 110 and set(records) == controls, "Archive relationship set changed")
    return records


def cohort(a, b, people):
    i, j = people[a]["island"], people[b]["island"]
    return i if i == j else "between"


def identity(people, counts):
    """Normalize observed mismatch rates by island combination on each chromosome."""
    strata = {q: cohort(*q, people) for q in counts}
    rates = {q: [d/n if n else None for d, n in sites] for q, sites in counts.items()}
    baselines = {}
    for name in sorted(set(strata.values())):
        refs = [rates[a, b] for (a, b), k in strata.items() if k == name and
                people[a]["family"] != people[b]["family"]]
        baselines[name] = [median(r for r in col if r is not None) for col in zip(*refs, strict=True)]
    for q, v in sorted(rates.items()):
        ratios = [r/m for r, m in zip(v, baselines[strata[q]], strict=True) if r is not None]
        status = ("incomplete" if len(ratios) < 22 else
                  "review" if max(ratios) <= .65 else "usable")
        yield dict(id1=q[0], id2=q[1], group=strata[q], status=status,
                   minimum=round(min(ratios), 6) if ratios else "NA",
                   maximum=round(max(ratios), 6) if ratios else "NA",
                   **{f"chr{i}": f"{d}/{n}" for i, (d, n) in enumerate(counts[q], 1)})


def sources():
    for r in read(PILOT/"inputs.tsv"):
        if r["input_id"] == SUPPLEMENT or r["public_source_accession"].startswith("AADR "):
            yield r
    cached = read(ADAPT/"pacific/sources.tsv")[1]
    require(cached["input_id"] == "pacific.npz", "Missing genotypes")
    yield dict(input_id="pacific.npz", public_source_accession="Pacific pooled panel 8268007",
               size_bytes=cached["size_bytes"], sha256=cached["sha256"])
    for p in [PILOT/"pooled/roster.tsv", PILOT/"pooled/controls.tsv",
              ROOT.parents[1]/"03_adaptive_kinship/outputs/background/families.tsv",
              OLD/"members.tsv", OLD/"local.tsv", OLD/"triad.tsv", OLD/"intervals.tsv",
              OLD/"maps.tsv", OLD/"segments.tsv", ADAPT/"pedigree/segments.tsv",
              ADAPT/"pacific/screen.tsv", ADAPT/"periods/late/screen.tsv"]:
        yield dict(input_id=p.relative_to(ROOT.parents[1]).as_posix(),
                   public_source_accession="Cross-site kinship 8268007",
                   size_bytes=p.stat().st_size, sha256=digest(p))
    yield dict(input_id="genetic_network", public_source_accession=
               "https://github.com/dgoldman0/genetic-network-discovery/tree/"+BUILDER,
               size_bytes="NA", sha256=CODE)
