"""Inputs and inclusion checks for Study 11. No raw genotype access."""
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PAC = ROOT / "02_pacific/network/outputs"
ADAPT = ROOT / "02_pacific/adaptive/outputs"
REC = ROOT / "06_kinship_benchmark/recovery"
AUS = ROOT / "08_joint_pedigrees/moedling/outputs"
TEN = ROOT / "10_dated_networks/outputs"
REVISION = "3b83d9f0553ec80bab714452480d220826fe3b8c"
MODES = ("all", "ts", "tv")
SCREENS = [ADAPT / part / "screen.tsv" for part in ("pacific", "periods/late")]
FILES = SCREENS + [PAC / name for name in ("people.tsv", "relationships.tsv", "panel.jsonl",
                                            "pairs.tsv", "identity.tsv", "inputs.tsv")]
FILES += [TEN / name for name in ("inputs.tsv", "members.tsv", "groups.tsv")]
FILES += [REC / "outputs" / name for name in ("checks.tsv", "controls.tsv", "identity_warnings.tsv",
                                              "swedish_labels.tsv", "inputs.tsv", "fits.tsv")]
FILES += [REC / "predict.py"]
FILES += [AUS / name for name in ("people.tsv", "recorded.tsv", "arm_scans.tsv", "source.tsv")]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def manifest():
    frozen = {r["input_id"]: r["sha256"] for r in read(TEN / "inputs.tsv")}
    for path in FILES:
        name = path.relative_to(ROOT).as_posix()
        checksum = digest(path)
        if path.parent == PAC or path in SCREENS:
            require(checksum == frozen[name], f"Pacific source changed: {name}")
        yield dict(input_id=name, public_source_accession="dgoldman0/adna-cross-site-kinship@" + REVISION,
                   size_bytes=path.stat().st_size, sha256=checksum)
    # Inherited upstream checksums identify the original measurements and publications.
    for folder, prefixes in [(PAC, ("v66.p1_", "2M.geno", "2022_Liu", "pacific.npz")),
                             (REC / "outputs", ("41586_",))]:
        for r in read(folder / "inputs.tsv"):
            if r["input_id"].startswith(prefixes):
                yield r


def pair(a, b):
    return (a, b) if a < b else (b, a)


def key(row):
    return pair(row["id1"], row["id2"])


def pacific():
    rows = read(PAC / "people.tsv")
    people = {r["person"]: r for r in rows}
    require(len(rows) == len(people) == 120 and
            Counter(r["island"] for r in rows) == {"Guam": 75, "Saipan": 45}, "Panel roster")
    for field in ("master_id", "skeletal_code"):
        require(len({p[field] for p in rows if p[field]}) == 120, "Repeated identity")
    panel = [json.loads(s) for s in (PAC / "panel.jsonl").read_text().splitlines()]
    primary = {r["id"]: r for r in panel if r["kind"] == "person"}
    require(primary.keys() == people.keys(), "Original primaries")
    annotations = {}
    for x, p in people.items():
        require(x == p["master_id"] + ".AG" == primary[x]["assay"] and not primary[x]["reserved"]
                and p["assessment"] == primary[x]["review"] in ("Pass", "PROVISIONAL_PASS")
                and p["full_date"] == primary[x]["date"] and float(p["date_ce"]) > 0
                and int(p["markers"]) > 0 and all(p[k] for k in
                    ("sex", "locality", "mt_haplo", "y_haplo", "full_date", "family")), x)
        for label in p["aadr_family_rel"].split(","):
            if ":" in label:
                degree, a, b = label.split(":")
                edge = pair(a + ".AG", b + ".AG")
                if set(edge) <= people.keys():
                    require(x in edge and annotations.setdefault(edge, degree) == degree, edge)
    known = read(PAC / "relationships.tsv")
    require(len(known) == len(annotations) == 110 and
            {key(r): r["aadr"] for r in known} == annotations and
            [key(r) for r in known if r["s33_row"] == "NA"] == [("I24499.AG", "I24503.AG")],
            "Archive and Liu Table S33 reconciliation")
    edges = set(annotations)
    require(all(people[x]["island"] == people[y]["island"] and
                people[x]["family"] == people[y]["family"] for x, y in edges), "Group mismatch")
    measured = {pair(r["a"], r["b"]) for r in panel if r["kind"] == "link"}
    require(measured == edges - {("I25188.AG", "I25191.AG")}, "Earlier graph")
    expected = set(combinations(sorted(people), 2))
    ids = read(PAC / "identity.tsv")
    require(len(ids) == len(expected) == 7140 and {key(r) for r in ids} == expected, "Identity census")
    for r in ids:
        require(r["status"] == "usable" and float(r["maximum"]) > .65 and
                all(int(r[f"chr{i}"].split("/")[1]) > 0 for i in range(1, 23)), key(r))
    scores = {mode: {} for mode in MODES}
    for r in read(PAC / "pairs.tsv"):
        table = scores[r["mode"]]
        total = Fraction(r["total8"])
        require(key(r) not in table and total >= 0 and (total * 2).denominator == 1, key(r))
        table[key(r)] = total
    require(all(s.keys() == expected for s in scores.values()), "Incomplete pair scan")
    screens = []
    for path in SCREENS:
        rows = read(path)
        calls = {key(r): r["call"] for r in rows}
        require(len(calls) == len(rows), "Ambiguous trigger")
        screens.append(calls)
    return people, edges, measured, scores, screens


def breaks():
    groups = defaultdict(lambda: defaultdict(set))
    for r in read(TEN / "members.tsv"):
        groups[r["hidden_a"], r["hidden_b"]][r["side"]].add(r["person"])
    trials = []
    for r in read(TEN / "groups.tsv"):
        if r["mode"] != "all" or int(r["left"]) < 2:
            continue
        split = groups[r["hidden_a"], r["hidden_b"]]
        left, right = (tuple(sorted(split[k])) for k in ("left", "right"))
        require((len(left), len(right)) == (int(r["left"]), int(r["right"])), "Earlier split")
        trials.append((right, left, r))
    require(Counter(len(q) for q, _, _ in trials) == {1: 11, 2: 1, 3: 1, 10: 1}, "Breaks")
    return trials


def europe():
    """Inventory released results. The archived writer exports votes and no total8 field."""
    writer = (REC / "predict.py").read_text(encoding="utf8")
    require("votes=" in writer and "total8" not in writer, "Recheck the prediction schema")
    checks = read(REC / "outputs/checks.tsv")
    labels = read(REC / "outputs/controls.tsv")
    warnings = read(REC / "outputs/identity_warnings.tsv")
    fits = read(REC / "outputs/fits.tsv")
    sweden = read(REC / "outputs/swedish_labels.tsv")
    for pop in ("S", "V"):
        panel = pop + "0"
        fit, = [r for r in checks if r["panel"] == panel]
        groups = {r["group"]: r for r in labels if r["panel"] == panel}
        possible, scored, n = (int(fit[k]) for k in ("possible", "scored", "people"))
        sites = [r for r in fits if r["panel"].startswith(pop) and r["panel"] != panel
                 and int(r["people"]) > 0]
        require(n * (n - 1) // 2 == possible > scored and sum(int(r["people"]) for r in sites) == n,
                panel)
        yield dict(panel=panel, people=n, sites=len(sites), possible=possible,
                   adaptive_scored=scored, unavailable=possible - scored,
                   combined=groups["all"]["controls"], combined_scored=groups["all"]["scorable"],
                   archive=groups["archive"]["controls"], archive_scored=groups["archive"]["scorable"],
                   identity_warnings=sum(r["pop"] == pop for r in warnings),
                   swedish_paper_only_below_point_one=sum(int(r["below_point_one"]) for r in sweden
                       if r["status"] == "paper_only") if pop == "S" else "NA",
                   swedish_paper_only_outside_midpoints=sum(int(r["outside_midpoints"]) for r in sweden
                       if r["status"] == "paper_only") if pop == "S" else "NA",
                   swedish_paper_only=groups["paper_only"]["controls"] if pop == "S" else "NA",
                   complete_total8="no")
