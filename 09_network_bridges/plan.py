"""Reconcile the merged historical graph with the archived public study records."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re

from bridges import between, components, graph, key, suggestions

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
BASE = HERE.parent / "04_eastern_mediterranean/network/baseline"
KIN = "medieval_jewish_kinship/outputs/"
EAST = "eastern_mediterranean/"
MED = EAST + "14_independent_search/outputs/"
DISC = "modern_placement/05_discovery/outputs/"
ROSTER = KIN + "historical_roster.tsv"
QUALITY = "modern_placement/04_backward/outputs/quality.tsv"
GRID = "medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv"
RELEASE = "add7d28e28619631fba24c0274b47adf4f9641af4f0a1131ac38aed948b55e90"
MERGED = "bb4f2ccfce4f104d003531f1873fd51fb2088df532085c6f7f5bf5cf5f60a378"
MATRIX = "a3393fc8ef4401357229a8bc6534551c49044d03a14821f63b10a257acaa0a8b"
POSITIVE = (("QED-2.SG", "QED-7.SG"), ("I33886.TW", "I33888.TW"),
            ("I33886.TW", "I33810.TW"), ("I33809.TW", "I33893.TW"))
ROUTES = {
    "med14": (MED+"screen.tsv", "start", "other"),
    "med14_late": (MED+"late/screen.tsv", "start", "other"),
    "med14_family": (MED+"alternative/family/screen.tsv", "start", "other"),
    "late02": (EAST+"02_historical_search/outputs/late/direct/pairs.tsv", "id1", "id2"),
    "erfurt04": (EAST+"04_erfurt_connections/outputs/direct/pairs.tsv", "id1", "id2"),
    "short04": (EAST+"04_erfurt_connections/outputs/short.tsv", "id1", "id2"),
    "reads07": (EAST+"07_erfurt_zeytinliada/outputs/edges.tsv", "id1", "id2"),
    "reads08": (EAST+"08_iznik_infant/outputs/comparisons.tsv", "id1", "id2"),
    "historical": (KIN+"stage2_jewish_vs_historical_hits.tsv", "jewish_id", "hist_id"),
    "dated05": (DISC+"audits.tsv", "start", "other"),
    "survey": ("diaspora_survey/outputs/evidence.tsv", "a", "b"),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, columns or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sources():
    registry = {x["file"]: x for x in read(BASE.parent/"outputs/inputs.tsv")}
    files = {ROSTER, QUALITY, GRID, DISC+"inputs.tsv", MED+"lebanon.tsv", MED+"duplicates.tsv",
             KIN+"stage4a_atlas_bias_audit.tsv", EAST+"13_dobric_links/outputs/context.tsv",
             "diaspora_survey/outputs/people.tsv", "diaspora_survey/outputs/raw_identity.tsv",
             "diaspora_survey/outputs/dates.tsv", *(r[0] for r in ROUTES.values())}
    for name in sorted(files):
        r = registry[name]
        check(digest(BASE/name) == r["sha256"], name)
        yield dict(input_id=name, public_source_accession=r["source"]+"@"+r["revision"],
                   size_bytes=r["size_bytes"], sha256=r["sha256"])
    matrix, = [r for r in read(BASE/(DISC+"inputs.tsv")) if r["key"] == "matrix"]
    check(matrix["sha256"] == MATRIX, "Unexpected matrix")
    yield dict(input_id=Path(matrix["source"]).name, public_source_accession=matrix["accession"],
               size_bytes=matrix["size_bytes"], sha256=MATRIX)
    for r in read(BASE/GRID):
        yield dict(input_id=r["source"], public_source_accession=r["accession"],
                   size_bytes=r["bytes"], sha256=r["sha256"])
    yield dict(input_id="merged.jsonl", public_source_accession="genetic-networks release "+RELEASE,
               size_bytes=856286, sha256=MERGED)


def projection(path):
    check(digest(path) == MERGED, "Use the registered portable release")
    persons, edges = {}, Counter()
    with path.open() as f:
        for r in map(json.loads, f):
            if r["kind"] == "person":
                check(not r["reserved"] and r["id"] not in persons, r["id"])
                persons[r["id"]] = r
            elif r["kind"] == "link":
                a, b = key(r["a"], r["b"])
                edges[a, b, r["network"]] += 1
    nodes = [dict(id=i, panels=",".join(p["networks"])) for i, p in sorted(persons.items())]
    links = [dict(a=a, b=b, panel=s, intervals=n) for (a, b, s), n in sorted(edges.items())]
    return nodes, links


def limits(text):
    """Return signed calendar years for the displayed archive bounds."""
    m = re.fullmatch(r"(\d+)(?:-(\d+))? (?:cal)?(BCE|CE)(?: - (\d+) (?:cal)?CE)?",
                     text.split(" (")[0])
    check(m, text)
    a, b, era, cross = m.groups()
    sign = -1 if era == "BCE" else 1
    lo = int(a)*sign
    hi = int(cross) if cross else int(b or a)*sign
    return min(lo, hi), max(lo, hi)


def people(ids):
    roster = read(BASE/ROSTER)
    check(len(roster) == 5939 and all(int(r["idx"]) == k for k, r in enumerate(roster)), "Order")
    quality = {r["id"]: r for r in read(BASE/QUALITY)}
    prior = {r["genetic_id"] for r in read(BASE/(KIN+"stage4a_atlas_bias_audit.tsv"))
             if r["role"] == "BG_HISTORICAL"}
    check(len(prior) == 2196, "Historical search scope")
    survey = {r["genetic_id"] for r in read(BASE/"diaspora_survey/outputs/people.tsv")}
    aliases = {r[c] for r in read(BASE/"diaspora_survey/outputs/raw_identity.tsv") for c in ("a","b")}
    uncertain = {r["master_id"] for r in read(BASE/"diaspora_survey/outputs/dates.tsv")
                 if r["timing"] == "unresolved"}
    dates = {r["id"]: r["paper_cal_ce"]+" CE" for r in read(BASE/(MED+"lebanon.tsv"))}
    venosa, = read(BASE/(EAST+"13_dobric_links/outputs/context.tsv"))
    dates["VEN015.AG"] = venosa["calibrated"]
    data = {}
    for i in sorted(ids):
        q = quality[i]
        r = roster[int(q["idx"])]
        check(q["exclude"] == "none" and q["build"] == "GRCh37" and q["release"].lower() == "pass"
              and .45 <= float(q["gc"]) < .55 and r["genetic_id"] == i and
              (r["data_type"], r["locality"], r["date_ce"], r["full_date"]) ==
              (q["assay"], q["site"], q["mean_ce"], q["full_date"]), "Eligibility "+i)
        check(r["master_id"] not in aliases | uncertain, "Resolve prior hold "+i)
        lo, hi = limits(dates.get(i, q["full_date"]))
        damage = int("_d." in i or i.endswith("_d") or r["master_id"].endswith("_pmd"))
        data[i] = dict(genetic_id=i, **{c: r[c] for c in ("master_id","idx","role","skeletal_code",
                       "sex","mt_haplo","y_haplo","aadr_family_rel","country","lat","lon","pub")},
                       **{c: q[c] for c in ("assay","site","mean_ce","full_date","review","warning","source")},
                       lo=lo, hi=hi, dates="hold" if not lo <= float(q["mean_ce"]) <= hi else
                       "reviewed" if i in dates else "archive",
                       damage=damage, prior=int(i in prior), survey=int(i in survey))
    check(len({r["master_id"] for r in data.values()}) == len(data) == 387, "Person count")
    return data


def prior_pairs(data):
    """Only explicit pair records count as direct prior measurements."""
    seen, tests, reads = (defaultdict(set) for _ in range(3))
    starts = set()
    master = {r["master_id"]: i for i,r in data.items()}
    for label, (filename, left, right) in ROUTES.items():
        for r in read(BASE/filename):
            a, b = r[left], r[right]
            if label == "dated05":
                starts.add(a)
            if label == "survey":
                a, b = master.get(a), master.get(b)
            if a not in data or b not in data or a == b:
                continue
            pair = key(a, b)
            if label.startswith("reads"):
                reads[pair].add(label)
                continue
            seen[pair].add(label)
            if r.get("tested","1") == "1" and r.get("reason","scored") == "scored":
                tests[pair].add(label)
    check(len(starts) == 28, "Historical seeds")
    return seen, tests, reads, starts


def describe(a, b, data, prior):
    seen, tests, reads, starts = prior
    pair = key(a, b)
    x, y = data[a], data[b]
    scope = []
    if any(t["role"].startswith("FOCAL") for t in (x,y)):
        scope.append("medieval")
    if x["prior"] and y["prior"]:
        scope.append("historical")
    if x["survey"] and y["survey"]:
        scope.append("survey")
    if any(i in starts and float(data[i]["mean_ce"]) >= float(data[j]["mean_ce"])
           for i,j in ((a,b),(b,a))):
        scope.append("dated05")
    gap = abs(float(x["mean_ce"])-float(y["mean_ce"]))
    lo, hi = max(x["lo"], y["lo"]), min(x["hi"], y["hi"])
    apart = max(0, lo-hi-int(hi < 0 < lo))
    def mentions(p, q):
        names = {q["master_id"], q["genetic_id"].split(".")[0]}
        return bool(names.intersection(re.findall(r"[A-Za-z0-9_-]+", p["aadr_family_rel"])))
    def names(values):
        return ",".join(sorted(values)) or "none"
    skeleton = x["skeletal_code"].strip().casefold()
    same = x["site"] == y["site"]
    repeat = (same and skeleton not in ("", "..", "n/a", "unknown") and
              skeleton == y["skeletal_code"].strip().casefold())
    l1, l2 = (math.radians(float(p["lat"])) for p in (x,y))
    d = math.radians(float(x["lon"])-float(y["lon"]))
    km = 12742*math.asin(math.sqrt(math.sin((l1-l2)/2)**2 + math.cos(l1)*math.cos(l2)*math.sin(d/2)**2))
    return dict(a=a, b=b, gap_years=gap, minimum_years=apart,
                band="hold" if "hold" in (x["dates"], y["dates"]) else
                "near" if gap <= 200 else "overlap" if not apart else "far",
                geography="same" if same else "local" if km < 10 else "separate", km=round(km,2),
                skeleton_hold=int(repeat), annotated=int(mentions(x,y) or mentions(y,x)),
                scope=names(scope), saved=names(seen[pair]), segments=names(tests[pair]),
                reads=names(reads[pair]))


def build(nodes, links, out):
    members = {r["id"]: set(r["panels"].split(",")) for r in nodes}
    adj = graph(members, [(r["a"],r["b"]) for r in links])
    check((len(members), len(links), len(set(components(adj).values())), len(suggestions(adj)))
          == (507, 180, 420, 251), "Historical graph")
    data = people([i for i,g in members.items() if g & {"mediterranean","jewish"}])
    prior = prior_pairs(data)
    rows = [dict(kind=kind, **describe(a,b,data,prior)) for a,b,kind in
            between(members,adj,"mediterranean","jewish")]
    check(len(rows) == 3000 and not any(int(r["annotated"]) for r in rows), "Target set")
    for a,b in POSITIVE:
        rec = describe(a,b,data,prior)
        check(rec["annotated"], "Control annotation")
        rows.append(dict(kind="control", **rec))
    save(out/"inputs.tsv", list(sources()))
    save(out/"nodes.tsv", nodes)
    save(out/"links.tsv", links)
    save(out/"people.tsv", list(data.values()))
    save(out/"plan.tsv", rows)
    print("Target pairs", Counter(r["kind"] for r in rows), Counter(r["band"] for r in rows[:-4]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("merged", type=Path)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    build(*projection(args.merged), args.out)
