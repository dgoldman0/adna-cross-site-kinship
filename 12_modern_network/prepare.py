"""Pin the public input files and extract the current toolkit's routes."""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
from shutil import copyfile
import sys

from tables import (HERE, MERGED, RELEASE, PLACEMENT, ENGINE, WORK, check,
                    components, digest, pair, read, save)

ROOT = HERE.parent
AADR = "AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW"
MODERN = "Behar 2013 Estonian Biocentre khazar3, Bray 2010 GEO GSE23636"
PAC = ROOT / "02_pacific/network/outputs"
NINE = ROOT / "09_network_bridges/outputs"


def prepare(release, placement, toolkit):
    inputs = []
    places = {"release": (release, "genetic-networks " + RELEASE),
              "placement": (placement, "public modern_placement@" + PLACEMENT),
              "study": (ROOT, "adna-cross-site-kinship@f0d2ef1"),
              "tool": (toolkit, "genetic-network-discovery@" + ENGINE)}

    def record(key, source, sha):
        inputs.append(dict(input_id=key, public_source_accession=source, sha256=sha))

    def source(base, name, copy=None):
        folder, ref = places[base]
        path = folder / name
        record(base + "/" + name, ref, digest(path))
        if copy is not None:
            dest = WORK / copy
            dest.parent.mkdir(parents=True, exist_ok=True)
            copyfile(path, dest)
        return path

    def study(path):
        return read(source("study", str(path.relative_to(ROOT))))

    for p in sorted((toolkit/"genetic_network").rglob("*.py")):
        source("tool", str(p.relative_to(toolkit)))
    sys.path.insert(0, str(toolkit))
    from genetic_network.model import Panel, decode
    from genetic_network.pedigrees.search import Layer
    from genetic_network.pedigrees.chains import shortest, disjoint, arm

    panel_file = source("release", "merged.jsonl", "merged.jsonl")
    panel = Panel.read(panel_file)
    check(panel.digest == MERGED and not panel.reserved and len(panel.modern) == 1916, "release")
    ped = source("release", "context/merged/pedigrees.jsonl")
    layer = Layer(panel, [decode(line) for line in ped.read_text().splitlines()])
    names = sorted(panel.people)
    edges = sorted({pair(x, y) for x in names for y in layer.adj[x]})
    check(len(names) == 507 and len(edges) == 234 and len(layer.links) == 180, "graph")
    groups = components(names, edges)
    group = {x: i for i, g in enumerate(groups) for x in g}
    kin = [k for k, r in layer.evidence.items() if r["evidence"] in ("parent_child", "recorded")]
    families = [g for g in components(names, kin) if len(g) > 1]
    blind = sorted({pair(r["a"], r["b"]) for r in
                    read(source("placement", "03_blind/outputs/segments.tsv"))})
    check(len(blind) == 6 and all(set(k) <= set(names) for k in blind), "blind controls")
    save("families", [dict(group=label, members=",".join(g), n=len(g))
                      for label, parts in [("recorded", families), ("prior", blind)] for g in parts])

    old = read(source("placement", "11_calibration/outputs/blocks.tsv"))
    blocks = [r["people"].split(",") for r in old]
    extra = defaultdict(list)
    prior = {x for block in blocks for x in block}
    check(len(prior) == 28 and len(blocks) == 10, "old blocks")
    people = {r["genetic_id"]: r for r in study(NINE/"people.tsv")}
    pac = {r["person"]: r for r in read(source("release", "context/pacific/people.tsv"))}
    check(list(pac.values()) == study(PAC/"people.tsv"), "Pacific release")
    pacmeta = {r["genetic_id"]: r for r in study(ROOT/"02_pacific/outputs/pooled/roster.tsv")}
    check(len(pac) == 120 and len(people) == 387 and set(pac) | set(people) == set(names), "rosters")
    identity = study(PAC/"identity.tsv")
    check({(r["id1"], r["id2"]) for r in identity} == set(combinations(sorted(pac), 2))
          and all(r["status"] == "usable" and float(r["maximum"]) > .65 and
                  all(int(r[f"chr{i}"].split("/")[1]) > 0 for i in range(1, 23))
                  for r in identity), "Pacific duplicate review")
    duplicates = [r for r in study(NINE/"identity.tsv") if r["identity"] == "1"]
    check(len(duplicates) == 7 and all(r["a"] in people and r["b"] not in names for r in duplicates),
          "technical replicates")
    check(len({r["master_id"] for r in [*people.values(), *pac.values()]}) == 507, "master IDs")
    sk = [r["skeletal_code"] for r in [*people.values(), *pac.values()] if r["skeletal_code"] != ".."]
    check(len(set(sk)) == len(sk), "skeletal code")
    quality = {r["id"]: r for r in read(source("placement", "04_backward/outputs/quality.tsv"))}
    dates = {r["person"]: r for r in study(ROOT/"10_dated_networks/outputs/dates.tsv")}
    check(sorted(dates) == names and all(r["release"] == MERGED for r in dates.values()), "dates")
    roster = {}
    for x in names:
        info = panel.people[x]
        d = dates[x]
        if x in pac:
            r, m = pac[x], pacmeta[x]
            check(x == info["assay"] == r["master_id"] + ".AG" and r["assessment"] in
                  ("Pass", "PROVISIONAL_PASS") and m["assessment"] == r["assessment"], x)
            n, year = int(r["markers"]), float(info["mean_ce"])
            country, assay = r["island"], m["data_type"]
            period = "1400-1850" if year >= 1400 else "851-1399"
            check(850 < year <= 1850 and n == int(m["snps_1240k"]), x)
            coverage = "low" if n < 200000 else "middle" if n < 600000 else "high"
        else:
            r, q = people[x], quality[x]
            check(q["exclude"] == "none" and q["idx"] == r["idx"] and
                  q["assay"] == r["assay"] and q["build"] == "GRCh37", x)
            period, country, assay, coverage = [q[k] for k in ("period", "country", "assay", "coverage")]
        if x not in prior:
            extra[period, country, assay, coverage].append(x)
        roster[x] = dict(person=x, networks=",".join(info["networks"]), region=country,
                         assay=assay, period=period, coverage=coverage, review=info["review"],
                         date=d["kind"], early=d["early"], late=d["late"], mean=info["mean_ce"],
                         component=group[x], size=len(groups[group[x]]), family=r.get("family", ""),
                         representative=r.get("representative", ""))
    blocks += [g for _, g in sorted(extra.items())]
    for i, b in enumerate(blocks):
        for x in b:
            roster[x].update(block=i, block_size=len(b))
    save("people", roster.values())

    # Propagate integer birth-year support through all links in sequence.
    def feasible(path):
        if any(dates[x]["kind"] == "hold" for x in path):
            return False
        def bounds(x):
            return int(dates[x]["early"])-100, int(dates[x]["late"])
        options = [bounds(path[0])]
        for a, b in zip(path, path[1:]):
            low, high = bounds(b)
            rules = arm(layer, a, b, 3)[-1]
            options = [(max(low, lo+i), min(high, hi+j)) for lo, hi in options
                       for i, j in rules if max(low, lo+i) <= min(high, hi+j)]
        return bool(options)

    paths = defaultdict(list)
    for p in edges:
        paths[p].append(p)
    for p in shortest(layer, maximum=2):
        paths[p[0], p[-1]].append(p)
    summary = []
    for (a, b), choices in sorted(paths.items()):
        good = [p for p in choices if feasible(p)]
        summary.append(dict(a=a, b=b, steps=len(choices[0])-1, shortest=len(choices),
                            feasible=len(good), disjoint=int(disjoint(good)),
                            witness=">".join(good[0]) if good else ""))
    save("routes", summary)
    save("arms", [dict(a=a, b=b, evidence=layer.evidence.get((a,b), {}).get("evidence","measured"),
                       parent=layer.evidence.get((a,b), {}).get("parent","unknown"),
                       spans=len(layer.links.get((a,b), ()))) for a,b in edges])
    for name in ["04_backward/" + f for f in ("common.py", "historical_screen.py", "history.py",
                                               "direct.cpp")] + ["03_blind/records.py","02_snowball/study.py"]:
        source("placement", name, name)
    original = read(source("placement", "08_single_seed/outputs/entries.tsv", "original.tsv"))
    direct = {(r["seed"], r["id"], r["a"], r["b"], r["chrom"], r["start_bp"], r["end_bp"],
               r["start_cm"], r["end_cm"]) for r in original}
    merged = {(r["seed"], r["origin"], r["a"], r["b"], *map(str, r["span"]))
              for r in map(json.loads, panel_file.read_text().splitlines()) if r["kind"] == "entry"}
    check(len(direct) == 1566 and direct == merged, "merged entry identity")
    for step in ("modern", "historical"):
        lock = read(source("placement", f"08_single_seed/outputs/{step}_lock.tsv"))
        for r in lock:
            record("prepared/" + r["file"], (MODERN if step == "modern" else AADR)
                   + " / public placement 08", r["sha256"])
    upstream = read(source("placement", "08_single_seed/outputs/inputs.tsv"))
    for r in upstream:
        if r["key"] in ("bed","bim","fam","tsv","br_bed","br_bim","br_fam","anno"):
            record("upstream/" + Path(r["source"]).name, r["accession"], r["sha256"])
    public = study(ROOT/"02_pacific/outputs/inputs.tsv") + study(NINE/"inputs.tsv")
    for r in public:
        if r["input_id"] in ("2M.geno.zst","v66.p1_2M_compatibility.aadr.patch.PUB.ind",
                             "v66.p1_2M_compatibility.aadr.patch.PUB.snp","medieval_jewish_and_hist_2m.npz"):
            record("cache/" + r["input_id"], r["public_source_accession"], r["sha256"])
    pacfile, = [r for r in study(ROOT/"02_pacific/adaptive/outputs/pacific/sources.tsv")
                if r["input_id"] == "pacific.npz"]
    record("cache/pacific.npz", AADR + " / Study 3", pacfile["sha256"])
    check(len({r["input_id"] for r in inputs}) == len(inputs), "duplicate manifest")
    save("inputs", inputs)
    print(len(groups), "components", len(families), "recorded families", len(blocks), "blocks",
          len(summary), "route pairs", sum(len(g) for g in blocks if len(g)>1), "movable")


if __name__ == "__main__":
    prepare(*(Path(x).resolve() for x in sys.argv[1:]))
