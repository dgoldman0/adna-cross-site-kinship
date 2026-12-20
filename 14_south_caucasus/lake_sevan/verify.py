"""Offline public-result audit. Optional checks repeat the source review and network build."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import cohort
from cohort import HERE, SITES, TRIO, digest, read, require, write
from build import network, sources
from figure import figure
from results import pairs, comparisons

OUT = HERE/"outputs"
EXTRA = ("I18470", "I18481")
ENDS = TRIO[0], TRIO[2]


def table(name):
    return read(OUT/(name+".tsv"))


def key(r):
    return r["a"], r["b"]


def compare(tmp):
    for p in tmp.iterdir():
        require(p.read_bytes() == (OUT/p.name).read_bytes(), "Reproduction differs for "+p.name)


def samples():
    require(table("inputs")[:4] == cohort.pins() and table("inputs")[4]["sha256"] == cohort.ZIP_SHA,
            "Input release")
    rows = table("people")
    people = {r["master_id"]:r for r in rows}
    require(len(people) == len(rows) == 52 and Counter(r["site"] for r in rows) == SITES, "Five sites")
    for field in ("genetic_id", "source_row", "skeletal_code"):
        require(len({p[field] for p in rows}) == 52, field)
    require(all(p["assessment"] == "Pass" and int(p["markers"]) >= 50000 and
                -1500 <= float(p["mean_ce"]) <= -800 for p in rows), "Eligibility")
    require(Counter(r["reason"] for r in table("excluded")) == {"date":12, "assessment":1, "coverage":1},
            "Archive exclusions")
    require(sum(r["basis"] == "direct" for r in rows) == 15 and
            {r["master_id"] for r in rows if r["basis"] == "relative"} == {"I18470", "I15749"}, "Dates")
    published = {r["master_id"]:r for r in table("source_review")}
    require(len(published) == 47 and sum(len(r["s2_rows"].split(",")) for r in published.values()) == 48,
            "Publication crosswalk")
    require(all("Tomb 4;" in published[k]["original_code"] for k in ENDS), "Tomb 4 membership")
    for a,b in (("I18470","I18468"), ("I18481","I19321")):
        require(people[a]["skeletal_code"].split(" (")[0] == people[b]["skeletal_code"].split(" (")[0]
                and people[a]["mt"] != people[b]["mt"], "Repeated burial number")
    controls = {key(r):r for r in table("relationships")}
    require(len(controls) == 7 and EXTRA not in controls and ENDS not in controls, "Controls")
    for (a,b), r in controls.items():
        for person, col in ((a,"row_a"), (b,"row_b")):
            require(published[person]["s1_row"] == r[col] and
                    f"{r['recorded']}:{a}:{b}" in people[person]["family_labels"], "Control provenance")
    require({r["parent"] for r in controls.values()} == {"unknown", "I18483", "I18166"}, "Parents")
    require(sum(int(r["representative"]) for r in rows) == 45, "Family reference")
    return people, controls


def parts(encoded):
    if encoded == "none":
        return []
    def ticks(x):
        return int(Decimal(x)*100)
    result = []
    for token in encoded.split(","):
        c, x, y = token.split(":")
        require(1 <= int(c) <= 22 and ticks(y)-ticks(x) >= 1200, "Short interval")
        result.append((int(c), ticks(x), ticks(y)))
    return result


def signals(people, controls):
    checks = table("identity")
    require(len(checks) == 1326 and all(r["autosomes"] == "22" and float(r["maximum"]) > .65
            and r["status"] == "usable" for r in checks), "Identity hold")
    require(len(table("fit")) == 6 and all(r["leaves"] == "1" and r["stable"] == "1"
            for r in table("fit")), "Training rotations")
    ids = {v["genetic_id"]:k for k,v in people.items()}
    draws = defaultdict(dict)
    for r in table("draws"):
        pair = ids[r["id1"]], ids[r["id2"]]
        index = r["arm"], int(r["draw"])
        require(index not in draws[pair], "Duplicate draw")
        draws[pair][index] = r
    leads = set()
    rows = table("screen")
    require(len(rows) == 1326 and {key(r) for r in rows} == set(combinations(sorted(people),2)), "All pairs")
    for r in rows:
        q = key(r)
        require(r["status"] == "scored" and int(r["overlap"]) >= 3000 and int(r["tv"]) >= 600,
                "Coverage "+str(q))
        hit = float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95
        require(int(r["trigger"]) == int(hit), "Regional threshold")
        if hit and r["original"] in ("segment","genome"):
            leads.add(q)
        if r["joint"] == "0":
            require(r["baseline"] == "none" and q not in draws, "Unexpected interval")
            continue
        history = draws[q]
        require(set(history) == set(product(("priority","density"),range(1,21))), "Incomplete draws")
        for arm in ("priority","density"):
            (chrom, lo, hi), = parts(r[arm+"_window"])
            require(hi-lo == 1200, "Wrong window size")
            def covers(row):
                return any(c == chrom and x <= lo and hi <= y for c,x,y in parts(row))
            votes = sum(covers(history[arm,j]["intervals"]) for j in range(1,21))
            require(covers(r["baseline"]) and votes == int(r[arm+"_votes"]) == 20, "Window recurrence")
        for j in range(1,21):
            require(all(history["priority",j][col] == history["density",j][col] for col in ("all_n","tv_n")),
                    "Density control")
    require(leads == set(controls) | {EXTRA} == set(draws), "Unexpected recovery")
    require({key(r) for r in table("pairs") if r["stable_lead"]=="1"} == leads, "Stable subset")
    require(sum(r["location"] != "same" for r in table("pairs")) == 972, "Inter-site count")
    extra, = (r for r in table("pairs") if key(r) == EXTRA)
    require(extra["gap_years"] == "150" and extra["basis"] == "relative+context", "Date conflict")
    require(all(r["recorded"]!="unlisted" or r["location"]=="same" for r in table("cases")),
            "Unexpected additional inter-site result")


def pedigrees():
    models = {r["model"]: r for r in table("models")}
    require(len(models) == 20 and all(r["dates"] == "1" for r in models.values()), "Date filters")
    fits, chrom = defaultdict(dict), defaultdict(dict)
    for r in table("scores"):
        k = (r["markers"],r["view"])
        fits[k][r["model"]] = float(r["log_ratio"])
        require(r["view"] != "arms" or r["ac"]=="0", "Leaking endpoint observations")
        require(r["view"] != "direct" or r["ab"]==r["bc"]=="0", "Direct view")
    for r in table("chromosomes"):
        chrom[r["markers"],r["model"]][int(r["chrom"])] = float(r["log_ratio"])
    require(len(table("scores")) == 120 and len(table("chromosomes")) == 880, "Missing fits")
    for mode in ("all","tv"):
        for view in ("direct","arms","joint"):
            scores = fits[mode,view]
            require(scores.keys() == models.keys(), "Missing model")
            if view == "arms":
                require({m for m,v in scores.items() if max(scores.values())-v <= 1e-5}
                        == {"maternal_uncle","paternal_uncle","nephew"}, "Masked tie")
        joint = fits[mode,"joint"]
        for model, v in joint.items():
            pieces = chrom[mode,model]
            require(set(pieces) == set(range(1,23)) and abs(sum(pieces.values())-v) < 2e-6, "Joint sum")
        winners = []
        for omitted in range(23):
            # Re-sum the retained contributions independently of the subtraction in results.py.
            score = {m:sum(v for c,v in chrom[mode,m].items() if c != omitted) for m in models}
            best = max(score, key=score.get)
            require(score[best] > max(v for k,v in score.items() if models[k]["group"]!="paternal")+1e-5,
                    "Side changes")
            if omitted:
                winners.append(best)
        expected = {"paternal_uncle":22} if mode=="all" else {"paternal_uncle":15,"paternal_half_brother":7}
        require(Counter(winners) == expected, "Omission sensitivity")


def portable(people, controls):
    records = [json.loads(line) for line in (OUT/"panel.jsonl").read_text().splitlines()]
    evidence = [json.loads(line) for line in (OUT/"evidence.jsonl").read_text().splitlines()]
    ids = {r["genetic_id"]:k for k,r in people.items()}
    require(Counter(r["kind"] for r in records) == {"panel":1,"person":52,"link":146}
            and {r["id"] for r in records if r["kind"]=="person"} == ids.keys(), "Panel contents")
    require(Counter(r["kind"] for r in evidence) == {"birth":52,"arm":7} and
            {r["release"] for r in evidence} == {digest(OUT/"panel.jsonl")}, "Evidence binding")
    require({(ids[r["a"]],ids[r["b"]]) for r in evidence if r["kind"]=="arm"} == controls.keys(),
            "Unexpected evidence")
    spans = defaultdict(list)
    offsets = {int(r["chrom"]): Decimal(r["offset_cm"]) for r in table("map")}
    expected = {}
    for r in table("segments"):
        q, mode = key(r), r["mode"]
        chrom, left, right = int(r["chrom"]), int(r["first_bp"]), int(r["last_bp"])
        lo, hi = Decimal(r["start_cm"]), Decimal(r["end_cm"])
        require(left < right and lo < hi and int(r["markers"]) > 0, "Empty segment")
        spans[q, mode].append(hi-lo)
        if q in controls and mode=="all" and hi-lo >= 8:
            expected[q, int(r["segment"])] = (chrom, left, right, lo+offsets[chrom], hi+offsets[chrom])
    measured = set()
    for r in table("measures"):
        k = key(r),r["mode"]
        lengths = spans[k]
        require(len(lengths) == int(r["segments"]) and
                all(sum(x for x in lengths if x>=n)==Decimal(r["total"+str(n)]) for n in (8,12)),
                "Span totals")
        measured.add(k)
    require(measured == set(product(set(controls)|{ENDS}, ("all","ts","tv")))
            and all(not spans[ENDS,m] for m in ("all","ts","tv")), "Endpoint measurements")
    for r in records:
        if r["kind"] == "link":
            q = ids[r["a"]], ids[r["b"]]
            c,l,h,x,y = r["span"]
            require(expected.pop((q,int(r["ref"].split("/")[-1]))) == (c,l,h,Decimal(x),Decimal(y)),
                    "Untraceable panel link")
    require(not expected, "Missing panel links")
    suggestion, = table("suggestions")
    require(tuple(ids[suggestion[p]] for p in "abc") == TRIO and suggestion["measured"]=="2" and
            suggestion["chrom"]=="5" and float(suggestion["end_cm"])-float(suggestion["start_cm"])==182.5,
            "Unexpected network comparison")


def verify(builder=None, anno=None, ind=None, supplement=None):
    sources(OUT, builder)
    people, controls = samples()
    signals(people, controls)
    pedigrees()
    portable(people, controls)
    require(figure() == (HERE/"figures/families.svg").read_text(encoding="utf-8"), "Figure differs")
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        pairs(OUT, tmp)
        write(tmp, "comparisons", comparisons(OUT))
        if builder:
            network(OUT, tmp, builder)
        compare(tmp)
        if any((anno,ind,supplement)):
            require(all((anno,ind,supplement)), "Supply both metadata files and the Southern Arc supplement")
            cohort.build(anno, ind, supplement, tmp/"sources")
            compare(tmp/"sources")
    print("Verified 52 people, 1,326 pair decisions, seven controls, one further lead,",
          "20 histories, 44 omissions and the isolated panel.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("builder", "anno", "ind", "supplement"):
        cli.add_argument("--"+arg, type=Path)
    verify(**vars(cli.parse_args()))
