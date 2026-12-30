"""Audit the Study 82 release without packages, a genotype cache or a network."""

import csv
import hashlib
import itertools
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
DIGEST = "5e2e235823c35ba414d9bd3e1782ed9d243f1fc38c946b8aea6017a675251671"
N = 768
CASES = ("turnover", "persistence", "split", "bypass", "absent")


def rows(name):
    with (OUT / (name+".tsv")).open() as f:
        result = list(csv.DictReader(f, delimiter="\t"))
    assert result and all(None not in r.values() and None not in r for r in result)
    return result


def index(records, fields):
    keys = fields.split()
    d = {tuple(r[k] for k in keys): r for r in records}
    assert len(d) == len(records)
    return d


def near(a, b):
    assert abs(float(a) - b) < 1.1e-8, (a, b)


def provenance():
    h = hashlib.sha256()
    files = sorted(OUT.glob("*.tsv"))
    for f in files:
        h.update(f.name.encode()+b"\0"+f.read_bytes())
    assert h.hexdigest() == DIGEST and len(files) == 30, (len(files), h.hexdigest())
    pins = index(rows("inputs"), "input")
    for (key,), r in pins.items():
        assert len(bytes.fromhex(r["sha256"])) == 32
        if r["source"] == "Repository":
            f = HERE.parent / key
            assert hashlib.sha256(f.read_bytes()).hexdigest() == r["sha256"], key
    for i in (78, 81):
        f = next(HERE.parent.glob(f"{i}_*")) / "outputs/inputs.tsv"
        with f.open() as stream:
            prior = {r["input"]: r["sha256"] for r in csv.DictReader(stream, delimiter="\t")}
        for (key,), r in pins.items():
            if key in prior:
                assert prior[key] == r["sha256"], key
    seen = set()
    for name, a, b, drift in [("main", 0, 1920, 12), ("repeat", 1920, 2688, 12),
                              ("weak", 2688, 3456, 2), ("phase", 6000, 7920, 12)]:
        table = rows(name+"_hashes")
        assert [int(r["seed"]) for r in table] == list(range(a, b))
        for r in table:
            assert int(r["drift"]) == drift and int(r["redraws"]) >= 0
            assert len(bytes.fromhex(r["evidence_sha256"])) == 32
            assert len(bytes.fromhex(r["genomes_sha256"])) == 32
            seen.add(r["genomes_sha256"])
    assert len(seen) == 5376


def plans():
    sites, blocks = rows("sites"), rows("blocks")
    assert len({r["column"] for r in sites}) == len(sites) == 3387
    assert [sum(int(r[k]) for r in sites) for k in ("background", "focal", "regional")] == [1710, 1536, 141]
    assert all(sum(int(r[k]) for k in ("background", "focal", "regional")) == 1 for r in sites)
    assert {int(r["chr"]) for r in blocks} == set(range(1, 23))
    markers = [[int(b[k]) for k in ("anchor", "b", "c")] for b in blocks]
    flat = list(itertools.chain.from_iterable(markers))
    assert len(set(flat)) == len(flat) == 1536
    for i, ids in enumerate(markers):
        assert int(blocks[i]["block"]) == i and int(blocks[i]["stretch"]) == i//8
        for j in ids:
            assert sites[j]["chr"] == blocks[i]["chr"] and sites[j]["focal"] == "1"
            assert .05 <= float(sites[j]["reference_frequency"]) <= .95
    band = {"short": (1, .06, .44), "middle": (2, .57, .95), "long": (4, 1.77, 2.15)}
    used = defaultdict(list)
    for w in rows("windows"):
        t = w["distance"]
        bit, low, high = band[t]
        a, b = int(w["first"]), int(w["second"])
        assert a < b and a ^ bit == b and blocks[a]["chr"] == blocks[b]["chr"]
        used[t].extend([a, b])
        d = [float(sites[j]["cm"])-float(sites[i]["cm"]) for i in markers[a] for j in markers[b]]
        assert low <= min(d) and max(d) <= high
        for k, stat in zip(("min_cm", "mean_cm", "max_cm"), (min(d), sum(d)/9, max(d))):
            near(w[k], stat)
    assert all(sorted(used[t]) == list(range(512)) for t in band)
    masks = rows("masks")
    assert len({r["roster_index"] for r in masks}) == len(masks) == 776
    assert Counter(int(r["site"]) for r in masks if r["held"] == "0") == {0: 50, 1: 102, 2: 316, 3: 304}
    atlas = rows("atlas")
    assert len(atlas) == 449 and sum(len(r["haplotypes"].split(",")) for r in atlas) == 452
    assert sum(int(r["variable"]) >= 2 for r in atlas) == 54
    assert sum(r["total"] == r["variable"] for r in atlas) == 26
    assert sum(int(r["pairs"]) for r in atlas) == 151
    assert {int(x) for r in atlas if int(r["pairs"]) for x in r["variable_columns"].split(",")} == {
        int(r["column"]) for r in sites if r["regional"] == "1"}


def results(prefix):
    suffix = "gap view set target method"
    performance = index(rows(prefix+"performance"), suffix+" history")
    limits = index(rows(prefix+"limits"), suffix)
    assert len(performance) == 5*len(limits) and len(limits) == (160 if prefix else 478)
    for k, r in limits.items():
        count = (6, 6, 4, 0, 0) if k[3] == "edge" else (2, 2, 0, 0, 0)
        errors = []
        for name, positives in zip(CASES, count):
            item = performance[k+(name,)]
            n = int(item["true"])
            hits, wrong, err = [int(item[q]) for q in ("hits", "wrong", "error_seeds")]
            candidates = N*(32 if k[3] == "edge" else 64)
            assert int(item["candidates"]) == candidates and int(item["seeds"]) == N
            assert n == N*positives and 0 <= hits <= n and 0 <= err <= wrong <= candidates-n
            assert bool(err) == bool(wrong)
            errors.append(err)
            if n:
                near(item["recall"], hits/n)
                assert 0 <= float(item["forced"]) <= 1
            else:
                assert item["recall"] == item["forced"] == "NA"
        assert max(errors) <= int(r["any_error"]) <= sum(errors)
        near(r["rate"], int(r["any_error"])/N)
        if k[3] == "corridor":
            assert float(r["rate"]) <= .05
    contrasts = index(rows(prefix+"contrasts"), suffix+" baseline")
    bank = "phase" if prefix else "main"
    simple = [r for r in rows("pairs_only") if r["set"] == bank]
    assert len(index(simple, "gap view distance")) == (18 if prefix else 30)
    for r in simple:
        key = (r["gap"], r["view"], bank, "corridor", "sites", "turnover")
        assert int(r["columns"]) == 14 and r["baseline"] == performance[key]["hits"]
        near(r["gain"], (int(r["hits"])-int(r["baseline"]))/(2*N))
        assert int(r["any_error_seeds"])/N <= .05
    for k, r in contrasts.items():
        a, b = [performance[k[:4]+(key, "turnover")] for key in k[4:]]
        delta = int(a["hits"])-int(b["hits"])
        near(r["gain"], delta/int(a["true"]))
        near(r["rank_gain"], float(a["forced"])-float(b["forced"]))
        assert int(r["helped"])+int(r["hurt"]) <= N
        assert -1 <= float(r["low"]) <= float(r["high"]) <= 1
    for r in rows(prefix+"support"):
        assert 0 <= int(r["shared"]) <= int(r["possible"])
        assert bool(int(r["unsupported"])) == (int(r["minimum"]) == 0)
    for r in rows(prefix+"similarity"):
        assert int(r["pairs"]) == 6*N
        near(r["win"], (int(r["correct"])+.5*int(r["ties"]))/(6*N))
    for r in rows(prefix+"positions"):
        assert int(r["turnover"]) > 0 and int(r["split"]) > 0
    if prefix:
        assert len({r["scores_sha256"] for r in rows("phase_scores")
                    if r["method"] == "sites" and r["view"] in ("phase8", "error10", "error25")}) == 1
        key = ("100", "phase8", "phase", "corridor", "changing")
        for baseline in ("sites", "shuffled", "phase_control"):
            assert float(contrasts[key+(baseline,)]["low"]) > 0
        assert float(contrasts[key+("sites",)]["gain"]) >= .05
        assert float(contrasts[key+("fixed",)]["low"]) < 0
        return
    totals, labels = defaultdict(Counter), {}
    for r in rows("calls"):
        k = tuple(r[f] for f in suffix.split())
        seed = int(r["seed"])
        key = k[:4]+(seed,)
        truth, call = [int.from_bytes(bytes.fromhex(r[x]), "little") for x in ("truth_hex", "accepted_hex")]
        assert labels.setdefault(key, truth) == truth and truth.bit_count() == (6 if k[3]=="edge" else 2)
        assert call.bit_length() <= (32 if k[3]=="edge" else 64)
        totals[k].update(seeds=1, hits=(call & truth).bit_count(), wrong=(call & ~truth).bit_count())
    assert len(totals) == 52
    for k, c in totals.items():
        assert c["seeds"] == N
        assert all(c[v] == int(performance[k+("turnover",)][v]) for v in ("hits", "wrong"))
    for r in rows("decision"):
        key = ("50", "sparse8", "main", "corridor", r["model"], r["baseline"])
        q = contrasts[key]
        assert q["gain"] == r["gain"] and float(q["high"]) < .05 and r["useful"] == "0"


if __name__ == "__main__":
    assert __debug__, "Run with Python assertions enabled"
    provenance()
    plans()
    for prefix in ("", "phase_"):
        results(prefix)
    assert sum(int(r["intervals"]) for r in rows("crossovers")) == 3386
    assert all(float(r["max_error"]) < .015 for r in rows("crossovers"))
    assert all(float(r["max_error"]) < 2e-7 for r in rows("arithmetic"))
    pos = index(rows("positive"), "view measurement")
    assert float(pos["ideal16", "short_swap"]["win"]) > .9
    print("Verified 30 tables, 5,376 distinct networks, matched sites and distances, all candidate counts,")
    print("primary decisions, simulation controls and the independent 200-generation phase comparison.")
