"""Check the published Saipan reconstruction and simulation tables without raw reads."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from pedigree_figure import OUTPUT, draw
from saipan_regions import PAIR, decode

ROOT = Path(__file__).resolve().parent
ARMS = ("reads", "tv", "single", "cost8", "cost12", "sparse", "all_refs")
TESTS = ("reads", "no_extra", "lower_error", "tv", "cost8", "cost12", "single")
FIELDS = ("total8", "total12", "n12", "longest")


def check_inputs(get, data):
    sources = data("sources")
    assert sources[:3] == get("pacific/sources")
    paths = [ROOT/"outputs/background/families.tsv", ROOT.parent/"02_pacific/outputs/pooled/controls.tsv",
             *(ROOT/"outputs/saipan"/(name+".tsv") for name in
               ("specimens", "screening", "intervals", "inputs", "recounts", "quality"))]
    for path, row in zip(paths, sources[3:], strict=True):
        assert row["input_id"] == path.name and int(row["size_bytes"]) == path.stat().st_size
        assert row["sha256"] == sha256(path.read_bytes()).hexdigest()
    local = {r["genetic_id"]: r for r in get("../../02_pacific/outputs/pooled/roster")
             if "Saipan" in r["locality"] and r["role"] == "PRIMARY"}
    members = {r["person"]: r for r in data("members")}
    assert set(local) == set(members) and len(members) == 45
    assert sorted(k for k, r in members.items() if r["focal"] == "1") == list(PAIR)
    ignore = {members[k]["family"] for k in PAIR}
    winners = set()
    for k in sorted(local, key=lambda k: (-int(local[k]["snps_1240k"]), k)):
        assert local[k]["snps_1240k"] == members[k]["markers"]
        fam = members[k]["family"]
        if fam not in ignore:
            winners.add(k)
            ignore.add(fam)
    assert len(winners) == 29 and winners == {k for k, r in members.items() if r["reference"] == "1"}
    known = {tuple(sorted((r["id1"], r["id2"]))) for r in get("../../02_pacific/outputs/pooled/controls")
             if r["control"] != "self" and r["id1"] in local and r["id2"] in local}
    pairs = data("local")
    assert len(pairs) == 903
    assert Counter(r["group"] for r in pairs) == dict(background=875, linked=9, parent=3,
                                                     siblings=3, degree2or3=13)
    for r, pair in zip(pairs, combinations(sorted(set(local)-set(PAIR)), 2), strict=True):
        a, b = pair
        assert (r["id1"], r["id2"]) == pair
        assert (r["group"] == "background") == (members[a]["family"] != members[b]["family"])
        assert (r["group"] in ("parent", "siblings", "degree2or3")) == (pair in known)
        assert int(r["refs"]) == 29-len({members[k]["family"] for k in pair} &
                                        {members[k]["family"] for k in winners})
        assert float(r["total8"]) >= float(r["total12"]) >= 12*int(r["n12"])
        assert float(r["total8"]) >= float(r["longest"]) >= 0
    return known


def check_maps(data, arms, spans, recurrent=True):
    maps = {int(r["chrom"]): r for r in data("maps")}
    assert list(maps) == list(range(1, 23))
    for r in maps.values():
        assert 2*(float(r["end"])-float(r["start"])) == int(r["bins"])
    scans = {r["arm"]: r for r in data("scans")}
    assert tuple(scans) == arms
    intervals = data("segments")
    masks = {key: set() for key in arms}

    def region(r):
        return {(int(r["chrom"]), j) for j in range(round(2*float(r["start"])), round(2*float(r["end"])))}

    for r in intervals:
        c, start, end = int(r["chrom"]), float(r["start"]), float(r["end"])
        assert float(maps[c]["start"]) <= start < end <= float(maps[c]["end"])
        assert float(r["cm"]) == end-start >= 8 and float(r["score"]) > 0
        assert 0 < int(r["first_bp"]) < int(r["last_bp"]) and int(r["markers"]) > 0
        assert 0 <= int(r["strict"]) <= int(r["opposite"]) <= int(r["called"])
        assert int(r["strict"]) <= int(r["high"]) <= int(r["called"])
        assert 0 <= int(r["tv_opposite"]) <= int(r["opposite"])
        key = r["arm"]
        assert not (region(r) & masks[key])
        masks[key].update(region(r))
        overlaps = [(False, "original_cm")]
        if recurrent:
            overlaps.append((True, "recurrent_cm"))
        for core, field in overlaps:
            old = [t for t in spans if t["chrom"] == r["chrom"]
                   and (t["region"] == "core") == core]
            length = sum(max(0., min(end, float(t["end_cm"]))-max(start, float(t["start_cm"]))) for t in old)
            assert abs(float(r[field])-length) < 1e-6
    for r in intervals:
        for k in arms:
            assert float(r["with_"+k]) == len(region(r) & masks[k])/2
    for key, row in scans.items():
        lengths = [float(s["cm"]) for s in intervals if s["arm"] == key]
        large = [v for v in lengths if v >= 12]
        assert len(lengths) == int(row["segments"])
        assert [float(row[k]) for k in FIELDS] == [sum(lengths), sum(large), len(large), max(lengths, default=0)]
        assert len(masks[key] & masks["reads"])/2 == float(row["shared_primary"])
    return scans


def check_scans(get, data):
    scans = check_maps(data, ARMS, get("saipan/intervals"))
    intervals = data("segments")
    main = [r for r in intervals if r["arm"] == "reads"]
    assert len(main) == 34 and len({r["chrom"] for r in main}) == 18
    assert [sum(int(r[k]) for r in main) for k in ("called", "opposite", "high", "strict")] == [
        60584, 36, 27048, 6]
    assert [float(scans["reads"][k]) for k in FIELDS] == [866, 801.5, 27, 79]
    assert float(scans["single"]["total8"]) == 599.5
    assert max(float(r["total8"]) for r in data("local") if r["group"] == "background") == 289
    return scans


def pedigree_models():
    expected = {"background": (0., 0.)}
    for kind in ("direct", "full", "half"):
        for d in range(1+(kind == "half"), 8):
            expected[f"{kind}_{d}"] = (2.**(1-d), 0.)
    expected["full_1"] = (.5, .25)
    for a, b in combinations_with_replacement(range(4, 8), 2):
        both = 2.**(2-a-b)
        expected[f"double_{a}_{b}"] = (2.**(1-a)+2.**(1-b)-2*both, both)
    return expected


def complete(rows, keys, wanted):
    actual = [tuple(r[k] for k in keys) for r in rows]
    assert set(actual) == wanted and len(actual) == len(wanted)


def check_simulations(data, scans, known, wanted):
    expected = pedigree_models()
    for i, r in enumerate(data("transmission")):
        assert int(r["seed"]) == 2459124692+i and int(r["replicates"]) == 8192
        shares = expected[r["model"]]
        for k, value in zip(("one", "two"), shares, strict=True):
            assert float(r["expected_"+k]) == value
            assert abs(float(r["observed_"+k])-value) <= 6*float(r["se_"+k])+1e-7
    assert [r["model"] for r in data("transmission")] == list(expected)
    for name in ("transmission", "banks", "matched"):
        assert all(re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in data(name))
    banks = ("reads", "lower_error", "tv", "single")
    complete(data("banks"), ("bank", "copies"), {(b, str(i)) for b in banks for i in range(3)})
    for b in banks:
        rows = [r for r in data("banks") if r["bank"] == b]
        assert all(r["replicates"] == "128" and r["sites"] == scans["reads" if b == "lower_error" else b]["markers"]
                   for r in rows)
        x, y, z = [float(r["mean_log_ratio"]) for r in rows]
        assert x < 0 < y < z
    fits = data("fits")
    complete(fits, ("arm", "model"), {(a, m) for a in TESTS for m in expected})
    for r in fits:
        row = scans.get(r["arm"], scans["reads"])
        assert int(r["calibration"]) == 4096 and 0 <= int(r["farther"]) <= 4096
        assert abs(float(r["tail"])-(1+int(r["farther"]))/4097) <= 5.1e-8
        for k in FIELDS:
            assert float(r[k]) == float(row[k])
            assert 0 <= float(r[k+"_05"]) <= float(r[k+"_50"]) <= float(r[k+"_95"])
    complete(data("confusion"), ("generated", "tested"), {(a, b) for a in expected for b in expected})
    for r in data("confusion"):
        assert r["held_out"] == "512" and 0 <= int(r["compatible"]) <= 512
        if r["generated"] == r["tested"]:
            assert int(r["compatible"]) >= 460
    complete(data("controls"), ("id1", "id2", "model"), {(*q, m) for q in known for m in expected})
    for r in fits+data("controls")+data("matched"):
        assert 0 <= float(r["tail"]) <= 1 and int(r["compatible"]) == (float(r["tail"]) >= .05)
    old = {(r["id1"], r["id2"], r["model"]): r for r in data("controls")}
    groups = {(r["id1"], r["id2"]): r for r in data("local")}
    complete(data("matched"), ("id1", "id2", "model"),
             {(*q, m) for q in known for m in wanted[groups[q]["group"]]})
    for r in data("matched"):
        q = (r["id1"], r["id2"])
        assert r["initial"] == old[(*q, r["model"])]["tail"]
        assert all(r[k] == groups[q][k] for k in ("markers", "total8", "group"))
        assert float(r["p05"]) <= float(r["median"]) <= float(r["p95"])
    recovered = {q for q in known if any((r["id1"], r["id2"]) == q and r["compatible"] == "1"
                                         for r in data("matched"))}
    return fits, groups, recovered


def check_models(data, scans, known):
    expected = pedigree_models()
    wanted = {"parent": {"direct_1"}, "siblings": {"full_1"},
              "degree2or3": {m for m in expected if not m.startswith("double_") and m[-1] in "23"}}
    fits, groups, recovered = check_simulations(data, scans, known, wanted)
    assert all(re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in data("two_simulated"))
    ok = {r["model"] for r in fits if r["arm"] == "reads" and r["compatible"] == "1"}
    assert ok == {"direct_3", "half_3", "full_3", "double_4_4", "double_4_5"}
    assert all(r["compatible"] == "0" for r in fits if r["model"] == "background")
    assert all(r["compatible"] == "1" for r in fits if r["model"] in ok)
    assert Counter(groups[q]["group"] for q in recovered) == dict(parent=1, siblings=3, degree2or3=11)
    results = {(r["generated"], r["tested"]): int(r["compatible"]) for r in data("confusion")}
    assert results["full_3", "double_4_4"] == 477 and results["double_4_4", "full_3"] == 490
    extra = {r["arm"]: r for r in data("two_copy")}
    assert tuple(extra) == TESTS[:-1]
    assert [r["intervals"] for r in extra.values() if r["intervals"] != "none"] == ["15:59.0-67.0"]
    assert extra["tv"]["total8"] == "8.0" and extra["reads"]["total8"] == "0.0"
    detections = {r["model"]: int(r["detected"]) for r in data("two_simulated") if r["arm"] == "reads"}
    assert [detections[k] for k in ("full_3", "double_4_4", "double_4_5")] == [2755, 7633, 6353]
    for r in extra.values():
        lengths = []
        if r["intervals"] != "none":
            for s in r["intervals"].split(","):
                c, a, b = re.fullmatch(r"(\d+):(-?[\d.]+)-(-?[\d.]+)", s).groups()
                assert 1 <= int(c) <= 22 and float(b)-float(a) >= 8
                lengths.append(float(b)-float(a))
        assert [float(r[k]) for k in FIELDS] == [sum(lengths), sum(v for v in lengths if v >= 12),
                                                   sum(v >= 12 for v in lengths), max(lengths, default=0)]
        assert 0 <= float(r["overlap"]) <= float(r["total8"])
    complete(data("two_simulated"), ("arm", "model"), {(a, m) for a in extra for m in expected})
    for r in data("two_simulated"):
        n = int(r["replicates"])
        assert n == 8192 and abs(float(r["rate"])-int(r["detected"])/n) <= 5.1e-8
        for k in ("at_least_total", "at_least_longest"):
            assert 0 <= int(r[k]) <= n
            if float(extra[r["arm"]]["total8"]) == 0:
                assert int(r[k]) == n


def check_screen(get, data, known):
    # Distinguish missing a scan threshold from missing an annotated degree.
    fit = {(r["id1"], r["id2"]) for r in data("matched") if r["compatible"] == "1"}
    for study, missed, recovered, votes in (("pooled", 3, 1, 20), ("late", 5, 3, 19)):
        rows = {(r["id1"], r["id2"]): r for r in get("background/pairs") if r["study"] == study}
        assert rows[PAIR]["trigger"] == rows[PAIR]["flag"] == "1" and PAIR not in known
        below = {pair for pair in known if rows[pair]["trigger"] == "0"}
        assert len(below) == missed and len(below & fit) == recovered
        assert all(r["group"] == "degree2or3" for r in data("local")
                   if (r["id1"], r["id2"]) in below)
        example = ("I24500.AG", "I24507.AG")
        assert example in below & fit and int(rows[example]["votes"]) == votes
        draws = [r for r in get("stability/draws") if r["study"] == study and r["arm"] == "priority"
                 and (r["id1"], r["id2"]) == example]
        assert len(draws) == 20
        assert sum(any(c == 11 and a <= 8000 and b >= 9200 for c, a, b in decode(r["intervals"]))
                   for r in draws if r["joint"] == "1") == votes


def verify_pedigree(get):
    def data(name):
        return get("pedigree/"+name)
    known = check_inputs(get, data)
    scans = check_scans(get, data)
    check_models(data, scans, known)
    check_screen(get, data, known)
    ET.parse(OUTPUT)
    assert draw() == OUTPUT.read_text(encoding="utf-8")
    print("Saipan maps, 903 local comparisons, 31 transmission models, sensitivity and controls verified.")
