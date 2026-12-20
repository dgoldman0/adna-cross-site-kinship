"""Verify the Guam–Saipan read follow-up from the public tables alone."""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isclose
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from epi_download import url
from marianas_download import FILES, IDS, LIBRARIES, PROJECT
from marianas_figure import OUTPUT, draw
from saipan_regions import STUDIES, decode, intersection
from verify_pedigree import ARMS, FIELDS, check_maps, check_simulations
from verify_saipan import MODES, check_comparisons, check_selections, check_totals

ROOT = Path(__file__).resolve().parent
PAIR = tuple(x+".AG" for x in IDS)
REL = "I24507.AG"
TARGET = ("chr15", "chr22")


def key(r):
    return r["id1"], r["id2"]


def check_inputs(get, data, meta):
    sources = data("sources")
    assert len(sources) == 9 and sources[:3] == get("pacific/sources")
    for r in sources[3:]:
        path = (ROOT.parent/"02_pacific/outputs/pooled" if r["input_id"] == "controls.tsv"
                else ROOT/"outputs")/r["input_id"]
        assert path.stat().st_size == int(r["size_bytes"])
        assert sha256(path.read_bytes()).hexdigest() == r["sha256"]
    for r, (run, name, size, md5) in zip(data("inputs"), FILES, strict=True):
        assert r["input_id"] == name and r["run"] == run and r["project"] == PROJECT
        assert r["url"] == url(run, name) and int(r["size_bytes"]) == size and r["md5"] == md5
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"])
    for i, row in enumerate(data("specimens")):
        assert row["genetic_id"] == PAIR[i] and row["master_id"] == IDS[i]
        assert all(meta[PAIR[i]][k] == v for k, v in row.items())
        assert ("P8348", "P8410")[i] in row["skeletal_code"]
        assert row["sex"] == "FM"[i] and row["mt_haplo"] == ("E1a1b", "E2a")[i]
        assert row["aadr_family_rel"] == ("..", "2.5d:I24507:I24607")[i]
    assert len(data("specimens")) == 2 and len(data("recounts")) == 12
    assert len(data("identity")) == 44
    for i, (person, r) in enumerate(zip(IDS, data("quality"), strict=True)):
        assert r["person"] == person and r["library"] == LIBRARIES[i] and int(r["groups"]) == (5, 3)[i]
        assert int(r["sites"]) == 1229976 and r["nonunique"] == "0"
        assert 0 < int(r["filtered"]) <= int(r["primary"])
        assert 0 < int(r["heterozygous"]) < int(r["calls"]) <= int(r["dp6"])
        assert int(r["dp6"]) <= int(r["covered"]) <= int(r["raw_sites"]) <= int(r["sites"])
        assert sum(int(r[k]) for k in ("first", "second", "other")) == int(r["filtered_bases"])
        assert 0 < int(r["filtered_bases"]) <= int(r["raw_bases"])
        n = int(r["archive_homo_sites"])
        matches = int(r["concordant"])
        assert (n, matches) == ((94563, 94425), (259622, 259249))[i]
        assert .95*n <= matches <= n
        assert int(r["required"]) == 100000 and int(r["passes"]) == int(n >= 100000) == i
        by_chrom = [v for v in data("identity") if v["person"] == PAIR[i]]
        assert sum(int(v["observed"]) for v in by_chrom) == n
        assert sum(int(v["matched"]) for v in by_chrom) == matches
        for c, v in enumerate(by_chrom, 1):
            assert int(v["chrom"]) == c and int(v["comparisons"]) == 120
            assert v["runner"] != PAIR[i] and v["runner"] in meta
            for prefix in ("", "next_"):
                rate = int(v[prefix+"matched"])/int(v[prefix+"observed"])
                assert isclose(rate, float(v[prefix+"agreement"]), abs_tol=6e-9)
            assert .95 <= float(v["agreement"]) <= 1 and 0 <= rate < float(v["agreement"])
        assert len(by_chrom) == 22
        assert isclose(float(r["concordance"]), int(r["concordant"])/n, abs_tol=6e-8)
        windows = [v for v in data("recounts") if v["person"] == person]
        assert sorted(int(v["chrom"]) for v in windows) == [4, 9, 11, 13, 15, 22]
        for v in windows:
            assert int(v["end_bp"])-int(v["start_bp"]) == 249999 and int(v["sites"]) > 0
            assert 0 < int(v["filtered_bases"]) <= int(v["raw_bases"])
            if v["chrom"] in ("15", "22"):
                span, = [s for s in data("intervals") if s["region"] == "chr"+v["chrom"]]
                assert int(span["first_bp"]) <= int(v["start_bp"]) < int(v["end_bp"]) <= int(span["last_bp"])


def check_regions(get, data):
    previous = {r["study"]: r for r in get("stability/pairs") if key(r) == PAIR}
    forward = {s: decode(previous[s]["baseline"]) for s in STUDIES}
    spans = {f"chr{c}": (c, x, y) for c, x, y in intersection(*forward.values())}
    assert spans == {"chr15": (15, 4766, 8865), "chr22": (22, 4594, 6913)}
    for s, row in zip(STUDIES, data("screening"), strict=True):
        ref, = [r for r in get(f"regional/{s}/checks") if key(r) == PAIR]
        assert row["study"] == s and row["ratio"] == previous[s]["ratio"]
        assert (row["overlap"], row["tv"]) == (ref["overlap"], ref["tv"])
        assert row["trigger"] == previous[s]["trigger"] == "0"
        assert row["votes"] == previous[s]["priority_votes"] == ("3" if s == "pooled" else "5")
        assert row["density_votes"] == previous[s]["density_votes"]
        assert sorted(range(1, 23), key=lambda i: float(row[f"chr{i}"]))[:2] == [22, 15]
        assert min(float(row[f"chr{i}"]) for i in range(1, 23)) > .8
        spans.update({f"{s}{c}": (c, a, b) for c, a, b in forward[s]})
        spans["window_"+s], = decode(previous[s]["priority_window"])
    totals, bins = data("coverage"), data("bins")
    fields = check_totals(totals)
    check_totals(bins)
    counts = {(r["region"], r["markers"]): r for r in totals}
    assert len(counts) == len(totals) == 38 and len(data("intervals")) == len(spans) == 8
    assert [counts["genome", m]["retained"] for m in MODES] == ["324650", "59078"]
    for r in data("intervals"):
        name = r["region"]
        c, x, y = spans[name]
        assert (int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"])) == (c, x/100, y/100)
        assert float(r["length_cm"]) == (y-x)/100
        assert r["targets"] == counts[name, "all"]["targets"]
        assert r["controls"] == counts[name+"_outside", "all"]["targets"]
        for m in MODES:
            v = [b for b in bins if b["region"] == name and b["markers"] == m]
            assert [float(b["lo_cm"]) for b in v] == [i/100 for i in range(x, y, 500)]
            assert [float(b["hi_cm"]) for b in v] == [min(i+500, y)/100 for i in range(x, y, 500)]
            for k in fields:
                assert int(counts[name, m][k]) == sum(int(b[k]) for b in v)
                assert counts[name+"_outside", m][k] == counts[f"chr{c}_outside", m][k]
    for suffix in ("", "_outside"):
        for k in fields:
            for m in MODES:
                assert int(counts["both"+suffix, m][k]) == sum(int(counts[t+suffix, m][k]) for t in TARGET)
    regions = [*spans, "both"]
    check_comparisons(data, counts, regions, spans, 118)
    check_selections(get, data, regions, lambda r: key(r) == PAIR)


def check_local(get, data, meta):
    families = {r["genetic_id"]: r["family"] for r in get("background/families") if r["study"] == "pooled"}
    known = set()
    for r in get("../../02_pacific/outputs/pooled/controls"):
        if r["control"] == "self":
            continue
        a, b = sorted(key(r))
        x, y = sorted((families[a], families[b]), key=int)
        if x != y:
            families = {k: x if v == y else v for k, v in families.items()}
        if a in meta and b in meta:
            known.add((a, b))
    assert len(known) == 110 and (REL, PAIR[1]) in known and PAIR not in known
    omitted = {families[v] for v in PAIR}
    winners = {}
    for k in sorted(meta, key=lambda v: (-int(meta[v]["snps_1240k"]), v)):
        winners.setdefault(families[k], k)
    assert len(winners) == 56 and len(omitted) == 2
    guam = {k for k in meta if meta[k]["country"] == "Guam"}
    saipan = set(meta)-guam
    assert (len(guam), len(saipan)) == (75, 45)
    assert len(data("members")) == len(meta) == 120
    for k, r in zip(sorted(meta), data("members"), strict=True):
        assert r["person"] == k and r["family"] == families[k] and r["markers"] == meta[k]["snps_1240k"]
        assert r["island"] == ("Guam" if k in guam else "Saipan")
        assert int(r["outside"]) == (families[k] not in omitted)
        assert int(r["representative"]) == (k in winners.values())
        assert int(r["reference"]) == int(r["outside"])*int(r["representative"])
    rows = data("local")
    assert len(rows) == 3485 and {key(r) for r in rows} == set(product(guam, saipan)) | known
    for r in rows:
        a, b = key(r)
        assert int(r["refs"]) == len(winners)-len({families[a], families[b]})
        assert int(r["markers"]) > 0
        assert 0 <= float(r["longest"]) <= float(r["total8"])
        assert float(r["total8"]) >= float(r["total12"]) >= 12*int(r["n12"])
        assert int(r["segments"]) >= int(r["n12"])
        assert 0 <= float(r["both"]) <= min(64.18, float(r["total8"]))
        assert isclose(float(r["both"]), float(r["chr15"])+float(r["chr22"]))
        if (a, b) in known:
            assert families[a] == families[b] and (a in guam) == (b in guam)
            tags = [s.split(":")[0] for s in meta[a]["aadr_family_rel"].split(",")
                    if set(s.split(":")[1:]) == {meta[a]["master_id"], meta[b]["master_id"]}]
            tag, = tags
            if "-" in tag:
                assert r["group"] == "parent"
            elif " " in tag:
                assert r["group"] == "siblings"
            else:
                assert r["group"] == {"1.0d": "degree1", "2.0d": "degree2", "2.5d": "degree2or3"}[tag]
        else:
            assert r["group"] == ("linked" if {families[a], families[b]} & omitted else "background")
    base = [r for r in rows if r["group"] == "background"]
    assert len(base) == 2960
    focus, = [r for r in rows if key(r) == PAIR]
    for k, r in zip((*FIELDS, *TARGET, "both"), data("ranks"), strict=True):
        value = float(focus[k])
        greater = sum(float(v[k]) > value for v in base)
        equal = sum(float(v[k]) == value for v in base)
        assert r["measure"] == k and float(r["observed"]) == value and int(r["background"]) == len(base)
        assert int(r["positive"]) == sum(float(v[k]) > 0 for v in base)
        assert (int(r["greater"]), int(r["equal"])) == (greater, equal)
        assert (int(r["first"]), int(r["last"])) == (greater+1, greater+equal+1)
    return known, focus


def check_triad(data):
    targets = [r for r in data("intervals") if r["region"] in TARGET]
    masks = []
    labels = ["/".join(q) for q in (PAIR, (PAIR[0], REL), (REL, PAIR[1]))]+["three_way"]
    for label, r in zip(labels, data("triad"), strict=True):
        assert r["comparison"] == label
        parts = [] if r["intervals"] == "none" else [s.split(":") for s in r["intervals"].split(",")]
        mask = {(c, i) for c, x, y in parts for i in range(int(2*float(x)), int(2*float(y)))}
        assert float(r["total8"]) == len(mask)/2
        for t in targets:
            amount = sum(max(0, min(float(y), float(t["end_cm"]))-max(float(x), float(t["start_cm"])))
                         for c, x, y in parts if c == t["chrom"])
            assert isclose(amount, float(r[t["region"]]))
        if label != "three_way":
            row, = [v for v in data("local") if "/".join(key(v)) == label]
            assert all(row[k] == r[k] for k in ("total8", "chr15", "chr22", "both"))
            masks.append(mask)
        else:
            assert mask == set.intersection(*masks)


def verify_marianas(get):
    def data(name):
        return get("marianas/"+name)
    meta = {r["genetic_id"]: r for r in get("../../02_pacific/outputs/pooled/roster")
            if r["role"] == "PRIMARY" and r["period"] == "late" and
            ("Saipan" in r["locality"] or r["country"] == "Guam")}
    check_inputs(get, data, meta)
    check_regions(get, data)
    known, focus = check_local(get, data, meta)
    check_triad(data)
    targets = [r for r in data("intervals") if r["region"] in TARGET]
    scans = check_maps(data, (*ARMS, "guam_refs", "saipan_refs"), targets, recurrent=False)
    assert all(scans["single"][k] == focus[k] for k in (*FIELDS, "markers", "segments"))
    expected = {"parent": {"direct_1"}, "siblings": {"full_1"}, "degree1": {"direct_1", "full_1"},
                "degree2": {"direct_2", "full_2", "half_2"},
                "degree2or3": {f"{a}_{i}" for a in ("direct", "full", "half") for i in (2, 3)}}
    fits, groups, recovered = check_simulations(data, scans, known, expected)
    check_results(data, fits, groups, recovered)
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Guam–Saipan intervals, reads, 3,375 cross-island scans, 110 controls and simulations verified.")


def check_results(data, fits, groups, recovered):
    assert [r["sha256"] for r in data("inputs")] == [
        "d336981d3fa87f9cd54394be712ce81ee4b199c858243b8335625fdd9048cfed",
        "9289b7ef3ddad40e16dcfb924ebec10828f5b565b12d5bd2e79030f8aaced8d1",
        "34fadf8d9e9b7299d1bf38cfc6dcf7e696e0fc639ab3344d605dd9373b0b99c9",
        "6da2d950f5333b152f77078af1bd0c1e40a1583e261a1d2a9ba2f21c6bd34035"]
    contrast = {(r["region"], r["markers"], r["subset"], r["metric"]): r
                for name in ("contrasts", "placement") for r in data(name)}
    for k, counts in [(("both", "all", "all", "opposite"), (2454, 1, 35.061415)),
                      (("both", "all", "all", "strict"), (407, 0, 5.420455)),
                      (("both", "all", "skip_original", "opposite"), (1084, 0, 28.963242)),
                      (("both", "all", "skip_every", "opposite"), (68, 0, .285714)),
                      (("both", "tv", "all", "opposite"), (469, 1, .75))]:
        assert tuple(float(contrast[k][j]) for j in ("matched", "seen", "expected")) == counts
    primary = [r for r in data("segments") if r["arm"] == "reads"]
    assert len(primary) == 15 and len({r["chrom"] for r in primary}) == 10
    assert isclose(sum(float(r["original_cm"]) for r in primary), 64.18)
    assert [sum(int(r[k]) for r in primary) for k in ("called", "opposite", "high", "strict")] == [
        10804, 9, 1823, 2]
    assert [float(r["total8"]) for r in data("scans")] == [336, 142, 182, 364, 336, 296.5, 328, 413.5, 325]
    cross = sorted((r for r in data("local") if r["group"] in ("linked", "background")),
                   key=lambda r: -float(r["total8"]))
    assert [(key(r), float(r["total8"])) for r in cross[:3]] == [
        (PAIR, 182), ((PAIR[0], "I24508.AG"), 170.5), ((PAIR[0], "I24500.AG"), 140.5)]
    background = [r for r in cross if r["group"] == "background"]
    assert max(float(r["total8"]) for r in background) == 125.5
    assert sum(int(r["markers"]) > int(cross[0]["markers"]) for r in background) == 1427
    for person, cm, lo, hi in (("I24508.AG", 170.5, 2, 2), ("I24500.AG", 140.5, 3, 3),
                               (REL, 110.5, 14, 14), ("I24504.AG", 71., 88, 91)):
        row = groups[PAIR[0], person]
        assert float(row["total8"]) == cm and float(row["both"]) == 0
        assert row["group"] == "linked"
        assert 1+sum(float(v["total8"]) > cm for v in cross) == lo
        assert sum(float(v["total8"]) >= cm for v in cross) == hi
        if person != REL:
            assert groups[tuple(sorted((REL, person)))]["group"] == "degree2or3"
    assert data("triad")[-1]["intervals"] == "none"
    assert Counter(groups[q]["group"] for q in recovered) == dict(
        parent=6, siblings=5, degree1=2, degree2=19, degree2or3=63)
    assert len({key(r) for r in data("matched") if float(r["initial"]) >= .05}) == 92
    assert all(int(r["farther"]) == 0 for r in fits if r["model"] == "background")
    assert all(r["compatible"] == "1" for r in fits if r["model"] in ("full_4", "full_5", "double_5_5"))
    assert all((r["compatible"] == "1") == (r["arm"] == "tv") for r in fits if r["model"] == "full_3")
    assert sum(r["compatible"] == "1" and r["arm"] == "reads" for r in fits) == 15
