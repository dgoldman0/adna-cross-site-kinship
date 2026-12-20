"""Verify Epi read summaries using only the checked-in tables."""
import re
from itertools import combinations
from math import isclose
import xml.etree.ElementTree as ET

from epi_download import FILES, url
from epi_reads_figure import draw, OUTPUT


def rate(row, column, numerator, denominator):
    if denominator == 0:
        assert row[column] == "NA"
    else:
        assert isclose(float(row[column]), numerator/denominator, abs_tol=6e-7)


def check_rates(row, prefix=""):
    def value(k):
        return float(row[prefix+k])
    for name, event, base in (("rate", "observed", "sites"), ("control_rate", "control_events", "control_sites"),
                              ("focal_rate", "seen", "matched"), ("matched_rate", "expected", "matched")):
        assert 0 <= value(event) <= value(base)
        rate(row, prefix+name, value(event), value(base))
    assert value("matched") <= value("sites")
    assert value("seen") <= value("observed")


def verify_reads(get):
    def rows(name):
        return get("epi_reads/"+name)

    for r, (run, name, size, md5) in zip(rows("inputs"), FILES, strict=True):
        assert r["input_id"] == name and r["run"] == run and r["project"] == "PRJEB24938"
        assert int(r["size_bytes"]) == size and r["md5"] == md5 and r["url"] == url(run, name)
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"])
    intervals = rows("intervals")
    spans = {r["region"]: r for r in intervals}
    assert len(intervals) == 4 and set(spans) == {"chr9", "chr13", "chr4", "chr11"}
    by_direction = {"forward": ["chr9", "chr13"], "reverse": ["chr4", "chr11"]}
    for name, r in spans.items():
        assert name in by_direction[r["direction"]] and name == "chr"+r["chrom"]
        test = "plain_regional" if r["direction"] == "forward" else "reverse"
        tracts = [t for t in get("epi/tracts") if t["test"] == test and t["chrom"] == r["chrom"]]
        assert sorted(t["mode"] for t in tracts) == ["all", "tv"]
        for unit in ("cm", "bp"):
            for key, op in (("start_"+unit, max), ("end_"+unit, min)):
                assert float(r[key]) == op(float(t[key]) for t in tracts)
    subjects = ["I4096", "I4106"]
    assert [r["person"] for r in rows("quality")] == subjects
    expected = []
    for q in rows("quality"):
        libs = [r for r in rows("libraries") if r["person"] == q["person"]]
        assert [r["treatment"] for r in libs] == ["minus", "minus", "half"]
        assert [r["library"] for r in libs] == ["L1", "L2", "L3"]
        expected.extend(q["person"]+"."+r["library"] for r in libs)
        assert all(int(r["groups"]) > 0 and int(r["sites"]) > 0 for r in libs)
        assert sum(int(t[k]) for t in libs for k in ("first", "second", "other")) == int(q["filtered_bases"])
        assert 0 < int(q["filtered_bases"]) <= int(q["raw_bases"])
        assert 0 < int(q["filtered"]) <= int(q["primary"])
        assert 0 < int(q["heterozygous"]) < int(q["calls"]) <= int(q["dp6"]) <= int(q["covered"])
        assert int(q["covered"]) <= int(q["raw_sites"]) <= int(q["sites"]) == 1229976
        rate(q, "concordance", int(q["concordant"]), int(q["archive_homo_sites"]))
        assert float(q["concordance"]) > .95 and int(q["archive_homo_sites"]) >= 100000
        checked = [r for r in rows("recounts") if r["person"] == q["person"]]
        assert sorted(int(r["chrom"]) for r in checked) == [4, 9, 11, 13]
        for r in checked:
            span = spans["chr"+r["chrom"]]
            assert int(span["start_bp"]) <= int(r["start_bp"]) < int(r["end_bp"]) <= int(span["end_bp"])
            assert int(r["end_bp"])-int(r["start_bp"]) == 249999
            assert int(r["sites"]) > 0 and 0 < int(r["filtered_bases"]) <= int(r["raw_bases"])

    def indexed(name, *cols):
        data = rows(name)
        out = {tuple(r[k] for k in cols): r for r in data}
        assert len(data) == len(out)
        return out
    coverage = indexed("coverage", "region", "markers")
    bins = rows("bins")
    counts = "targets archive retained raw covered depth6 called opposite high_depth strict strict_excluded".split()
    assert len(coverage) == 32
    for r in list(coverage.values())+bins:
        vals = {k: int(r[k]) for k in counts}
        assert 0 <= vals["retained"] <= vals["archive"] <= vals["targets"]
        assert 0 <= vals["called"] <= vals["depth6"] <= vals["covered"] <= vals["raw"] <= vals["targets"]
        assert 0 <= vals["strict_excluded"] <= vals["strict"] <= vals["opposite"] <= vals["called"]
        assert vals["strict"] <= vals["high_depth"] <= vals["called"]
    assert int(coverage["genome", "all"]["archive"]) == 896131
    assert int(coverage["genome", "all"]["retained"]) == 442848
    assert int(coverage["genome", "tv"]["retained"]) == 85201
    assert int(coverage["forward", "all"]["retained"]) == 6838
    for mode in ("all", "tv"):
        for name, span in spans.items():
            parts = [r for r in bins if r["region"] == name and r["markers"] == mode]
            assert float(parts[0]["lo_cm"]) == float(span["start_cm"])
            assert float(parts[-1]["hi_cm"]) == float(span["end_cm"])
            assert all(x["hi_cm"] == y["lo_cm"] for x, y in zip(parts, parts[1:]))
            for k in counts:
                assert sum(int(r[k]) for r in parts) == int(coverage[name, mode][k])
        for k in counts:
            for direction, names in by_direction.items():
                assert sum(int(coverage[n, mode][k]) for n in names) == int(coverage[direction, mode][k])
                assert (int(coverage[direction, mode][k])+int(coverage[direction+"_rest", mode][k])
                        == int(coverage["genome", mode][k]))
            assert sum(int(coverage[n, mode][k]) for n in ("forward", "reverse", "rest")) == int(
                coverage["genome", mode][k])

    controls = indexed("controls", "first", "second", "markers")
    replication = indexed("replication", "first", "second", "markers", "region")
    contrasts = indexed("contrasts", "markers", "region", "metric", "subset")
    breakdown = indexed("components", "markers", "region", "subset")
    uncommon = indexed("uncommon", "markers", "region", "band", "restriction")
    assert (len(controls), len(replication), len(contrasts), len(uncommon)) == (30, 180, 216, 72)
    assert len(breakdown) == 72
    for (mode, region, subset), row in breakdown.items():
        pooled = contrasts[mode, region, "mismatch", subset]
        opposite = contrasts[mode, region, "opposite", subset]
        assert row["matched"] == pooled["matched"] == opposite["matched"]
        for suffix, col in (("", "seen"), ("_expected", "expected")):
            def number(field):
                return float(row[field+suffix])
            assert number("between") == float(pooled[col])
            assert number("opposite") == float(opposite[col])
            assert isclose(number("between"), number("residual")+
                           (number("within_left")+number("within_right"))/2, abs_tol=2e-6)
            assert isclose(number("het_left")+number("het_right"),
                           number("one_het")+2*number("both_het"), abs_tol=3e-6)
            assert number("one_het")+number("both_het")+number("opposite") <= int(row["matched"])+2e-6
    assert int(contrasts["all", "forward", "opposite", "unused"]["targets"]) == 5535
    assert int(contrasts["tv", "forward", "opposite", "unused"]["targets"]) == 730
    for mode in ("all", "tv"):
        for x, y in combinations(expected, 2):
            r = controls[x, y, mode]
            assert (r["kind"] == "within") == (x.split(".")[0] == y.split(".")[0])
            assert 0 <= int(r["unanimous_opposite"]) <= int(r["opposite"]) <= int(r["calls"]) <= int(r["covered"])
            assert int(r["unanimous_opposite"]) <= int(r["depth10"]) <= int(r["covered"])
            assert 0 <= float(r["mismatch"]) <= 1
        for region in [*spans, *by_direction]:
            for x, y in combinations(expected, 2):
                r = replication[x, y, mode, region]
                assert r["kind"] == controls[x, y, mode]["kind"]
                check_rates(r)
            for metric in ("opposite", "strict", "mismatch"):
                for subset in ("all", "retained", "excluded", "common", "selected", "unused"):
                    r = contrasts[mode, region, metric, subset]
                    check_rates(r)
                    if subset == "all":
                        den = "high_depth" if metric == "strict" else "called"
                        assert r["sites"] == coverage[region, mode][den]
                        if metric == "mismatch":
                            assert r["rate"] == coverage[region, mode]["mismatch"]
                        else:
                            assert float(r["observed"]) == int(coverage[region, mode][metric])
                    if subset in ("all", "retained"):
                        parts = ("retained", "excluded") if subset == "all" else ("selected", "unused")
                        for field in ("targets", "sites", "observed", "control_sites", "control_events"):
                            total = sum(float(contrasts[mode, region, metric, k][field]) for k in parts)
                            assert isclose(float(r[field]), total, abs_tol=2e-6)
            for restriction in ("all", "no_observed_local"):
                for band in ("to_1", "1_to_5", "to_5"):
                    r = uncommon[mode, region, band, restriction]
                    check_rates(r)
                    check_rates(r, "carrier_")
                    assert 0 <= int(r["sites"]) <= int(r["eligible"])
                    assert int(r["sites"]) <= int(uncommon[mode, region, band, "all"]["sites"])
                    assert r["observed"] == r["carrier_observed"]
                    assert int(r["carrier_sites"]) == int(r["left"])+int(r["right"])-float(r["observed"])
                    assert int(r["shared_excluded"]) <= float(r["observed"])
                    assert 0 <= int(r["local_none"]) <= int(r["local_under5"]) <= int(r["sites"])
                for field in ("sites", "left", "right", "observed", "eligible", "archive", "carrier_sites"):
                    assert sum(float(uncommon[mode, region, b, restriction][field])
                               for b in ("to_1", "1_to_5")) == float(uncommon[mode, region, "to_5", restriction][field])
    assert int(uncommon["all", "forward", "to_5", "all"]["archive"]) == 2429
    assert int(uncommon["tv", "forward", "to_5", "all"]["archive"]) == 396
    assert sum(int(r["strict"]) > 0 for r in bins if r["markers"] == "all") == 28
    for direction, expected_counts in (("forward", (57, 9, 12, 1)), ("reverse", (79, 18, 16, 0))):
        assert tuple(int(coverage[direction, mode]["strict"]) for mode in ("all", "tv")) == expected_counts[:2]
        assert tuple(float(uncommon["all", direction, band, "all"]["observed"])
                     for band in ("to_5", "to_1")) == expected_counts[2:]
        assert float(uncommon["all", direction, "to_1", "no_observed_local"]["observed"]) == 0
        for mode in ("all", "tv"):
            pairs = [r for r in replication.values() if r["region"] == direction
                     and r["markers"] == mode and r["kind"] == "between"]
            assert len(pairs) == 9 and all(float(r["focal_rate"]) < float(r["matched_rate"]) for r in pairs)
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Epi archive identities, read evidence, location bins, library controls and carrier counts verified.")
