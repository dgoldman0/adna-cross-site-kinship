"""Verify the Saipan audit against the compact screening and read tables."""
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from math import isclose
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from epi_download import url
from saipan_download import FILES, IDS, PROJECT
from saipan_figure import OUTPUT, draw
from saipan_regions import CHROMS, STUDIES, check_specimens, decode, focal
from verify_epi_reads import check_rates

ROOT = Path(__file__).resolve().parent
MODES = ("all", "tv")
PARTS = [f"chr{c}" for c in CHROMS]
REGIONS = ["core", *PARTS, "six", "other_five"]
SUBSETS = ("all", "pooled", "unused", "missing_pair", "common")


def verify_inputs(get, read):
    sources = read("sources")
    assert sources[:3] == get("pacific/sources")
    assert len(sources) == 10
    for r in sources[3:]:
        path = ROOT/"outputs"/r["input_id"]
        assert path.stat().st_size == int(r["size_bytes"])
        assert sha256(path.read_bytes()).hexdigest() == r["sha256"]
    archived = (
        "db63f43ab624d756fc131caf788cefabd401fa2902300f69ab5be4dbc3e9e547",
        "a8d0143e749c18568f5b16108b1e1af9a54dd207deafb9616276a5d5507190fa",
        "726b6875b93066e2c5abe7d76fa60073cd94d65821ad6e6727f437709364d996",
        "e5638dba32b759a7c17ffb5fcb88ef06c800c2116dd6fee76c84401ad247c548",
    )
    for r, (run, filename, size, md5), filehash in zip(read("inputs"), FILES, archived, strict=True):
        assert r["input_id"] == filename and r["project"] == PROJECT and r["run"] == run
        assert r["md5"] == md5 and r["url"] == url(run, filename) and int(r["size_bytes"]) == size
        assert r["sha256"] == filehash
    profiles = dict(pooled=get("pacific/chromosomes"), late=get("periods/late/chromosomes"))
    assert read("specimens") == check_specimens(get("../../02_pacific/outputs/pooled/roster"), profiles)
    screened = [r for r in get("background/pairs") if focal(r)]
    assert len(screened) == 2
    for s, row in zip(STUDIES, read("screening"), strict=True):
        r, = [r for r in screened if r["study"] == s]
        assert r["automatic"] == r["inferred_exceptional"] == "1" and "known" not in r["groups"]
        assert row["study"] == s and row["recurrent_cm"] == r["retained_cm"]
        assert row["votes"] == r["votes"] == "20"
        assert row["rank"] == r["inferred_rank"] and row["inferred_peers"] == r["inferred_peers"]
        orig, = [r for r in get(f"regional/{s}/checks") if focal(r)]
        assert (row["overlap"], row["tv"]) == (orig["overlap"], orig["tv"])
        ratios, = [r for r in profiles[s] if focal(r)]
        values = [float(ratios["chr"+str(i)]) for i in range(1, 23)]
        assert (min(values), max(values)) == (float(row["chr_min"]), float(row["chr_max"]))
    for person, row in zip(IDS, read("quality"), strict=True):
        assert row["person"] == person and row["library"] == "S"+person[1:]+".Y1.E2.L1"
        assert int(row["groups"]) >= 1 and row["nonunique"] == "0"
        assert 0 < int(row["filtered"]) <= int(row["primary"])
        assert int(row["sites"]) == 1229976
        assert 0 < int(row["heterozygous"]) < int(row["calls"]) <= int(row["dp6"])
        assert int(row["dp6"]) <= int(row["covered"]) <= int(row["raw_sites"]) <= int(row["sites"])
        assert sum(int(row[f]) for f in ("first", "second", "other")) == int(row["filtered_bases"])
        assert 0 < int(row["filtered_bases"]) <= int(row["raw_bases"])
        total = int(row["archive_homo_sites"])
        assert total >= 100000 and int(row["concordant"]) >= .95*total
        assert isclose(float(row["concordance"]), int(row["concordant"])/total, abs_tol=6e-8)
        checks = [r for r in read("recounts") if r["person"] == person]
        assert sorted(int(r["chrom"]) for r in checks) == [2, 4, 9, 11, 13]
        assert sum(int(r["sites"]) for r in checks) == 633
        for window in checks:
            assert int(window["end_bp"])-int(window["start_bp"]) == 249999
            assert int(window["sites"]) > 0 and 0 < int(window["filtered_bases"]) <= int(window["raw_bases"])
            if window["chrom"] == "2":
                span = read("intervals")[0]
                assert int(span["first_bp"]) <= int(window["start_bp"]) < int(window["end_bp"]) <= int(span["last_bp"])


def check_spans(get, read):
    # Count whole intervals at every original boundary. A separate check from
    # the repeated interval intersection used in the read workflow.
    spans = read("intervals")
    assert [r["region"] for r in spans] == ["core", *PARTS]
    assert [int(r["chrom"]) for r in spans] == [2, *CHROMS]
    forward = {r["study"]: decode(r["baseline"]) for r in get("stability/pairs") if focal(r)}
    assert sorted(forward) == ["late", "pooled"]
    for row in spans:
        assert Decimal(row["end_cm"])-Decimal(row["start_cm"]) == Decimal(row["length_cm"])
        assert int(row["last_bp"]) > int(row["first_bp"])
        assert 0 < int(row["targets"]) and 0 < int(row["controls"])
    assert [(int(r["chrom"]), round(float(r["start_cm"])*100), round(float(r["end_cm"])*100))
            for r in spans[1:]] == forward["pooled"]
    assert (spans[0]["start_cm"], spans[0]["end_cm"]) == ("143.43", "180.48")
    draws = [r for r in get("stability/draws") if focal(r) and r["arm"] == "priority"]
    assert Counter(r["study"] for r in draws) == {"pooled": 20, "late": 20}
    cores = []
    for parts in [*forward.values(), *(decode(r["intervals"]) for r in draws)]:
        cores.extend([(a, b) for c, a, b in parts if c == 2 and a <= 14343 and b >= 18048])
    assert len(cores) == 42 and max(a for a, _ in cores) == 14343 and min(b for _, b in cores) == 18048
    return {r["region"]: r for r in spans}


def check_totals(rows):
    fields = ("targets", "raw", "covered", "depth6", "called", "joint_archive", "retained",
              "opposite", "high_depth", "strict")
    for r in rows:
        n = {k: int(r[k]) for k in fields}
        assert 0 <= n["strict"] <= n["opposite"] <= n["called"] <= n["depth6"]
        assert n["strict"] <= n["high_depth"] <= n["called"]
        assert n["depth6"] <= n["covered"] <= n["raw"] <= n["targets"]
        assert 0 <= n["retained"] <= n["joint_archive"] <= n["targets"]
        assert r["mismatch"] == "NA" if not n["called"] else 0 <= float(r["mismatch"]) <= 1
    return fields


def check_counts(read, spans):
    totals = read("coverage")
    keys = check_totals(totals)
    data = {(r["region"], r["markers"]): r for r in totals}
    assert len(data) == len(totals) == (2*len(REGIONS)+1)*2
    assert data["genome", "all"]["targets"] == "1229976"
    assert data["genome", "all"]["retained"] == "372391"
    assert data["genome", "tv"]["retained"] == "68778"
    windows = read("bins")
    check_totals(windows)
    for m in MODES:
        for k in keys:
            assert int(data["core", m][k]) <= int(data["chr2", m][k])
            assert data["core_outside", m][k] == data["chr2_outside", m][k]
            for name, parts in (("six", PARTS), ("other_five", [v for v in PARTS if v != "chr2"])):
                for suffix in ("", "_outside"):
                    assert int(data[name+suffix, m][k]) == sum(int(data[v+suffix, m][k]) for v in parts)
        for name, r in spans.items():
            bins = [b for b in windows if b["markers"] == m and b["region"] == name]
            assert bins[0]["lo_cm"] == r["start_cm"] and bins[-1]["hi_cm"] == r["end_cm"]
            assert all(a["hi_cm"] == b["lo_cm"] for a, b in zip(bins, bins[1:]))
            for k in keys:
                assert int(data[name, m][k]) == sum(int(b[k]) for b in bins)
            if m == "all":
                assert r["targets"] == data[name, m]["targets"]
                assert r["controls"] == data[name+"_outside", m]["targets"]
    for name, m in data:
        if m == "tv":
            assert all(int(data[name, m][k]) <= int(data[name, "all"][k]) for k in keys)
    return data


def check_comparisons(read, counts, regions=REGIONS, windows=("core", *PARTS), local_size=43):
    events = read("contrasts")
    metrics = {(r["region"], r["markers"], r["subset"], r["metric"]): r for r in events}
    assert len(events) == len(metrics) == len(regions)*len(MODES)*len(SUBSETS)*3
    for r in events:
        check_rates(r)
        name, m, subset, metric = [r[f] for f in ("region", "markers", "subset", "metric")]
        for suffix, k in (("", ""), ("_outside", "control_")):
            original = counts[name+suffix, m]
            n = int(r[k+"sites"])
            if subset == "all":
                assert n == int(original["high_depth" if metric == "strict" else "called"])
                if metric == "mismatch":
                    assert r[k+"rate"] == original["mismatch"]
                else:
                    assert float(r["control_events" if k else "observed"]) == int(original[metric])
            if subset == "missing_pair":
                assert n <= int(metrics[name, m, "unused", metric][k+"sites"])
            if subset in ("pooled", "unused"):
                assert n <= int(metrics[name, m, "all", metric][k+"sites"])
        if name in windows and subset == "all" and metric != "mismatch":
            bins = [b for b in read("bins") if b["region"] == name and b["markers"] == m]
            for k in ("matched", "seen", "expected"):
                assert abs(float(r[k])-sum(float(b[metric+"_"+k]) for b in bins)) < 2e-5
    parts = read("components")
    assert len(parts) == len(metrics)//3
    for r in parts:
        key = r["region"], r["markers"], r["subset"]
        if key[2] not in SUBSETS:
            raise AssertionError(key)
        opp, mis = (metrics[key+(k,)] for k in ("opposite", "mismatch"))
        assert opp["matched"] == mis["matched"] == r["matched"]
        assert opp["sites"] == r["sites"]
        for suffix, field in (("", "seen"), ("_expected", "expected")):
            def v(k):
                return float(r[k+suffix])
            assert v("opposite") == float(opp[field]) and v("between") == float(mis[field])
            assert abs(v("residual")+(v("within_left")+v("within_right"))/2-v("between")) < 2e-6
            assert abs(v("het_left")+v("het_right")-2*v("both_het")-v("one_het")) < 3e-6
            assert v("one_het")+v("both_het")+v("opposite") <= int(r["matched"])+2e-6
    uncommon = read("uncommon")
    index = {(r["region"], r["markers"], r["band"], r["restriction"]): r for r in uncommon}
    assert len(uncommon) == len(index) == len(regions)*2*3*2
    for (region, mode, band, restriction), r in index.items():
        check_rates(r)
        check_rates(r, "carrier_")
        assert r["observed"] == r["carrier_observed"]
        assert int(r["carrier_sites"]) == int(r["left"])+int(r["right"])-float(r["observed"])
        assert int(r["carrier_sites"]) <= int(r["sites"]) <= int(r["eligible"])
        assert 0 <= int(r["local_none"]) <= int(r["local_under5"]) <= int(r["sites"])
        assert int(r["shared_unused"]) <= float(r["observed"])
        if int(r["sites"]):
            assert 0 <= float(r["local_median"]) <= local_size
        if restriction == "no_observed_local":
            assert int(r["sites"]) <= int(index[region, mode, band, "all"]["sites"])
        if band == "to_5":
            for k in ("eligible", "sites", "matched", "seen", "observed", "expected", "carrier_sites"):
                a, b = (index[region, mode, part, restriction] for part in ("to_1", "1_to_5"))
                assert abs(float(r[k])-float(a[k])-float(b[k])) < 2e-6


def check_selections(get, read, regions=REGIONS, match=focal):
    sizes = {(r["study"], 0): r for r in get("stability/pairs") if match(r)}
    sizes.update({(r["study"], int(r["draw"])): r for r in get("stability/draws")
                  if match(r) and r["arm"] == "priority"})
    assert len(sizes) == 42
    for r in read("selections"):
        ref = sizes.pop((r["study"], int(r["draw"])))
        assert (r["all_n"], r["tv_n"]) == (ref["all_n"], ref["tv_n"])
        assert int(r["all_n"]) <= int(r["union"]) <= int(r["all_n"])+int(r["tv_n"])
        assert re.fullmatch("[0-9a-f]{64}", r["mask_sha256"])
    assert not sizes
    index = {(r["region"], r["markers"], r["metric"], r["subset"]): r
             for name in ("contrasts", "placement") for r in read(name)}
    assert len(read("placement")) == len(regions)*len(MODES)*2*3
    for region in regions:
        for panel in MODES:
            for metric in ("opposite", "strict", "mismatch"):
                key = region, panel, metric
                start, skipped, never, unused = [index[key+(s,)] for s in
                                                ("all", "skip_original", "skip_every", "unused")]
                for row in (skipped, never):
                    check_rates(row)
                    if metric == "strict":
                        other = index[region, panel, "opposite", row["subset"]]
                        assert float(row["observed"]) <= float(other["observed"])
                    if metric == "mismatch":
                        assert row["matched"] == index[region, panel, "opposite", row["subset"]]["matched"]
                for field in ("sites", "control_sites", "matched", "seen", "observed", "control_events"):
                    a, b, c, d = [float(r[field]) for r in (start, skipped, never, unused)]
                    assert 0 <= c <= b and b+d <= a+2e-6
    return index


def check_findings(lookup, read):
    for region, markers, subset, metric, n, observed, expected in (
            ("core", "all", "all", "opposite", 2049, 0, 39.575993),
            ("core", "all", "all", "strict", 804, 0, 13.121837),
            ("core", "tv", "all", "opposite", 446, 0, 7.17749),
            ("core", "all", "unused", "opposite", 968, 0, 0),
            ("core", "all", "skip_original", "opposite", 872, 0, 32.182659),
            ("core", "all", "skip_every", "opposite", 76, 0, 3.654762),
            ("six", "all", "all", "opposite", 18771, 74, 314.476133),
            ("six", "all", "all", "strict", 8313, 28, 133.31249),
            ("six", "tv", "all", "opposite", 4212, 13, 54.291933),
            ("six", "all", "skip_every", "opposite", 622, 3, 17.857576),
            ("other_five", "all", "all", "strict", 5320, 8, 78.153749)):
        r = lookup[region, markers, metric, subset]
        assert (int(r["matched"]), float(r["seen"]), float(r["expected"])) == (n, observed, expected)
    windows = [r for r in read("bins") if r["markers"] == "all"]
    for name, events in (("chr1", [1, 7]), ("chr2", [1, 6, 2, 3, 8])):
        assert [int(r["strict"]) for r in windows if r["region"] == name and int(r["strict"])] == events
    assert all(int(r["strict"]) == 0 for r in windows if r["region"] not in ("chr1", "chr2"))
    for r in read("uncommon"):
        if r["region"] == "six" and r["markers"] == "all" and r["band"] == "to_5":
            ref = (15, 14, 3.848927) if r["restriction"] == "all" else (2, 1, .533279)
            assert tuple(float(r[k]) for k in ("observed", "seen", "expected")) == ref


def verify_saipan(get):
    def read(name):
        return get("saipan/"+name)

    verify_inputs(get, read)
    spans = check_spans(get, read)
    counts = check_counts(read, spans)
    check_comparisons(read, counts)
    check_findings(check_selections(get, read), read)
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Saipan identities, intervals, count checks, contradictions and mismatch decomposition verified.")
