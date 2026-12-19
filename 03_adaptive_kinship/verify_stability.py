"""Reconstruct vote profiles and outcomes from the compact public tables."""
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from stability_figure import OUTPUT, draw

ROOT = Path(__file__).resolve().parent


def ticks(x):
    v = Decimal(x)*100
    assert v == int(v)
    return int(v)


def decode(value):
    if value == "none":
        return []
    parts = []
    for span in value.split(","):
        c, x, y = span.split(":")
        c, x, y = int(c), ticks(x), ticks(y)
        assert 1 <= c <= 22 and y-x >= 1200
        assert not parts or (parts[-1][0], parts[-1][2]) < (c, x)
        parts.append((c, x, y))
    return parts


def check_track(anchor, repeats, tracks):
    changes = Counter()
    seen = Counter()
    for segments in repeats:
        for c, x, y in segments:
            changes[c, x] += 1
            changes[c, y] -= 1
    for row in tracks:
        c = int(row["chrom"])
        last = None
        for interval in row["intervals"].split(","):
            a, b, n = interval.split(":")
            a, b, n = ticks(a), ticks(b), int(n)
            assert a < b and 1 <= n <= 20 and (last is None or last <= a)
            seen[c, a] += n
            seen[c, b] -= n
            last = b
    assert changes == seen
    # The first best window starts either at the anchor or a draw's left edge.
    # Directly count distinct covering draws there, independently of the sweep.
    by_chrom = defaultdict(list)
    for k, segments in enumerate(repeats):
        for c, x, y in segments:
            by_chrom[c].append((x, y, k))
    peak, window = 0, []
    for c, x, y in anchor:
        candidates = by_chrom[c]
        for start in sorted({x} | {a for a, _, _ in candidates if x < a <= y-1200}):
            votes = len({k for lo, hi, k in candidates if lo <= start and hi >= start+1200})
            if votes > peak:
                peak, window = votes, [(c, start, start+1200)]
    return sum(map(bool, repeats)), peak, window


def verify_stability(get):
    def read(name):
        return get("stability/"+name)

    def key(r):
        return r["study"], r["id1"], r["id2"]

    method, = read("method")
    assert (method["version"], method["seed"], method["draws"], method["majority"]) == (
        "1", "0x41444e4100000000", "20", "11")
    assert method["gap_cm"] == "0.035" and method["width_cm"] == "12.0"
    assert method["priority_sha256"] == hashlib.sha256((ROOT/"marker_priority.c").read_bytes()).hexdigest()
    assert method["pilot_sha256"] == get("epi/inputs")[-1]["sha256"]
    studies = ("pooled", "early", "late", "medieval", "viking")
    assert read("inputs") == [dict(study=s, **r) for s in studies for r in get(f"regional/{s}/inputs")]
    eligible = {key(r): r for r in get("location/positives")
                if r["variant"] == "plain_regional" and r["joint"] == "1"}
    pairs = read("pairs")
    assert len(pairs) == len(eligible) == 405 and set(map(key, pairs)) == set(eligible)
    calls = {key(dict(study=s, **r)): r for s in studies for r in get(f"regional/{s}/checks")}
    draws = defaultdict(dict)
    tracks = defaultdict(list)
    for r in read("draws"):
        d = draws[key(r), r["arm"]]
        assert int(r["draw"]) not in d
        d[int(r["draw"])] = r
    for r in read("tracks"):
        tracks[key(r), r["arm"]].append(r)
    groups = defaultdict(list)
    for r in pairs:
        pair = key(r)
        ref = eligible[pair]
        assert r["joint"] == "1" and r["original"] == "segment"
        assert r["trigger"] == ref["trigger"] == calls[pair]["new_pass"]
        anchor = decode(r["baseline"])
        expected = []
        for span in ref["overlaps"].split(","):
            c, x, y = re.fullmatch(r"(\d+):(-?[\d.]+)-(-?[\d.]+)", span).groups()
            if ticks(y)-ticks(x) >= 1200:
                expected.append((int(c), ticks(x), ticks(y)))
        assert anchor == expected and anchor
        sizes = {}
        for arm in ("priority", "density"):
            repetitions = []
            batch = draws.pop((pair, arm))
            assert set(batch) == set(range(1, 21))
            for k in range(1, 21):
                run = batch[k]
                ns = tuple(int(run[m]) for m in ("all_n", "tv_n"))
                assert 0 < ns[0] <= int(r["all_n"]) and 0 < ns[1] <= int(r["tv_n"])
                assert ns == sizes.setdefault(k, ns)
                spans = decode(run["intervals"])
                assert int(run["joint"]) == bool(spans)
                if spans:
                    assert run["original"] == "segment"
                    total = sum(y-x for _, x, y in spans)
                    longest = max(y-x for _, x, y in spans)
                    a, b = float(run["llr_all"]), float(run["llr_tv"])
                    assert ((total >= 8000 and a >= 10 and b >= 3.5)
                            or (total >= 5000 and longest >= 2000 and a >= 8 and b >= 3.5)
                            or (total >= 5000 and a >= 5.5 and b >= 8))
                repetitions.append(spans)
            passes, votes, window = check_track(anchor, repetitions, tracks.pop((pair, arm), []))
            assert passes == int(r[arm+"_passes"]) and votes == int(r[arm+"_votes"])
            assert window == decode(r[arm+"_window"]) and votes <= passes
        assert r["evidence"] == ("stable" if int(r["priority_votes"]) >= 11 else "unstable")
        for tag in calls[pair]["groups"].split(","):
            groups[r["study"], tag].append(r)
    assert not draws and not tracks

    reference = [r for r in get("location/summary") if r["variant"] == "plain_regional"]
    for s, old in zip(read("summary"), reference, strict=True):
        for k in ("study", "group", "possible", "scored", "unscored", "flags", "direct_joint", "screen_joint"):
            assert s[k] == old[k]
        for scope in ("direct", "screen"):
            subset = [p for p in groups[s["study"], s["group"]] if scope == "direct" or p["trigger"] == "1"]
            for arm in ("priority", "density"):
                for metric in ("passes", "votes"):
                    for cutoff in (5, 11, 15, 20):
                        field = arm+"_"+metric
                        value = s[f"{scope}_{field}_{cutoff}"]
                        if old[scope+"_joint"] == "NA":
                            assert value == "NA"
                        else:
                            assert int(old[scope+"_joint"]) == len(subset)
                            assert int(value) == sum(int(p[field]) >= cutoff for p in subset)
    assert len({tuple(sorted((r["id1"], r["id2"]))) for r in pairs}) == 253
    assert sum(int(r["priority_passes"]) >= 11 for r in pairs) == 380
    assert sum(int(r["priority_votes"]) >= 11 for r in pairs) == 371
    assert sum(int(r["density_votes"]) >= 11 for r in pairs) == 392
    extra = [r for r in pairs if int(r["priority_passes"]) >= 11 > int(r["priority_votes"])]
    assert sum("known" in calls[key(r)]["groups"].split(",") for r in extra) == 8
    for group, counts in {"known": (115, 108, 89, 88), "prior_across": (2, 0, 0, 0),
                          "guam_saipan": (4, 0, 0, 0), "fiji_unrelated": (2, 2, 0, 0)}.items():
        r, = [s for s in read("summary") if s["study"] == "pooled" and s["group"] == group]
        assert tuple(int(r[k]) for k in ("direct_joint", "direct_priority_votes_11", "screen_joint",
                                         "screen_priority_votes_11")) == counts
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Marker counts, maps, full-window votes, controls and figure verified for 405 comparisons.")
