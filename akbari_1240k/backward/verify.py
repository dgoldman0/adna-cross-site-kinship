#!/usr/bin/env python3
"""Verify the compact survey offline without any genetic observations or installed packages."""

import re
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
from statistics import mean

from records_io import digest, read
from summarize import rows, tier

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")


def ints(r, keys):
    return tuple(int(r[k]) for k in keys.split())


def index(entries, key):
    d = {r[key]: r for r in entries}
    assert len(d) == len(entries), key
    return d


def sources(root):
    locks = index(read(HERE / "checksums.tsv"), "file")
    assert set(locks) == {f.name for f in root.iterdir() if f.is_file()}
    for f, r in locks.items():
        assert digest(root / f) == r["sha256"], f
    inputs = index(read(root / "inputs.tsv"), "name")
    assert len(inputs) == 50
    for name, r in inputs.items():
        assert not Path(name).is_absolute() and int(r["bytes"]) > 0
        assert re.fullmatch("[a-f0-9]{64}", r["sha256"])
    parent = HERE / "work/inputs/akbari_1240k"
    if not parent.exists():
        parent = HERE.parent
    for p in (
        "outputs/bundle.tsv",
        "outputs/capture.tsv",
        "outputs/coverage.tsv",
        "outputs/identity_review.tsv",
        "screen/outputs/components.tsv",
        "screen/outputs/identity_review.tsv",
    ):
        assert digest(parent / p) == inputs[p]["sha256"], p
    for r in read(parent / "outputs/bundle.tsv"):
        assert inputs["observed/" + r["name"]]["sha256"] == r["sha256"]
    held = {
        r["capture"].removeprefix("akbari4:") for r in read(parent / "outputs/identity_review.tsv")
    }
    original = index(read(parent / "outputs/capture.tsv"), "genetic_id")
    roster = index(read(root / "roster.tsv"), "id")
    assert len(held) == 55 and len(original) == 9426 and set(roster) == original.keys() - held
    assert len({r["master"] for r in roster.values()}) == len(roster) == 9371
    blocks = read(root / "blocks.tsv")
    assert len(blocks) == len(roster)
    pools = defaultdict(list)
    broad = defaultdict(list)
    eligible = set()
    for n, (h, r) in enumerate(roster.items()):
        date = float(r["bp"])
        assert date == float(original[h]["mean_bp"]) and int(r["band"]) == (1950 - date) // 250
        assert original[h]["master_id"] == r["master"] and r["region"] == original[h]["region"]
        assert n == int(blocks[n]["row"])
        r["pool"] = int(blocks[n]["block"])
        r["key"] = (r["region"], r["band"], r["assay"], r["coverage"])
        broad[r["key"]].append(date)
        if ints(r, "unrelated guard review") == (1, 0, 0):
            eligible.add(h)
        if r["pool"] >= 0:
            assert h in eligible
            pools[r["pool"]].append(r)
    (fit,) = read(root / "fit.tsv")
    assert (
        ints(fit, "dimensions blocks participants eligible")
        == (25, len(pools), sum(map(len, pools.values())), len(eligible))
        == (25, 1092, 7442, 7962)
    )
    for p in pools.values():
        assert 5 <= len(p) <= 9 and len({r["key"] for r in p}) == 1
    for r in roster.values():
        dates = broad[r["key"]]
        r["limit"] = max(dates) if len(dates) >= 5 else float("inf")
    limits = {
        k: (max(float(x["bp"]) for x in v), {x["component"] for x in v}) for k, v in pools.items()
    }
    return roster, limits, eligible


def verify_starts(root, roster):
    modern = index(read(root / "modern.tsv"), "person")
    grids = index(read(root / "grids.tsv"), "grid")
    sizes = Counter(x[0] for x in modern)
    assert sizes == dict(A=1449, P=325, B=467, G=272) and not read(root / "modern_holds.tsv")
    assert len(grids) == 10 and sum(int(r["pairs"]) for r in grids.values()) == comb(2513, 2)
    assert sum(int(r["excluded"]) for r in grids.values()) == 9
    for (a, b), r in grids.items():
        assert int(r["pairs"]) == (comb(sizes[a], 2) if a == b else sizes[a] * sizes[b])
        assert int(r["retained"]) + int(r["excluded"]) == int(r["pairs"])
        assert float(r["corr"]) > 0.85 and int(r["flags"]) == 0
    windows = index(read(root / "windows.tsv"), "window")
    counts = Counter()
    by_window = defaultdict(Counter)
    per_pair = defaultdict(list)
    starts = {}
    for r in rows(root, "starts"):
        seed, w, g, a, b = [r[k] for k in ("seed", "window", "grid", "a", "b")]
        assert a != b and a in modern and b in modern and a[0] + b[0] == g
        assert min(float(r["left_lr"]), float(r["right_lr"])) >= 6
        win = windows[w]
        lo, hi = ints(win, "start_cm end_cm")
        assert hi - lo == 12
        prev = per_pair[a, b, win["chrom"]]
        assert all(abs(lo - x) >= 12 for x in prev)
        prev.append(lo)
        n, weak, strong, d, reg = ints(r, "eligible weak both entries regional")
        assert 0 <= reg <= d <= strong <= weak <= n <= len(roster)
        assert seed not in starts
        starts[seed] = (w, g, a, b, d, reg)
        counts[g] += 1
        if d:
            by_window[w, g].update(origins=d, possible=d * (weak - 1))
    assert len(starts) == 84515 and counts == {k: int(r["starts"]) for k, r in grids.items()}
    assert sum(n for k, n in counts.items() if tier(k) == "original") == 41315
    return starts, by_window


def verify_entries(root, starts, roster):
    direct = {}
    totals = Counter()
    regional = Counter()
    people = defaultdict(set)
    for r in rows(root, "direct"):
        seed, h = r["seed"], r["person"]
        assert (seed, h) not in direct and h in roster
        assert int(r["n"]) >= 50 and 10 <= int(r["tv"]) <= int(r["n"])
        assert min(float(r["left"]), float(r["right"])) >= 2.5 and float(r["peak"]) >= 0.5
        # Values were rounded for the ledger after filtering at full precision.
        assert all(float(r[k]) >= 0 for k in ["left_tv", "right_tv", "gain", "tv_gain"])
        direct[seed, h] = r["regional"]
        totals[seed] += 1
        regional[seed] += int(r["regional"])
        for x in starts[seed][2:4]:
            people[x].add(h)
    assert len(direct) == 267157 and len({h for _, h in direct}) == 9370
    for s, info in starts.items():
        assert info[-2:] == (totals[s], regional[s])
    assert sum(map(len, people.values())) == 489593
    return direct, people


def verify_paths(root, starts, windows, direct, people, roster, limits, eligible):
    seen = set()
    priority = defaultdict(list)
    additional = defaultdict(set)
    fine_counts = Counter()
    counts = Counter()
    for r in rows(root, "paths"):
        s, i, j = r["seed"], r["intermediate"], r["target"]
        w, g, a, b = starts[s][:4]
        assert (s, i, j) not in seen and direct[s, i] == r["direct_regional"]
        seen.add((s, i, j))
        x, y = roster[i], roster[j]
        date = float(y["bp"])
        assert date > float(x["bp"]) and int(r["n"]) >= 100 and int(r["tv"]) >= 20
        assert float(r["z"]) >= 3 and float(r["z_tv"]) >= 2
        assert min(float(r[k]) for k in ["left", "right", "gain", "tv_gain"]) >= 0
        new = r["already"] == "0"
        assert not new or (s, j) not in direct
        assert int(r["exchange"]) == int(new and date > x["limit"])
        fine = False
        if new and x["pool"] >= 0 and j in eligible:
            oldest, families = limits[x["pool"]]
            fine = date - oldest >= 250 and y["component"] not in families
        assert int(r["fine"]) == int(fine)
        if fine:
            fine_counts[g, "same" if x["region"] == y["region"] else "different"] += 1
            if r["regional"] == r["direct_regional"] == "1":
                priority[w, i, j].append(s)
                additional[a].add(j)
                additional[b].add(j)
        kind = "new" if new else "already"
        counts[kind] += 1
        windows[w, g][kind + "_passed"] += 1
        windows[w, g][kind + "_regional"] += int(r["regional"])
    assert counts == dict(new=177856, already=24381)
    assert len(priority) == 68554 and sum(map(len, priority.values())) == 72099
    assert len({j for w, i, j in priority}) == 6995
    assert len({(i, j) for w, i, j in priority}) == 68301
    assert sum(len(targets - people[x]) for x, targets in additional.items()) == 120586
    assert sum(bool(targets - people[x]) for x, targets in additional.items()) == 1955
    survey = read(root / "opportunities.tsv")
    assert len(survey) == len(windows)
    for r in survey:
        c = windows.pop((r["window"], r["grid"]))
        assert c["origins"] == int(r["origins"]) and c["possible"] == sum(
            ints(r, "same_date later earlier")
        )
        assert int(r["earlier"]) == sum(ints(r, "new_tested already_tested"))
        assert int(r["new_tested"]) == sum(ints(r, "new_small new_order new_control"))
        for prefix in ["new_", "already_"]:
            v = [
                int(r[prefix + k])
                for k in ("tested", "enough", "scores", "halves", "passed", "regional")
            ]
            assert v == sorted(v, reverse=True)
            assert [c[prefix + "passed"], c[prefix + "regional"]] == v[-2:]
    assert not windows
    return priority, fine_counts


def controls(root, fine_counts):
    broad = read(root / "exchange.tsv")
    tight = read(root / "fine_exchange.tsv")
    uniform = read(root / "union_exchange.tsv")
    tables = {"regional": broad, "neighbors": tight, "union": uniform}
    assert len(broad) == 400 and len(tight) == len(uniform) == 800
    for r, u in zip(tight, uniform):
        assert all(r[k] == u[k] for k in ("grid", "region_pair", "draw", "tested"))
        if "G" in r["grid"]:
            assert r == u
        if r["draw"] == "0":
            assert fine_counts[r["grid"], r["region_pair"]] == int(r["passed"])
    assert sum(fine_counts.values()) == 101051
    for r in read(root / "controls.tsv"):
        pooled = r["control"] == "regional"
        label = r["subset"]
        field = "passed" if pooled else r["filter"]
        totals = Counter()
        wins = Counter()
        for row in tables[r["control"]]:
            if label in ("all", row["grid"], tier(row["grid"]), row.get("region_pair")):
                d = int(row["draw"])
                totals[d] += int(row["enough"])
                wins[d] += int(row[field])
        assert len(totals) == 40 and ints(r, "assessable passing") == (totals[0], wins[0])
        actual, *swaps = [wins[d] / totals[d] for d in range(40)]
        for k, value in zip(
            ("observed", "average", "minimum", "maximum"),
            (actual, mean(swaps), min(swaps), max(swaps)),
        ):
            assert float(r[k]) == round(value, 9)
        assert float(r["ratio"]) == round(actual / mean(swaps), 4)
        tail = sum(x >= actual for x in swaps)
        assert int(r["ge"]) == tail and float(r["upper_tail"]) == (1 + tail) / 40


def repetitions(root, priority, starts):
    expected = {k for k, v in priority.items() if len(v) > 1}
    observed = Counter()
    separate = Counter()
    for r in read(root / "repeated.tsv"):
        key = r["window"], r["intermediate"], r["target"]
        expected.remove(key)
        seeds = priority[key]
        assert sorted(seeds) == r["seeds"].split(",")
        pairs = [set(starts[s][2:4]) for s in seeds]
        freq = Counter(x for pair in pairs for x in pair)
        disjoint = any(p.isdisjoint(q) for p, q in combinations(pairs, 2))
        assert ints(r, "starts people max_per_person disjoint") == (
            len(pairs),
            len(freq),
            max(freq.values()),
            int(disjoint),
        )
        observed[key[1]] += 1
        separate[key[1]] += disjoint
    assert not expected and sum(observed.values()) == 2774 and sum(separate.values()) == 531
    base = index(read(root / "intermediates.tsv"), "intermediate")
    tables = []
    for prefix in ("", "union_"):
        outcomes = Counter()
        disjoint_counts = Counter()
        seen = {}
        for r in read(root / (prefix + "repeat_controls.tsv")):
            w, h, j = r["window"], r["intermediate"], r["target"]
            assert (w, h, j) not in seen
            seen[w, h, j] = r
            outcomes[h] += 1
            disjoint_counts[h] += int(r["disjoint"])
            assert int(r["offered"]) >= 2
            assert 0 <= int(r["disjoint_repeats"]) <= int(r["repeats"]) <= int(r["substitutes"])
        if not prefix:
            assert set(seen) == {k for k, v in priority.items() if len(v) > 1}
            assert observed == outcomes and separate == disjoint_counts
        tables.append(seen)
        data = index(read(root / (prefix + "intermediates.tsv")), "intermediate")
        assert set(data) == set(base) and len(data) == 9371
        for h, r in data.items():
            assert all(
                r[k] == base[h][k]
                for k in (
                    "direct",
                    "regional",
                    "substitutes",
                    "opportunities",
                    "disjoint_opportunities",
                )
            )
            assert ints(r, "observed disjoint") == (outcomes[h], disjoint_counts[h])
            assert (
                int(r["opportunities"]) >= outcomes[h]
                and int(r["disjoint_opportunities"]) >= disjoint_counts[h]
            )
    a, b = tables
    assert len(a.keys() & b.keys()) == 1985
    expected = a.keys() | b.keys()
    total = 0
    omissions = Counter()
    for r in read(root / "stability.tsv"):
        k = r["window"], r["intermediate"], r["target"]
        expected.remove(k)
        assert (r["outcome"] == "passed") == (k in b)
        assert int(r["original_starts"]) == (len(priority[k]) if k in a else 0)
        assert int(r["uniform_starts"]) == int(b[k]["offered"] if k in b else 0)
        disjoint = all(k in t and t[k]["disjoint"] == "1" for t in tables)
        assert int(r["stable_disjoint"]) == int(disjoint)
        for label, letters in [("behar", "AP"), ("bray", "B"), ("gladstein_hammer", "G")]:
            remaining = [
                set(starts[s][2:4])
                for s in priority.get(k, [])
                if not set(starts[s][1]).intersection(letters)
            ]
            survives = disjoint and any(len(p | q) == 4 for p, q in combinations(remaining, 2))
            assert int(r["without_" + label]) == int(survives)
            omissions[label] += int(survives)
        omissions["all"] += int(all(int(r[f]) for f in r if f.startswith("without_")))
        if k in b:
            assert int(r["n"]) >= 100 and int(r["tv"]) >= 20
            assert float(r["z"]) >= 3 and float(r["z_tv"]) >= 2
            assert all(float(r[f]) >= 0 for f in ("left", "right", "gain", "tv_gain"))
        total += disjoint
    assert not expected and total == 390
    assert omissions == dict(behar=265, bray=146, gladstein_hammer=228, all=1)


def main(root):
    roster, limits, eligible = sources(root)
    starts, windows = verify_starts(root, roster)
    direct, people = verify_entries(root, starts, roster)
    priority, fine = verify_paths(root, starts, windows, direct, people, roster, limits, eligible)
    controls(root, fine)
    repetitions(root, priority, starts)
    print(
        f"Verified {len(starts):,} starts, {len(direct):,} entries, 202,237 paths, the controls and 390 repeats with disjoint partners under both marker rules."
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs")
