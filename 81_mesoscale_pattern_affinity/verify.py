"""Offline audit of the Study 81 release. Python standard library only."""

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
ARM = ["turnover", "persistence", "split", "bypass", "absent"]
N = 768
EXPECTED = "3e5b6ce852882e6b4015efe2854e150815c044f969bac5e6deddde14e80be333"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rows(name, base=OUT):
    with (base / (name + ".tsv")).open() as f:
        result = list(csv.DictReader(f, delimiter="\t"))
    assert result and all(None not in v and None not in v.values() for v in result), name
    return result


def close(x, y):
    assert abs(float(x) - y) < 1.1e-8, (x, y)


def number(r, *columns):
    return tuple(int(r[k]) for k in columns)


def index(name, fields):
    r = rows(name)
    d = {tuple(v[k] for k in fields.split()): v for v in r}
    assert len(d) == len(r)
    return d


def inputs():
    previous = next(HERE.parent.glob("78_*"))
    ledger = previous / "outputs"
    pins = {r["input"]: r["sha256"] for r in rows("inputs")}
    old = {r["input"]: r["sha256"] for r in rows("inputs", ledger)}
    for f, h in pins.items():
        if f in ("Discovery", "pattern_atlas"):
            continue
        if f in ("observations.py", "simulate.py", "sources.py"):
            assert sha(previous / f) == h
        elif f in ("inputs.tsv", "europe_grid.tsv", "markers.tsv"):
            assert sha(ledger / f) == h
        else:
            assert old[f] == h
    markers = rows("europe_grid", ledger)
    f = {r["column"] for r in markers if r["background"] == "0"}
    g = {r["column"] for r in markers if r["background"] == "1"}
    assert len(f) == 1091 and len(g) == 1710 and not f & g
    aligned = {
        r["column"]
        for r in rows("harmonization", ledger)
        if r["status"] == "aligned" and set(r["first"] + r["second"]) in (set("AC"), set("GT"))
    }
    assert aligned == f
    matched = rows("match")
    assert len(matched) == 1091 and {r["focal_col"] for r in matched} == f
    others = {r["matched_col"] for r in matched}
    assert len(others) == 1091 and others < g
    people = set()
    for r in rows("donors"):
        ids = set(map(int, r["donor_indices_in_preparation"].split(",")))
        assert not people & ids and len(ids) == int(r["count"])
        people.update(ids)
    assert len(people) == 304
    original = {r["state"]: r for r in rows("markers", ledger) if int(r["routes"])}
    states = rows("states")
    assert len(original) == len(states) == 25
    for r in states:
        source = original[r["key"]]
        assert number(r, "chromosome", "aligned", "total") == number(source, "chr", "aligned", "markers")
        assert int(r["aligned"]) < int(r["total"]) and r["clean"] != source["flagged"]
    assert sum(int(r["clean"]) for r in states) == 8
    definitions = rows("definitions")
    assert len(definitions) == 24
    for r in definitions:
        assert not int(r["intact"])
        assert any(r[k] != r["clear_" + k] for k in "abcd")
    for name, start, stop in [("main", 32, 1568), ("weak", 800, 1568), ("fresh", 1568, 2336)]:
        batches = rows(name + "_hashes")
        assert [int(r["first"]) for r in batches] == list(range(start, stop, 16))
        assert all(int(r.get("histories", r.get("seeds"))) == 16 for r in batches)
        for col in [k for k in batches[0] if k.endswith("sha256")]:
            assert len({int(r[col], 16) for r in batches}) == len(batches)
    assert sum(int(r["intervals"]) for r in rows("crossovers")) == 2800
    assert all(float(r["max_error"]) < 0.015 for r in rows("crossovers"))


def check_networks(perf, limits):
    # Decode masks without the simulation libraries or any fitted scores.
    true = {}
    counter = defaultdict(Counter)
    errors = defaultdict(set)
    seen = set()
    totals = defaultdict(dict)
    for r in rows("calls"):
        t, m, a = r["target"], r["method"], r["history"]
        seed = int(r["seed"])
        k = (t, m, a, seed)
        assert k not in seen and 800 <= seed < 1568
        seen.add(k)
        y, s = int(r["truth_hex"], 16), int(r["called_hex"], 16)
        assert 0 <= s < 2 ** (32 if t == "edge" else 64)
        assert true.setdefault((t, a, seed), y) == y
        hit, wrong = (y & s).bit_count(), (s & ~y).bit_count()
        if wrong:
            errors[t, m].add(seed)
        counter[t, m, a].update(
            dict(
                hits=hit,
                wrong=wrong,
                error_seeds=int(wrong > 0),
                exact_networks=int(y == s),
                abstain=int(s == 0),
            )
        )
        totals[t, m, a][seed] = hit
    assert len(seen) == 2 * 11 * 5 * N
    main = ("50", "sparse8", "12")
    for (t, m, a), counts in counter.items():
        row = perf[main + (t, m, a)]
        assert all(int(row[c]) == n for c, n in counts.items())
        assert len(errors[t, m]) == int(limits[main + (t, m)]["any_error"])
    positions = Counter()
    for seed in range(800, 1568):
        for j, a in enumerate(ARM):
            edges = true["edge", a, seed]
            assert edges.bit_count() == [6, 6, 4, 0, 0][j]
            if j == 1:
                assert edges == true["edge", "turnover", seed]
            derived = 0
            for b in range(4):
                left = (edges >> (4 * b)) & 15
                right = (edges >> (16 + 4 * b)) & 15
                assert max(left.bit_count(), right.bit_count()) <= 1
                for i in range(4):
                    positions[0, b, i, a] += (left >> i) & 1
                    positions[1, b, i, a] += (right >> i) & 1
                    if (left >> i) & 1:
                        derived |= right << (16 * b + 4 * i)
            assert derived == true["corridor", a, seed]
            assert derived.bit_count() == [2, 2, 0, 0, 0][j]
    for r in rows("positions"):
        key = number(r, "side", "middle", "endpoint")
        assert number(r, "turnover_true", "split_true") == tuple(
            positions[key + (a,)] for a in ("turnover", "split")
        )
    return totals


def check_tables():
    key = "gap view drift target method"
    perf = index("performance", key + " history")
    limits = index("limits", key)
    assert len(perf) == 1100 and len(limits) == 220
    assert set(index("scores", key)) == set(limits)
    totals = check_networks(perf, limits)
    for k, r in perf.items():
        j = ARM.index(k[-1])
        edge = k[3] == "edge"
        n, h, w, e, x, z = number(r, "true", "hits", "wrong", "error_seeds", "exact_networks", "abstain")
        assert int(r["candidates"]) == (32 if edge else 64) * N
        assert n == N * ([6, 6, 4, 0, 0] if edge else [2, 2, 0, 0, 0])[j]
        assert 0 <= h <= n and 0 <= e <= w and N >= max(x, z) and x + e <= N
        if n:
            close(r["recall"], h / n)
            assert 0 <= float(r["forced"]) <= 1
        else:
            assert r["recall"] == "NA" and x == z == N - e
        if h + w:
            close(r["precision"], h / (h + w))
        else:
            assert r["precision"] == "NA"
    for k, r in limits.items():
        n = int(r["any_error"])
        arm_errors = [int(perf[k + (a,)]["error_seeds"]) for a in ARM]
        assert max(arm_errors) <= n <= sum(arm_errors)
        close(r["rate"], n / N)
        assert float(r["low"]) <= n / N + 1e-8 <= float(r["high"]) + 1e-8
    for k, r in index("intervals", key + " history").items():
        v = float(perf[k]["recall"])
        close(r["recall"], v)
        assert float(r["low"]) <= v <= float(r["high"])
    for k, r in index("contrasts", key + " baseline history").items():
        a, b = k[:5] + k[6:], k[:4] + k[5:]
        close(r["gain"], float(perf[a]["recall"]) - float(perf[b]["recall"]))
        if k[:3] == ("50", "sparse8", "12"):
            x, y = totals[a[3:]], totals[b[3:]]
            assert number(r, "helped", "hurt") == (sum(x[i] > y[i] for i in x), sum(x[i] < y[i] for i in x))
    sides = index("sides", "gap view drift method history interval")
    for k, r in perf.items():
        if k[3] == "edge":
            cells = [sides[k[:3] + k[4:] + (side,)] for side in ("0", "1")]
            assert all(sum(int(c[v]) for c in cells) == int(r[v]) for v in ("true", "hits"))
    assert all(int(r["unsupported"]) == 0 for r in rows("coverage"))
    for r in rows("state_support"):
        assert 0 <= int(r["above_one_sd"]) <= int(r["measured"]) <= int(r["people"])
    assert len(rows("decision")) == 20 and not any(int(r["added_value"]) for r in rows("decision"))
    for r in rows("decision"):
        base = tuple(r[v] for v in ("gap", "view", "drift", "target"))
        ch = perf[base + ("changing", "turnover")]
        loc = perf[base + ("local", "turnover")]
        close(r["gain"], float(ch["recall"]) - float(loc["recall"]))
        assert int(r["recall_ok"]) == int(float(ch["recall"]) >= 0.8)
        assert int(r["errors_ok"]) == int(
            max(
                float(limits[base + (v,)]["rate"])
                for v in ("changing", "local", "static", "permuted", "alleles")
            )
            <= 0.05
        )
        assert float(r["gain"]) < 0.05
    for r in rows("positive"):
        assert 0 <= int(r["all_candidates"]) <= int(r["eligible"]) <= 2048
        if r["score"] == "marginal" and r["view"] == "exact":
            close(r["forced"], 1 / 16)
    for name in ("changing", "static", "local", "alleles", "permuted", "background"):
        m = [r for r in rows("false_maxima") if r["method"] == name]
        assert sum(int(v["maxima"]) for v in m) == 384 and sum(int(v["top_nine"]) for v in m) == 9
    fresh = index("fresh", "target method history")
    for (t, m, a), r in fresh.items():
        n, h, w = number(r, "true", "hits", "wrong")
        if n:
            close(r["recall"], h / n)
        if t != "minimum" and m in ("changing", "local", "permuted", "static", "alleles", "background"):
            assert r["cutoff"] == limits["50", "sparse8", "12", t, m]["logit_cutoff"]
    for r in rows("fresh_comparisons"):
        a, b = (float(fresh[r["target"], r[name], "turnover"]["recall"]) for name in ("method", "baseline"))
        close(r["gain"], a - b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    inputs()
    check_tables()
    lines = sorted(f"{sha(f)}  {f.name}\n" for f in OUT.glob("*.tsv"))
    release = hashlib.sha256("".join(lines).encode()).hexdigest()
    assert release == EXPECTED, release
    print(
        f"Verified {len(lines)} tables, 84,480 call masks, both targets and all five histories. {release}"
    )
