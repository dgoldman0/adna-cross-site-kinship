"""Standard-library audit of the study's public, compact evidence tables."""

import csv
import hashlib
import itertools
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
AREAS = [
    "france",
    "germany",
    "hungary",
    "italy",
    "poland",
    "ukraine",
    "united_kingdom",
    "georgia",
    "turkey",
]
CHRS = range(19, 23)


def records(name):
    with (OUT / (name + ".tsv")).open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows and all(None not in r and None not in r.values() for r in rows)
    return rows


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_sources():
    for row in records("inputs"):
        assert re.fullmatch("[a-f0-9]{64}", row["sha256"])
        if row["source"] == "Repository":
            assert digest(HERE.parent / row["input"]) == row["sha256"], row
    assert len({r["input"] for r in records("inputs")}) == len(records("inputs"))
    sel = records("selection")
    people = [r for r in sel if r["status"] == "selected"]
    assert (
        len(people)
        == len({r["component"] for r in people})
        == len({r["roster_index"] for r in people})
        == 288
    )
    sites = defaultdict(set)
    for r in people:
        c = r["period"], r["area"]
        sites[c].add(r["site"])
        lo, hi = int(r["early"]), int(r["late"])
        assert (
            0 <= hi - lo <= 700
            and float(r["chr1_coverage"]) >= 0.25
            and r["assay"] in ("0", "1")
        )
        t = (lo + hi) / 2
        assert -2500 <= t <= -500 if c[0] == "0" else 250 <= t <= 1750
    assert min(map(len, sites.values())) >= 2
    assert not {r["site"] for r in people if r["period"] == "0"} & {
        r["site"] for r in people if r["period"] == "1"
    }
    assert [(r["period"], r["area"]) for r in people] == [
        (p, a) for p in ("0", "1") for a in AREAS for _ in range(16)
    ]
    donors = records("donors")
    assert len(donors) == len({r["name"] for r in donors}) == 1399
    a, b = [{r["name"] for r in donors if r[k] == "1"} for k in ("include", "omit")]
    assert len(a) == len(b) == 800 and len(a & b) == 488
    assert a - b == {
        r["name"] for r in donors if r["label"] in ["CEU", "TSI", "IBS", "FIN", "GBR"]
    }
    assert [int(r["nearest_target_bp"]) for r in records("capture")] == [0] * 6 + [
        10,
        30,
        6,
    ]
    archived = records("archive")
    assert len(archived) == len({r["sample"] for r in archived}) == 76
    kept = {r["sample"]: r for r in archived if r["status"] == "retained"}
    assert len(kept) == len({r["component"] for r in kept.values()}) == 33
    for a in archived:
        for col in ("phase_sha256", "pileup_sha256", "qc_sha256"):
            assert re.fullmatch("[0-9a-f]{64}", a[col])
        if a["status"] == "retained":
            assert float(a["reported_gp99"]) >= 0.65
            assert (
                abs(
                    1
                    - int(a["discordant"]) / int(a["tv_reads"])
                    - float(a["concordance"])
                )
                < 1e-7
            )
    direct = records("archive_panel")
    assert {r["sample"] for r in direct} == set(kept)
    for r in direct + records("concordance"):
        total = int(r.get("tested") or r["homozygotes"])
        assert total > 0
        assert math.isclose(1 - int(r["discordant"]) / total, float(r["agreement"]))
    subset = [r for r in records("archive_sample") if r["status"] == "selected"]
    early = [r for r in people if r["period"] == "0" and r["area"] in AREAS[:7]]
    assert sorted(Counter(r["group"] for r in subset).values()) == [5, 5, 6]
    assert not {r["site"] for r in subset} & {r["site"] for r in early}
    assert not {kept[r["sample"]]["component"] for r in subset} & {
        r["component"] for r in early
    }
    jobs = records("jobs")
    assert len(jobs) == 20 and sum(int(r["people"]) for r in jobs) == 5760
    for c in CHRS:
        q = {r["arm"]: r for r in jobs if int(r["chr"]) == c}
        assert set(q) == {"include", "omit", "shuffle", "omit_shuffle", "tv"}
        assert len({r["input_sha256"] for r in q.values()}) == 1
        assert len({r["output_sha256"] for r in q.values()}) == 5
        assert len({r["entered"] for k, r in q.items() if k != "tv"}) == 1
        assert 0 < int(q["tv"]["entered"]) < int(q["include"]["entered"])
    for row in records("gp"):
        assert 0 < int(row["gp99"]) < int(row["genotypes"])
    for row in records("pairs"):
        assert 0 < int(row["accessible"]) <= int(row["endpoints"]) - int(row["hidden"])
    return people


def matrices(name, n, key):
    tables = defaultdict(dict)
    for r in records(name):
        if int(r["areas"]) != n:
            continue
        x = tuple(map(float, r["later_scores"].split(",")))
        assert len(x) == n and all(math.isfinite(t) for t in x)
        assert r["early"] not in tables[r[key]]
        tables[r[key]][r["early"]] = x
    return {k: [v[a] for a in AREAS[:n]] for k, v in tables.items()}


def compare(a, b):
    score = []
    for x, y in zip(a, b, strict=True):
        assert len(x) == len(y)
        z = [
            (x[i] - x[j]) * (y[i] - y[j])
            for i, j in itertools.combinations(range(len(x)), 2)
        ]
        score.append(sum(0.5 if v == 0 else float(v > 0) for v in z))
    return score


def forecast(y, f, l):
    # Independent two-variable solution of the training normal equations.
    result = []
    for i in range(len(y)):

        def center(data, i=i):
            x = [v for k, row in enumerate(data) if k != i for v in row]
            m = sum(x) / len(x)
            z = [v - m for v in x]
            sd = math.sqrt(sum(v * v for v in z) / len(z))
            return [v / sd for v in z], [(v - m) / sd for v in data[i]], m, sd

        a, u, _, _ = center(f)
        b, v, _, _ = center(l)
        t, _, m, s = center(y)
        diag = len(a) + 1
        ab = sum(x * z for x, z in zip(a, b))
        at = sum(x * z for x, z in zip(a, t)) * s
        bt = sum(x * z for x, z in zip(b, t)) * s
        w = (diag * at - ab * bt) / (diag**2 - ab**2)
        h = (diag * bt - ab * at) / (diag**2 - ab**2)
        result.append([m + w * x + h * z for x, z in zip(u, v)])
    return result


def verify_scores(n):
    a = matrices("raw", n, "set")
    y = a["all"]
    for row in records("controls"):
        if int(row["areas"]) == n:
            assert sum(compare(a[row["first"]], a[row["second"]])) == float(
                row["agree"]
            )
    p = matrices("predictions", n, "prediction")
    f = matrices("features", n, "measure")
    if n == 7:
        checks = {
            "available": 91,
            "tv_matched": 98,
            "include_matched": 109,
            "omit_matched": 112,
        }
        for measure, expected in checks.items():
            assert sum(compare(f["short_common_" + measure], y)) == expected
    for arm in ("include", "omit", "shuffle", "omit_shuffle", "tv"):
        for tag, key in (
            ("", "short_common_"),
            ("rare_", "short_rare_"),
            ("long_", "long_common_"),
            ("joint_", "short_joint_"),
        ):
            base = key + arm + "_"
            assert base + "freq" in f
            est = forecast(y, f[base + "freq"], f[base + "phase"])
            saved = p[tag + arm + "_linked"]
            assert (
                max(abs(x - z) for row, g in zip(est, saved) for x, z in zip(row, g))
                < 1e-12
            )
    scores = {k: compare(x, y) for k, x in p.items()}
    for row in records("predictions"):
        if int(row["areas"]) == n:
            assert scores[row["prediction"]][AREAS.index(row["early"])] == float(
                row["agree"]
            )
    rows = [r for r in records("metrics") if int(r["areas"]) == n]
    assert len(rows) == (n + 5) * len(p)
    for r in rows:
        k = n - int(r["omitted"] in AREAS)
        possible = k * k * (k - 1) // 2
        assert int(r["comparisons"]) == possible
        assert 0 <= float(r["agree"]) <= possible
        assert abs(float(r["fraction"]) - float(r["agree"]) / possible) < 1e-10
        if r["omitted"] == "none":
            assert sum(scores[r["prediction"]]) == float(r["agree"])
    for r in records("sensitivity"):
        if int(r["areas"]) != n or r["omitted"] != "none":
            continue
        one = r["prediction"]
        two = one.replace("include_", "omit_")
        assert int(r["comparisons"]) - sum(compare(p[one], p[two])) == float(
            r["reversals"]
        )
        assert int(r["include_wins"]) - int(r["omit_wins"]) == sum(scores[one]) - sum(
            scores[two]
        )
    for r in records("criterion"):
        if int(r["areas"]) == n:
            assert sum(compare(p[r["prediction"]], a[r["criterion"]])) == float(
                r["agree"]
            )
    return {k: sum(v) for k, v in scores.items()}


def verify_extra():
    y = matrices("raw", 7, "set")["all"]
    weights = matrices("weights", 7, "prediction")
    for arm in ("include", "omit", "shuffle", "omit_shuffle"):
        x = forecast(y, weights[arm + "_common"], weights[arm + "_rare"])
        assert (
            max(
                abs(v - w)
                for u, z in zip(x, weights[arm + "_weighted"])
                for v, w in zip(u, z)
            )
            < 1e-12
        )
    for r in records("weights"):
        assert compare(weights[r["prediction"]], y)[AREAS.index(r["early"])] == float(
            r["agree"]
        )
    for r in records("adjustment"):
        if (
            r["omitted"] != "none"
            or r["method"] != "imputed"
            or r["measure"] != "weighted_rare"
        ):
            continue
        left, right = weights["include_weighted"], weights["omit_weighted"]
        assert float(r["include_agree"]) == sum(compare(left, y))
        assert float(r["omit_agree"]) == sum(compare(right, y))
        assert float(r["reversals"]) == 147 - sum(compare(left, right))
    bands = records("frequency_bands")
    assert len(bands) == 10 and all(int(r["sites"]) >= 100 for r in bands)
    mixed = records("mixed")
    assert len(mixed) == 30
    row = next(
        r
        for r in mixed
        if (r["omitted"], r["common_sites"], r["model"])
        == ("none", "imputed", "recorded_rare")
    )
    for k in ("include", "omit"):
        assert sum(compare(weights[k + "_hybrid"], y)) == float(row[k])
    assert 147 - sum(
        compare(weights["include_hybrid"], weights["omit_hybrid"])
    ) == float(row["reversals"])
    groups = defaultdict(dict)
    for r in records("archive_scores"):
        groups[r["measure"]][r["early"]] = [
            float(r[k]) for k in ("north_central", "mediterranean", "levant")
        ]
    a = {k: [v[s] for s in AREAS[:7]] for k, v in groups.items()}
    for r in records("archive_ranking"):
        x, y = a[r["measure"]], a[r["criterion"]]
        assert sum(compare(x, y)) == float(r["agree"])
        assert sum(compare([v[:2] for v in x], [v[:2] for v in y])) == float(
            r["europe_agree"]
        )
    hidden = records("hidden")
    assert len(hidden) == 108
    for key in itertools.product(
        CHRS, ("include", "omit", "tv"), ("rare", "common", "ultrarare")
    ):
        rows = {
            r["observation"]: r
            for r in hidden
            if (int(r["chr"]), r["arm"], r["band"]) == key
        }
        for k in (
            "n",
            "minor",
            "predicted",
            "donor",
            "error",
            "donor_error",
            "projection",
            "donor_ss",
            "abs_shift",
        ):
            assert math.isclose(
                float(rows["all"][k]),
                float(rows["minor"][k]) + float(rows["major"][k]),
                abs_tol=1e-8,
            )
        assert (
            int(rows["minor"]["minor"]) == int(rows["minor"]["n"])
            and int(rows["major"]["minor"]) == 0
        )
    assert len(records("matched")) == 500
    assert len(records("adjustment")) == 70
    for r in records("adjustment"):
        assert all(
            0 <= float(r[k]) <= 147
            for k in ("include_agree", "omit_agree", "reversals")
        )
    for r in records("regional"):
        assert (
            abs(
                float(r["observed_ss"])
                + float(r["imputed_ss"])
                - 2 * float(r["cross"])
                - float(r["error"])
            )
            < 1e-8
        )


if __name__ == "__main__":
    assert __debug__
    verify_sources()
    scores = verify_scores(7)
    verify_scores(9)
    verify_extra()
    if OUT == HERE / "outputs":
        from figure import build

        assert (HERE / "figures/regions.html").read_text() == build()
    print(
        "PASS. 288 independent components, 76 archived products, 5,760 imputations, both sets of rankings, donor reversals, masked observations and controls."
    )
    print(
        "Common frequencies and linked scores out of 147",
        [
            (k, scores[k + "_freq"], scores[k + "_linked"])
            for k in ("include", "omit", "shuffle", "omit_shuffle")
        ],
    )
