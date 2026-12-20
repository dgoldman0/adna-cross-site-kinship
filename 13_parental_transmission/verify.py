"""Offline checks of the fixed public tables. Requires only the standard library."""
from collections import defaultdict
import csv
from hashlib import sha256
from math import sqrt
from pathlib import Path
import re
from statistics import median
import sys

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent/"01_viking_age_pilot"
OUT = ROOT/"outputs"
TARGET = "VK20.SG"


def require(condition, context):
    if not condition:
        raise ValueError(context)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(name):
    return read(OUT/(name+".tsv"))


def total(rows, *keys):
    return tuple(sum(int(r[k]) for r in rows) for k in keys)


def subset(data, **conditions):
    return [r for r in data if all(r[k] == str(v) for k, v in conditions.items())]


def origin():
    inputs = table("inputs")
    require(len({r["file"] for r in inputs}) == len(inputs) == 106, "input identity")
    upstream = {r["input_id"]: r for r in read(PRIOR/"outputs/inputs.tsv")}
    for r in inputs:
        source, name = r["source"], r["file"]
        require(re.fullmatch("[0-9a-f]{64}", r["sha256"]) and int(r["bytes"]) > 0, name)
        if source in ("Study 1 public archive", "Study 1 provenance"):
            path = PRIOR/"outputs"/name if name.endswith(".tsv") else PRIOR/name
            require(path.stat().st_size == int(r["bytes"]) and
                    sha256(path.read_bytes()).hexdigest() == r["sha256"], path)
        if source == "Study 1 upstream record":
            require(upstream[name]["sha256"] == r["sha256"] and
                    upstream[name]["size_bytes"] == r["bytes"], name)
    pieces = [r for r in inputs if r["file"].startswith("read_")]
    boundaries = [tuple(map(int, re.fullmatch(r"read_(\d+)_(\d+)\.bgzf", r["file"]).groups()))
                  for r in pieces]
    require(len(pieces) == 48 and boundaries[0] == (0, 65536)
            and boundaries[1][0] == 1390000000 and boundaries[-1][1] == 1780000000
            and all(x[1] == y[0] for x, y in zip(boundaries[1:], boundaries[2:]))
            and all(b-a == int(r["bytes"]) for (a, b), r in zip(boundaries, pieces)), "ranges")
    require(total(table("slice"), "blocks", "records", "first_bp", "last_bp") ==
            (33552, 8909257, 164799872, 206743529), "BAM slice")
    ids = table("identity")
    require([r["person"] for r in ids] == ["VK20", "wes056", "mbv111", "mbv190", "mbv250"]
            and len({r["run"] for r in ids}) == 5, "sample order")
    for r, old in zip(table("read_control"), read(PRIOR/"outputs/k1_mbv190_chr1_and_clean_qc.tsv")):
        for field in r.keys() & old.keys():
            require(float(r[field]) == float(old[field]), (r, field))
        for name in ("VK20", "wes056"):
            fraction = int(r["opposite_vs_"+name]) / int(r["n_hom_vs_"+name])
            require(round(fraction, 5) == float(r["raw_ibs0_vs_"+name]), name)
    for name in ("VK20", "wes056"):
        n, m = total(table("orientation"), name+"_checked", name+"_agree")
        require(.98*n < m <= n, name)
    print("Input identities, reference files, range coverage, read controls and orientation passed.")


def families():
    counts, validation, siblings = table("yield"), table("validation"), table("siblings")
    require((len(counts), len(validation), len(siblings)) == (48, 96, 24), "family grid")
    for r in counts:
        key = {k: r[k] for k in ("chrom", "known", "hidden", "gp", "markers", "child")}
        require(sum(int(r[k]) for k in ("low", "conflict", "ambiguous", "same", "distinct"))
                == int(r["grid"]), r)
        for cls in ("same", "distinct"):
            v, = subset(validation, **key, transmission=cls)
            require(int(r[cls]) == int(v["predicted"]) ==
                    sum(int(v[k]) for k in ("hidden_low", "hidden_het", "checked")), v)
            require(all(0 <= int(v[k]) <= int(v["checked"]) for k in ("agree", "major_agree")), v)
        # Reciprocal masks of the same heterozygous child check exactly
        # the same sites whenever both adults have confident homozygotes.
        mirror = dict(key, known=key["hidden"], hidden=key["known"])
        reverse, = subset(validation, **mirror, transmission="distinct")
        require((v["checked"], v["agree"]) == (reverse["checked"], reverse["agree"]), key)
        key.pop("child")
        s, = subset(siblings, **key)
        who = "daughter" if r["child"] == "wes056" else "son"
        require(int(s[who]) == int(r["same"])+int(r["distinct"]), s)
        require(int(s["opposite"]) == int(s["low"])+int(s["heterozygous"])+int(s["homozygous"])
                <= int(s["son"])-int(s["extra"]) <= int(s["daughter"]), s)
    for child, expected in (("wes056", (5406, 1800, 1791)), ("mbv250", (5132, 1838, 1832))):
        r = subset(validation, gp=.99, child=child, hidden="mbv190", markers="all", transmission="distinct")
        require(total(r, "predicted", "checked", "agree") == expected, child)
        print(child, "predictions, checks and agreements", *expected)
    thin = table("thin")
    require(len(thin) == 4800, "missing masks")
    grouped = defaultdict(dict)
    for r in thin:
        key = tuple(r[k] for k in ("chrom", "child", "markers", "mask", "keep_pct"))
        grouped[key][r["hidden"]] = (int(r["checked"]), int(r["agree"]))
    require(len(grouped) == 2400, "duplicated mask")
    for key, pair in grouped.items():
        n, yes = pair["mbv190"]
        require((n, yes) == pair["mbv111"] and 0 <= yes <= n, key)
        if key[-1] != "50":
            newer = "50" if key[-1] == "25" else "25"
            a, b = grouped[key[:-1]+(newer,)]["mbv190"]
            require(n <= a and yes <= b and n-yes <= a-b, "mask nesting")
    for pct in (50, 25, 10):
        a = subset(thin, hidden="mbv190", keep_pct=pct, markers="all")
        tv = subset(thin, hidden="mbv190", keep_pct=pct, markers="tv")
        print(pct, "% block retention, median checks", median(int(r["checked"]) for r in a),
              "empty transversion masks", sum(int(r["checked"]) == 0 for r in tv))


def reads():
    for r in table("reads"):
        require(int(r["predicted"]) == int(r["shallow"])+int(r["mixed"])+int(r["checked"])
                and 0 <= int(r["agree"]) <= int(r["checked"]), r)
    depth = table("depth")
    require(len(depth) == 48, "depth")
    for r in depth:
        require(int(r["child_het"]) == int(r["shallow"])+int(r["mixed"])+int(r["predicted"])
                and int(r["predicted"]) == int(r["hidden_low"])+int(r["hidden_het"])+int(r["checked"])
                and 0 <= int(r["full_mixed_errors"]) <= int(r["full_mixed"]) <= int(r["checked"])
                and int(r["full_mixed_errors"]) <= int(r["checked"])-int(r["agree"]), r)
        if (r["retained_pct"], r["min_reads"]) == ("100", "6"):
            prior, = subset(table("reads"), region=r["region"], markers=r["markers"], min_reads=6)
            require((r["checked"], r["agree"]) == (prior["checked"], prior["agree"]), r)
    for pct in (100, 50, 25, 10):
        r = subset(depth, markers="all", retained_pct=pct)
        sites, bases = total(subset(r, min_reads=6), "sites", "bases")
        cells = [total(subset(r, min_reads=n), "agree", "checked") for n in (6, 3, 1)]
        print(f"{bases/sites:.2f}x depth, agreements and checks at minima 6, 3, 1", cells)
    most_sparse = subset(depth, markers="all", retained_pct=10, min_reads=1)
    require(total(most_sparse, "agree", "checked", "full_mixed_errors") == (679, 920, 237), "depth errors")


def search():
    recovered = subset(table("recovery"), markers="all")
    original = read(PRIOR/"outputs/k1_trio_phasing_by_segment.tsv")
    require(len(recovered) == len(original) == 15, "recovery")
    for r, prior in zip(recovered, original):
        require((r["region"], r["paternal"], r["maternal"], r["origin"]) ==
                (prior["region"], prior["n_paternal_sites"], prior["n_maternal_sites"],
                 prior["inferred_origin"]), prior)
    directions = {r["region"]: r["origin"] for r in recovered if float(r["cm"]) >= 8}
    persons = {r["genetic_id"] for r in table("candidates")}
    require(len(persons) == 72 and TARGET in persons, "candidate IDs")
    by_region = defaultdict(dict)
    for r in table("scores"):
        a, b, tv = (int(r[k]) for k in ("baseline_sites", "distinct", "tv_sites"))
        x, z = float(r["direct_sum"]), float(r["tv_sum"])
        q = [float(r["q"+str(j)]) for j in range(1, 5)]
        y = sum(q)
        eligible = min(a, b) >= 30
        if eligible:
            require(abs(x/sqrt(a)-float(r["baseline"])) < 1e-9 and
                    abs((x+abs(y))/sqrt(a+b)-float(r["family"])) < 1e-9, r)
        else:
            require(r["baseline"] == r["family"] == "NA", r)
        side = ("unresolved" if not eligible or abs(y) < 1e-10 else
                "paternal" if y > 0 else "maternal")
        tests = [z, q[0]+q[1], q[2]+q[3]]+[y-w for w in q]
        stable = eligible and tv >= 6 and (min(tests) > 1e-10 or max(tests) < -1e-10)
        require(r["favored"] == side and int(r["stable"]) == stable, r)
        require(r["person"] not in by_region[r["region"]], r)
        by_region[r["region"]][r["person"]] = r
    ranks = table("ranks")
    selected = subset(ranks, mode="selected")
    require(len(by_region) == len(ranks) == 239 and len(selected) == len(directions) == 13, "windows")
    for r in ranks:
        group = by_region[r["region"]]
        target = group[TARGET]
        require(r["target_stable"] == target["stable"] and r["target_direction"] == target["favored"], r)
        require(int(r["stable"]) == int(r["stable_paternal"])+int(r["stable_maternal"]) <=
                int(r["candidates"]), r)
        if r["mode"] == "selected":
            require(set(group) == persons and target["favored"] == directions[r["region"]], r)
            valid = [v for v in group.values() if v["baseline"] != "NA"]
            require(len(valid) == int(r["candidates"]) and total(valid, "stable") == (int(r["stable"]),), r)
            for mode in ("baseline", "family"):
                rank = sum(float(v[mode])+1e-10 >= float(target[mode]) for v in valid)
                require(rank == int(r[mode+"_rank"]), r)
    for r in table("budget"):
        k = int(r["reviews"])
        a, b = ({x["region"] for x in selected if int(x[m+"_rank"]) <= k} for m in ("baseline", "family"))
        require((len(a), len(b), len(b-a), len(a-b)) == total([r], "baseline", "family", "gained", "lost"), r)
        print("Review limit", k, "direct", len(a), "family", len(b))
    bg = subset(ranks, mode="background")
    require(total(selected, "target_stable") == (7,) and total(bg, "target_stable") == (64,)
            and sum(r["baseline_rank"] != "NA" for r in bg) == 220, "direction stability")
    print("Trio reproduction, scores, stability, ranks and review budgets passed.")


def fingerprints():
    paths = set()
    for line in (ROOT/"checksums.sha256").read_text().splitlines():
        expected, name = line.split()
        path = OUT/Path(name).name
        require(sha256(path.read_bytes()).hexdigest() == expected, name)
        paths.add(path)
    require(paths == set(OUT.glob("*.tsv")), "table inventory")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        OUT = Path(sys.argv[1])
    require(len(sys.argv) <= 2, "Usage: python3 verify.py [directory]")
    origin()
    families()
    reads()
    search()
    fingerprints()
    print("All 17 public tables verified.")
