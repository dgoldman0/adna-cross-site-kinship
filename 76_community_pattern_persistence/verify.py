"""Offline checks of Study 76. Uses the standard library and published tables."""
import csv
import hashlib
import math
from pathlib import Path
import re
import statistics

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
DIGEST = "9fb69056eaa491ec64890246121295ab815f18c523ebaf323f0e8ed6890d7450"
LOOKS = [1, 2, 4, 6, 8, 10]
N = 256
CONTRASTS = {"wide", "europe"}
CONTROLS = {"isolated", "assortative", "open"}
STABLE = CONTROLS | {"exogamy", "immigration", "neighbours"}
BRANCHES = {"isolated_to_open", "open_to_isolated", "open_to_assortative",
            "assortative_to_open", "open_to_immigration"}


def require(cond, message):
    if not cond:
        raise ValueError(message)


def read(key):
    with (OUT / (key+".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(name, columns, n):
    items = read(name)
    out = {tuple(row[k] for k in columns.split()): row for row in items}
    require(len(items) == len(out) == n, name + " missing or duplicate keys")
    return out


def close(a, b, tol=2e-8):
    require(math.isclose(float(a), float(b), abs_tol=tol), f"{a} differs from {b}")


def files():
    manifest = ROOT / "checksums.tsv"
    require(hashlib.sha256(manifest.read_bytes()).hexdigest() == DIGEST, "Manifest changed")
    with manifest.open() as f:
        pins = {row["file"]: row["sha256"] for row in csv.DictReader(f, delimiter="\t")}
    for key, digest in pins.items():
        data = (ROOT / key).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, key)
        if key.endswith((".md", ".py", ".tsv")):
            require(not re.search(rb"/(?:home|media)/|[A-Za-z]:\\Users", data), "Local path in " + key)
    require({p.name for p in OUT.iterdir()} ==
            {Path(k).name for k in pins if k.startswith("outputs/")}, "Unexpected output set")


def inputs():
    d = {r["input"]: r["digest"] for r in read("inputs")}
    require(len(d) == 34 and d["collection"].startswith("5b5f6c49")
            and d["merge_manifest"].startswith("8baa81f0") and d["store_manifest"].startswith("91f503e7"),
            "Collection binding")
    for i in range(1, 23):
        require(len(d[f"ref/chr{i}.hdf5"]) == 64, "Incomplete autosome manifest")
    require(len({r["sha256"] for r in read("stream_hashes")}) == 4, "Missing bank hash")
    win = index("patterns", "group member", 12)
    for g, chroms in enumerate([[1, 15, 9, 14], [2, 18, 4, 11], [7, 11, 16, 19]], 1):
        for m, chrom in enumerate(chroms, 1):
            row = win[str(g), str(m)]
            pos = list(map(int, row["positions"].split(",")))
            require(int(row["chrom"]) == chrom and len(row["sequence"]) == len(pos) == 8
                    and pos == sorted(set(pos)), "Invalid window")
    templates = index("observation_templates", "contrast site", 8)
    for c in CONTRASTS:
        rows = [r for (contrast, site), r in templates.items() if contrast == c]
        require(sorted(int(r["n"]) for r in rows) == [52, 102, 304, 318], "Site census")
        require(all(float(r["median_span_years"]) > 0 for r in rows), "Date coverage")
    bad = index("date_exceptions", "assay_id", 9)
    for r in bad.values():
        require(float(r["late_ce"]) < 0 < float(r["mean_ce"]) and
                r["action"] == "retain_width_only", "Unhandled date conflict")


def traces():
    rows = index("trajectory", "contrast arm generation group", 2*11*20*4)
    for (contrast, arm, gen, group), r in rows.items():
        require(contrast in CONTRASTS and arm in STABLE | BRANCHES and 1 <= int(gen) <= 20
                and group in ("1", "2", "3", "all") and int(r["n"]) == N, "Trajectory keys")
        f = {k: float(r[k]) for k in ("complete", "two_plus", "child_pairs", "parent_pairs",
                                       "assembled", "lost", "excess", "within", "between")}
        require(0 <= f["complete"] <= f["two_plus"] <= 80, "Birth count")
        require(0 <= f["assembled"] <= f["child_pairs"] <= 480 and
                0 <= f["lost"] <= f["parent_pairs"] <= 480, "Pair counts")
        close(f["excess"], f["within"]+f["between"])
        close(f["child_pairs"]-f["parent_pairs"], f["assembled"]-f["lost"], 3e-8)
        close(r["assembled_fraction"], f["assembled"]/f["child_pairs"])
        close(r["loss_fraction"], f["lost"]/f["parent_pairs"])
        ref = arm.split("_to_")[0] if arm in BRANCHES else "open"
        base = rows[contrast, ref, gen, group]
        close(r["diff"], f["excess"] - float(base["excess"]))
        if arm in BRANCHES and int(gen) <= 10:
            require(all(r[k] == base[k] for k in f), "Different pre-change histories")
        if group == "all":
            for k in f:
                close(r[k], sum(float(rows[contrast, arm, gen, g][k]) for g in "123")/3)
    intervals = index("uncertainty", "contrast arm generation group metric", 2*11*4*4*5)
    for (contrast, arm, gen, group, metric), r in intervals.items():
        require(gen in ("10", "11", "14", "20") and
                metric in ("complete", "two_plus", "within", "between", "excess") and
                int(r["n"]) == N, "Interval keys")
        trace = rows[contrast, arm, gen, group]
        ref = arm.split("_to_")[0] if arm in BRANCHES else "open"
        require(r["reference"] == trace["reference"] == ref, "Incorrect comparison")
        base = rows[contrast, ref, gen, group]
        close(r["mean"], trace[metric])
        close(r["difference"], float(trace[metric]) - float(base[metric]))
        require(float(r["lo"]) <= float(r["mean"]) <= float(r["hi"]) and
                float(r["diff_lo"]) <= float(r["difference"]) <= float(r["diff_hi"]),
                "Inverted interval")
        if metric == "excess":
            for suffix in ("lo", "hi"):
                close(r[suffix], trace["excess_" + suffix])
                close(r["diff_" + suffix], trace["diff_" + suffix])


def alerts():
    cols = "contrast prior arm view method"
    detection = index("detection", cols, 2*8*17)
    first = index("first_calls", cols, len(detection))
    by_delay = index("by_delay", cols+" delay", len(detection)*6)
    paired = index("paired", "contrast arm view comparator delay", 2*5*4*2*6)
    refs = index("thresholds", "contrast prior view method delay", 2*3*17*6)
    for r in refs.values():
        require(8 <= int(r["scale_n"]) <= 128 and float(r["sd"]) > 0 and
                math.isfinite(float(r["max_cutoff"])), "Invalid threshold")
    codes = {}
    for key, r in first.items():
        seq = [int(ch, 16) for ch in r["delay_codes_in_seed_order"]]
        require(len(seq) == N and set(seq) <= {0, *LOOKS}, "Invalid first look")
        codes[key] = seq
    for key, r in detection.items():
        c, prior, arm, view, method = key
        require(c in CONTRASTS and prior in CONTROLS and prior == arm.split("_to_")[0], "Wrong baseline")
        seq = codes[key]
        false = sum(bool(n) for n in codes[c, prior, prior, view, method])
        require(false == int(r["false_n"]) and (false <= .05*N) == bool(int(r["calibrated"])), "False alarms")
        require(int(r["n"]) == N and seq.count(0) == int(r["no_alert"]), "Alert accounting")
        when = "."
        for t in LOOKS:
            d = by_delay[key+(str(t),)]
            k = sum(0 < n <= t for n in seq)
            require(seq.count(t) == int(d["first"]) <= int(d["assessable"]) <=
                    int(r["any_assessable"]) <= N, "Eligibility accounting")
            require(k == int(d["cumulative"]) == int(r[f"by{t}"]), "Cumulative alerts")
            if when == "." and k/N >= .8 and false/N <= .05:
                when = str(t)
            if arm != prior and method in ("ancestry_pc", "same_markers"):
                p = paired[c, arm, view, method, str(t)]
                alt = codes[c, prior, arm, view, "pattern"]
                delta = [int(0 < a <= t)-int(0 < b <= t) for a, b in zip(alt, seq)]
                require(delta.count(1) == int(p["only_pattern"]) and
                        delta.count(-1) == int(p["only_comparator"]), "Paired alerts")
                m = statistics.mean(delta)
                half = 1.96*statistics.stdev(delta)/math.sqrt(N)
                close(p["difference"], m)
                close(p["lo"], m-half)
                close(p["hi"], m+half)
        require(r["delay80"] == when, "Wrong detection delay")


if __name__ == "__main__":
    files()
    inputs()
    traces()
    alerts()
    print("Study 76 verified. Input and artifact pins, 1,760 generation rows, 1,760 interval rows, "
          "272 alert series and 480 paired comparisons.")
