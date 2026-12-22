"""Audit the public records and benchmark arithmetic without genome files."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

from compare import HERE, PUBLIC, STUDY, comparison, read, shared


def check(ok, message):
    if not ok:
        raise ValueError(message)


def by(rows, *keys):
    result = defaultdict(list)
    for r in rows:
        result[tuple(r[key] for key in keys)].append(r)
    return result


def inputs(folder, toolkit):
    rows = read(folder/"inputs.tsv")
    check(rows[:4] == read(STUDY/"xinjiang"/"outputs"/"inputs.tsv")[:4], "Archive provenance")
    check(len({r["input_id"] for r in rows}) == len(rows) == 87, "Input inventory")
    for r in rows[4:]:
        if r["public_source_accession"].startswith("genetic-network-discovery@"):
            if not toolkit:
                continue
            path = toolkit/r["input_id"]
        else:
            path = HERE.parents[1]/r["input_id"]
        check(path.stat().st_size == int(r["size_bytes"]) and
              sha256(path.read_bytes()).hexdigest() == r["sha256"], "Changed input " + path.name)


def trios(folder):
    keys = ("cluster", "markers")
    scores = by(read(folder/"trio_scores.tsv"), *keys)
    centres = by(read(folder/"centres.tsv"), *keys)
    results = by(read(folder/"trios.tsv"), *keys)
    original = read(STUDY/"xinjiang"/"outputs"/"trios.tsv")
    refs = read(folder/"trio_references.tsv")
    excluded = {m for r in read(STUDY/"xinjiang"/"outputs"/"clusters.tsv") for m in r["members"].split(",")}
    check(len({r["master_id"] for r in refs}) == 100 and
          all(r["master_id"] not in excluded for r in refs), "Trio references")
    check(len(scores) == len(centres) == len(results) == len(original) == 8, "Eight joint fits")
    for old in original:
        key = old["cluster_id"], old["markers"]
        rows = scores[key]
        summary, = results[key]
        check(len(rows) == len({r["model"] for r in rows}) == 152, "Graph count")
        check(sum(int(r["centered"]) for r in rows) == 123, "Centre count")
        aliases = {v: float(r["log_ratio"]) for r in rows for v in r["aliases"].split(",")}
        peak = max(aliases.values())
        check(len(aliases) == 210 and float(summary["peak"]) == peak, "Alias coverage")
        check(round(peak, 4) == float(old["best_log_ratio"]) and summary["sites"] == old["sites_n"]
              and summary["centres"] == old["b"], "Archived middle person and score")
        check({r["order"] for r in centres[key]} == {"ABC", "BAC", "ACB"}, "Missing order")
        for c in centres[key]:
            group = {v.split("/")[1]: n for v, n in aliases.items() if v.startswith(c["order"]+"/")}
            high = max(group.values())
            near = {k for k, v in group.items() if high-v <= 2}
            check(len(group) == 70 and float(c["peak"]) == high
                  and abs(float(c["loss"])-(peak-high)) < 1e-6
                  and set(c["histories"].split(",")) == near, "Ordered score discrepancy")
            if c["b"] == old["b"]:
                check(high == peak and near == set(old["models_within_2ll"].split(",")), "Ordered histories")
        close = [r["model"] for r in rows if peak-float(r["log_ratio"]) <= 2]
        check(close == summary["histories"].split(",") and len(close) == int(summary["within_two"]),
              "Joint near ties")
        for r in rows:
            delta = peak-float(r["log_ratio"])
            check(abs(delta-float(r["loss"])) < 1e-6 and (delta <= 1e-5) == bool(int(r["best"])),
                  "Joint score ranking")


def selection(folder):
    pairs = read(folder/"pairs.tsv")
    counts = read(folder/"counts.tsv")
    groups = by(pairs, "panel", "history")
    flags = defaultdict(set)
    for r in pairs:
        if int(r["trigger"]):
            flags[r["panel"], r["a"]].add(r["b"])
            flags[r["panel"], r["b"]].add(r["a"])
    reviews = set()
    for r in pairs:
        panel, a, b = r["panel"], r["a"], r["b"]
        triggered = float(r["ratio"]) <= .95 and float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2
        common = set() if triggered else flags[panel, a] & flags[panel, b]
        nearby = not triggered and r["site_a"] == r["site_b"] and float(r["km"]) < 10 and int(r["overlap"]) >= 100000
        local = nearby and float(r["z"]) >= 2.5 and float(r["z_tv"]) >= 2
        selected = bool(local or common)
        check([int(r[k]) for k in ("trigger", "nearby", "local", "triangle", "selected")] ==
              [triggered, nearby, local, bool(common), selected], "Gate discrepancy")
        check(r["via"] == (",".join(sorted(common)) or "-"), "Recursive review")
        if selected:
            reviews.add((panel, a, b))
    for row in counts:
        group = groups[row["panel"], row["history"]]
        for name in ("trigger", "local", "triangle", "selected", "common_12"):
            value = sum(int(r[name]) for r in group if r[name] != "NA")
            check(int(row[name]) == value, "Wrong total " + name)
        check(int(row["local"])+int(row["triangle"])-int(row["both"]) == int(row["selected"]),
              "Double counting")
    denominators = {p: sum(int(r["total"]) for r in counts if r["panel"] == p)
                    for p in {r["panel"] for r in counts}}
    check(denominators == dict(xinjiang=11628, hetian=5253, sim2801=9730, sim2802=9730, sim2803=9730),
          "Incorrect panel sizes")
    for panel, n, triggered, selected in [("xinjiang", 11306, 19, 14), ("hetian", 5232, 12, 11)]:
        row, = [r for r in counts if r["panel"] == panel]
        check((int(row["scorable"]), int(row["trigger"]), int(row["selected"])) ==
              (n, triggered, selected), "Public denominator")
    observed = {(r["a"], r["b"]) for r in groups["xinjiang", "public"] if r["trigger"] == "1"}
    archived = read(STUDY/"xinjiang"/"outputs"/"main_leads.tsv")
    check(observed == {(r["a"], r["b"]) for r in archived if r["trigger"] == "1"}, "Original flags")
    check({("C390", "C402"), ("C1699", "C1703")} <= observed, "Close relatives")
    for history, expected in [("line4", (18, 0, 18, 18)), ("cousins4", (18, 0, 18, 18)),
                              ("line5", (18, 0, 14, 13)), ("coparents", (18, 0, 18, 0)),
                              ("unrelated", (28920, 0, 0, 0))]:
        summaries = [r for r in counts if r["history"] == history]
        check(tuple(sum(int(r[k]) for r in summaries)
                    for k in ("scorable", "trigger", "selected", "common_12")) == expected,
              "Simulated control count " + history)
    return reviews


def diagnostics(folder, selections):
    keys = ("panel", "a", "b")
    review, tracks, omissions, classes = [
        by(read(folder/(name+".tsv")), *keys)
        for name in ("reviews", "segments", "omissions", "substitutions")]
    check(set(review) == set(tracks) == set(omissions) == set(classes) == selections, "Missing diagnostics")
    people = defaultdict(set)
    controls = {}
    for r in read(folder/"pairs.tsv"):
        if r["trigger"] == "1":
            people[r["panel"]].update((r["a"], r["b"]))
        if r["selected"] == "1":
            controls[r["panel"], r["a"], r["b"]] = r
    correct = Counter()
    for pair, result in review.items():
        row, = result
        peers = set(row["peers"].split(","))
        check(len(peers) == int(row["n_peers"]) == 40 and not peers.intersection(pair[1:])
              and not peers & people[pair[0]], "Reference membership")
        check(len(tracks[pair]) == 4 and {(r["direction"], r["markers"]) for r in tracks[pair]} ==
              set(product(("forward", "reverse"), ("all", "tv"))), "Missing segment fit")
        spans = shared(tracks[pair])
        longest = (spans[0][2]-spans[0][1])/100 if spans else 0
        check(longest == float(row["common_cm"]) and int(row["common_12"]) == (longest >= 12)
              and controls[pair]["common_12"] == row["common_12"],
              "Common interval " + str(pair))
        if spans:
            check((int(row["chrom"]), round(float(row["start_cm"])*100),
                   round(float(row["end_cm"])*100)) == spans[0], "Interval coordinates")
        regions = ("genome", "common") if spans else ("genome",)
        check(len(classes[pair]) == 6*len(regions) and {(r["region"], r["substitution"])
              for r in classes[pair]} == set(product(regions, ("AC", "AG", "AT", "CG", "CT", "GT"))),
              "Substitution classes")
        if pair[1:] == ("C388", "C392"):
            common = [r for r in classes[pair] if r["region"] == "common"]
            check(len(common) == 6 and all(float(r["ratio"]) < 1 for r in common)
                  and sum(int(r["both"]) for r in common) == (6 if pair[0] == "hetian" else 5),
                  "Hetian substitution pattern")
        check(len(omissions[pair]) == 46 and {(r["markers"], int(r["omit"])) for r in omissions[pair]} ==
              set(product(("all", "tv"), range(23))), "Missing chromosome omission")
        for r in omissions[pair]:
            if r["omit"] == "0":
                history = controls[pair]["history"]
                if history in ("line4", "cousins4") and r["best"] == "4":
                    correct[r["markers"]] += 1
                if history == "coparents":
                    check(r["best"] == "0", "Unrelated parents")
            if pair[1:] in (("C1646", "C1647"), ("C1647", "C1649")):
                check(r["best"] == "4" and (r["omit"] != "0" or "3" in r["within_two"]),
                      "Wutulan degree sensitivity")
            values = [float(r["d"+str(d)]) for d in range(7)]
            check(values[0] == 0 and int(r["sites"]) > 0, "Unrelated model")
            for k, limit in (("best", 1e-5), ("within_two", 2)):
                for d, v in enumerate(values):
                    diff = max(values)-v
                    check(abs(diff-limit) <= .0000011 or
                          (str(d) in r[k].split(",")) == (diff <= limit), "Degree ranking")
    check(correct == {"all": 25, "tv": 23}, "Simulated degree recovery")
    saved = read(folder/"comparison.tsv")
    check(saved == [{k: str(v) for k, v in r.items()} for r in comparison(folder)], "Public comparison")
    check(Counter((r["tracks"], float(r["longest_cm"]) >= 12) for r in saved) ==
          {("8", True): 7, ("8", False): 4, ("4", False): 3}, "Unique pairs and intersections")


def verify(folder, toolkit=None):
    inputs(folder, toolkit)
    trios(folder)
    diagnostics(folder, selection(folder))
    print("Verified eight trio fits, five panel screens, 106 reviews and seven public pairs sharing at least 12 cM.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE/"outputs")
    parser.add_argument("--toolkit", type=Path, help="Also verify the 65 toolkit source hashes")
    args = parser.parse_args()
    verify(args.out, args.toolkit)
