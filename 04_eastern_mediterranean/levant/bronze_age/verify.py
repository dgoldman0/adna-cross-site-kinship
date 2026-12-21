"""Check the compact study offline, with optional release and source replay."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from roster import (OUT, ROOT, PANEL, SITES, HVAR, S1, TABLE, PIN, TRIO, read, digest,
                    pins, groups, families, require, prepare)
from report import report, key, decision
from followup import follow, combined, decode, encode
from family import histories
from figure import FIGURE, draw
from sources import review
from verify_stability import check_track
from stability_rules import frequencies


def table(name):
    rows = read(OUT/(name+".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def sources(builder, raw):
    pinned = table("inputs")
    require(pinned[:4] == pins() and (pinned[4]["input_id"], pinned[4]["sha256"]) == (S1, TABLE), "Input manifest")
    for row in pinned[5:]:
        require(digest(ROOT/row["input_id"]) == row["sha256"], row["input_id"])
    for r in table("dependencies"):
        tool = r["source"] == "genetic-network-discovery"
        if tool:
            require(r["revision"] == PIN, "Toolkit revision")
            if not builder:
                continue
        require(digest((builder if tool else ROOT)/r["path"]) == r["sha256"], r["path"])
    files = table("replay")
    require(len({r["table"] for r in files}) == len(files) == 17, "Reverse-order replay manifest")
    for r in files:
        require(digest(OUT/r["table"]) == r["sha256"], "Replay mismatch "+r["table"])
    if raw:
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"selection"
            prepare(*raw, out)
            review(OUT, out, raw[2])
            match(out)


def roster():
    people = {p["master_id"]: p for p in table("people")}
    require(len(people) == len(table("people")) == len({r["genetic_id"] for r in people.values()}) == 430,
            "Assays and identities")
    require(len({(r["site"], r["skeletal_code"]) for r in people.values()}) == 430, "Repeat skeleton")
    require(Counter(r["reason"] for r in table("excluded")) == {"assessment": 14, "coverage": 14, "damage": 1},
            "Exclusions")
    bronze = {k for k, r in people.items() if r["region"] == "Bronze"}
    require(Counter(people[k]["site"] for k in bronze) == SITES, "Sites")
    for k in bronze:
        r = people[k]
        require(r["assessment"] == "Pass" and r["damage"] == "0" and int(r["markers"]) >= 50000 and
                -2000 <= float(r["mean_ce"]) <= -1200 and int(r["late"]) >= float(r["mean_ce"]) >= int(r["early"]),
                "Bronze Age selection "+k)
    copied = {k: dict(r) for k, r in people.items()}
    links = families(copied)
    require(all(r["family"] == people[k]["family"] and r["representative"] == int(people[k]["representative"])
                for k, r in copied.items()), "Representatives")
    require({k: v for k, v in links.items() if set(k) <= bronze} == {key(r): r["archive"] for r in table("controls")},
            "Archive relationships")
    refs, sites, tests = groups(people)
    require(len(refs) == 211 and sum(map(len, sites.values())) == 61 and len(tests) == 5, "Contrast sets")
    published = {r["master_id"]: r for r in table("publication")}
    require(set(published) == {k for r in table("families") for k in key(r)}, "Source coverage")
    for r in table("controls"):
        for end in ("a", "b"):
            observed = published[r[end]]
            require((observed["family"], observed["sample_row"]) == (r["family_number"], r["row_"+end]),
                    "Published family evidence")
    checks = table("identity")
    require([key(r) for r in checks] == list(combinations(people, 2)), "Identity census")
    for r in checks:
        usable = int(r["autosomes"]) == 22 and float(r["maximum"]) > .65
        require(usable == (r["status"] == "usable"), "Identity rule")
    require([key(r) for r in checks if r["status"] == "hold"] == [("I15498", "I15550")], "Identity hold")
    return people


def screen(name, people):
    rows = table(name)
    bronze = {k for k, r in people.items() if r["region"] == "Bronze"}
    portable = {k for k, r in people.items() if r["panel"] == "1"}
    historical = {k for k, r in people.items() if r["region"] not in ("Bronze", "peers")}
    require(len(historical) == 356 and len(portable) == 12 and portable <= historical, "Original study")
    old = set(combinations(sorted(portable), 2)) | HVAR
    local = set(combinations(sorted(bronze), 2))
    mixed = {tuple(sorted((a, b))) for a in bronze for b in historical}
    pairs = {"historical": old, "local": local, "pooled": old | local | mixed}[name]
    require([key(r) for r in rows] == sorted(pairs), "Incomplete comparison set "+name)
    draws = defaultdict(dict)
    for repeat in table(name+"_draws"):
        label = (repeat["id1"], repeat["id2"], repeat["arm"])
        index = int(repeat["draw"])
        spans = decode(repeat["intervals"])
        require(index not in draws[label] and bool(spans) == bool(int(repeat["joint"])) and
                not any(c == 18 for c, _, _ in spans), "Repeat record")
        draws[label][index] = (spans, repeat["all_n"], repeat["tv_n"])
    windows = {key(r): r for r in table(name+"_windows")}
    for r in rows:
        a, b = (people[k] for k in key(r))
        expected = ("low_overlap" if int(r["overlap"]) < 3000 or int(r["tv"]) < 600 else
                    "damage" if "1" in (a["damage"], b["damage"]) else "scored")
        require(r["status"] == expected, "Unexpected fit status")
        if expected != "scored":
            require(r["trigger"] == r["original"] == "NA", "Withheld pair")
            continue
        trigger = float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95
        require(trigger == bool(int(r["trigger"])) and r["original"] in ("segment", "genome", "asymmetric"),
                "Threshold or identity check")
        anchor = decode(r["baseline"])
        require(bool(anchor) == bool(int(r["joint"])) and not any(c == 18 for c, _, _ in anchor), "Marker mask")
        if not anchor:
            require(r["priority_votes"] == r["density_votes"] == "NA", "Unexpected votes")
            continue
        require(r["original"] == "segment", "Joint segment disposition")
        for arm in ("priority", "density"):
            data = draws.pop((a["genetic_id"], b["genetic_id"], arm))
            require(set(data) == set(range(1, 21)), "Incomplete repeats")
            sizes = {k: v[1:] for k, v in data.items()}
            if arm == "priority":
                reference = sizes
            else:
                require(sizes == reference, "Density check")
            series = [v[0] for v in data.values()]
            _, tracks = frequencies(anchor, series)
            _, count, region = check_track(anchor, series, tracks)
            require(count == int(r[arm+"_votes"]) and encode(region) == r[arm+"_window"], "Window votes")
        if decision(r)["recurrent"]:
            w = windows.pop(key(r))
            require(w["window"] == r["priority_window"] and int(w["start_bp"]) < int(w["end_bp"]), "Map")
    require(not draws and not windows, "Orphan evidence")


def results():
    summary = {(r["fit"],r["group"]): r for r in table("summary")}
    for fit, group, counts in [
        ("local", "bronze", (2278, 2271, 8, 6)), ("local", "recorded", (8, 8, 6, 4)),
        ("local", "cross_site", (1743, 1736, 0, 0)), ("local", "overlapping", (754, 751, 0, 0)),
        ("local", "both_direct", (45, 45, 0, 0)), ("pooled", "portable", (816, 816, 0, 0)),
        ("pooled", "mixed", (24208, 23873, 0, 0)), ("pooled", "bronze", (2278, 2273, 12, 10)),
        ("pooled", "cross_site", (1743, 1738, 0, 0)), ("pooled", "recorded", (8, 8, 7, 5))]:
        require(tuple(int(summary[fit, group][f]) for f in ("pairs", "scored", "lead", "stable_lead")) == counts,
                fit+" "+group)
    for fit in ("historical", "pooled"):
        require([summary[fit, group]["stable_lead"] for group in
                 ("original", "Hvar", "Qornet_control", "start_Qornet")] == ["1", "2", "1", "0"], "Controls")
    require({key(r): int(r["common_chromosomes"]) for r in table("families") if
             r["recorded"] == "-" and r["local_stable_lead"] == r["pooled_stable_lead"] == "1"}
            == {("I6566", "I6570"): 4, ("I10264", "I2198"): 1}, "Unlisted leads")
    markers = {k for k in range(1, 23) if k != 18}
    require({(r["markers"], r["model"], int(r["chrom"])) for r in table("likelihood")} ==
            {(m, k, c) for m in ("all", "tv") for k, _ in histories() for c in markers}, "Family scores")
    require(len(table("omissions")) == 44 and all(r["best"] in ("half_uncle", "half_nephew")
            for r in table("omissions")), "Joint sensitivity")
    require(len(table("contrasts")) == 1680 and {int(r["chrom"]) for r in table("contrasts")} == markers,
            "Contrast map")
    require(all(abs(float(r["estimate"])) < 2*float(r["se"]) for r in table("effects")+table("combined")),
            "Contrasts and error bars")


def panel():
    old, new, evidence = [[json.loads(s) for s in path.read_text(encoding="utf-8").splitlines()] for path in
                          (PANEL/"panel.jsonl", OUT/"panel.jsonl", OUT/"evidence.jsonl")]
    require(old[1:] == new[1:len(old)], "Original release changed")
    people = {r["id"]: r for r in new if r["kind"] == "person"}
    links = [r for r in new if r["kind"] == "link"]
    roots = {k for k, r in people.items() if r["root"]}
    require(len(people) == 80 and len(roots) == 4 and len(links) == 21 and len(new) == 102, "Graph size")
    windows = {key(r): r for r in table("local_windows")}
    recorded = {key(r) for r in table("controls")}
    for r in links[17:]:
        pair = tuple(people[k]["master_id"] for k in key(r))
        w = windows[pair]
        require(pair in recorded and all(float(w[k+"_observed"]) < float(w[k+"_expected"]) for k in ("all","tv")),
                "Export criteria")
        c, x, y = w["window"].split(":")
        require(r["span"] == [int(c), int(w["start_bp"]), int(w["end_bp"]), x, y], "Export bounds")
    require(all(not roots.intersection(key(r)) and r["span"][0] != 18 for r in links), "Original reach")
    require(len(table("reach")) == 8 and all(r["reached"] == "0" for r in table("reach")), "Starting profiles")
    require(len(evidence) == 89 and all(r["release"] == digest(OUT/"panel.jsonl") for r in evidence), "Evidence")
    suggestion, = table("suggestions")
    require(tuple(people[suggestion[k]]["master_id"] for k in ("c", "b", "a")) == TRIO, "Baq'ah query")


def match(folder):
    for file in folder.iterdir():
        require(file.read_bytes() == (OUT/file.name).read_bytes(), "Changed "+file.name)


def verify(builder, raw):
    require(__debug__, "Enable assertions for the interval audit")
    sources(builder, raw)
    people = roster()
    for fit in ("local", "historical", "pooled"):
        screen(fit, people)
    results()
    panel()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        report(OUT, folder)
        follow(OUT, folder)
        combined(OUT, folder)
        if builder:
            from build import build
            build(OUT, folder, builder)
        match(folder)
    ElementTree.parse(FIGURE)
    require(FIGURE.read_text(encoding="utf-8") == draw(), "Figure data")
    print("Verified 68 additions, 92,235 identity checks, three screens, all repeat votes, "
          "14 family models, allele contrasts, comparison panel and figure.")
    if builder:
        print("Rebuilt the 80-person panel, evidence, four searches and Baq'ah suggestion.")
    if raw:
        print("Reproduced the selection and publication audit.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path)
    cli.add_argument("--raw", type=Path, nargs=3, metavar=("ANNO", "IND", "S1"))
    verify(**vars(cli.parse_args()))
