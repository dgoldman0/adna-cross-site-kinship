"""Verify the public evidence without sequence reads or optionally verify reference inputs."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from panel import (
    HERE,
    OUT,
    ROOT,
    REF,
    DEST,
    OLD,
    FOCAL,
    PEOPLE,
    J,
    URLS,
    cohort,
    prepare,
    read,
    write,
    require,
    digest,
)
from measure import BASES, FILTERS, classify, replicated
from results import generate
from direction import catalogue


def table(name):
    rows = read(OUT / (name + ".tsv"))
    require(rows and all(None not in r and None not in r.values() for r in rows), name)
    return rows


def sources():
    for r in table("inputs"):
        p = r["input_id"]
        if "/" in p:
            require(digest(ROOT / p) == r["sha256"], p)
    expected = {
        "observations",
        "checks",
        "fragments",
        "candidate_bases",
        "annotations",
        "opportunities",
        "substitutions",
        "comparison_markers",
    }
    require(
        len(table("replay")) == len(expected)
        and {r["table"] for r in table("replay")} == {n + ".tsv" for n in expected},
        "Replay set",
    )
    for r in table("replay"):
        require(digest(OUT / r["table"]) == r["sha256"], r["table"])
    sources_by_id = {r["input_id"]: r["public_source_accession"] for r in table("inputs")}
    require(
        len(sources_by_id) == len(table("inputs"))
        and all(sources_by_id[name] == prefix + name for name, prefix in URLS.items()),
        "Reference list",
    )


def check_depth(r):
    d = sum(int(r[b]) for b in [*BASES, "disagree"])
    require(
        d == int(r["fragments"]) <= int(r["accepted"])
        and all(0 <= int(r[k]) <= d for k in ("distinct", "interior", "reverse")),
        r["pos"],
    )
    counts = [b for b in BASES if int(r[b])]
    expected = (
        "." if not d else counts[0] if len(counts) == 1 and int(r["disagree"]) == 0 else "mixed"
    )
    require(expected == r["allele"], r["pos"])
    if d:
        require(30 <= int(r["min_mq"]) < 255 and int(r["min_bq"]) >= 30, "Base quality")


def panel_checks():
    sites = {r["pos"]: r for r in table("panel")}
    require(len(sites) == len(table("panel")) == 3088, "Panel size")
    targets = {r["target"]: r for r in sites.values() if r["target"] != ".."}
    require(len(targets) == len(table("named")) == 11, "Targets")
    require(targets["Y6720"]["ambiguous"] == "1", "Recurrent marker")
    for s in table("named"):
        a = targets[s["marker"]]
        require(all(a[k] == s[k] for k in ("pos", "ancestral", "derived", "external")), s["marker"])
    obs = {(r["person"], r["pos"]): r for r in table("observations")}
    require(len(obs) == len(table("observations")), "Multiple calls")
    for (k, p), r in obs.items():
        check_depth(r)
        require(
            r["state"] == classify(r, sites[p])
            and replicated(r) == bool(int(r["replicated"]))
            and k in PEOPLE,
            "State",
        )
    for k in PEOPLE:
        require(all((k, r["pos"]) in obs for r in targets.values()), k)
        stats = next(r for r in table("checks") if r["person"] == k)
        counts = Counter(obs.get((k, p), {}).get("state", "missing") for p in sites)
        require(
            sum(int(stats[v]) for v in counts) == len(sites)
            and all(int(stats[v]) == n for v, n in counts.items()),
            k,
        )
        if k not in J:
            old = [r for r in read(DEST / "y_calls.tsv") if r["person"] == k]
            require(len(old) == int(stats["earlier_sites"]) == 97, k)
            for r in old:
                new = obs.get((k, r["pos"]), {})
                require(
                    r["pos"] in sites
                    and all(r[b] == new.get(b, "0") for b in [*BASES, "disagree"]),
                    k,
                )
        else:
            require(
                int(stats["earlier_sites"])
                == sum(r["person"] == k for r in read(OLD / "y_calls.tsv")),
                k,
            )
    fragments = defaultdict(list)
    for r in table("fragments"):
        fragments[r["person"], r["pos"]].append(r)
    for k in FOCAL:
        for s in targets.values():
            r = obs[k, s["pos"]]
            raw = fragments[k, s["pos"]]
            tally = Counter(f["status"] for f in raw)
            require(all(int(r[b]) == tally[b] for b in FILTERS), "Rejected observations")
            good = [f for f in raw if f["status"] == "accepted"]
            require(
                all(
                    f["same_name"] == "1"
                    and f["base"] == r["allele"]
                    and int(f["end_margin"]) >= 3
                    and int(f["bq"]) >= 30
                    and 30 <= int(f["mapq"]) < 255
                    for f in good
                ),
                "Observations",
            )
            require(
                len({(f["start"], f["end"]) for f in good}) == int(r["distinct"])
                and sum(int(f["end_margin"]) >= 10 for f in good) == int(r["interior"]),
                "Boundaries",
            )
    b = {r["marker"]: r for r in table("named_counts")}
    for marker, values in (
        ("S21355", [".."] * 3),
        ("FT178874", ["G2/1", "T1/0", "T1/0"]),
        ("S1896", ["G2/2", "..", ".."]),
        ("YP4759", ["A4/4", "A9/6", "A5/5"]),
    ):
        require([b[marker][k] for k in FOCAL] == values, marker)
    require(
        {r["person"]: r["passes_through"] for r in table("placements") if r["mode"] == "primary"}
        == dict(zip(FOCAL, ["E-M34", "E-PF6748", "E-PF6748"])),
        "Placements",
    )
    strict = {r["person"]: r for r in table("placements") if r["mode"] == "ten_base_margin"}
    require(
        [strict[k]["passes_through"] for k in FOCAL] == ["E-M34", "E-Y5427", "E-PF6748"]
        and strict[FOCAL[0]]["ancestral_replicated"] == "S1896",
        "Ten-base margin",
    )
    return obs


def broader(obs):
    opp = table("opportunities")
    require(
        [r["people"] for r in opp] == [",".join(g) for g in [*combinations(FOCAL, 2), FOCAL]],
        "Pair order",
    )
    require(
        all(int(r["concordant"]) + int(r["discordant"]) == int(r["joint"]) for r in opp)
        and opp[-1]["joint"] == "494242",
        "Discovery",
    )
    raw = {(r["person"], r["pos"]): r for r in table("candidate_bases")}
    for key, r in raw.items():
        check_depth(r)
        if key in obs:
            require(all(r[f] == obs[key][f] for f in r), "Overlap with panel")
    selected = table("search")
    require(
        len(selected) == len(table("annotations")) == len({p for k, p in raw}) == 3045,
        "Search census",
    )
    passed = {r["pos"] for r in selected if int(r["before_mask"])}
    require(
        passed == {"13198571", "14279114", "21145449", "21269638"}
        and not any(int(r["passes"]) for r in selected),
        "Masked contrasts",
    )
    tests = {r["pos"]: r for r in table("substitutions") if r["test"] == "1"}
    require(len(tests) == 15, "Catalogue")
    comp = table("comparison_markers")
    require(len(comp) == len(PEOPLE) * 4, "Supplement")
    for r in comp:
        check_depth(r)
        s = tests[r["pos"]]
        require(
            r["state"] == classify(r, s) and r["marker"] == s["target"] and s["tv"] == "1",
            "Direction",
        )
        key = (r["person"], r["pos"])
        if key in raw:
            require(all(raw[key][f] == r[f] for f in raw[key]), "Recount")
        if r["marker"] != "FTD268" and r["person"] in (*FOCAL, "I15732", "I15733"):
            require(
                replicated(r)
                and r["state"] == ("ancestral" if r["person"] in FOCAL else "derived"),
                "Comparison direction",
            )


def verify(reference=False):
    sources()
    broader(panel_checks())
    with TemporaryDirectory() as d:
        folder = Path(d)
        if reference:
            refs = HERE / "work/refs"
            prepare(refs, REF, folder)
            write(folder, "substitutions", catalogue(refs))
        else:
            write(folder, "people", cohort())
        generate(OUT, folder)
        for p in folder.iterdir():
            require(digest(p) == digest(OUT / p.name), p.name)
    print(
        "Verified 8 public profiles, 3,088 markers, 11 targets, 3,045 candidate positions, "
        "4 supplementary sites and 8 replay hashes."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--reference", action="store_true")
    verify(cli.parse_args().reference)
