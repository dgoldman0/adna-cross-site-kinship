"""Offline checks for the registered pairs, control recoveries and input assignments."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from design import (
    DEST,
    E_GROUP,
    NERKIN,
    FITS,
    OUT,
    digest,
    fit,
    pair,
    prepare,
    read,
    require,
    roster,
    write,
)
from summarize import summarize
from evidence import evidence, ORDER
from verify import check_screen, match
from report import decision
from specimens import identities, files, QUARANTINE
from fetch import requests
from markers import comparisons, summary, state, markers, BRANCHES, TAIL


def table(name):
    rows = read(DEST / (name + ".tsv"))
    require(rows and all(None not in r and None not in r.values() for r in rows), name)
    return rows


def screens(people):
    replay = table("replay")
    expected = {"marker_map.tsv", "identity.tsv", "centers.tsv"} | {
        f + s + ".tsv" for f in FITS for s in ("", "_fit", "_windows", "_draws")
    }
    require(len(replay) == 15 and {r["table"] for r in replay} == expected, "Measurement list")
    for r in replay:
        require(digest(DEST / r["table"]) == r["sha256"], r["table"])
    census = table("identity")
    require([pair(r) for r in census] == list(combinations(people, 2)), "Identity checks")
    held = {pair(r) for r in census if r["status"] == "hold"}
    require(
        held
        == {pair(r) for r in census if int(r["autosomes"]) != 22 or float(r["maximum"]) <= 0.65}
        == {("IRN23", "IRN25")},
        "Identity alerts",
    )
    plan = table("plan")
    require(held.isdisjoint(pair(r) for r in plan), "Unexpected target identity")
    focus = [p for p in plan if p["group"] == "focus"]
    require(
        Counter(p["system"] for p in focus) == {"Y": 11, "mt": 40}
        and len({p["west_or_first"] for p in focus}) == 18
        and len({p["lake_or_second"] for p in focus}) == 25,
        "Lineage set",
    )
    overlapping = [p for p in focus if p["burial_gap"] == "0"]
    require(
        len(overlapping) == 10
        and all(p["system"] == "mt" and p["direct_both"] == "0" for p in overlapping),
        "Timing",
    )
    require(table("regional_fit") == read(OUT / "neighbors_fit.tsv"), "Study 20 reference")
    for name in FITS:
        chosen, targets = fit(people, plan, name)
        check_screen(name, chosen, targets, held, DEST, omit18=name != "local")
        windows = {pair(r): r for r in table(name + "_windows")}
        for r in table(name):
            if decision(r)["stable_lead"]:
                w = windows[pair(r)]
                require(
                    all(
                        float(w[m + "_observed"]) < float(w[m + "_expected"]) for m in ("all", "tv")
                    ),
                    "Residual mismatch",
                )
    groups = {(r["fit"], r["group"]): r for r in table("summary")}
    for f in FITS:
        for g, n in (("all_cross", 3536), ("focus", 51), ("later", 104)):
            if g == "later" and f != "regional":
                continue
            r = groups[f, g]
            require(
                int(r["scored"]) == int(r["pairs"]) == n
                and all(r[k] == "0" for k in ("thresholds", "lead", "joint", "recurrent")),
                f + " " + g,
            )
        r = groups[f, "original_controls"]
        require(
            (r["lead"], r["stable_lead"]) == (("14", "12") if f == "regional" else ("13", "11"))
            and groups[f, "first_degree"]["lead"] == "6",
            "Controls",
        )
    common = [r for r in table("review") if all(r[f + "_stable_lead"] == "1" for f in FITS)]
    require(
        len(common) == 11 and all(int(r["common_chromosomes"]) > 0 for r in common),
        "Common intervals",
    )
    exploratory = {
        (r["person_1"], r["person_2"])
        for r in table("review")
        if r["group"] == "other" and all(r[f + "_wider"] == "1" for f in FITS)
    }
    require(exploratory == {("I10101", "RISE412"), ("I10263", "I18276")}, "Wider set")


def alignments(people, folder):
    replay = table("read_replay")
    require(
        len(replay) == 10
        and len({r["table"] for r in replay}) == 10
        and all(digest(DEST / r["table"]) == r["sha256"] for r in replay),
        "Read replay",
    )
    require(
        len(requests()) == 42
        and sum(int(r["last"]) - int(r["first"]) + 1 for r in requests()) == 174340986,
        "Public byte count",
    )
    checks = identities(table("file_comparisons"), people)
    write(folder, "identity_check", checks)
    accepted = {r["run"] for r in checks if r["use_Y"]}
    require(
        len(checks) == 5
        and all(r["passes"] for r in checks)
        and accepted == {"ERR4174102", "ERR4174034", "ERR4174112"},
        "Library check",
    )
    info = files()
    require(
        {r["person"] for (run, idx), r in info.items() if run in accepted} == E_GROUP,
        "Levantine submissions",
    )
    records = {r["person"]: r for r in table("y_profiles")}
    require(set(records) == E_GROUP | NERKIN and len(records) == 6, "Y profiles")
    manifest = defaultdict(list)
    for item in requests():
        require(len(item["sha256"]) == 64, "Digest length")
        manifest[item["url"]].append((int(item["first"]), int(item["last"])))
    require(set(manifest) == {r["url"] for r in info.values()}, "Alignment census")
    for (run, idx), r in info.items():
        spans = sorted(manifest[r["url"]])
        if idx or run in QUARANTINE:
            require(spans == [(0, int(r["bytes"]) - 1)], "Whole-file retrieval")
            continue
        p = records[r["person"]]
        require(
            p["run"] == run and 0 < int(p["kept"]) <= int(p["y_records"]) and spans[0][0] == 0,
            "Y measurement",
        )
        require(all(u[1] + 1 == v[0] for u, v in zip(spans[1:], spans[2:])), "Contiguous bytes")
        if p["mode"] == "suffix":
            require(
                int(r["bytes"]) == spans[-1][1] + 1 == spans[1][0] + TAIL[r["person"]], "Suffix"
            )
        else:
            require((run, True) in info and int(p["first_block"]) == spans[1][0], "Index")
    sites = table("y_sites")
    rows = table("y_calls")
    require(
        len(sites) == 97
        and len(rows) == len(sites) * 6
        and len({s["pos"] for s in sites}) == len(sites),
        "Marker set",
    )
    for who, p in records.items():
        selected = [r for r in rows if r["person"] == who]
        require([{k: r[k] for k in sites[0]} for r in selected] == sites, "Path coverage")
        for r in selected:
            require(
                r["run"] == p["run"]
                and r["state"] == state(r, r)
                and all(int(r[k]) >= 0 for k in ["A", "C", "G", "T", "disagree"]),
                "Base counts",
            )
    key = {r["person"]: r for r in rows if r["marker"] == "YP4759"}
    for person, count, interior in zip(ORDER, (4, 9, 5, 3, 4, 0), (4, 6, 5, 3, 2, 0), strict=True):
        r = key[person]
        require(
            int(r["A" if person in E_GROUP else "G"]) == int(r["distinct_bounds"]) == count
            and int(r["at_least_ten_from_ends"]) == interior
            and r["state"]
            == ("derived" if person in E_GROUP else "ancestral" if count else "missing"),
            "YP4759",
        )
    pairs = list(comparisons(rows))
    require(
        sum(int(t["different"]) for t in pairs) == 6
        and all(
            t["joint"] == 0
            for t in pairs
            if t["markers"] == "transversions" or (t["a"], t["b"]) == ("I3966", "RISE423")
        ),
        "Y sharing and missing coverage",
    )
    write(folder, "y_pairs", pairs)
    write(folder, "y_branches", summary(rows))
    refs = BRANCHES / "work/refs"
    if (refs / "y.json").exists() and (refs / "markers.txt").exists():
        sites, paths = markers(people, refs)
        write(folder, "y_sites", sites)
        write(folder, "y_paths", paths)


def verify():
    require(__debug__, "Enable interval checks")
    people = roster()
    screens(people)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        prepare(folder)
        summarize(DEST, folder)
        alignments(people, folder)
        evidence(DEST, folder)
        require(
            len(table("hazor")) == 4
            and all(
                r["lead"] == r["joint"] == r["different"] == "0" and r["joint_Y"] == "3"
                for r in table("hazor")
            ),
            "Earlier Hazor comparisons",
        )
        match(folder, DEST)
    print(
        "Verified 39,903 identity checks, 3,536 Bronze Age pairs, 104 later comparisons, "
        "three fits, control intervals, 25 replay hashes, five file checks and six Y profiles."
    )


if __name__ == "__main__":
    verify()
