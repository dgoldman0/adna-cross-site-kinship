"""Audit chronology, transmission scores, pedigree envelopes and source assignments offline."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from assessment import DEG, FILES, derive
from evidence import ROLES, inventory
from families import (
    OUT,
    BASE,
    T1,
    T19,
    TESTS,
    COMPLEX,
    OLD,
    contrasts,
    controls,
    digest,
    exclusions,
    file_pins,
    pair,
    pairs,
    read,
    require,
    roster,
    stress,
)
from figure import FIGURE, draw
from limits import SCENARIOS, MODELS, closure, calendars
from sources import rebuild
from armenia import pins


def table(name):
    r = read(OUT / (name + ".tsv"))
    require(all(None not in v and None not in v.values() for v in r), name)
    return r


def provenance(builder):
    require(table("inputs")[:4] == pins(), "Public v66 input hashes")
    releases = table("versions")
    history = {(r["person"], r["version"]): r for r in releases}
    require(
        len(releases) == len(history) == 117
        and len(table("noratus")) == 20
        and len(table("beniamin")) == 18,
        "Site inventory",
    )
    for k in {r["person"] for r in releases}:
        require(len({history[k, v]["sex"] for v in ("54", "62", "66")}) == 1, "Sex mismatch")
    for k in ("R11536", "R11675"):
        require(
            len({history[k, v]["date"] for v in ("54", "62", "66")}) == 1, "Direct date changed"
        )
    require(
        all(
            history["I18470", v]["date"] == "1150-1050 BCE"
            and history["I18467", v]["date"] == "1420-1250 BCE"
            for v in ("54", "62")
        )
        and "Tethering" in history["I18470", "66"]["method"]
        and history["I18470", "66"]["date"] == "1550-1300 BCE"
        and history["I18467", "66"]["date"] == "1450-1250 BCE",
        "Date provenance",
    )
    nor = {r["person"]: r for r in table("noratus")}
    require(
        {k for k, p in nor.items() if "Tomb 1;" in p["code"]} == T1
        and {k for k, p in nor.items() if "Tomb 19;" in p["code"]} == T19
        and all(nor[k]["age"] == ".." for k in T1 | T19),
        "Burial identity",
    )
    require(
        "19(27)" in history["I18467", "66"]["code"]
        and all("1/3" in history[k, "66"]["code"] for k in ("I18468", "I18470"))
        and "PSUAMS-9006" in nor["I19329"]["published"],
        "Short codes",
    )
    ben = {r["person"]: r for r in table("beniamin")}
    require(
        ben["R11655"]["excluded"] == "True"
        and "CONTAM" in ben["R11655"]["notes"]
        and "R11655" not in roster()
        and "R11655" not in {x for q in pairs() for x in q},
        "Excluded burial",
    )
    if builder is not None:
        require(list(file_pins(builder)) == table("kinship_code"), "Toolkit changed")
    require(
        {r["file"] for r in table("replays")} == {name + ".tsv" for name in FILES}
        and all(
            r["forward_sha256"] == r["reverse_sha256"] == digest(OUT / r["file"])
            for r in table("replays")
        ),
        "Replay hashes",
    )


def calendar_checks():
    # Exhaustive independent test on a toy clock. Two equivalent parent paths
    # for full siblings require a common feasible set of birth differences.
    for name, (degree, edges) in MODELS.items():
        if name.startswith(("line", "reverse")):
            left, right = (0, degree) if name.startswith("line") else (degree, 0)
        else:
            left, right = map(int, name[4:].split("_"))
        feasible = defaultdict(list)
        for u in product([1, 2], repeat=left):
            for v in product([1, 2], repeat=right):
                for x, y in product(range(5), repeat=2):
                    if not u and x < v[0] or not v and y < u[0]:
                        continue
                    feasible[sum(v) + y - sum(u) - x].append((x, y))
        for gap in range(-14, 15):
            m = closure(edges, (1, 2, 0, 4), {"A": (0, 0), "C": (gap, gap)})
            require((m is not None) == bool(feasible[gap]), name + " gap")
            if m is None:
                continue
            for i, k in enumerate(("A", "C")):
                ages = [r[i] for r in feasible[gap]]
                require((-m["d" + k][k], m[k]["d" + k]) == (min(ages), max(ages)), name + " ages")
        for years in SCENARIOS.values():
            low, high, min_age, max_age = years
            m = closure(edges, years, {})
            later = right * high - left * low + max_age - min_age
            earlier = left * high - right * low + max_age - min_age
            if left == 0:
                later -= max(0, high - min_age)
            if right == 0:
                earlier -= max(0, high - min_age)
            require((m["dA"]["dC"], m["dC"]["dA"]) == (later, earlier), name + " analytic bounds")
    rows = table("calendar")
    require(
        len(rows) == 2 * 2 * 3 * 24
        and all((r["feasible"] == "1") == (float(r["minimum_shift"]) == 0) for r in rows),
        "Date matrix",
    )
    for q, model, low, high in [
        (COMPLEX, "full1_2", 3.5, 96.5),
        (("I18470", "R11675"), "full2_1", 100, 0),
    ]:
        (r,) = [
            r
            for r in rows
            if pair(r) == q
            and r["scenario"] == "broad"
            and r["source"] == "publication"
            and r["degree"] == "2"
            and r["feasible"] == "1"
        ]
        require(
            r["model"] == model and float(r["age_a_max"]) == low and float(r["age_c_min"]) == high,
            "Sole second-degree solution",
        )
    dates = calendars()
    require(
        dates["archive"]["R11536"][0] - dates["archive"]["I18467"][1] == 203
        and dates["publication"]["I18470"][0] - dates["publication"]["R11675"][1] == 173.5,
        "Effective gaps",
    )
    require(
        len(table("three_people")) == 1728
        and all(int(r["all_dates"]) <= int(r["feasible"]) for r in table("three_people")),
        "Extra constraints",
    )
    require(
        len(table("control_dates")) == 72
        and all(r["compatible"] == "1" for r in table("control_dates")),
        "Control dates",
    )
    require(
        {
            r["model"]
            for r in table("hypothetical_ages")
            if r["source"] == "publication" and r["feasible"] == "1"
        }
        == {"full1_3", "full3_1"},
        "Exploratory ages",
    )

    loops = [r for r in table("shared_ancestor_dates") if r["scenario"] == "broad"]
    require(
        len(loops) == 12
        and max(int(r["maximum_later_c"]) for r in loops) == 184
        and all(r["feasible"] == "0" for r in loops),
        "Alternate family calendar",
    )
    cases = [
        r
        for r in rows
        if r["source"] == "archive"
        and r["scenario"] == "broad"
        and pair(r) == COMPLEX
        and r["degree"] == "2"
        and r["feasible"] == "1"
    ]
    require(
        len(cases) == 1 and (cases[0]["age_a_max"], cases[0]["age_c_min"]) == ("5", "95"),
        "Archive age limits",
    )


def check_petrous_dates():
    rows = table("petrous_dates")
    require(len(rows) == 2 * 2 * 3 * 2 * 12, "Tissue test inventory")
    reference = {(pair(r), r["scenario"], r["source"], r["model"]): r for r in table("calendar")}
    # A sample formed exactly at death remains a possible observation during life.
    for r in rows:
        original = reference[pair(r), r["scenario"], r["source"], r["model"]]
        if r["event"] == "during_life":
            require(
                float(r["minimum_shift"]) <= float(original["minimum_shift"]), "Lifetime bounds"
            )
        elif r["feasible"] == "1":
            require(
                0 <= float(r["carbon_age_min"]) <= float(r["carbon_age_max"]) <= 5,
                "Early life bounds",
            )
        require((float(r["minimum_shift"]) == 0) == (r["feasible"] == "1"), "Tissue feasibility")
    for src, gap in (("publication", 204.5), ("archive", 203)):
        t19 = [
            r
            for r in rows
            if pair(r) == COMPLEX
            and r["scenario"] == "broad"
            and r["degree"] == "2"
            and r["source"] == src
        ]
        # A full aunt can be born 48 years before her sibling, who can have a son at 60.
        (late,) = [r for r in t19 if r["event"] == "during_life" and r["feasible"] == "1"]
        require(
            late["model"] == "full1_2"
            and float(late["carbon_age_min"]) == gap - (48 + 60)
            and float(late["years_to_death_max"]) == 208 - gap,
            "Late collagen bound",
        )
        require(
            min(float(r["minimum_shift"]) for r in t19 if r["event"] == "early")
            == gap - (48 + 60 + 5),
            "Childhood collagen bound",
        )
    for scenario, models in [("adult", set()), ("broad", {"reverse2", "full2_1"})]:
        t1 = [
            r
            for r in rows
            if pair(r) != COMPLEX
            and r["scenario"] == scenario
            and r["source"] == "publication"
            and r["event"] == "early"
            and r["feasible"] == "1"
        ]
        require({r["model"] for r in t1 if r["degree"] == "2"} == models, "Tomb 1 second degree")
        if scenario == "adult":
            require({r["model"] for r in t1} == {"reverse3", "full3_1"}, "Tomb 1 third degree")


def genetic_checks():
    p = roster()
    active = {r["family"] for r in p.values() if r["representative"] == "1"}
    ident = {pair(r): r for r in read(BASE / "measurements/identity.tsv")}
    require(
        len(ident) == 7875
        and all(
            ident[q]["autosomes"] == "22"
            and ident[q]["status"] == "usable"
            and float(ident[q]["maximum"]) > 0.65
            for q in pairs()
        ),
        "Identity",
    )
    maps = {(pair(r), r["reference"]): r for r in table("maps")}
    require(len(maps) == len(table("maps")) == 101, "Marker subsets")
    for q, role, setting in contrasts():
        r = maps[q, setting]
        require(
            int(r["refs"]) == len(active - exclusions(q, p, setting))
            and r["role"] == role
            and float(r["spacing_cm"]) == (0.1 if setting == "sparse" else 0.05)
            and 0 < int(r["tv_sites"]) <= int(r["all_sites"])
            and int(r["tv_shared"]) <= int(r["tv_in_all"]),
            "Marker audit",
        )
    scores = defaultdict(dict)
    for r in table("likelihoods"):
        q, ref, mode = pair(r), r["reference"], r["markers"]
        require(r["sites"] == maps[q, ref][mode + "_sites"], "Sites per likelihood")
        scores[q, ref, mode][r["model"]] = float(r["score"])
    require(len(scores) == 202 and len(table("likelihoods")) == 5064, "Score census")
    for (q, ref, mode), s in scores.items():
        expected = set(DEG)
        if q == COMPLEX and ref == "primary":
            expected.update(n for n, e in stress())
            require(abs(s["loop_unrelated"]) < 1e-5, "Null in the related-parents case")
        require(set(s) == expected and abs(s["background"]) < 1e-5, "Model inventory")
        for name in DEG:
            if name.startswith("line"):
                opposite = "reverse" + name[4:]
            elif name.startswith(("full", "half")):
                x, y = name[4:].split("_")
                opposite = name[:4] + y + "_" + x
            else:
                continue
            require(abs(s[name] - s[opposite]) < 0.00001, "Unoriented comparison")
    rows = table("ranks")
    require(
        len(rows) == 202 and sum(r["control_agrees"] == "1" for r in rows) == 2 * len(controls()),
        "Recorded range recovery",
    )
    require(all(r["degree"] == "2" for r in rows if pair(r) == COMPLEX), "Tomb 19 robustness")
    require(
        len(table("omissions")) == 660
        and all(r["degree"] == "2" for r in table("omissions") if pair(r) == COMPLEX),
        "Omission results",
    )
    for mode, expected in [("all", {"2": 11, "3": 11}), ("tv", {"2": 20, "3": 2})]:
        require(
            Counter(
                r["degree"]
                for r in table("omissions")
                if pair(r) == ("I18470", "R11675") and r["markers"] == mode
            )
            == expected,
            "Tomb 1 omissions",
        )
        require(
            all(r["degree"] == "3" for r in table("omissions") if pair(r) == OLD),
            "Tomb 1 companion",
        )
        q = [pair(r) for r in table("cross_site") if r["markers"] == mode]
        require(len(q) == 76 and set(q[:2]) == TESTS, "Between-site ranks")


def reference_checks():
    ref = {pair(r): r for r in table("reference_pairs")}
    require(
        Counter(r["role"] for r in ref.values()) == {"target": 2, "control": 12, "lower": 6},
        "Reference set",
    )
    require({q for q, r in ref.items() if r["action"] == "date_review"} == TESTS, "Date holds")
    for col in ["rank_all", "rank_tv"]:
        require(
            ref[COMPLEX][col] == "7"
            and {
                r[col]
                for r in ref.values()
                if r["role"] == "control" and r["recorded"].startswith("1.0d")
            }
            == set("123456"),
            "Regional mismatch ranks",
        )
    require(
        ref["I14617", "I16216"]["screen"] == "asymmetric"
        and ref["I14617", "I16216"]["rank_all"] == "..",
        "Lower-coverage cousin",
    )
    choices = table("date_assignments")
    require(
        len({(r["interval_for_burial17"], r["interval_for_burial7"]) for r in choices})
        == len(choices)
        == 12,
        "Ordered dates",
    )
    for name, gaps in (("published", (204.5, 173.5)), ("exchanged", (-96.5, 4.5))):
        (row,) = [r for r in choices if r["assignment"] == name]
        require((float(row["tomb19_years"]), float(row["tomb1_years"])) == gaps, name)
    require(
        sum(max(float(r["tomb19_years"]), float(r["tomb1_years"])) <= 4.5 for r in choices) == 4,
        "Nonunique fit",
    )
    files = OUT.parent / "runs.tsv"
    require(
        digest(files) == "8f361410c25c9fdf46c7c20a6331ed086e71096e51e975ab3e1e9ce8bff36138",
        "Alignment metadata digest",
    )
    runs = read(files)
    require(
        len(runs) == len({r["run"] for r in runs}) == 10
        and {r["person"]: r["role"] for r in runs} == ROLES,
        "Public run identifiers",
    )
    p = roster()
    for r in runs:
        v = p[r["person"]]
        require(
            (r["specimen"], r["assay"], r["archive_sites"])
            == (v["skeletal_code"], v["assay"], v["markers"]),
            "Specimen identity",
        )


def verify(archive=None, builder=None, runs=None, **paths):
    require(__debug__, "Use normal assertions")
    provenance(builder)
    calendar_checks()
    check_petrous_dates()
    genetic_checks()
    reference_checks()
    with TemporaryDirectory() as d:
        tmp = Path(d)
        if archive:
            rebuild(archive, tmp, **paths)
        derive(OUT, tmp)
        for f in tmp.iterdir():
            require(f.read_bytes() == (OUT / f.name).read_bytes(), f.name)
        if runs:
            inventory(tmp, runs, **{k: v for k, v in paths.items() if k in ("arc", "folder")})
            require(
                (tmp / "runs.tsv").read_bytes() == (OUT.parent / "runs.tsv").read_bytes(),
                "Run inventory",
            )
    require(draw() == FIGURE.read_text(encoding="utf-8"), "Figure")
    ElementTree.parse(FIGURE)
    print(
        "Verified 39 date histories, 97 unique pairs, 101 settings, 660 omissions, 12 controls and all date envelopes."
    )
    if archive:
        print(
            "Reconstructed the source tables from the three public metadata releases and original supplements."
        )
    if builder:
        print("Verified the pinned study and toolkit code.")
    print("Checked 20 recorded comparisons, 12 date assignments and 10 alignment records.")
    if runs:
        print("Rebuilt the metadata inventory from the publication tables and public run records.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "builder", "folder", "old", "arc", "runs"):
        cli.add_argument("--" + key, type=Path, default=argparse.SUPPRESS)
    verify(**vars(cli.parse_args()))
