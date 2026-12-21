"""Freeze the Levant and Lake Sevan comparisons before using any autosomal scores."""

import sys
from collections import Counter
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEST = HERE / "outputs"
sys.path.insert(0, str(HERE.parent / "20_middle_east"))
from cohort_east import (  # noqa: E402
    LEVANT,
    OUT,
    ROOT,
    SEVAN,
    archive_edges,
    digest,
    gap,
    km,
    pair,
    pins,
    read,
    require,
    write,
)
from roster import QED  # noqa: E402

BRANCH = ROOT / "21_lineage_branches/outputs"
SWEEP = ROOT / "22_network_sweep/outputs"
REV = "d9f9eaadc44674b64d11a805f709212d2572afcb"
FITS = ("local", "masked", "regional")
E_GROUP = {"I10769", "I10770", "I3966"}
NERKIN = {"I15732", "I15733", "RISE423"}
EAST = {"early_Levant", "Sevan"}


def inputs():
    sources = [
        LEVANT / "people.tsv",
        LEVANT / "controls.tsv",
        SEVAN / "people.tsv",
        SEVAN / "relationships.tsv",
        SEVAN / "source_review.tsv",
        OUT / "people.tsv",
        OUT / "relationships.tsv",
        OUT / "neighbors.tsv",
        OUT / "neighbors_fit.tsv",
        OUT / "dependencies.tsv",
        BRANCH / "coverage.tsv",
        SWEEP / "cross_panel.tsv",
        SWEEP / "calendar.tsv",
        SWEEP / "matches.tsv",
    ]
    sources += [
        ROOT / "20_middle_east" / f for f in ("score.py", "plan.py", "cohort_east.py", "verify.py")
    ]
    sources.append(LEVANT.parent / "followup.py")
    rows = pins()
    for f in sources:
        rows.append(
            dict(
                input_id=str(f.relative_to(ROOT)),
                public_source_accession="adna-cross-site-kinship " + REV,
                size_bytes=str(f.stat().st_size),
                sha256=digest(f),
            )
        )
    for r in read(OUT / "dependencies.tsv"):
        if r["source"] == "adna-cross-site-kinship":
            require(digest(ROOT / r["path"]) == r["sha256"], r["path"])
    return rows


def roster():
    people = {r["master_id"]: r for r in read(OUT / "people.tsv") if r["group"] != "lower"}
    require(len(people) == 283 and list(people) == sorted(people), "Reference panel")
    for f in ("genetic_id", "source_row"):
        require(len({r[f] for r in people.values()}) == len(people), f)
    codes = [(r["locality"], r["skeletal_code"].casefold()) for r in people.values()]
    libs = [
        v.strip()
        for r in people.values()
        for v in r["libraries"].split(",")
        if v.strip() not in ("", "..")
    ]
    require(
        len(set(codes)) == len(codes) and len(set(libs)) == len(libs),
        "Specimen or library collision",
    )
    registered = {}
    for folder in (LEVANT, SEVAN):
        for r in read(folder / "people.tsv"):
            if folder == LEVANT and not (
                r["region"] == "Bronze" or (r["region"] == "Levant" and r["panel"] == "1")
            ):
                continue
            k = r["master_id"]
            require(k not in registered and k in people, k)
            p = people[k]
            for field in (
                "genetic_id source_row locality site skeletal_code sex early late y mt libraries "
                "family family_labels markers age"
            ).split():
                require(p[field] == r[field], (k, field))
            registered[k] = p
    require(
        Counter(r["group"] for r in registered.values())
        == {"early_Levant": 68, "Sevan": 52, "later_Levant": 2},
        "Targets",
    )
    require(
        set(registered) == {k for k, p in people.items() if p["group"] in EAST} | set(QED),
        "Panel union",
    )
    require(
        all(people[a]["group"] == people[b]["group"] for a, b in archive_edges(people)),
        "Family annotation",
    )
    return people


def plan(people):
    index = {r["genetic_id"]: k for k, r in people.items()}
    registered = {k: p for k, p in people.items() if p["group"] in EAST or k in QED}
    controls = archive_edges(registered)
    expected = {
        pair(r) for r in read(LEVANT / "controls.tsv") + read(SEVAN / "relationships.tsv")
    } | {QED}
    require(set(controls) == expected and len(controls) == 16, "Published controls")
    matches = {}
    omitted = []
    for r in read(SWEEP / "cross_panel.tsv"):
        if {"lake_sevan", "mediterranean"} <= set((r["panels_a"] + "," + r["panels_b"]).split(",")):
            if r["a"] not in index or r["b"] not in index:
                omitted.append(r)
                continue
            require(r["archived_scores"] == "..", "Earlier comparison")
            matches[tuple(sorted((index[r["a"]], index[r["b"]])))] = r
    require(
        len(matches) == 71
        and len(omitted) == 6
        and all("I26753.AG" in pair(r) and r["timing"] == "over_180" for r in omitted),
        "Study 22 pairs",
    )
    coverage = {(r["person"], r["system"]): r for r in read(BRANCH / "coverage.tsv")}
    dates = {r["person"]: r for r in read(SWEEP / "calendar.tsv")}
    caution = {
        r["master_id"] for r in read(SEVAN / "people.tsv") if r["location_review"] != "ordinary"
    }
    require(caution == {"I18478"}, "Location review")
    west = [k for k, v in registered.items() if v["group"] != "Sevan"]
    lake = [k for k, v in registered.items() if v["group"] == "Sevan"]
    cross = {tuple(sorted((x, y))): (x, y) for x, y in product(west, lake)}
    require(len(cross) == 3640 and matches.keys() <= cross.keys(), "Cross-study membership")
    require(not cross.keys() & {pair(r) for r in read(OUT / "neighbors.tsv")}, "Prior scores")
    targets = []
    for a, b in sorted(set(controls) | cross.keys()):
        k = (a, b)
        x, y = cross.get(k, k)
        u, v = people[x], people[y]
        r = matches.get(k, {})
        ids = [p["genetic_id"] for p in (u, v)]
        birth = max(
            0,
            max(int(dates[w]["earliest"]) for w in ids) - min(int(dates[w]["latest"]) for w in ids),
        )
        years = gap(u, v)
        require(birth == max(0, years - 100) and (not r or birth == int(r["min_birth_gap"])), k)
        active = u["group"] != "later_Levant"
        primary = bool(r) and birth <= 180
        kind = (
            "control"
            if k in controls
            else "later"
            if not active
            else "focus"
            if primary
            else "other"
        )
        shared = [s for s in ("Y", "mt") if r.get("shared_" + s, "..") != ".."]
        require(len(shared) <= 1 and bool(shared) == bool(r), k)
        label = shared[0] if shared else ".."
        flags = {}
        for s in ("Y", "mt"):
            flags["mapped_" + s] = int(
                all(coverage.get((w, s), {}).get("state") == "mapped" for w in ids)
            )
        distance = km(u, v)
        targets.append(
            dict(
                a=a,
                b=b,
                group=kind,
                local=int(active),
                west_or_first=x,
                lake_or_second=y,
                site_1=u["site"],
                site_2=v["site"],
                location_review=int(bool(caution.intersection(k))),
                km=round(distance, 1)
                if k in cross and not caution.intersection(k) and distance is not None
                else "NA",
                date_1=u["date"],
                date_2=v["date"],
                direct_both=int(u["basis"] == v["basis"] == "direct"),
                burial_gap=years,
                mean_gap=abs(float(u["mean_ce"]) - float(v["mean_ce"])),
                birth_gap=birth,
                system=label,
                shared=r.get("shared_" + label, ".."),
                method=("exact" if r["exact_" + label] == "1" else "nested") if r else "..",
                E_comparison=int(x in E_GROUP and y in NERKIN),
                first=int(controls.get(k, "").startswith("1.0d")),
                **flags,
            )
        )
    require(
        Counter(r["group"] for r in targets) == dict(focus=51, other=3485, later=104, control=16),
        "Plan",
    )
    return targets


def fit(people, targets, name):
    require(name in FITS, name)
    chosen = {k: r for k, r in people.items() if name == "regional" or r["group"] in EAST}
    pairs = [pair(r) for r in targets if name == "regional" or int(r["local"])]
    require((len(chosen), len(pairs)) == ((283, 3656) if name == "regional" else (120, 3551)), name)
    return chosen, pairs


def prepare(out):
    people = roster()
    targets = plan(people)
    for f in FITS:
        fit(people, targets, f)
    write(out, "inputs", inputs())
    write(out, "people", people.values())
    write(out, "plan", targets)


if __name__ == "__main__":
    prepare(DEST)
