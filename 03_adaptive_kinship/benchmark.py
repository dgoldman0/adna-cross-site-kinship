"""Evaluate saved scores against public metadata and the frozen earlier screens."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import asin, cos, radians, sin, sqrt
from pathlib import Path
import re

from panels import ROOT, PACIFIC, VIKING, read, write, digest
from adaptive import REASONS
from study_paths import OUT, panel_dir

P = PACIFIC / "outputs"
V = VIKING / "outputs"
STUDIES = ("pacific", "medieval", "viking")


def pair(x, y):
    return tuple(sorted((x, y)))


def key(row):
    return pair(row["id1"], row["id2"])


def roster_path(study):
    return {"pacific": P / "pooled/roster.tsv", "medieval": OUT / "medieval_roster.tsv",
            "viking": V / "viking_roster.tsv"}[study]


def references(study, people):
    """Use labels strictly after inference. Return control sets and previous flags."""
    groups, previous = {}, set()
    if study == "pacific":
        controls = [r for r in read(P / "pooled/controls.tsv") if r["control"] != "self"]
        groups["known"] = {key(r) for r in controls}
        for row in controls:
            a, b = people[row["id1"]], people[row["id2"]]
            if row["control"] == "S1Q":
                label = "published"
            else:
                label, = [v.split()[0] for v, left, right in
                          (item.strip().split(":") for item in re.split("[,;]", a["aadr_family_rel"]))
                          if pair(left, right) == pair(a["master_id"], b["master_id"])]
            groups.setdefault("known_"+label, set()).add(key(row))
        groups["original_six"] = {key(r) for r in read(P / "candidates.tsv")}
        groups["fiji_unrelated"] = {key(r) for r in read(P / "pooled/fiji_review.tsv")
                                      if r["kin_best"] == "Unrelated"}
        previous.update(key(r) for r in controls if r["tier"] in ("1", "2"))
        previous.update(key(r) for r in read(P / "pooled/flag_comparison.tsv")
                        if r["pooled_tier"] in ("1", "2"))
    elif study == "viking":
        controls = [r for r in read(V / "self_and_known_controls.tsv") if r["master1"] != r["master2"]]
        hits = read(V / "bonferroni_cross_site_discoveries.tsv")
        groups["known"] = {key(r) for r in controls}
        groups["prior_segment"] = {key(r) for r in hits if r["call_tier"].startswith("TIER1")}
        groups["prior_genome"] = {key(r) for r in hits if r["call_tier"].startswith("TIER2")}
        groups["background"] = {key(r) for r in read(V / "negative_control_null.tsv")}
        previous.update(key(r) for r in controls + hits if r["pass_discovery"] == "True")
    else:
        ids = {r["master_id"]: i for i, r in people.items()}
        groups["erfurt_known"] = {pair(ids[a], ids[b]) for r in people.values()
                                  for a, b in re.findall(r":(I\d+):(I\d+)", r["aadr_family_rel"])}
        groups["norwich_siblings"] = set(combinations(["SB605.SG", "SB606.SG", "SB671.SG"], 2))
        groups["known"] = groups["erfurt_known"] | groups["norwich_siblings"]
    return groups, previous


def geography(people):
    """Cache only metadata used by the pilot's site and 10 km rule."""
    positions = {}
    for k, r in people.items():
        loc = "".join(x for x in r["locality"].lower().split("(")[0] if x.isalnum())
        try:
            lat, lon = radians(float(r["lat"])), radians(float(r["lon"]))
        except ValueError:
            lat = lon = float("nan")
        positions[k] = loc, lat, lon
    return positions


def cross_site(a, b):
    if a[0] == b[0]:
        return False
    hav = sin((a[1]-b[1])/2)**2 + cos(a[1])*cos(b[1])*sin((a[2]-b[2])/2)**2
    return 2*6371*asin(min(1., sqrt(hav))) >= 10.


def compare(study, path):
    roster = roster_path(study)
    people = {r["genetic_id"]: r for r in read(roster) if r["role"] == "PRIMARY"}
    folder = panel_dir(study)
    if digest(roster) != read(folder / "sources.tsv")[0]["sha256"]:
        raise ValueError("Roster changed since scoring")
    groups, previous = references(study, people)
    controls = defaultdict(list)
    for label, pairs in groups.items():
        for k in pairs:
            controls[k].append(label)
    exclusions = {key(r) for r in read(P / "distance_review.tsv")} if study == "pacific" else set()
    positions = geography(people)
    screen = {key(r): r["call"] for r in read(folder / "screen.tsv")}
    profiles = {key(r): r for r in read(folder / "chromosomes.tsv")}
    counts, detail, review = defaultdict(Counter), [], []
    observed = set()
    with path.open() as f:
        stream = csv.DictReader(f, delimiter="\t")
        for (i, j), r in zip(combinations(people, 2), stream, strict=True):
            if (r["id1"], r["id2"]) != (i, j):
                raise ValueError("Pair alignment error")
            k = pair(i, j)
            a, b = people[i], people[j]
            cross = k not in exclusions and cross_site(positions[i], positions[j])
            status = r["status"]
            call = screen.get(k, "none" if status == "scored" else "unresolved")
            labels = ["all", "cross_site" if cross else "local", *controls.get(k, ())]
            if study == "pacific":
                if k in exclusions:
                    labels.append("na_island_review")
                if a["period"] != b["period"]:
                    labels.append("across" if cross else "across_local")
                    if cross and "I24239.AG" not in k:
                        labels.append("across_omit_I24239")
                elif cross:
                    labels.append(a["period"])
                    if a["period"] == "late" and {a["country"], b["country"]} == {"USA", "Guam"}:
                        labels.append("late_guam_saipan")
            if study == "medieval" and not cross:
                labels.append("erfurt" if a["country"] == "Germany" else "norwich")
            for label in labels:
                c = counts[label]
                c["possible"] += 1
                c[status] += 1
                c["previous"] += int(k in previous)
                c["previous_scored"] += int(k in previous and status == "scored")
                c["triggers"] += int(k in screen)
                c["flat_triggers"] += int(r["flat_trigger"])
                if status == "scored":
                    for failure in r["score_fail"].split(","):
                        c["failed_"+failure] += 1
                c[call] += 1
            if k in controls or k in screen:
                observed.add(k)
                detail.append(dict(study=study, groups=",".join(labels), **r, call=call,
                                   locality1=a["locality"], locality2=b["locality"],
                                   gap_years=abs(float(a["date_ce"])-float(b["date_ce"]))))
            if k in screen:
                values = [float(v) for field, v in profiles[k].items() if field.startswith("chr") and v != "NA"]
                row = dict(study=study, id1=i, id2=j, call=call, chromosomes=len(values),
                           minimum=min(values, default="NA"), maximum=max(values, default="NA"))
                for field in ("master_id", "skeletal_code", "locality", "sex", "mt_haplo", "y_haplo"):
                    row[field+"_1"], row[field+"_2"] = a[field] or "..", b[field] or ".."
                review.append(row)
    if not (set(controls) | set(screen)) <= observed:
        raise ValueError(f"Unmatched controls or calls for {study}")
    rows = []
    for label, c in counts.items():
        comparable = study != "medieval" and label not in ("all", "local", "na_island_review")
        rows.append(dict(study=study, group=label, possible=c["possible"],
                         **{name: c[name] for name in REASONS},
                         previous=c["previous"] if comparable else "NA",
                         previous_scored=c["previous_scored"] if comparable else "NA",
                         **{name: c[name] for name in ("flat_triggers", "failed_all", "failed_tv",
                                                      "failed_deficit", "triggers", "asymmetric",
                                                      "check_identity", "genome", "segment")},
                         flags=c["genome"]+c["segment"]))
    return rows, detail, review


def evaluate(work):
    results, controls, identities, composition = [], [], [], []
    for study in STUDIES:
        rows, detail, review = compare(study, work / f"{study}.tsv")
        results.extend(rows)
        controls.extend(detail)
        identities.extend(review)
        people = {r["genetic_id"]: r for r in read(roster_path(study))}
        mass = Counter()
        for r in read(panel_dir(study) / "consensus_memberships.tsv"):
            person = people[r["genetic_id"]]
            area = person["country"]
            if study == "pacific" and area == "USA":
                area = "Saipan"
            mass[r["path"], area] += float(r["weight"])
        composition.extend(dict(study=study, path=p, region=area, mass=round(x, 6))
                           for (p, area), x in sorted(mass.items()))
    write(OUT / "composition.tsv", composition)
    write(OUT / "comparison.tsv", results)
    write(OUT / "review.tsv", controls)
    write(OUT / "identity.tsv", identities)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, default=ROOT / "work")
    evaluate(cli.parse_args().work)
