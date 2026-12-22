"""Recount marker-selection votes from frozen observations without refitting any genotypes."""

from collections import Counter, defaultdict
import csv
from decimal import Decimal
from io import StringIO
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
STUDY = "4a68a9e15f4f22676a75760375e699677a86081b"
SILK_ROAD = "231baa8931d92b3dc46bdff6e001af4346d313b7"


def table(revision, name):
    raw = subprocess.check_output(["git", "-C", ROOT, "show", f"{revision}:{name}.tsv"])
    return list(csv.DictReader(StringIO(raw.decode()), delimiter="\t"))


def decode(value):
    if value == "none":
        return []
    spans = []
    for item in value.split(","):
        c, left, right = item.split(":")
        spans.append((int(c), int(Decimal(left) * 100), int(Decimal(right) * 100)))
    return spans


def check(condition, key):
    if not condition:
        raise ValueError(key)


def replay(rules, rows, draws, tracks=None):
    groups = defaultdict(dict)
    profiles = []
    for row in draws:
        key = row["study"], row["id1"], row["id2"], row["arm"]
        number = int(row["draw"])
        check(number not in groups[key], key)
        groups[key][number] = decode(row["intervals"])
    results = Counter()
    for r in rows:
        ids = {key: r[key] for key in ("study", "id1", "id2")}
        anchor = decode(r["baseline"])
        for arm in rules.ARMS:
            key = (*ids.values(), arm)
            group = groups.pop(key)
            check(set(group) == set(range(1, rules.DRAWS + 1)), key)
            counts, track = rules.frequencies(anchor, [group[i] for i in sorted(group)])
            for field, value in counts.items():
                check(str(value) == r[arm + "_" + field], (key, field))
            profiles.extend(dict(**ids, arm=arm, chrom=str(t["chrom"]), intervals=t["intervals"])
                            for t in track)
        label = "stable" if int(r["priority_votes"]) >= rules.MAJORITY else "unstable"
        check(label == r["evidence"], ids)
        results[label] += 1
    check(not groups, "Extra draws")
    if tracks is not None:
        check(profiles == tracks, "Changed support intervals")
    return results


def main(site):
    sys.path.insert(0, str(site))
    from adaptive_kinship import stability_rules as rules

    base = "03_adaptive_kinship/outputs/stability/"
    pairs, draws, tracks = [table(STUDY, base + f) for f in ("pairs", "draws", "tracks")]
    check(len(draws) == 16200 and len(tracks) == 8924, "Study 3 coverage")
    check(replay(rules, pairs, draws, tracks) == {"stable": 371, "unstable": 34}, "Study 3 decisions")
    print("Reconstructed 405 benchmark decisions and 8,924 support rows from 16,200 saved draws.")

    base = "28_silk_road/dulan/outputs/"
    people = table(SILK_ROAD, base + "people")
    ids = {r["master_id"]: r["genetic_id"] for r in people}
    check(len(ids) == len(people), "Dulan master IDs")
    for fit in ("main", "nepal"):
        draws = table(SILK_ROAD, base + fit + "_draws")
        # Study 28 saved repeat-level records only for focal comparisons.
        pair, = [r for r in table(SILK_ROAD, base + fit + "_pairs")
                 if r["joint"] == "1" and r["pair_role"] in {"focal", "focal_control"}]
        check(len(draws) == 40 and {ids[pair["a"]], ids[pair["b"]]} ==
              {draws[0]["id1"], draws[0]["id2"]}, "Dulan identifiers")
        row = dict(pair, study="dulan_" + fit, id1=draws[0]["id1"], id2=draws[0]["id2"])
        check(replay(rules, [row], draws) == {"stable": 1}, fit)
        print("Dulan", fit, "priority votes", row["priority_votes"], "of", rules.DRAWS)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
