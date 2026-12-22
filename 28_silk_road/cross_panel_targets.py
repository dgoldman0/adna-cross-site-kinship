"""Rebuild the seven-panel comparison before reading genotypes."""
import argparse
import csv
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from registry_dates import load, minimum_gap, within

RELEASE = "dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11"
SILK = {"dulan", "xinjiang"}
NETWORKS = sorted(SILK | {"jewish", "middle_east", "mediterranean", "lake_sevan", "pacific"})


def selected(row):
    return within(row["birth_gap"]) and (
        row["match_type"] == "exact" or {row["net_a"], row["net_b"]} == SILK
        or (row["system"] == "Y" and row["depth"] >= 27 and row["birth_gap"] == 0))


def targets(registry):
    from genetic_network.lineages.evidence import compare, tree_key
    panel, ev, times, audit = load(registry, RELEASE, NETWORKS, projection=True)
    calls = [(key, row) for key, row in ev.observations.items()
             if row["branch"] and not row["flags"] and row["support"] == "reported"]
    matches = {}
    for (i, left), (j, right) in combinations(calls, 2):
        a, b = left["person"], right["person"]
        system = left["system"]
        if system != right["system"] or a == b or tuple(sorted((a, b))) in ev.holds:
            continue
        na, nb = (set(panel.people[x]["networks"]) for x in (a, b))
        if na & nb or not ((na | nb) & SILK):
            continue
        depth = None
        if i in ev.projected and j in ev.projected:
            u, v = ev.projected[i], ev.projected[j]
            state, shared = compare(u, v, ev.projection_trees)
            if state not in ("ancestor", "descendant", "same_branch"):
                continue
            kind = "exact" if state == "same_branch" else "nested"
            depth = len(ev.projection_trees[tree_key(u)].path(shared)) - 1
        elif left["branch"] == right["branch"]:
            kind, shared = "exact", left["branch"]
        else:
            continue
        (net_a, a), (net_b, b) = sorted([(",".join(sorted(na)), a), (",".join(sorted(nb)), b)])
        gap = minimum_gap(times[a], times[b])
        row = dict(id_a=a, id_b=b, net_a=net_a, net_b=net_b, system=system,
                   match_type=kind, shared=shared, birth_gap=gap, depth=depth,
                   date_a=audit[a][0], date_b=audit[b][0], registry=RELEASE)
        key = a, b, system
        if matches.setdefault(key, row) != row:
            raise ValueError(f"Conflicting lineage comparisons for {key}")
    rows = [matches[key] for key in sorted(matches)]
    kept = [r for r in rows if selected(r)]
    counts = (len(rows), sum(within(r["birth_gap"]) for r in rows),
              sum(r["match_type"] == "exact" for r in kept), len(kept))
    return kept, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--builder", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    sys.path.insert(0, str(args.builder.resolve()))
    rows, counts = targets(args.registry)
    print("matches, within 180 years, exact within 180 years, targets:", counts)
    path = HERE / "outputs/cross_panel_targets.tsv"
    if args.check:
        with path.open() as stream:
            if list(csv.DictReader(stream, delimiter="\t")) != [
                    {k: str(v) if v is not None else "" for k, v in r.items()} for r in rows]:
                raise ValueError("Different targets")
        return
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
