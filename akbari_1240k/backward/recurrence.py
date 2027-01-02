"""Count people once across partners, and distinguish repeated from disjoint starts."""

import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from records_io import RESULT, read, save
from summarize import rows


def main(root):
    starts = {s["seed"]: (s["window"], s["grid"], s["a"], s["b"]) for s in rows(root, "starts")}
    direct = set()
    panel = set()
    for row in rows(root, "direct"):
        _, _, a, b = starts[row["seed"]]
        h = row["person"]
        direct.update([(a, h), (b, h)])
        panel.add(h)

    table = []
    repeats = []
    counts = []
    for strict in (False, True):
        name = "priority" if strict else "new"
        groups = defaultdict(list)
        by_person = set()
        by_start = set()
        for r in rows(root, "paths"):
            if r["already"] == "1":
                continue
            if strict and not r["fine"] == r["regional"] == r["direct_regional"] == "1":
                continue
            s, i, j = r["seed"], r["intermediate"], r["target"]
            w, g, a, b = starts[s]
            groups[i, j, w].append(s)
            by_person.update([(a, j), (b, j)])
            by_start.add((s, j))
        novel = by_person - direct
        new_only = {j for _, j in novel} - panel
        repeated = disjoint = multi = shared = 0
        by_window = Counter()
        for (i, j, w), seeds in sorted(groups.items()):
            by_window[w] += 1
            if len(seeds) < 2:
                continue
            assert len(set(seeds)) == len(seeds)
            repeated += 1
            grids = {starts[s][1] for s in seeds}
            pairs = [set(starts[s][2:]) for s in seeds]
            freq = Counter(x for pair in pairs for x in pair)
            largest = max(freq.values())
            separate = any(p.isdisjoint(q) for p, q in combinations(pairs, 2))
            shared += largest == len(seeds)
            disjoint += separate
            multi += len(grids) > 1
            if strict:
                repeats.append(
                    dict(
                        window=w,
                        intermediate=i,
                        target=j,
                        starts=len(seeds),
                        people=len(freq),
                        max_per_person=largest,
                        disjoint=int(separate),
                        grids=",".join(sorted(grids)),
                        seeds=",".join(sorted(seeds)),
                    )
                )
        counts.append(by_window)
        table.append(
            dict(
                subset=name,
                direct_people=len(panel),
                direct_person_targets=len(direct),
                start_targets=len(by_start),
                person_targets=len(by_person),
                added_person_targets=len(novel),
                participants_with_additions=len({x for x, _ in novel}),
                outside_panel=len(new_only),
                outside_ids=",".join(sorted(new_only)) or "-",
                windows=len(by_window),
                pair_windows=len(groups),
                repeated=repeated,
                common_participant=shared,
                disjoint=disjoint,
                multiple_grids=multi,
            )
        )
    save(root / "recurrence.tsv", table)
    repeats.sort(
        key=lambda r: (-r["starts"], -r["people"], r["window"], r["intermediate"], r["target"])
    )
    save(root / "repeated.tsv", repeats)
    save(
        root / "locations.tsv",
        [
            dict(
                window=w,
                chrom=r["chrom"],
                start_bp=r["start_bp"],
                end_bp=r["end_bp"],
                new_pairs=counts[0][w],
                priority_pairs=counts[1][w],
            )
            for r in read(root / "windows.tsv")
            for w in [r["window"]]
        ],
    )
    print(table)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else RESULT)
