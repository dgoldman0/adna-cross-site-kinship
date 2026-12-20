"""Run the unchanged segment check on former Pacific flags without promoting any pair."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import toolkit
from adaptive import PILOT_FILE, inspect_pairs, cross_fit, apply_quality
from benchmark import P, key
from panels import ROOT, read, moments, write
from periods import REPORT, WORK, original
from score_trace import pilot_background


def main(snp, pilot):
    panel = original("pacific", snp)
    stats = moments(panel, ROOT/"work/pacific.moments.npz")
    result = cross_fit(stats)
    apply_quality(result, panel.rows)
    prior, center, scale = pilot_background(stats, panel.rows)[0]
    ix = {r["genetic_id"]: i for i, r in enumerate(panel.rows)}
    groups = defaultdict(list)
    ids = set()
    for row in read(P/"pooled/flag_comparison.tsv"):
        if row["pooled_tier"] not in ("1", "2"):
            continue
        i, j = sorted(ix[x] for x in key(row))
        if result.reason[i, j]:
            raise ValueError("Unscored prior flag")
        if row["local"] == "1":
            label = "across_local" if row["group"] == "across" else "na_island"
        elif row["group"] == "across":
            label = "across_guam" if "I24239.AG" in key(row) else "across_other"
        elif {row["region1"], row["region2"]} == {"Guam", "Saipan"}:
            label = "guam_saipan"
        else:
            label = "other_late"
        groups[label].append((i, j, row["pooled_tier"]))
        ids.add((i, j))
    assert len(ids) == 3536
    evidence = {}
    ordered = sorted(ids)
    for offset in range(0, len(ordered), 500):
        selected = ordered[offset:offset+500]
        calls, _, _ = inspect_pairs(panel, result, pilot, WORK, selected)
        for k, r in zip(selected, calls, strict=True):
            evidence[k] = r
        print("Earlier flags checked", len(evidence), flush=True)
    rows = []
    for label, values in sorted(groups.items()):
        records = [evidence[i, j] for i, j, _ in values]
        outcomes = Counter(r["call"] for r in records)
        rows.append(dict(group=label, pairs=len(records), prior_segments=sum(t == "1" for _, _, t in values),
                         prior_ratio=round(median(float(prior[i, j]) for i, j, _ in values), 7),
                         new_ratio=round(median(r["adjusted"] for r in records), 7),
                         prior_z=round(median(float((center-prior[i, j])/scale[i, j]) for i, j, _ in values), 7),
                         new_z=round(median(r["z"] for r in records), 7),
                         triggered=sum(r["score_fail"] == "none" for r in records),
                         **{f"diagnostic_{c}": outcomes[c] for c in ("asymmetric", "check_identity", "genome", "segment")}))
    write(REPORT / "prior_flags.tsv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    args = cli.parse_args()
    main(args.snp, args.pilot)
