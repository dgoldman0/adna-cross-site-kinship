"""Post hoc audit of the lowest adjusted probability. Descriptive only."""
import csv
import os
from pathlib import Path
import sys

import numpy as np

from pattern_atlas.adapters.discovery import reference_statistics, unpack_dosage
from pattern_atlas.models.recognition import (
    fit_rare_cluster, polarize_minor_draws, two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import load_catalog

from measure import strict
from run import save


def inspect(run):
    def read(name):
        with (run / "outputs" / f"{name}.tsv").open() as src:
            return list(csv.DictReader(src, delimiter="\t"))

    best = min((r for r in read("markers") if r["adjusted"] != "NA"),
               key=lambda r: (float(r["adjusted"]), float(r["p"]), r["key"]))
    key, band = best["key"], best["band"]
    row = next(r for r in read("patterns") if r["key"] == key)
    calls = next(r for r in read("matches") if r["key"] == key and r["method"] == "pattern")
    roster = read("roster")
    cat = load_catalog(*(Path(os.environ[env]) for env in ("STORE", "PANEL", "RELEASE")))
    cols = np.array(list(map(int, row["cols"].split(","))))
    chrom, _, _, state = map(int, key.split("_"))
    raw = unpack_dosage(cat.packed, cat.cohort.panel_rows, cols)
    freq = reference_statistics(raw[cat.cohort.reference]).smoothed
    obs = polarize_minor_draws(single_draws(raw), (freq < .5).astype(np.int8))
    model = fit_rare_cluster(obs[cat.cohort.catalog], np.minimum(freq, 1-freq), max_k=2)
    test = obs[cat.cohort.fit_only]
    p = two_copy_carrier_posterior(test, model)[:, state-1]
    carriers = np.flatnonzero(strict(test, p) == 1)
    assert carriers.tolist() == list(map(int, calls["carrier_ids"].split(",")))
    controls = dict(tuple(map(int, u.split(":"))) for u in calls["units"].split(","))
    with np.load(run / "measurements" / f"chr{chrom:02d}.npz") as archive:
        block = archive[f"{key}_pattern_{band}"]
    people = block[:, [0,2]].astype(int)
    assert len(block) == int(best["usable"])
    rows = []
    for i in sorted(carriers, key=lambda i: int(roster[i]["first"]) + int(roster[i]["last"])):
        r = roster[i]
        assert cat.cohort.members[cat.cohort.fit_only[i]].master_id == r["master_id"]
        peers = set(np.flatnonzero([person["site"] == r["site"] for person in roster]))
        omit = np.isin(people, list(peers)).any(axis=1)
        delta = block[:, 4] - block[:, 5]
        rows.append(dict(key=key, band=band, person=i, master_id=r["master_id"], site=r["site"],
                         country=r["country"], first=r["first"], last=r["last"],
                         minor_draws="".join({-1: "?", 0: "0", 1: "1"}[x] for x in test[i]),
                         posterior=p[i], control=controls.get(i, "NA"),
                         comparisons=(people == i).sum(), site_comparisons=omit.sum(),
                         effect_without_carrier_site=delta[~omit].mean() if (~omit).any() else np.nan))
    save(run / "lead.tsv", rows)


if __name__ == "__main__":
    inspect(Path(sys.argv[1]))
