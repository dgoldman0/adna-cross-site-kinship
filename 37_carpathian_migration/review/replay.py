"""Reconstruct the 63 selected windows and two controls on the frozen public panel."""
import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
OUT = STUDY / "outputs"
sys.path.insert(0, str(STUDY))
import export_panel as base
import stability
from cohort import GENO, IND, PILOT_FILE, PILOT_HASH, SNP, pair_key, require
from panels import digest, read, write


def select():
    corrections = STUDY.parent / "66_historical_metadata_and_pedigrees/outputs/birth_date_overrides.tsv"
    require(digest(corrections) == "2758033dfb0f3999872d929a9655057568750e90e48d86bb4617b477ca71b401",
            "Changed burial review")
    fixed = {r["person"]: (int(r["early"]), int(r["late"])) for r in read(corrections)}
    people = {r["master_id"]: r for r in read(OUT / "people.tsv") if base.is_panel_member(r)}
    held = {p for r in read(OUT / "identity.tsv") if r["status"] == "hold" for p in pair_key(r)}
    wins = {pair_key(r): r for r in read(OUT / "main_windows.tsv")}
    original = {pair_key(r) for r in map(json.loads, (OUT / "panel.jsonl").read_text().splitlines())
                if r["kind"] == "link"}
    old, new, selected = set(), set(), {}
    controls = {("Anapa-11", "Anapa-9"): 30, ("A1821", "KFP-6"): 0}
    for r in read(OUT / "main_leads.tsv"):
        key = pair_key(r)
        if r["pair_role"] != "focal" or r["trigger"] != "1" or r["joint"] != "1":
            continue
        w = wins.get(key)
        if not w or not base.reproducible(r) or w["both_alleles_excess"] != "1":
            continue
        if any(float(w[m + "_observed"]) >= float(w[m + "_expected"]) for m in ("all", "tv")):
            continue
        a, b = [people[x] for x in key]
        ids = tuple(sorted([a["genetic_id"], b["genetic_id"]]))
        dates = [(int(x["early"]), int(x["late"])) for x in (a, b)]
        revised = [fixed.get(x["genetic_id"], span) for x, span in zip((a, b), dates)]
        def gap(spans):
            require(all(lo <= hi for lo, hi in spans), "Inverted burial interval")
            return max(0, max(lo for lo, _ in spans) - min(hi for _, hi in spans))
        require(gap(dates) == int(r["date_gap_yr"]), f"Gap mismatch {key}")
        if gap(dates) == 0:
            old.add(ids)
        if gap(revised) == 0:
            new.add(ids)
        if key in controls or (gap(dates) and not gap(revised)):
            require(held.isdisjoint(key) and key not in selected, f"Held or repeated {key}")
            require(key not in controls or gap(revised) == controls[key], f"Control {key}")
            selected[key] = (r, w, gap(revised))
    require(original == old and len(old) == 1532 and old <= new and len(new - old) == 63
            and len(selected) == 65 and controls.keys() <= selected.keys(), "Selection changed")
    return selected


def prepare(archive, tmp):
    for r in read(OUT / "inputs.tsv"):
        path = PILOT_FILE if r["input_id"] == PILOT_FILE.name else archive / r["input_id"]
        require(path.stat().st_size == int(r["size_bytes"]) and digest(path) == r["sha256"],
                "Bad input " + path.name)
    require(digest(PILOT_FILE) == PILOT_HASH, "Pilot changed")
    roster = OUT / "people.tsv"
    people = read(roster)
    ids = [s.split()[0] for s in (archive / IND).read_text().splitlines()]
    targets = [dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people]
    require(all(ids[x["source_row"]] == x["genetic_id"] for x in targets), "Assay order")
    snp = archive / SNP
    with snp.open() as stream:
        calls = base.stream_aadr(archive / GENO, len(ids), sum(1 for _ in stream), targets)
    packed = base.pack_npz(tmp / "panel.npz", people, calls, digest(snp))
    panel = base.load_panel(roster, packed, snp)
    require(panel.g.shape == (1718, 778718) and panel.tv.sum() == 165039, "Panel changed")
    base.log("Reconstructing the full background")
    sums = base.moments(panel)
    fit = base.cross_fit(sums)
    base.apply_quality(fit, panel.rows)
    ix = {r["master_id"]: i for i, r in enumerate(panel.rows)}
    for r in read(OUT / "identity.tsv"):
        if r["status"] == "hold":
            i, j = map(ix.get, pair_key(r))
            fit.reason[i, j] = fit.reason[j, i] = 6
    data, _ = base.regional_fit(panel, sums, fit, base.compiler(tmp))
    return panel, fit, data


def recount(panel, i, j, window):
    c, lo, hi = map(float, window.split(":"))
    mask = (panel.chrom == c) & (panel.cm >= lo) & (panel.cm <= hi)
    a, b = panel.g[[i, j]][:, mask]
    called = (a != 3) & (b != 3)
    opposite = np.abs(a.astype(int) - b) == 2
    return dict(het_sites=int((((a == 1) | (b == 1)) & called).sum()),
                discordant_codes=int((opposite & called).sum()),
                tv_discordant_codes=int((opposite & called & panel.tv[mask]).sum()))


def replay(archive, workers):
    selected = select()
    with TemporaryDirectory() as td:
        panel, fit, data = prepare(archive, Path(td))
        names = [r["master_id"] for r in panel.rows]
        indices = {tuple(sorted((names[i], names[j]))): k
                   for k, (i, j) in enumerate(zip(data["i"], data["j"]))
                   if tuple(sorted((names[i], names[j]))) in selected}
        require(indices.keys() == selected.keys(), "Missing scorable comparisons")
        keys = sorted(selected)
        rows = []
        with stability.worker_pool("review", panel, fit, data, PILOT_FILE, workers) as pool:
            order = [indices[key] for key in keys]
            first = pool.map(stability.inspect, order, chunksize=1)
            reverse = pool.map(stability.inspect, order[::-1], chunksize=1)[::-1]
            for pos in (2, -1):
                require(stability.inspect(order[pos])[0] == first[pos][0], "Serial check failed")
            for key, k, (left, *_), (right, *_) in zip(keys, order, first, reverse, strict=True):
                base.check_schedule(left, right)
                lead, window, gap = selected[key]
                for field in ("trigger", "joint", "baseline", "original", "evidence"):
                    require(str(left[field]) == lead[field], f"Changed {key} {field}")
                for field in ("priority_votes", "priority_window", "density_votes"):
                    require(str(left[field]) == lead[field + "_fwd"], f"Changed {key} {field}")
                values = base.window_audit(panel, fit, data, k, left["priority_window"])
                for field, value in values.items():
                    if field not in ("a", "b"):
                        require(str(value) == window[field], f"{key} {field} {value} vs {window[field]}")
                counts = recount(panel, data["i"][k], data["j"][k], left["priority_window"])
                if counts["het_sites"] == 0:
                    require(counts["discordant_codes"] == values["all_observed"] and
                            counts["tv_discordant_codes"] == values["tv_observed"], f"Mismatch {key}")
                rows.append(dict(a=key[0], b=key[1], reviewed_gap=gap, window=values["window"],
                                 votes=left["priority_votes"], **counts))
        return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    args = cli.parse_args()
    require(not args.output.exists(), "Use a new file")
    result = replay(args.archive, args.workers)
    write(args.output, result)
    print(len(result), digest(args.output))
