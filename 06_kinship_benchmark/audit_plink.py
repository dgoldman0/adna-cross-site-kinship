"""Audit the PLINK extension against direct counts and the original exhaustive pilot."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from audit_calibration import check_route, direct_counts, one, segment_reference
from calibrate import HERE, MAP, RANKED, check, check_panel_lock, digest, panel, read, write
from pilot_costs import RANK_PATHS, check_times, report
from plink_screen import distances


def check_ranking(path, i, j, scores, expected):
    with np.load(path/"scores.npz") as measured:
        check(np.array_equal(i, measured["i"]) and np.array_equal(j, measured["j"]),
              "Different eligible pairs")
        check(measured["scores"].shape == scores.shape and
              np.allclose(measured["scores"], scores, rtol=0, atol=1e-10), "Different scores")
    rows = read(path/"rank.tsv")
    check(len(rows) == len(expected), "Wrong review capacity")
    for r, (row, k) in enumerate(zip(rows, expected, strict=True), 1):
        check([int(row[f]) for f in ("rank", "index", "i", "j")] == [r, k, i[k], j[k]]
              and abs(float(row["score"]) - scores[k]) <= 1e-10, "Changed ranking")


def audit(base, direct, snp, n):
    lock = check_panel_lock(base, n)
    check(digest(direct/"measures.tsv") == lock["sweep_sha256"], "Wrong exhaustive pilot")
    p = panel(SimpleNamespace(base=base, snp=snp))
    ov, diff = direct_counts(p)
    x = distances(base/"plink", ov)
    mask = ov > 0
    check(np.array_equal(x[mask], diff[mask]/ov[mask]), "PLINK mismatches differ")
    records, draws = segment_reference(direct)
    with np.load(direct/"measurements.npz") as d:
        check(np.array_equal(ov, d["overlap"][0]) and
              list(d["names"]) == [r["master_id"] for r in p.rows], "Exhaustive panel")
        i, j = np.where(np.triu(d["reason"] == 0, 1))
        check(np.array_equal(i, d["i"]) and np.array_equal(j, d["j"]) and
              len(i) == len(records) == int(lock["sweep"]), "Exhaustive pair inventory")
        z = d["z"][0]
    k = min(25, int(np.ceil(len(i)*0.01)))
    lists = {}
    stable = {idx for idx in draws if int(records[idx]["votes"]) >= 11}
    for method, values, sign in (("adaptive", z, -1), ("plink", diff[i, j]/ov[i, j], 1)):
        check(np.isfinite(values).all(), "Invalid reference score")
        # Independent ordering from the original fit or the observed integer counts.
        order = sorted(range(len(i)), key=lambda t: (sign*values[t], i[t], j[t]))[:k]
        path = base/(method + "_top")
        follow = base/(method + "_top_stable")
        for stage in (path, follow):
            check_ranking(stage, i, j, values, order)
        check_route(follow, sorted(order), len(p.bp), records, draws)
        lists[method] = set(order)
    common = lists["adaptive"] & lists["plink"]
    binary, = (r for r in read(HERE/"outputs/inputs.tsv") if r["input_id"] == "plink1.9")
    software = one(base/"plink/software.tsv")
    check(software == dict(plink_sha256=binary["sha256"], options_sha256=digest(HERE/"plink.args")),
          "PLINK version or options changed")
    summary = dict(people=n, roster_sha256=lock["roster_sha256"], calls_sha256=lock["calls_sha256"],
                   markers=len(p.bp), possible=n*(n-1)//2, distances=int(np.triu(mask, 1).sum()),
                   eligible=len(i), slots=k, both=len(common), stable_both=len(common & stable),
                   adaptive_stable=len(lists["adaptive"] & stable), plink_stable=len(lists["plink"] & stable),
                   **software,
                   matrix_sha256=digest(base/"plink/pairs.mdist.bin"), sweep_sha256=lock["sweep_sha256"])
    timing = []
    paths = {"prepare": base}
    paths.update(dict.fromkeys(("plink_convert", "plink_check", "plink_distance"), base/"plink"))
    paths.update({s: base/s for s in RANKED})
    for stage, path in paths.items():
        t = one(path/f"{stage}.time.tsv")
        check(t["stage"] == stage, f"Invalid {stage} timing")
        timing.append(dict(people=n, **t))
    return summary, timing


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("reference", type=Path, help="Previous calibration root, read only")
    cli.add_argument("snp", type=Path)
    cli.add_argument("sizes", type=int, nargs="+", choices=(128, 256))
    args = cli.parse_args()
    check(digest(args.snp) == MAP and args.sizes in ([128], [256], [128, 256]), "Map or sizes")
    panels, times = [], []
    for size in args.sizes:
        summary, timing = audit(args.work/f"n{size}", args.reference/f"n{size}/sweep/panel",
                                args.snp, size)
        panels.append(summary)
        times.extend(timing)
    fields = "people stage utc exit_code wall_s cpu_s peak_group_bytes largest_process_kib".split()
    check_times([tuple(t[key] for key in fields) for t in times])
    write(args.work/"plink_panels.tsv", panels)
    write(args.work/"plink_times.tsv", times)
    report(panels, {(r["people"], r["stage"]): r for r in times}, RANK_PATHS)
