"""Check a completed pilot on its compute host. Export aggregate cost and integrity records."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from calibrate import check, digest, panel, read, write


def one(file):
    row, = read(file)
    return row


def direct_counts(p):
    """Count opposite homozygotes and shared markers independently of either program."""
    size = len(p.rows)
    ov = np.zeros((size, size))
    diff = np.zeros_like(ov)
    for start in range(0, len(p.bp), 8192):
        block = p.g[:, start:start+8192]
        observed = (block != 3).astype(np.float32)
        ov += observed @ observed.T
        diff += (block == 0).astype(np.float32) @ (block == 2).astype(np.float32).T
    return ov, diff + diff.T


def segment_reference(direct):
    records = read(direct/"measures.tsv")
    rows = read(direct/"density.tsv")
    draws = {int(r["index"]): r for r in rows}
    check(len(rows) == len(draws), "Repeated density record")
    check([int(r["index"]) for r in records] == list(range(len(records))), "Segment order")
    check(set(draws) == {k for k, r in enumerate(records) if r["joint"] == "1"}, "Draws")
    return records, draws


def check_route(path, expected, markers, records, draws):
    routed = read(path/"routed.tsv")
    meta = one(path/"counts.tsv")
    check(int(meta["markers"]) == markers and int(meta["scored"]) == len(records) and
          int(meta["referred"]) == len(routed), "Route totals")
    check([int(r["index"]) for r in routed] == expected, "Changed routing")
    for r in routed:
        k = int(r["index"])
        baseline = records[k]
        check(all(r[t] == baseline[t] for t in ("original", "joint", "intervals")),
              "Changed segment outcome")
        check((r["votes"], r["density"]) == ((baseline["votes"], draws[k]["density_votes"])
              if k in draws else ("NA", "NA")), "Changed marker votes")
    return len(routed)


def audit(base, size, snp):
    p = panel(SimpleNamespace(base=base, snp=snp))
    ready = one(base/"prepared.tsv")
    conversion = one(base/"read/conversion.tsv")
    check(int(ready["people"]) == len(p.rows) == size, "Wrong roster")
    check(ready["packed_sha256"] == digest(base/"panel.npz") and
          ready["roster_sha256"] == digest(base/"panel.tsv"), "Changed panel")
    for ext, key in (("bed", "calls"), ("bim", "bim"), ("fam", "fam")):
        check(conversion[key + "_sha256"] == digest(base/"read"/f"calls.{ext}"), ext)
    check(int(conversion["markers"]) == len(p.bp) and
          int(conversion["transversions"]) == p.tv.sum(), "Marker set")
    ov, diff = direct_counts(p)
    native = base/"read/Read_Results.tsv"
    seen, alerts = set(), set()
    for r in read(native):
        i, j = [int(x.removeprefix("P")) for x in r["PairIndividuals"].split(",")]
        check(0 <= i < j < size and (i, j) not in seen, "Unexpected READv2 pair")
        seen.add((i, j))
        if r["Rel"] in ("First Degree", "Second Degree", "Third Degree"):
            alerts.add((i, j))
        else:
            check(r["Rel"] in ("IdenticalTwins/SameIndividual", "Unrelated",
                               "Unrelated/Consistent with Third Degree"), "Unknown READv2 call")
        check(int(float(r["OverlapNSNPs"])) == ov[i, j], "Overlap differs")
        check(abs(float(r["Nonnormalized_P0"])*ov[i, j] - diff[i, j]) < 1e-6,
              "Mismatches differ")
    check(seen == set(zip(*np.where(np.triu(ov > 0, 1)))), "Missing READv2 pair")

    direct = base/"sweep/panel"
    records, draws = segment_reference(direct)
    counts = {}
    with np.load(direct/"measurements.npz") as d:
        check(np.array_equal(ov, d["overlap"][0]), "Exhaustive overlaps")
        check(list(d["names"]) == [r["master_id"] for r in p.rows], "Exhaustive IDs")
        i, j = np.where(np.triu(d["reason"] == 0, 1))
        check(np.array_equal(i, d["i"]) and np.array_equal(j, d["j"]) and len(i) == len(records),
              "Exhaustive pair inventory")
        first = read(base/"native/native.tsv")
        check([int(r["index"]) for r in first] == np.flatnonzero(d["trigger"]).tolist() and
              all(r["original"] == records[int(r["index"])]["original"] for r in first),
              "Native dispositions differ")
        matched = [k for k, pair in enumerate(zip(i, j)) if pair in alerts]
        for stage, expected in (("ordinary", np.flatnonzero(d["trigger"]).tolist()),
                                ("wide", np.flatnonzero(d["route"]).tolist()), ("follow", matched)):
            counts[stage] = check_route(base/stage, expected, len(p.bp), records, draws)
    timing = []
    for stage, path in (("prepare", base), ("convert", base/"read"), ("roundtrip", base/"read"),
                        ("read", base/"read"), ("ordinary", base/"ordinary"),
                        ("wide", base/"wide"), ("sweep", base/"sweep"),
                        ("native", base/"native"), ("follow", base/"follow")):
        t = one(path/f"{stage}.time.tsv")
        check(t["stage"] == stage and t["exit_code"] == "0", "Unsuccessful run")
        timing.append(dict(people=size, **t))
    summary = dict(**ready, **conversion, possible=size*(size-1)//2, read_pairs=len(seen),
                   **counts, read_referrals=len(alerts), sweep=len(records), joint=len(draws),
                   read_sha256=digest(native), sweep_sha256=digest(direct/"measures.tsv"))
    return summary, timing


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("snp", type=Path)
    cli.add_argument("sizes", type=int, nargs="+", choices=(64, 128, 256))
    args = cli.parse_args()
    summaries, times = [], []
    for n in args.sizes:
        result, timing = audit(args.work/f"n{n}", n, args.snp)
        summaries.append(result)
        times.extend(timing)
        print(f"Verified {n} people, {result['read_pairs']} READv2 rows, "
              f"{result['sweep']} exhaustive segment checks")
    write(args.work/"calibration_panels.tsv", summaries)
    write(args.work/"calibration_times.tsv", times)
