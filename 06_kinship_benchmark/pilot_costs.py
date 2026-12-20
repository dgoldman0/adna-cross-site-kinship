"""Print stage combinations and illustrative capacity calculations from compact pilot records."""
import csv
from datetime import datetime, timedelta
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PATHS = {
    "adaptive_flag": ("native",),
    "read_native": ("convert", "read"),
    "adaptive_trigger_stable": ("ordinary",),
    "adaptive_wide_stable": ("wide",),
    "direct_stable": ("sweep",),
    "read_native_stable": ("convert", "read", "follow"),
}
PLINK_STAGES = ("plink_convert", "plink_distance")
RANK_PATHS = {
    "plink_distance_only": ("plink_distance",),
    "plink_with_conversion": PLINK_STAGES,
    "adaptive_top": ("adaptive_top",),
    "plink_top": (*PLINK_STAGES, "plink_top"),
    "adaptive_top_stable": ("adaptive_top_stable",),
    "plink_top_stable": (*PLINK_STAGES, "plink_top_stable"),
}


def records(path):
    with (HERE / path).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_times(times):
    end = None
    for _, _, utc, status, wall, cpu, peak, rss in sorted(times, key=lambda r: r[2]):
        start = datetime.fromisoformat(utc)
        if (status != "0" or not 0 < float(wall) <= 1140 or
                not math.isfinite(float(cpu)) or float(cpu) <= 0 or
                not 0 < int(peak) <= 32*1024**3 or int(rss) <= 0):
            raise ValueError("Invalid timing or resource limit")
        if end and start < end - timedelta(seconds=1):
            raise ValueError("Overlapping stages")
        end = start + timedelta(seconds=float(wall))


def report(panels, timing, paths):
    print("people path wall_s cpu_s peak_group_GiB wall_including_subset_s")
    for r in panels:
        n = int(r["people"])
        for name, stages in paths.items():
            entries = [timing[n, s] for s in stages]
            wall = sum(float(t["wall_s"]) for t in entries)
            cpu = sum(float(t["cpu_s"]) for t in entries)
            peak = max(int(t["peak_group_bytes"]) for t in entries)
            total = wall + float(timing[n, "prepare"]["wall_s"])
            print(n, name, f"{wall:.3f} {cpu:.3f} {peak/2**30:.3f} {total:.3f}")


def main():
    panels = records("outputs/calibration_panels.tsv")
    timing = {(int(r["people"]), r["stage"]): r for r in records("outputs/calibration_times.tsv")}
    report(panels, timing, PATHS)

    # A capacity scenario for the unmodified READv2 process, without conversion.
    # Two READv2 calls per size and round in the prospective comparison.
    scales = records("scaling.tsv")
    p, q = (int(r["possible"]) for r in panels)
    m, k = (int(timing[n, "read"]["peak_group_bytes"]) for n in (128, 256))
    print("Unmeasured sizes are projections. No allocations or benchmark calls.")
    print("people READv2_pair_evaluations projected_group_GiB")
    for r in scales:
        pairs = int(r["possible_pairs"])
        memory = m + (pairs-p)*(k-m)/(q-p)
        print(r["people"], 2*int(r["rounds"])*pairs, f"{memory/2**30:.2f}")
    for bound in (256, 512, 1223):
        pairs = sum(2*int(r["possible_pairs"])*int(r["rounds"]) for r in scales
                    if int(r["people"]) <= bound)
        estimates = [pairs*float(timing[int(r["people"]), "read"]["wall_s"]) /
                     int(r["possible"])/3600 for r in panels]
        print("READv2-only hours through", bound, "at each pilot rate:",
              *(f"{e:.2f}" for e in estimates))


if __name__ == "__main__":
    main()
