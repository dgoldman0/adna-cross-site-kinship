"""Print stage combinations and illustrative capacity calculations from compact pilot records."""
import csv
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


def records(path):
    with (HERE / path).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    panels = records("outputs/calibration_panels.tsv")
    timing = {(int(r["people"]), r["stage"]): r for r in records("outputs/calibration_times.tsv")}
    print("people path wall_s cpu_s peak_group_GiB wall_including_subset_s")
    for r in panels:
        n = int(r["people"])
        for name, stages in PATHS.items():
            entries = [timing[n, s] for s in stages]
            wall = sum(float(t["wall_s"]) for t in entries)
            cpu = sum(float(t["cpu_s"]) for t in entries)
            peak = max(int(t["peak_group_bytes"]) for t in entries)
            total = wall + float(timing[n, "prepare"]["wall_s"])
            print(n, name, f"{wall:.3f} {cpu:.3f} {peak/2**30:.3f} {total:.3f}")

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
