"""Check the Study 6 design and compact calibration records without genotype access."""

import csv
import hashlib
import io
from pathlib import Path
import re
from pilot_costs import PATHS, RANK_PATHS, check_times

HERE = Path(__file__).resolve().parent
TEMPLATES = {
    "freeze": (
        "lock_id artifact_id role public_source_or_revision version bytes sha256 "
        "access_group frozen_utc"
    ),
    "attempts": (
        "attempt_id condition arm replicate runtime_id context_id model_snapshot "
        "settings_id permissions_id input_lock start_utc finish_utc wall_seconds "
        "cpu_seconds peak_ram_mib peak_disk_mib tool_calls status first_divergence "
        "outputs_sha256"
    ),
    "resources": (
        "attempt_id panel roster_sha256 calls_sha256 path round stage status host_lock "
        "cache_state workers people markers possible_pairs scored_pairs withheld_pairs "
        "referrals segment_pairs wall_seconds cpu_seconds peak_ram_mib peak_scratch_mib "
        "retained_bytes transfer_bytes"
    ),
    "effort": (
        "attempt_id stage actor action_id scope_id intervention_kind active_seconds "
        "wait_seconds tool_calls cost currency"
    ),
    "actions": (
        "attempt_id event_index time_utc actor rule_id scope_id observed_action "
        "evidence_id parameters_id input_sha256 output_sha256 stated_reason "
        "independent_class affected_people affected_pairs"
    ),
    "pairs": (
        "attempt_id panel pair_key method route eligible status reason native_call "
        "native_score shared_markers shared_transversions joint window priority_votes "
        "matched_votes peer_count background_rank selected review_rank"
    ),
    "review": (
        "attempt_id pair_key rank evidence_id reason locked_utc"
    ),
    "labels": (
        "panel pair_key label_kind degree source_id source_entry method_used conflict "
        "identity_status sealed_utc"
    ),
    "trace": (
        "study revision pair_key stage rule_at_time actor evidence_id decision "
        "first_new_dependency later_rule_id evidence_status"
    ),
}


def table(relative, header):
    with (HERE / relative).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        columns = header.split()
        if next(reader, None) != columns:
            raise ValueError(f"Unexpected header in {relative}")
        rows = []
        for index, row in enumerate(reader, 2):
            if len(row) != len(columns) or any(not cell.strip() for cell in row):
                raise ValueError(f"Bad record in {relative} on line {index}")
            rows.append(tuple(row))
        return rows


def roster_digest(rows, size):
    def key(i):
        person = rows[i]["master_id"]
        return hashlib.sha256(("study6-scale-v1|" + person).encode()).digest(), person
    selected = sorted(sorted(range(len(rows)), key=key)[:size])
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=["master_id", "genetic_id", "role", "damage"],
                            delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows[i] for i in selected)
    return hashlib.sha256(out.getvalue().encode()).hexdigest()


def calibration(inputs):
    for name, expected in (
        ("calibration_panels.tsv", "1d3f05a8027383be521ca3b2eb0d8d0e96f5a99c2802d5bb66b38b434c880641"),
        ("calibration_times.tsv", "b1c580f09c6f8bde8e71a5e04547debcceae97195a7967cfc4adfc939b20575c"),
        ("plink_panels.tsv", "448ff39eb8db50a3fa8d641228ed3a3f6f3ebb4030341600f09ee3ee44d6e1e8"),
        ("plink_times.tsv", "d71a4c3ebc277d738d619f5c436c4c8eef1514b090121d26f0130cb405d0d912"),
    ):
        if hashlib.sha256((HERE/"outputs"/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Artifact differs from the audited compute-host copy: {name}")
    with (HERE/"../05_americas/continent/outputs/people.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    archives = table("../05_americas/continent/outputs/panels.tsv",
                     "panel input_id size_bytes sha256")
    if (len(rows) != 1223 or roster_digest(rows, 1223) != inputs[7][3] or
            [(x[0], x[2], x[3]) for x in inputs[7:9]] != [x[1:] for x in archives[:2]]):
        raise ValueError("Study 5 parent cohort has changed")
    header = ("people repeated_positions masked_hets roster_sha256 packed_sha256 markers "
              "transversions calls_sha256 bim_sha256 fam_sha256 possible read_pairs ordinary "
              "wide follow read_referrals sweep joint read_sha256 sweep_sha256")
    panels = table("outputs/calibration_panels.tsv", header)
    if [r[0] for r in panels] != ["128", "256"]:
        raise ValueError("Unexpected pilot sizes")
    for rec in panels:
        r = dict(zip(header.split(), rec))
        n = int(r["people"])
        if r["roster_sha256"] != roster_digest(rows, n):
            raise ValueError("Pilot roster differs from registered hash order")
        if any(not re.fullmatch("[0-9a-f]{64}", v) for k, v in r.items() if k.endswith("sha256")):
            raise ValueError("Malformed digest")
        if not (0 < int(r["transversions"]) <= int(r["markers"]) and
                0 <= int(r["ordinary"]) <= int(r["wide"]) <= int(r["sweep"]) <=
                int(r["read_pairs"]) == int(r["possible"]) == n*(n-1)//2 and
                0 <= int(r["follow"]) <= min(int(r["read_referrals"]), int(r["sweep"])) and
                int(r["read_referrals"]) <= int(r["possible"]) and
                0 <= int(r["joint"]) <= int(r["sweep"])):
            raise ValueError("Invalid pilot accounting")
    original = [dict(zip(header.split(), rec)) for rec in panels]
    plink_calibration(original, inputs[-1][3])
    for name, stages in (
        ("calibration", "prepare convert roundtrip read ordinary wide sweep native follow"),
        ("plink", "prepare plink_convert plink_check plink_distance adaptive_top plink_top "
                  "adaptive_top_stable plink_top_stable"),
    ):
        times = table(f"outputs/{name}_times.tsv",
                      "people stage utc exit_code wall_s cpu_s peak_group_bytes largest_process_kib")
        expected = sorted((p[0], s) for p in panels for s in stages.split())
        if sorted(row[:2] for row in times) != expected:
            raise ValueError(f"Missing or repeated {name} stage")
        check_times(times)


def plink_calibration(original, binary):
    header = ("people roster_sha256 calls_sha256 markers possible distances eligible slots both "
              "stable_both adaptive_stable plink_stable plink_sha256 options_sha256 "
              "matrix_sha256 sweep_sha256")
    panels = table("outputs/plink_panels.tsv", header)
    options = hashlib.sha256((HERE/"plink.args").read_bytes()).hexdigest()
    for ref, row in zip(original, panels, strict=True):
        r = dict(zip(header.split(), row))
        shared = "people roster_sha256 calls_sha256 markers possible sweep_sha256".split()
        if (any(r[k] != ref[k] for k in shared) or r["eligible"] != ref["sweep"] or
                r["distances"] != ref["read_pairs"] or r["plink_sha256"] != binary or
                r["options_sha256"] != options or not re.fullmatch("[0-9a-f]{64}", r["matrix_sha256"])):
            raise ValueError("PLINK measurements differ from the pilot inputs or specification")
        slots, both, stable, adaptive, plink = (
            int(r[k]) for k in ("slots", "both", "stable_both", "adaptive_stable", "plink_stable")
        )
        if not (slots == min(25, (int(r["eligible"]) + 99) // 100) and
                0 <= stable <= both <= slots and 2*slots-both <= int(r["eligible"]) and
                0 <= adaptive-stable <= slots-both and 0 <= plink-stable <= slots-both and
                adaptive+plink-stable <= int(ref["joint"])):
            raise ValueError("Invalid shortlist capacity, intersection or stable-pair count")


def main():
    header = "input_id public_source_accession size_bytes sha256"
    expected = table("../05_americas/continent/outputs/inputs.tsv", header)[:7]
    inputs = table("outputs/inputs.tsv", header)
    if len(expected) != 7 or inputs[:7] != expected or len(inputs) != 12:
        raise ValueError("Expected public archive records differ from Study 5")
    if inputs[-1] != ("plink1.9", "Ubuntu noble amd64 plink1.9 1.90~b7.2-231211-1 executable",
                      "2027016", "0105040613b5e2d89f634e415b935a7221a1cfb1a6069c119cc06f1282bd9253"):
        raise ValueError("PLINK build changed")
    if (HERE/"plink.args").read_text().split() != (
            "--bfile calls --distance square bin 1-ibs flat-missing "
            "--threads 15 --memory 4096 --out pairs").split():
        raise ValueError("PLINK measurement options changed")

    conditions = table(
        "environments.tsv",
        "condition runtime context reference_runs procedure_attempts review_attempts",
    )
    if conditions != [
        ("baseline", "pinned", "manual", "2", "3", "3"),
        ("context", "pinned", "manual_and_examples", "0", "3", "3"),
        ("runtime", "alternate", "manual", "2", "3", "0"),
    ]:
        raise ValueError("Environment or attempt plan changed")

    panels = table(
        "simulation.tsv",
        "panel ceu_families yri_families ceu_singletons yri_singletons "
        "people_at_0.10x people_at_0.50x replicate_first replicate_last",
    )
    planned = [
        (f"{group}_{level}", *counts.split(), low, high, "1", "20")
        for group, counts in (
            ("one", "8 0 48 0"),
            ("balanced", "4 4 24 24"),
            ("sparse", "7 1 42 6"),
        )
        for level, low, high in (("mixed", "28", "84"), ("uniform", "0", "112"))
    ]
    if panels != planned:
        raise ValueError("Simulation composition or pairing changed")

    sizes = table("scaling.tsv", "people possible_pairs rounds")
    if sizes != [
        (str(n), str(n * (n - 1) // 2), "3") for n in (128, 256, 512, 1024, 1223)
    ]:
        raise ValueError("Unexpected scaling panels, pair counts or timing rounds")

    rules = table("rules.tsv", "rule_id stage required_action preserve stop_if")
    stages = "inputs roster panels markers detection segments routes background review seal"
    if [r[:2] for r in rules] != [
        (f"R{i:02d}", name) for i, name in enumerate(stages.split(), 1)
    ]:
        raise ValueError("Unexpected rule order or missing stage")

    contrasts = table("comparisons.tsv", "contrast left right population endpoint")
    names = ("detector rank plink_rank ordinary transfer same_check same_budget plink_budget widen bypass "
             "background refit reach combine repeatability adherence context judgment")
    timing = [
        ("native_cost", "adaptive_flag", "read_native", "scaling", "throughput_and_cost"),
        ("pipeline_cost", "adaptive_trigger_stable", "read_native_stable",
         "scaling", "throughput_and_cost"),
        ("rank_cost", "adaptive_top", "plink_top", "scaling", "throughput_and_cost"),
        ("rank_segment_cost", "adaptive_top_stable", "plink_top_stable",
         "scaling", "throughput_and_cost"),
        ("wider_cost", "adaptive_trigger_stable", "adaptive_wide_stable",
         "scaling", "incremental_recovery"),
        ("direct_cost", "adaptive_wide_stable", "direct_stable",
         "scaling", "incremental_recovery"),
        ("review_cost", "fixed_list", "reviewer_list", "pooled_public", "interventions_and_time"),
    ]
    original = contrasts[:-len(timing)]
    if [r[0] for r in original] != names.split() or any(r[1] == r[2] for r in original):
        raise ValueError("Missing, reordered or degenerate comparison")
    if contrasts[-len(timing):] != timing:
        raise ValueError("Efficiency comparisons differ from the registered paths")
    if [r for r in original if r[0].startswith("plink_")] != [
        ("plink_rank", "adaptive_top", "plink_top", "common_plink", "selected"),
        ("plink_budget", "adaptive_top_stable", "plink_top_stable", "common_plink", "retained"),
    ]:
        raise ValueError("PLINK must use the same eligible set at both endpoints")
    paths = {p for _, left, right, panel, _ in timing if panel == "scaling" for p in (left, right)}
    if paths != set(PATHS) | {name for name in RANK_PATHS if "_top" in name} or len(paths) != 10:
        raise ValueError("Timed comparisons do not cover the ten registered paths")
    for stage in ("plink_top", "plink_top_stable"):
        if RANK_PATHS[stage] != ("plink_convert", "plink_distance", stage):
            raise ValueError("Incomplete accounting for PLINK")

    for name, fields in TEMPLATES.items():
        if table(f"templates/{name}.tsv", fields):
            raise ValueError(f"Keep observations outside the {name} template")
    calibration(inputs)
    from recovery.verify import verify as check_recovery
    check_recovery()
    print("Verified the study plan, both calibrations, matched inputs, shortlist counts and timings.")


if __name__ == "__main__":
    main()
