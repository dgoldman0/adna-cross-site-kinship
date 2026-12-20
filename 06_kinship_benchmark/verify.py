"""Offline Study 6 design checks only. No genotype, software or benchmark access."""

import csv
from pathlib import Path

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


def main():
    header = "input_id public_source_accession size_bytes sha256"
    expected = table("../05_americas/continent/outputs/inputs.tsv", header)[:4]
    inputs = table("outputs/inputs.tsv", header)
    if len(expected) != 4 or inputs[:4] != expected:
        raise ValueError("Expected public archive records differ from Study 5")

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
    names = ("detector rank ordinary transfer same_check same_budget widen bypass "
             "background refit reach combine repeatability adherence context judgment")
    timing = [
        ("native_cost", "adaptive_flag", "read_native", "scaling", "throughput_and_cost"),
        ("pipeline_cost", "adaptive_trigger_stable", "read_native_stable",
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

    for name, fields in TEMPLATES.items():
        if table(f"templates/{name}.tsv", fields):
            raise ValueError(f"Keep observations outside the {name} template")
    print("Study 6 plan only. No source data, results or agent behavior verified.")


if __name__ == "__main__":
    main()
