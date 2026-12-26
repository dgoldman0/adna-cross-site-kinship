#!/usr/bin/env python3
"""Standalone Phase 1 verification suite for Study 66 (`66_historical_metadata_and_pedigrees`)."""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FORBIDDEN_PATHS = ("/media/projectspace/dna-analysis", "/media/projectspace/jewish-genetics")


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    assert p.is_file(), f"Missing output: {p}"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows, f"Empty TSV: {p}"
    return rows


def main() -> int:
    # 1. Zero hardcoded private paths in committed files
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_PATHS:
            assert bad not in txt, f"Forbidden private path {bad!r} in {p}"

    # 2. Unified profiles & coverage
    profs = read_tsv("unified_historical_profiles.tsv")
    assert len(profs) == 13713, f"Expected 13713 canonical profiles, got {len(profs)}"
    assert len({r["genetic_id"] for r in profs}) == 13713
    cov = read_tsv("profile_field_coverage.tsv")
    assert len(cov) == 41
    assert sum(int(r["n_people"]) for r in cov) == 13713

    # 3. Parent-child metadata audit & compute queue invariants
    aud = read_tsv("parent_child_metadata_audit.tsv")
    assert len(aud) == 452
    buckets = Counter(r["audit_bucket"] for r in aud)
    assert buckets["BLOCKED_HELD"] == 1
    assert buckets["UNIPARENTAL_CONFLICT_REVIEW"] == 3
    assert buckets["SELF_CONTRADICTORY_REVIEW"] == 2
    assert buckets["REVERSED_AADR_ORDER_CANDIDATE"] == 47
    # Every reversed-order testable mother-son pair must be mt-compatible (0 conflicts)
    rev = [r for r in aud if r["audit_bucket"] == "REVERSED_AADR_ORDER_CANDIDATE"]
    assert all(not r["mt_compat"].startswith("conflict") for r in rev)
    assert all(not r["y_compat"].startswith("conflict") for r in rev)

    queue = read_tsv("compute_queue_first_degree.tsv")
    assert len(queue) == 433
    assert all(r["audit_bucket"] not in ("BLOCKED_HELD", "ALREADY_DIRECTED_CLEAN") for r in queue)

    # 4. Flagship components & out-of-network historical AADR
    comps = read_tsv("top_components_dossier_queue.tsv")
    assert len(comps) == 104
    assert int(comps[0]["n_people"]) == 275

    oon = read_tsv("out_of_network_historical_aadr.tsv")
    assert len(oon) == 871
    o_stat = Counter(r["intake_status"] for r in oon)
    assert o_stat["unscreened_historical_candidate"] == 685
    assert o_stat["duplicate_master_id_already_in_network"] == 186

    print(
        "Study 66 Phase 1 verification PASSED "
        f"({len(profs)} unified profiles, {len(aud)} parent-child pairs audited, "
        f"{len(queue)} queued for Phase 2 compute, {len(comps)} flagship components, "
        f"{o_stat['unscreened_historical_candidate']} unscreened historical AADR candidates)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
