#!/usr/bin/env python3
"""Standalone offline verification suite for Study 60 (60_pontic_volga_steppe_ba)."""
from __future__ import annotations

import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

REQUIRED_OUTPUTS = [
    "inputs.tsv",
    "excluded.tsv",
    "people.tsv",
    "identity.tsv",
    "duplicate_clusters.tsv",
    "aadr_family_edges.tsv",
    "main_fit.tsv",
    "tv_only_fit.tsv",
    "within_site_baselines.tsv",
    "main_leads.tsv",
    "main_windows.tsv",
    "tv_only_leads.tsv",
    "tv_only_windows.tsv",
    "stage2_audit.tsv",
    "stage2_tracts.tsv",
    "trios.tsv",
    "clusters.tsv",
    "panel_summary.tsv",
    "panel.jsonl",
    "evidence.jsonl",
    "trees.tsv",
]

FORBIDDEN_SUBSTRINGS = (
    "/".join(("", "media", "projectspace", "dna-analysis")),
    "/".join(("", "media", "projectspace", "jewish-genetics")),
    "/".join(("", "home", "kir", "")),
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def encode_canonical(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def main() -> int:
    errors: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            errors.append(msg)

    for fn in REQUIRED_OUTPUTS:
        p = OUT / fn
        check(p.is_file() and p.stat().st_size > 0, f"Missing or empty output: {fn}")
    for fn in ("study60_pontic_volga_steppe_ba.png", "study60_pontic_volga_steppe_ba.pdf"):
        p = FIG / fn
        check(p.is_file() and p.stat().st_size > 10_000, f"Missing or tiny figure: {fn}")
    for fn in ("DESIGN.md", "README.md", "prepare_cohort.py", "pack_bundle.py", "run_regional_screen.py", "build_panel.py", "make_figure.py"):
        check((HERE / fn).is_file(), f"Missing study file: {fn}")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1

    sm = read_tsv(OUT / "panel_summary.tsv")[0]
    people = read_tsv(OUT / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    dups = [r for r in people if r["group"] == "duplicate_within_pkg"]
    excl = read_tsv(OUT / "excluded.tsv")
    id_rows = read_tsv(OUT / "identity.tsv")
    dup_cl = read_tsv(OUT / "duplicate_clusters.tsv")

    check(len(people) == 819 and len(focal) == 813 and len(dups) == 6, f"People split mismatch: {len(people)}/{len(focal)}/{len(dups)}")
    check(len(excl) == 393, f"Expected 393 excluded rows (387 pre-dup + 6 dup), got {len(excl)}")
    check(len(dup_cl) == 6 and len(id_rows) == 7, f"Expected 6 dup clusters and 7 identity rows (incl. 1 audited sparse_hold), got {len(dup_cl)}/{len(id_rows)}")
    check(int(sm["cross_panel_duplicates"]) == 0 and int(sm["cross_panel_bridges"]) == 0, "Expected 0 cross-panel dups/bridges")
    for r in focal:
        check(int(r["early"]) <= int(r["late"]), f"Inverted calendar bounds on {r['genetic_id']}")
        check(int(r["snps_1240k"]) >= 20000, f"Focal profile below 20k SNPs: {r['genetic_id']}")
        check(-10000 <= int(r["mean_ce"]) < -800, f"Focal mean_ce out of [-10000, -800): {r['genetic_id']} ({r['mean_ce']})")
        check(0.0 <= float(r["lon"]) < 60.0, f"Focal lon out of [0, 60): {r['genetic_id']} ({r['lon']})")

    ws = read_tsv(OUT / "within_site_baselines.tsv")
    check(len(ws) >= 35, f"Unexpectedly few sites in within_site_baselines.tsv: {len(ws)}")

    panel_recs = [json.loads(line) for line in (OUT / "panel.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    panel_digest = sha256("".join(encode_canonical(r) + "\n" for r in panel_recs).encode("utf-8")).hexdigest()
    check(panel_digest == sm["panel_digest"], "panel.jsonl digest mismatch vs panel_summary.tsv")
    hdr = panel_recs[0]
    check(hdr.get("kind") == "panel" and hdr.get("schema") == 1 and hdr.get("build") == "GRCh37" and hdr.get("min_cm") == "4",
          f"Invalid panel header: {hdr}")
    check(hdr.get("inputs") == file_sha256(OUT / "inputs.tsv"), "panel header inputs SHA-256 mismatch")
    check(hdr.get("measurements") == file_sha256(OUT / "main_leads.tsv"), "panel header measurements SHA-256 mismatch")

    p_people = [r for r in panel_recs[1:] if r.get("kind") == "person"]
    p_links = [r for r in panel_recs[1:] if r.get("kind") == "link"]
    exp_links = int(sm["panel_links_total"])
    check(len(p_people) == 813 and len(p_links) == exp_links == 137, f"Unexpected panel counts: people={len(p_people)}, links={len(p_links)}")
    p_ids = {r["id"] for r in p_people}
    check(len(p_ids) == 813 and p_ids == {r["genetic_id"] for r in focal}, "panel.jsonl ID set mismatch")

    link_pairs = set()
    for lk in p_links:
        check({lk["a"], lk["b"]} <= p_ids and lk["a"] != lk["b"], f"Invalid link endpoints: {lk}")
        c, sbp, ebp, scm, ecm = lk["span"]
        check(1 <= int(c) <= 22 and int(sbp) < int(ebp) and Decimal(str(ecm)) - Decimal(str(scm)) >= Decimal("12"), f"Invalid panel span: {lk}")
        link_pairs.add(tuple(sorted((lk["a"], lk["b"]))))
    check(len(link_pairs) == 137, f"Expected 137 unique linked pairs, got {len(link_pairs)}")

    for req_pair in (
        ("I11840.AG", "I6728.SG"),
        ("I1450.AG", "I6728.SG"),
        ("I0357.AG", "I1450.AG"),
        ("I0243.AG", "I7671.AG"),
        ("I29558.TW", "I33868.TW"),
        ("NIK001.AG", "VOR003.SG"),
        ("VIN001.AG", "VS5001.AG"),
        ("ESY005.AG", "VS5001.AG"),
        ("I6107.SG", "I6301.AG.TW"),
        ("I29568.TW", "RISE552.SG"),
        ("NEO302.SG", "NEO305.SG"),
        ("I6408.SG", "I6737.SG"),
        ("I8448.AG", "MUR021.AG"),
        ("BOO003.AG", "BOO005.AG"),
    ):
        check(tuple(sorted(req_pair)) in link_pairs, f"Missing expected validated link: {req_pair}")
    for forbid_pair in (
        ("I11637.AG", "NEO687.SG"),
        ("I0357.AG", "I6728.SG"),
        ("I11840.AG", "I1450.AG"),
    ):
        check(tuple(sorted(forbid_pair)) not in link_pairs, f"Unexpectedly promoted pair: {forbid_pair}")

    ev_recs = [json.loads(line) for line in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    ev_births = [r for r in ev_recs if r.get("kind") == "birth"]
    ev_arms = [r for r in ev_recs if r.get("kind") == "arm"]
    check(len(ev_births) == 813 and len(ev_arms) == int(sm["evidence_arms_total"]),
          f"Unexpected evidence counts: births={len(ev_births)}, arms={len(ev_arms)}")
    check(all(r.get("release") == panel_digest for r in ev_recs), "evidence.jsonl release digest mismatch")
    check({r["person"] for r in ev_births} == p_ids, "evidence.jsonl birth IDs mismatch")
    arm_pairs = [tuple(sorted((r["a"], r["b"]))) for r in ev_arms]
    check(len(arm_pairs) == len(set(arm_pairs)), "Duplicate pair in evidence.jsonl arms")
    check(link_pairs <= set(arm_pairs), "panel.jsonl link missing matching evidence arm")

    trees = read_tsv(OUT / "trees.tsv")
    check(len(trees) == int(sm["trees_after"]) and int(sm["trees_after"]) >= int(sm["trees_before"]), "trees.tsv monotonic check failed")
    s2 = read_tsv(OUT / "stage2_audit.tsv")
    check(len(s2) == 87, f"Expected 87 Stage-2 audit rows, got {len(s2)}")
    check(all(r["verdict"] == "cross_panel_unrelated_0cm" for r in s2 if r["scope"] == "cross_panel"),
          "Expected all cross-panel Stage-2 targets to be unrelated 0 cM")
    trios = read_tsv(OUT / "trios.tsv")
    check(len(trios) == 20, f"Expected 20 trio rows, got {len(trios)}")

    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.jsonl")):
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_SUBSTRINGS:
            if bad in txt:
                check(False, f"Forbidden private path '{bad}' found in {p.name}")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1

    print(
        f"PASS: Study 60 verified offline — {len(p_people)} focal people, {len(p_links)} measured >=12 cM links "
        f"({sm['panel_links_cross_site']} cross-site), {len(ev_arms)} pedigree arms ({sm['evidence_arms_recorded']} recorded, "
        f"{sm['evidence_arms_lead']} lead), 0 cross-panel duplicates/bridges, 6 within-cohort duplicate clusters collapsed, "
        f"trees {sm['trees_before']} -> {sm['trees_after']}, digest={panel_digest[:12]}..."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
