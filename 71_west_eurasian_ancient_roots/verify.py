#!/usr/bin/env python3
"""Standalone offline regression & hygiene verifier for Study 71 (West Eurasian Ancient Roots)."""
from __future__ import annotations

import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
P1_OUT = ROOT / "01_anatolia_levant_early_neolithic" / "outputs"
P2_OUT = ROOT / "02_europe_paleo_meso" / "outputs"
S2_OUT = ROOT / "03_stage2_verification" / "outputs"


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    builder = Path("/media/projectspace/genetic-network-discovery")
    if not builder.is_dir():
        builder = REPO.parent / "genetic-network-discovery"
    require(builder.is_dir(), f"Missing companion genetic-network-discovery checkout at {builder}")

    # 1. Verify both standalone surface panels
    verifier = REPO / "64_global_coverage_expansion" / "common" / "verify_surface_panel.py"
    subprocess.run([sys.executable, str(verifier), "--out", str(P1_OUT), "--builder", str(builder)], check=True)
    subprocess.run([sys.executable, str(verifier), "--out", str(P2_OUT), "--builder", str(builder), "--base-trees", str(P1_OUT / "trees.tsv")], check=True)

    # 2. Verify disjoint focal rosters & zero archaic hominins
    p1_focal = {r["genetic_id"]: r for r in read_tsv(P1_OUT / "people.tsv") if r["group"] == "focal"}
    p2_focal = {r["genetic_id"]: r for r in read_tsv(P2_OUT / "people.tsv") if r["group"] == "focal"}
    require(len(p1_focal) == 183, f"Expected 183 P1 focal people, got {len(p1_focal)}")
    require(len(p2_focal) == 337, f"Expected 337 P2 focal people, got {len(p2_focal)}")
    require(not (set(p1_focal) & set(p2_focal)), "Overlap between Panel 1 and Panel 2 focal IDs")
    for gid, r in {**p1_focal, **p2_focal}.items():
        require(int(r["mean_ce"]) > -48050, f"Archaic-age individual leaked into focal roster: {gid}")
        # Verify no >12 ka link in surface panel.jsonl
    for p_out, focal_map in ((P1_OUT, p1_focal), (P2_OUT, p2_focal)):
        for line in (p_out / "panel.jsonl").read_text(encoding="utf-8").splitlines():
            obj = json.loads(line)
            if obj["kind"] == "link":
                require(int(focal_map[obj["a"]]["mean_ce"]) >= -10050 and int(focal_map[obj["b"]]["mean_ce"]) >= -10050,
                        f"Surface panel contains >12 ka link: {obj}")

    # 3. Verify Stage-2 disposition table and evidence_layer.jsonl
    for fn in ("final_disposition.tsv", "local_sensitivity_summary.tsv", "local_sensitivity_tracts.tsv", "evidence_layer.jsonl", "inputs.tsv"):
        require((S2_OUT / fn).is_file(), f"Missing Stage-2 output: {S2_OUT / fn}")
    disp = read_tsv(S2_OUT / "final_disposition.tsv")
    require(len(disp) == 121, f"Expected 121 Stage-2 evaluated pairs, got {len(disp)}")
    promoted = [r for r in disp if r["disposition"] == "promoted_evidence_layer"]
    require(len(promoted) == 13, f"Expected 13 promoted pairs, got {len(promoted)}")

    ev_recs = [json.loads(line) for line in (S2_OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    hdr = ev_recs[0]
    require(hdr["kind"] == "evidence_layer" and hdr["schema"] == 1 and hdr["build"] == "GRCh37" and hdr["map_id"] == "grch37_1240k_std",
            f"Bad evidence_layer header: {hdr}")
    pchecks = [r for r in ev_recs if r["kind"] == "person_check"]
    links = [r for r in ev_recs if r["kind"] == "link"]
    arms = [r for r in ev_recs if r["kind"] == "arm"]
    require(len(pchecks) == 23, f"Expected 23 person_check records, got {len(pchecks)}")
    require(len(arms) == 13, f"Expected 13 arms, got {len(arms)}")
    require(len(links) == 99, f"Expected 99 measured zero-null tracts, got {len(links)}")
    pcheck_ids = {r["id"] for r in pchecks}
    for lk in links:
        require(lk["a"] in pcheck_ids and lk["b"] in pcheck_ids, f"Link endpoint missing person_check: {lk}")
        span = lk["span"]
        require(float(span[4]) - float(span[3]) >= 12.0 - 1e-6, f"Link shorter than 12 cM: {lk}")

    # Verify inputs.tsv digests on Stage-2 outputs
    for r in read_tsv(S2_OUT / "inputs.tsv"):
        iid = r["input_id"]
        target = {
            "local_sensitivity_summary.tsv": S2_OUT / "local_sensitivity_summary.tsv",
            "local_sensitivity_tracts.tsv": S2_OUT / "local_sensitivity_tracts.tsv",
            "final_disposition.tsv": S2_OUT / "final_disposition.tsv",
            "anatolia_levant_early_neolithic_panel.jsonl": P1_OUT / "panel.jsonl",
            "europe_paleo_meso_panel.jsonl": P2_OUT / "panel.jsonl",
        }.get(iid)
        if target is not None:
            require(file_sha256(target) == r["sha256"], f"SHA-256 mismatch for {iid}")

    # 4. Verify figures exist and no private paths leaked into committed files
    require((ROOT / "figures" / "study71_west_eurasian_roots_summary.png").is_file(), "Missing summary PNG")
    require((ROOT / "figures" / "study71_west_eurasian_roots_summary.pdf").is_file(), "Missing summary PDF")

    private_re = re.compile(r"/media/projectspace/(?:dna-analysis|jewish-genetics)")
    for p in ROOT.rglob("*"):
        if "work" in p.parts or "__pycache__" in p.parts or not p.is_file():
            continue
        if p.suffix in (".py", ".md", ".json", ".tsv", ".jsonl"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            require(not private_re.search(txt), f"Hardcoded private path found in {p}")

    print(
        f"ALL STUDY 71 CHECKS PASSED: P1=183 (5 surface links), P2=337 (11 surface links), "
        f"Stage-2 evidence_layer=13 pairs / 99 zero-null >=12 cM tracts (121 evaluated), "
        f"trees=7006->7031, figures OK, zero private paths."
    )


if __name__ == "__main__":
    main()
