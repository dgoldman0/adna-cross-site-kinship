#!/usr/bin/env python3
"""Standalone offline verification suite for Study 56 (56_viking_scandinavia)."""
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
    "main_fit.tsv",
    "tv_only_fit.tsv",
    "within_site_baselines.tsv",
    "main_leads.tsv",
    "main_windows.tsv",
    "tv_only_leads.tsv",
    "tv_only_windows.tsv",
    "stage2_audit.tsv",
    "stage2_tracts.tsv",
    "clusters.tsv",
    "panel_summary.tsv",
    "panel.jsonl",
    "evidence.jsonl",
    "seam_evidence_layer.jsonl",
    "trees.tsv",
]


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

    # 1. Required files and figures
    for fn in REQUIRED_OUTPUTS:
        p = OUT / fn
        check(p.is_file() and p.stat().st_size > 0, f"Missing or empty output: {fn}")
    for fn in ("study56_viking_scandinavia.png", "study56_viking_scandinavia.pdf"):
        p = FIG / fn
        check(p.is_file() and p.stat().st_size > 10_000, f"Missing or tiny figure: {fn}")
    for fn in ("DESIGN.md", "README.md", "prepare_cohort.py", "run_regional_screen.py", "build_panel.py", "make_figure.py"):
        check((HERE / fn).is_file(), f"Missing study file: {fn}")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1

    # 2. Summary, people, excluded, and duplicate guard consistency
    sm = read_tsv(OUT / "panel_summary.tsv")[0]
    people = read_tsv(OUT / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    dups = [r for r in people if r["group"] == "duplicate_within_pkg"]
    excl = read_tsv(OUT / "excluded.tsv")
    id_rows = read_tsv(OUT / "identity.tsv")
    dup_cl = read_tsv(OUT / "duplicate_clusters.tsv")

    check(len(people) == 579 and len(focal) == 575 and len(dups) == 4, f"People split mismatch: {len(people)}/{len(focal)}/{len(dups)}")
    check(len(excl) == 527, f"Expected 527 excluded rows (12+488+23+4), got {len(excl)}")
    check(len(focal) + len(excl) == 1102, "Focal + excluded must equal 1,102 Study 1 rows")
    check(len(id_rows) == 4 and len(dup_cl) == 4, f"Expected 4 duplicate holds/clusters, got {len(id_rows)}/{len(dup_cl)}")
    check(int(sm["cross_panel_duplicates"]) == 0, "Expected 0 cross-panel duplicates")
    for r in focal:
        check(int(r["early"]) <= int(r["late"]), f"Inverted calendar bounds on {r['genetic_id']}")
        check(int(r["snps_1240k"]) >= 20000, f"Focal profile below 20k SNPs: {r['genetic_id']}")

    # 3. Within-site baseline audit
    ws = read_tsv(OUT / "within_site_baselines.tsv")
    check(len(ws) == 30, f"Expected 30 sites >=5 focal in within_site_baselines.tsv, got {len(ws)}")
    santok = [r for r in ws if r["site"] == "Santok"]
    check(len(santok) == 1 and float(santok[0]["main_median_ratio_all"]) < 0.990 and float(santok[0]["main_median_ratio_tv"]) > 1.0,
          "Expected Santok all-SNP depression with TV rebound > 1.0")

    # 4. Portable panel.jsonl & evidence.jsonl round-trip and release digest binding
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
    check(len(p_people) == 575 and len(p_links) == 22, f"Unexpected panel counts: people={len(p_people)}, links={len(p_links)}")
    p_ids = {r["id"] for r in p_people}
    check(len(p_ids) == 575 and p_ids == {r["genetic_id"] for r in focal}, "panel.jsonl ID set mismatch vs focal people.tsv")
    link_pairs = set()
    for lk in p_links:
        check({lk["a"], lk["b"]} <= p_ids and lk["a"] != lk["b"], f"Invalid link endpoints: {lk}")
        c, sbp, ebp, scm, ecm = lk["span"]
        check(1 <= int(c) <= 22 and int(sbp) < int(ebp) and Decimal(str(ecm)) - Decimal(str(scm)) >= Decimal("12"), f"Invalid panel span: {lk}")
        link_pairs.add(tuple(sorted((lk["a"], lk["b"]))))
    check(len(link_pairs) == 22, "Expected 22 unique linked pairs in panel.jsonl")
    check(("VK342.SG", "VK517.SG") in link_pairs and ("VK342.SG", "VK527.SG") in link_pairs, "Missing Öland x Skomsta cross-site links")

    ev_recs = [json.loads(line) for line in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    ev_births = [r for r in ev_recs if r.get("kind") == "birth"]
    ev_arms = [r for r in ev_recs if r.get("kind") == "arm"]
    check(len(ev_births) == 575 and len(ev_arms) == 26, f"Unexpected evidence counts: births={len(ev_births)}, arms={len(ev_arms)}")
    check(all(r.get("release") == panel_digest for r in ev_recs), "evidence.jsonl release digest mismatch")
    check({r["person"] for r in ev_births} == p_ids, "evidence.jsonl birth IDs mismatch")

    # 5. Companion canonical-registry-v1 seam_evidence_layer.jsonl contract
    seam_recs = [json.loads(line) for line in (OUT / "seam_evidence_layer.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    shdr = seam_recs[0]
    check(
        shdr.get("kind") == "evidence_layer" and shdr.get("schema") == 1
        and shdr.get("build") == "GRCh37" and shdr.get("min_cm") == "4"
        and shdr.get("map_id") == "grch37_1240k_std",
        f"Invalid seam_evidence_layer header: {shdr}",
    )
    spchecks = [r for r in seam_recs[1:] if r.get("kind") == "person_check"]
    slinks = [r for r in seam_recs[1:] if r.get("kind") == "link"]
    sarms = [r for r in seam_recs[1:] if r.get("kind") == "arm"]
    check(len(spchecks) == 34 and len(slinks) == 10 and len(sarms) == 19,
          f"Unexpected seam layer counts: pc={len(spchecks)}, links={len(slinks)}, arms={len(sarms)}")
    s_checked = {r["id"] for r in spchecks}
    s_link_pairs = set()
    for lk in slinks:
        check({lk["a"], lk["b"]} <= s_checked, f"Seam link missing person_check: {lk}")
        c, sbp, ebp, scm, ecm = lk["span"]
        check(1 <= int(c) <= 22 and int(sbp) < int(ebp) and Decimal(str(ecm)) - Decimal(str(scm)) >= Decimal("12"), f"Invalid seam span: {lk}")
        s_link_pairs.add(tuple(sorted((lk["a"], lk["b"]))))
    check(s_link_pairs == {("VK144.SG", "VK279.SG"), ("VK153.SG", "VK156.SG"), ("VK20.SG", "wes056.SG")},
          f"Unexpected seam link pairs: {s_link_pairs}")
    s_holds = {tuple(sorted((r["a"], r["b"]))) for r in sarms if r.get("evidence") == "hold"}
    check(s_holds == {("PCA0333.SG", "PCA0386.SG")}, f"Expected mixture hold on PCA0333.SG x PCA0386.SG, got {s_holds}")
    check(not (s_holds & s_link_pairs), "Seam link crosses a held pair")

    # 6. Monotonic trees.tsv check
    trees = read_tsv(OUT / "trees.tsv")
    check(len(trees) == 6064, f"Expected 6,064 nodes in trees.tsv, got {len(trees)}")
    check(len({(r["system"], r["branch"]) for r in trees}) == len(trees), "Duplicate nodes in trees.tsv")

    # 7. Public-data boundary check: zero private paths leaked
    banned = (
        "/media/" + "projectspace/" + "dna-analysis",
        "/media/" + "projectspace/" + "jewish-genetics",
        "/home/" + "kir/",
    )
    for p in list(HERE.glob("*.md")) + list(HERE.glob("*.py")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.jsonl")):
        txt = p.read_text(encoding="utf-8")
        for b in banned:
            check(b not in txt, f"Private path {b!r} found in {p.name}")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1

    print(
        f"PASS: Study 56 verified (people=575, dup_holds=4, xpanel_dup=0, panel_links=22, "
        f"panel_arms=26, seam_layer=34pc/10segs(3pairs)/19arms(1hold), trees=6064, digest={panel_digest[:12]})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
