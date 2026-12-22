#!/usr/bin/env python3
"""
Standalone offline verifier for Study 15 (15_eurasian_steppe: Xiongnu Mongolia
and Iron Age Kazakhstan). Checks committed inputs, cohort counts, identity holds,
control recovery across all 6 fits, scoped distant-kinship and nearest-ancestry
targeted audits, unordered 152-history trios, lineage tables, extended trees.tsv,
and registry-compatible panel.jsonl / evidence.jsonl files without needing AADR
genotype files on disk.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from schedule_replay import check_export


SUBSTUDIES = ("xiongnu_mongolia", "iron_age_kazakhstan")
EXPECTED_ARM_KEYS = {
    "a", "b", "copy", "detection", "evidence", "kind", "markers", "parent", "release", "source"
}
VALID_ARM_EVIDENCE = {"recorded", "hold", "parent_child", "lead", "screen_segment"}


def req(cond, msg):
    if not cond:
        raise AssertionError(msg)


def read_tsv(path):
    req(path.exists(), f"Missing file: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_panel_and_evidence(sub_dir, expected_people, expected_links, expected_arms, builder):
    out = sub_dir / "outputs"
    p_path = out / "panel.jsonl"
    e_path = out / "evidence.jsonl"
    req(p_path.exists() and e_path.exists(), f"Missing panel/evidence in {sub_dir.name}")

    p_rows = [json.loads(line) for line in p_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    header = p_rows[0]
    req(header["kind"] == "panel", "First row must be panel header")
    req(header["schema"] == 1, "Panel schema must be 1")
    req(header["min_cm"] == "4", "Panel min_cm must be '4'")
    req(header["build"] == "GRCh37", "Panel build must be GRCh37")
    req(header["inputs"] == sha256(out / "inputs.tsv"), f"Panel inputs digest mismatch in {sub_dir.name}")
    req(header["measurements"] == sha256(out / "main_leads.tsv"), f"Panel measurements digest mismatch in {sub_dir.name}")

    people = [r for r in p_rows if r["kind"] == "person"]
    links = [r for r in p_rows if r["kind"] == "link"]
    req(len(people) == expected_people, f"{sub_dir.name} people={len(people)} != {expected_people}")
    req(len(links) == expected_links, f"{sub_dir.name} links={len(links)} != {expected_links}")
    pids = {r["id"] for r in people}
    for lk in links:
        req(lk["a"] in pids and lk["b"] in pids, f"Link endpoint missing in {sub_dir.name}")

    ev_rows = [json.loads(line) for line in e_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    req(len(births) == expected_people, f"{sub_dir.name} births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"{sub_dir.name} arms={len(arms)} != {expected_arms}")
    for b in births:
        req(b["person"] in pids, f"Unknown birth person {b['person']}")
        req(b["sex"] in {"M", "F", "?"}, f"Invalid sex {b['sex']} in {sub_dir.name}")
        req(int(b["early"]) <= int(b["late"]), f"Invalid birth bounds for {b['person']}")
    for a in arms:
        req(set(a.keys()) == EXPECTED_ARM_KEYS, f"Unexpected arm keys in {sub_dir.name}: {sorted(a.keys())}")
        req(a["detection"] is None, f"Arm detection must be null in {sub_dir.name}")
        req(a["evidence"] in VALID_ARM_EVIDENCE, f"Invalid arm evidence {a['evidence']}")
        req(a["a"] in pids and a["b"] in pids, f"Unknown arm endpoint in {sub_dir.name}")

    if builder is not None:
        sys.path.insert(0, str(builder.resolve()))
        from genetic_network.model import Panel
        panel = Panel.read(p_path)
        req(len(panel.people) == expected_people, f"Panel.read count mismatch in {sub_dir.name}")
        for r in ev_rows:
            req(r["release"] == panel.digest, f"Evidence release digest mismatch in {sub_dir.name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional genetic-network-discovery checkout")
    args = ap.parse_args()

    # 1. Global summary across all 6 fits
    summary = read_tsv(HERE / "outputs/summary.tsv")
    req(len(summary) == 6, f"Expected 6 fit rows in summary.tsv, got {len(summary)}")
    by_key = {(r["substudy"], r["fit"]): r for r in summary}

    # Substudy 15A: Xiongnu Mongolia
    req(int(by_key[("xiongnu_mongolia", "main")]["focal_people"]) == 77, "15A focal_people != 77")
    req(int(by_key[("xiongnu_mongolia", "main")]["focal_controls_triggered"]) == 10, "15A main controls != 10")
    req(int(by_key[("xiongnu_mongolia", "wider")]["focal_controls_triggered"]) == 10, "15A wider controls != 10")
    req(int(by_key[("xiongnu_mongolia", "external")]["focal_controls_triggered"]) == 10, "15A external controls != 10")
    req(int(by_key[("xiongnu_mongolia", "main")]["focal_triggered"]) == 12, "15A main triggers != 12")
    req(int(by_key[("xiongnu_mongolia", "main")]["focal_cross_site"]) == 3, "15A main cross-site != 3")

    # Substudy 15B: Iron Age Kazakhstan
    req(int(by_key[("iron_age_kazakhstan", "main")]["focal_people"]) == 86, "15B focal_people != 86")
    req(int(by_key[("iron_age_kazakhstan", "main")]["focal_controls_triggered"]) == 14, "15B main controls != 14")
    req(int(by_key[("iron_age_kazakhstan", "external")]["focal_controls_triggered"]) == 14, "15B external controls != 14")
    req(int(by_key[("iron_age_kazakhstan", "core_800_300")]["focal_controls_triggered"]) == 11, "15B core controls != 11")
    req(int(by_key[("iron_age_kazakhstan", "main")]["focal_triggered"]) == 15, "15B main triggers != 15")

    # 2. Check both substudies' inputs, identity holds, leads, trios, lineages, and panels
    for sub, n_focal, n_links, n_arms in (
        ("xiongnu_mongolia", 77, 11, 12),
        ("iron_age_kazakhstan", 86, 11, 15),
    ):
        sdir = HERE / sub
        sout = sdir / "outputs"
        check_export(sout, read_tsv)
        inputs = read_tsv(sout / "inputs.tsv")
        req(len(inputs) >= 5, f"Missing input hashes in {sub}")
        req(all("public_source_accession" in r and r["public_source_accession"] for r in inputs),
            f"Missing public_source_accession in {sub}/outputs/inputs.tsv")

        people = read_tsv(sout / "people.tsv")
        req(sum(1 for r in people if r["group"] == "focal") == n_focal, f"Focal count mismatch in {sub}")
        req(len(read_tsv(sout / "identity_centers.tsv")) == 22, f"Expected 22 identity centers in {sub}")
        req(len(read_tsv(sout / "trios.tsv")) == 12, f"Expected 12 trio mode rows in {sub}")
        req(len(read_tsv(sout / "trio_centres.tsv")) == 36, f"Expected 36 trio centre rows in {sub}")
        lin = read_tsv(sout / "lineage_matches.tsv")
        close = [r for r in lin if r["within_180yr"] == "1"]
        counts = len(lin), len(close), sum(r["match_type"] == "exact" for r in close)
        req(counts == ((662, 655, 63) if n_focal == 77 else (1000, 976, 99)), f"Chronology changed in {sub}")
        req(all(r["net_person"] != r["focal_id"] for r in lin), "Self match")
        req(not any(r["focal_master"] == "DEL001" and r["net_person"] == "KRY001.AG"
                    for r in close), "244-year minimum birth gap was compressed")

        check_panel_and_evidence(sdir, n_focal, n_links, n_arms, args.builder)

    # 3. Specific verified findings
    mn_id = read_tsv(HERE / "xiongnu_mongolia/outputs/identity.tsv")
    req(sum(1 for r in mn_id if r["status"] == "hold") == 0, "Expected 0 Mongolia identity holds")
    req(len(mn_id) == 1 and (mn_id[0]["a"], mn_id[0]["b"], mn_id[0]["status"]) == ("JAA001", "JAG001", "close_usable"),
        "Expected JAA001 x JAG001 close_usable row in Mongolia identity.tsv")
    kz_id = read_tsv(HERE / "iron_age_kazakhstan/outputs/identity.tsv")
    req(len(kz_id) == 1 and (kz_id[0]["a"], kz_id[0]["b"], kz_id[0]["status"]) == ("MJ-51", "TAL003", "hold"),
        "Expected MJ-51 x TAL003 identity hold in Kazakhstan")

    # Verify targeted nearest-ancestry audits
    audits = read_tsv(HERE / "outputs/targeted_audits.tsv")
    req(len(audits) == 18, f"Expected 18 targeted audit rows (9 pairs x 2 banks), got {len(audits)}")
    amap = {(r["a"], r["b"], r["ref_bank"]): r for r in audits}
    req(float(amap[("ATS001", "DA39", "nearest_ancestry_30")]["common_4way_total_cm"]) > 70.0, "ATS001 x DA39 4-way check")
    req(float(amap[("ATS001", "DA39", "nearest_ancestry_30")]["gk_tv_llr"]) > 40.0, "ATS001 x DA39 near30 TV LLR check")
    req(float(amap[("BSB002", "MJ-56", "nearest_ancestry_30")]["common_4way_total_cm"]) > 80.0, "BSB002 x MJ-56 4-way check")
    req(float(amap[("BSB002", "MJ-56", "nearest_ancestry_30")]["gk_tv_llr"]) > 50.0, "BSB002 x MJ-56 near30 TV LLR check")
    req(float(amap[("SGZ001", "SGZ002", "nearest_ancestry_30")]["common_4way_total_cm"]) > 90.0, "SGZ001 x SGZ002 4-way check")
    req(int(amap[("SGZ001", "SGZ002", "nearest_ancestry_30")]["common_4way_n"]) == 4, "SGZ001 x SGZ002 4-segment check")
    req(amap[("ULN006", "ULN007", "nearest_ancestry_30")]["gk_all_best"] == "unrelated", "ULN006 x ULN007 rejection check")
    req(float(amap[("ULN007", "ULN010", "nearest_ancestry_30")]["common_4way_longest_cm"]) == 0.0, "ULN007 x ULN010 0 cM check")

    # Verify Berel unique hub BRE009 and Tasmola unique hub AKB001
    kz_trios = {(r["members"], r["markers"]): r for r in read_tsv(HERE / "iron_age_kazakhstan/outputs/trios.tsv")}
    req(kz_trios[("BRE003,BRE005,BRE009", "all")]["centres_within_2ll"] == "BRE009", "Berel hub BRE009 check")
    req(kz_trios[("BRE003,BRE005,BRE009", "tv")]["centres_within_2ll"] == "BRE009", "Berel TV hub BRE009 check")
    req(kz_trios[("AKB001,KSH001,NUR002", "all")]["centres_within_2ll"] == "AKB001", "Tasmola hub AKB001 check")

    dates = {r["person"]: r for r in read_tsv(HERE / "outputs/registry_dates.tsv")}
    req(len(dates) == 1000 and dates["KRY001.AG"]["first_birth"] == "264", "Registry date bounds")
    # Verify extended trees.tsv and lineage_inputs.tsv
    trees = read_tsv(HERE / "outputs/trees.tsv")
    req(len(trees) >= 2000, f"Expected >= 2000 reference tree nodes, got {len(trees)}")
    req(len(read_tsv(HERE / "outputs/lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")

    print(
        "Study 15 (15_eurasian_steppe: Xiongnu Mongolia, Iron Age Kazakhstan) verification passed: "
        "all 6 fits, 24/24 AADR controls, MJ-51xTAL003 identity hold, targeted nearest-ancestry audits, "
        "unordered trios, lineage tables, extended trees.tsv, and standalone panels verified."
    )


if __name__ == "__main__":
    main()
