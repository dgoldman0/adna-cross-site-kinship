#!/usr/bin/env python3
"""Export Study 55 (55_pan_mediterranean) validated grch37_1240k_std seams and rescued
within-site distant relatives as a canonical-registry-v1 role=evidence layer
(`outputs/evidence_layer.jsonl`).

Every link endpoint is checked against the live genetic-networks release so that:
  - all endpoints exist in merged.jsonl and are non-reserved;
  - no endpoint carries an active incompatible map_id (e.g. grch37_mediterranean_legacy);
  - no link crosses a reviewed identity hold;
  - no emitted arm conflicts with an existing arm in pedigrees.jsonl.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

# Exact GRCh37 bp coordinates for the 20 Adaptive Kinship 12 cM priority windows
# resolved from markers.snp (Study 55 stability run, all 16-20/20 votes, local-peer validated).
VALIDATED_WINDOWS = [
    # 3 cross-panel cemetery seams (20/20 votes, 1,274-3,376 cM 4-way)
    ("TAQ005.AG", "TAQ015.AG", 1, 81618807, 91917479, "107.32", "119.32", "study55/seam_tarquinia_1", "screen_segment", "Study 55 Pan-Med cross-panel Tarquinia seam (20/20 votes, 3375.5 cM 4-way)"),
    ("I14790.AG", "I14791.AG", 1, 58337219, 66591873, "82.88", "94.88", "study55/seam_oylum_hoyuk", "screen_segment", "Study 55 Pan-Med cross-panel Oylum Hoyuk seam (20/20 votes, 2583.9 cM 4-way)"),
    ("TAQ015.AG", "TAQ018.AG", 6, 38614198, 45527132, "57.87", "69.87", "study55/seam_tarquinia_2", "screen_segment", "Study 55 Pan-Med cross-panel Tarquinia seam (20/20 votes, 1274.4 cM 4-way)"),
    # 3 newly rescued Baq'ah 3rd-degree pairs (20/20 votes, 209-538 cM 4-way on 8-9/30 same-site peers; active_maps empty)
    ("I6566.AG", "I6570.AG", 2, 16372318, 26928811, "33.16", "45.16", "study55/rescue_baqah_1", "screen_segment", "Study 55 Pan-Med Baq'ah rescue (20/20 votes, 538.4 cM 4-way, 9/30 local peers)"),
    ("I6459.AG", "I6566.AG", 2, 185405580, 204814676, "193.84", "205.84", "study55/rescue_baqah_2", "screen_segment", "Study 55 Pan-Med Baq'ah rescue (20/20 votes, 271.9 cM 4-way, 8/30 local peers)"),
    ("I3987.AG", "I6460.AG", 5, 14075268, 25495542, "29.16", "41.16", "study55/rescue_baqah_3", "screen_segment", "Study 55 Pan-Med cross-pub Baq'ah rescue (20/20 votes, 209.2 cM 4-way, 8/30 local peers)"),
    # 6 newly rescued Lasithi pairs surviving local/Aegean-peer Stage-2 (16-20/20 votes, 86-389 cM 4-way)
    ("HGC006-035.AG", "HGC017-023-029.AG", 4, 120012991, 136543440, "126.27", "138.27", "study55/rescue_lasithi_1", "screen_segment", "Study 55 Pan-Med Lasithi rescue (20/20 votes, 389.1 cM 4-way)"),
    ("HGC011.AG", "I0073.AG", 1, 164659590, 175424814, "171.89", "183.89", "study55/rescue_lasithi_2", "screen_segment", "Study 55 Pan-Med cross-pub Lasithi rescue (20/20 votes, 358.7 cM 4-way Aegean peers)"),
    ("HGC011.AG", "HGC018.AG", 1, 20498664, 30892456, "41.35", "53.35", "study55/rescue_lasithi_3", "screen_segment", "Study 55 Pan-Med Lasithi rescue (20/20 votes, 280.0 cM 4-way)"),
    ("HGC001.AG", "HGC017-023-029.AG", 7, 82065915, 96886435, "98.18", "110.18", "study55/rescue_lasithi_4", "screen_segment", "Study 55 Pan-Med Lasithi rescue (20/20 votes, 187.5 cM 4-way)"),
    ("HGC001.AG", "HGC040.AG", 12, 101832092, 113766317, "116.99", "128.99", "study55/rescue_lasithi_5", "screen_segment", "Study 55 Pan-Med Lasithi rescue (17/20 votes, 129.1 cM 4-way, 30/30 Greek peers)"),
    ("HGC003.AG", "I0073.AG", 6, 71667115, 90123995, "84.61", "96.61", "study55/rescue_lasithi_6", "screen_segment", "Study 55 Pan-Med cross-pub Lasithi rescue (16/20 votes, 86.3 cM 4-way Aegean peers)"),
    # 1 newly rescued Smiljan pair (20/20 votes, 78.5 cM 4-way)
    ("I23995.AG", "I23996.AG", 13, 88419191, 99266781, "82.44", "94.44", "study55/rescue_smiljan_1", "screen_segment", "Study 55 Pan-Med Smiljan rescue (20/20 votes, 78.5 cM 4-way)"),
    # 7 recorded controls newly promoted to 16-20/20 stable (arms already exist as 'recorded' in pedigrees.jsonl)
    ("HGC020.AG", "HGC063.AG", 1, 112816851, 147786766, "140.13", "152.13", "study55/control_lasithi_1", None, ""),
    ("I18199.AG.TW", "I18201.TW", 8, 2975550, 6930798, "6.52", "18.52", "study55/control_punic_1", None, ""),
    ("I18201.TW", "I18202.AG.TW", 8, 94950721, 103806914, "105.65", "117.65", "study55/control_punic_2", None, ""),
    ("I18201.TW", "I18203.AG.TW", 14, 43170632, 56257851, "38.12", "50.12", "study55/control_punic_3", None, ""),
    ("I35948.TW", "I37207.TW", 1, 206315933, 216057646, "214.24", "226.24", "study55/control_lucena_1", None, ""),
    ("MYG002.AG", "MYG005.AG", 4, 122361249, 137989419, "127.88", "139.88", "study55/control_mygdalia_1", None, ""),
    ("R12245.SG", "R12246.SG", 20, 12667678, 19614524, "32.68", "44.68", "study55/control_anatolia_1", None, ""),
]

# Additional arm-only records (no grch37_1240k_std link due to map_id isolation, stability absence, or ROH/peer caveat)
EXTRA_ARMS = [
    ("I3703.AG", "I6567.AG", "screen_segment", "Study 55 Pan-Med Baq'ah rescue (20/20 votes, 103.8 cM 4-way; link withheld from grch37_1240k_std because I3703.AG holds grch37_mediterranean_legacy link)"),
    ("HGC005.AG", "HGC011.AG", "lead", "Study 55 Pan-Med Lasithi Stage-2 distant lead (34.4 cM 4-way, 0/135 null, GK onlyAB_3 +61.7/+23.0 LL)"),
    ("syr005.SG", "syr013.SG", "lead", "Study 55 Pan-Med Tell Qarassa lead (20/20 votes, 45.4 cM 4-way; retained as lead pending Arabian-peer and high-ROH caveats)"),
]


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks/current release directory")
    args = ap.parse_args()

    people = {}
    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            people[r["id"]] = r
    mem = {r["id"]: r for r in csv.DictReader((args.registry / "membership.tsv").open(encoding="utf-8"), delimiter="\t")}
    existing_arms = {}
    holds = set()
    for line in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "arm":
            pair = tuple(sorted((r["a"], r["b"])))
            existing_arms[pair] = r
            if r["evidence"] == "hold":
                holds.add(pair)

    trigs = {tuple(sorted((r["a"], r["b"]))): r for r in csv.DictReader((OUT / "triggers.tsv").open(encoding="utf-8"), delimiter="\t")}

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 55 Pan-Mediterranean seams and rescued distant kin",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    arm_rows: list[dict] = []
    seen_arms: set[tuple[str, str]] = set()

    for a_raw, b_raw, chrom, sbp, ebp, scm, ecm, ref, arm_ev, arm_src in VALIDATED_WINDOWS:
        a, b = sorted((a_raw, b_raw))
        pair = (a, b)
        assert pair not in holds, f"Link crosses held pair {pair}"
        for who in pair:
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            cur_map = mem[who].get("map_id", "")
            assert cur_map in ("", "grch37_1240k_std"), f"Incompatible map_id {cur_map!r} on {who}"
            touched_people.add(who)
        link_rows.append(dict(kind="link", a=a, b=b, span=[chrom, sbp, ebp, scm, ecm], ref=ref))
        if arm_ev is not None:
            assert pair not in existing_arms, f"Unexpected existing arm for {pair}: {existing_arms[pair]}"
            assert pair not in seen_arms
            seen_arms.add(pair)
            markers = int(trigs[pair]["overlap"]) if pair in trigs else 0
            arm_rows.append(dict(
                kind="arm", a=a, b=b, evidence=arm_ev, copy="unknown",
                markers=markers, parent="unknown", detection=None, source=arm_src,
            ))

    for a_raw, b_raw, arm_ev, arm_src in EXTRA_ARMS:
        a, b = sorted((a_raw, b_raw))
        pair = (a, b)
        assert pair not in holds and pair not in existing_arms and pair not in seen_arms
        for who in pair:
            assert who in people and not people[who]["reserved"]
            touched_people.add(who)
        seen_arms.add(pair)
        markers = int(trigs[pair]["overlap"]) if pair in trigs else 0
        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence=arm_ev, copy="unknown",
            markers=markers, parent="unknown", detection=None, source=arm_src,
        ))

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    records = [header, *check_rows, *link_rows, *arm_rows]
    out_path = OUT / "evidence_layer.jsonl"
    out_path.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")
    print(f"Wrote {out_path}: {len(check_rows)} person_checks, {len(link_rows)} links, {len(arm_rows)} arms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
