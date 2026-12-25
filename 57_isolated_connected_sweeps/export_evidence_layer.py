#!/usr/bin/env python3
"""Export Study 57 (57_isolated_connected_sweeps) validated cross-site discoveries,
Hallstatt Jura and Cifer-Pac merges, and map-compatible cross-panel seams as a
canonical-registry-v1 role=evidence layer (`outputs/evidence_layer.jsonl`,
map_id=grch37_1240k_std).

Sources (all public tracked tables inside 57_isolated_connected_sweeps/outputs/):
  - deep_dive/deepdive_local_tracts.tsv & deepdive_local_sensitivity.tsv:
      18 regional local-peer-validated 0/135-null 4-way pHMM pairs across
      Cifer-Pac <-> Modling (94.7 km), Kaspan-6 -> AKB001[11] (566.1 km),
      Omsk Sargat Bitiya <-> Bogdanovo-2 (45.2 km), Berel cross-panel seam,
      Hallstatt Jura 20-person merge, Roman IA Zealand (12.2 km),
      Medieval Sint-Truiden (0.3 km), and Winterbourne Kingston WBK105 x WBK15.
  - phase2_bipartite/phase2_stage2_tracts.tsv & phase2_stage2_summary.tsv:
      4 map-compatible jewish <-> carpathian_migration Avar orphan seams
      (MGS292 -> MGS178/MGS432/CSK032, CSK025 -> CSK032).
  - phase3_connected/phase3_stage2_tracts.tsv & phase3_stage2_summary.tsv:
      5 map-compatible jewish AADR-annotated Avar/Winterbourne Kingston seams
      (KUP022 x KUP026, LEO087 x LEO097, MGS047 x MGS316, MGS115 x MGS167,
      WBK34 x WBK40).
  - deep_dive/deepdive_stage2_summary.tsv:
      1 arm-only cross-panel seam (QED-2.SG x QED-4.SG, Mount Lebanon, withheld
      from grch37_1240k_std links because QED-2.SG carries grch37_mediterranean_legacy).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    s = f"{float(val):.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def load_summary_ov(path: Path) -> dict[tuple[str, str], int]:
    out: dict[tuple[str, str], int] = {}
    with path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pk = tuple(sorted((r["a"], r["b"])))
            out[pk] = int(r["ov_all"])
    return out


def load_zero_null_tracts(path: Path) -> dict[tuple[str, str], list[dict]]:
    by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("source") != "4way_phmm":
                continue
            if float(r["length_cm"]) < 12.0:
                continue
            if int(r["null_le_pair_all"]) != 0 or int(r["null_le_pair_tv"]) != 0:
                continue
            pk = tuple(sorted((r["a"], r["b"])))
            by_pair[pk].append(r)
    for pk in by_pair:
        by_pair[pk].sort(key=lambda x: (int(x["chrom"]), int(x["start_bp"])))
    return by_pair


# 18 regional local-peer-validated pairs from outputs/deep_dive/deepdive_local_tracts.tsv
LOCAL_MEASURED_SPECS: list[tuple[str, str, str, str, str]] = [
    ("CGG_2_018917.SG", "MGS054.AG", "study57/cifer_modling", "screen_segment",
     "Study 57 cross-border Slovakia-Austria link (Cifer-Pac x Modling 94.7 km, 144.3 cM 4-way on Central EU peers, 6/6 sub, 22/22 TV LOCO, trios center CGG_2_018917)"),
    ("CGG_2_018917.SG", "CGG_2_018920.SG", "study57/cifer_pac", "screen_segment",
     "Study 57 Cifer-Pac 2nd-degree rescue (1279.9 cM 4-way on Central EU peers, 14/14 zero-null, 6/6 sub, 22/22 TV LOCO; Study 37 contextual date-gap rescue)"),
    ("CGG_2_018917.SG", "CGG_2_018924.SG", "study57/cifer_pac", "screen_segment",
     "Study 57 Cifer-Pac 3rd-degree rescue (452.2 cM 4-way on Central EU peers, 5/5 zero-null, 6/6 sub, 22/22 TV LOCO; Study 37 contextual date-gap rescue)"),
    ("CSP002.AG", "NUR002.AG", "study57/kaspan_akb001", "screen_segment",
     "Study 57 Kazakhstan cross-site bridge (Kaspan-6 x Nurken-2 566.1 km, 49.3 cM 4-way chr10 on Steppe peers, 6/6 sub, 22/22 TV LOCO, overlapping direct C14)"),
    ("BIY007.AG", "I30387.TW", "study57/omsk_sargat", "screen_segment",
     "Study 57 cross-pub Omsk Sargat bridge (Bitiya k.4 x Bogdanovo-2 k.2 45.2 km, 196.6 cM 4-way chr4 on Steppe peers, 6/6 sub, triply corroborated on chr4 by I30386 and BGD001)"),
    ("BRE001.AG", "BRE020.AG", "study57/seam_berel", "screen_segment",
     "Study 57 cross-panel Berel Pazyryk seam (iron_age_kazakhstan x steppe_altai, 34.4 cM 4-way chr9 on Steppe peers, 6/6 sub, 22/22 TV LOCO, trio centers BRE001 with I0562)"),
    ("CGG_2_023659.SG", "CGG_2_023660.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Parancot Tumulus 5 [Camp du Chateau GPS] x Les Moidons, 81.1 cM 4-way on NW EU peers, 22/22 TV LOCO)"),
    ("CGG_2_023659.SG", "CGG_2_023698.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Parancot Tumulus 5 x Parancot_85, 72.7 cM 4-way chr1 on NW EU peers, 6/6 sub, 22/22 TV LOCO, trio centers CGG_2_023659)"),
    ("CGG_2_023659.SG", "CGG_2_023682.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura bridge (Parancot Tumulus 5 x Parancot Tumulus 9, 21.9 cM local chr1 + 50.6 cM global chr2, 22/22 TV LOCO, trio centers CGG_2_023659)"),
    ("CGG_2_023659.SG", "CGG_2_023724.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Parancot Tumulus 5 x Les Moidons Tumulus 10, 47.3 cM 4-way chr2 on NW EU peers, 6/6 sub, 21/22 TV LOCO, trio centers CGG_2_023682)"),
    ("CGG_2_023682.SG", "CGG_2_023702.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura cross-component bridge (Parancot Tumulus 9 x Tumulus 1, 89.5 cM 4-way chr9 on NW EU peers, 6/6 sub, 22/22 TV LOCO)"),
    ("CGG_2_023687.SG", "CGG_2_023690.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura Les Moidons pair (48.7 cM 4-way chr2 on NW EU peers, 6/6 sub, 22/22 TV LOCO; distinct chr2 copy from 023659/023682/023724)"),
    ("CGG_2_023678.SG", "CGG_2_023687.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Parancot Tumulus 7 x Les Moidons, 141.6 cM 4-way chr6+chr5 on NW EU peers, 6/6 sub, 22/22 TV LOCO)"),
    ("CGG_2_023690.SG", "CGG_2_023698.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Les Moidons x Parancot_85, 132.1 cM 4-way chr6+chr17 on NW EU peers, 6/6 sub)"),
    ("CGG_2_023678.SG", "CGG_2_023690.SG", "study57/jura_merge", "screen_segment",
     "Study 57 Hallstatt Jura merge (Parancot Tumulus 7 x Les Moidons, 34.2 cM 4-way chr16 on NW EU peers, 22/22 TV LOCO)"),
    ("CGG_2_011889.SG", "CGG_2_107494.SG", "study57/zealand_ia", "screen_segment",
     "Study 42/57 Roman IA Zealand cross-site link (Rosenaeen x Mosede Fort 12.2 km, 141.1 cM 4-way chr3 on NW EU peers, 22/22 TV LOCO)"),
    ("ST0019.SG", "ST2542.SG", "study57/sint_truiden", "screen_segment",
     "Study 57 Medieval Sint-Truiden cross-square link (Trudoplein x Groenmarkt 0.3 km, 59.6 cM 4-way chr2 on NW EU peers, 22/22 TV LOCO)"),
    ("WBK105.SG", "WBK15.SG", "study57/seam_wbk", "screen_segment",
     "Study 57 cross-panel Winterbourne Kingston seam (jewish x iron_age_nw_europe, 33.1 cM 4-way chr12 on NW EU peers, 22/22 TV LOCO; WBK105 active_maps empty)"),
]

# 4 Phase 2 map-compatible jewish <-> carpathian_migration Avar orphan seams
PHASE2_JEWISH_SEAMS: list[tuple[str, str, str, str, str]] = [
    ("MGS178.AG", "MGS292.AG", "study57/seam_avar_p2", "recorded",
     "Study 57 cross-panel Avar seam (jewish x carpathian_migration, Modling AADR 1.0d siblings, 2491.2 cM 4-way across 24 tracts, 6/6 sub, 22/22 TV LOCO)"),
    ("MGS292.AG", "MGS432.AG", "study57/seam_avar_p2", "recorded",
     "Study 57 cross-panel Avar seam (jewish x carpathian_migration, Modling AADR 1.0d father-daughter, 1847.9 cM 4-way across 10 tracts, 6/6 sub, 22/22 TV LOCO)"),
    ("CSK032.AG", "MGS292.AG", "study57/seam_avar_p2", "screen_segment",
     "Study 57 cross-panel Vienna Basin Avar seam (Csokorgasse x Modling 16.4 km, 41.9 cM 4-way, 6/6 sub, 22/22 TV LOCO)"),
    ("CSK025.AG", "CSK032.AG", "study57/seam_avar_p2", "recorded",
     "Study 57 cross-panel Avar seam (jewish x carpathian_migration, Csokorgasse AADR 3.0d, 157.0 cM 4-way, 22/22 TV LOCO)"),
]

# 5 Phase 3 map-compatible jewish AADR-annotated Avar & Winterbourne Kingston seams
PHASE3_JEWISH_SEAMS: list[tuple[str, str, str, str, str]] = [
    ("KUP022.AG", "KUP026.AG", "study57/seam_avar_p3", "recorded",
     "Study 57 cross-panel Avar seam (carpathian_migration x jewish, Kunpeszer AADR 1.0d father-son, 3361.6 cM 4-way across 21 tracts, 6/6 sub, 22/22 TV LOCO)"),
    ("LEO087.AG", "LEO097.AG", "study57/seam_avar_p3", "recorded",
     "Study 57 cross-panel Avar seam (jewish x carpathian_migration, Leobersdorf AADR 1.0d brothers, 2414.7 cM 4-way across 24 tracts, 6/6 sub, 22/22 TV LOCO)"),
    ("MGS047.AG", "MGS316.AG", "study57/seam_avar_p3", "recorded",
     "Study 57 cross-panel Avar seam (carpathian_migration x jewish, Modling AADR 1.0d siblings, 2315.1 cM 4-way across 20 tracts, 6/6 sub, 20/22 TV LOCO)"),
    ("MGS115.AG", "MGS167.AG", "study57/seam_avar_p3", "recorded",
     "Study 57 cross-panel Avar seam (jewish x carpathian_migration, Modling AADR 2.0d, 1005.8 cM 4-way across 8 tracts, 6/6 sub, 22/22 TV LOCO)"),
    ("WBK34.SG", "WBK40.SG", "study57/seam_wbk_p3", "recorded",
     "Study 57 cross-panel Winterbourne Kingston seam (iron_age_nw_europe x jewish, AADR 1.0d, 1741.8 cM 4-way across 14 tracts, 6/6 sub, 22/22 TV LOCO)"),
]

# Arm-only bridges (withheld from grch37_1240k_std measured links due to legacy map isolation)
ARM_ONLY_SPECS: list[tuple[str, str, str, str]] = [
    ("QED-2.SG", "QED-4.SG", "lead",
     "Study 04/57 cross-panel Qornet ed-Deir Mount Lebanon seam (mediterranean x roman_anatolia, 152.8 cM 4-way chr10+chr11, 6/6 sub despite ds.minus, 22/22 TV LOCO; arm-only because QED-2.SG carries grch37_mediterranean_legacy)"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True,
                    help="Path to genetic-networks/current release directory")
    ap.add_argument("--out", type=Path, default=OUT / "evidence_layer.jsonl",
                    help="Output JSONL path (default: outputs/evidence_layer.jsonl)")
    args = ap.parse_args()

    people: dict[str, dict] = {}
    existing_links: set[tuple[str, str]] = set()
    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            people[r["id"]] = r
        elif r.get("kind") == "link":
            existing_links.add(tuple(sorted((r["a"], r["b"]))))

    mem = {r["id"]: r for r in csv.DictReader((args.registry / "membership.tsv").open(encoding="utf-8"), delimiter="\t")}
    existing_arms: dict[tuple[str, str], dict] = {}
    holds: set[tuple[str, str]] = set()
    for line in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "arm":
            pk = tuple(sorted((r["a"], r["b"])))
            existing_arms[pk] = r
            if r["evidence"] == "hold":
                holds.add(pk)

    ov_all: dict[tuple[str, str], int] = {}
    for sp in (
        OUT / "deep_dive/deepdive_stage2_summary.tsv",
        OUT / "deep_dive/deepdive_local_sensitivity.tsv",
        OUT / "phase2_bipartite/phase2_stage2_summary.tsv",
        OUT / "phase3_connected/phase3_stage2_summary.tsv",
    ):
        ov_all.update(load_summary_ov(sp))

    tracts_local = load_zero_null_tracts(OUT / "deep_dive/deepdive_local_tracts.tsv")
    tracts_p2 = load_zero_null_tracts(OUT / "phase2_bipartite/phase2_stage2_tracts.tsv")
    tracts_p3 = load_zero_null_tracts(OUT / "phase3_connected/phase3_stage2_tracts.tsv")

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 57 topology-partitioned cross-site bridges and cross-panel seams",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    seen_spans: set[tuple] = set()
    arm_map: dict[tuple[str, str], tuple[str, str]] = {}

    def emit_measured_group(specs, tract_bank: dict[tuple[str, str], list[dict]]) -> None:
        for a_raw, b_raw, ref_prefix, arm_ev, arm_src in specs:
            a, b = sorted((a_raw, b_raw))
            pk = (a, b)
            assert pk not in holds, f"Held pair {pk}"
            assert pk not in existing_links, f"Already linked in merged.jsonl: {pk}"
            assert pk not in existing_arms, f"Already has arm in pedigrees.jsonl: {pk}"
            for who in pk:
                assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
                cur_map = mem[who].get("map_id", "")
                assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
                touched_people.add(who)
            ts = tract_bank.get(pk, [])
            assert ts, f"No qualifying >=12 cM 0/135-null 4-way tracts for {pk}"
            for idx, r in enumerate(ts, 1):
                chrom = int(r["chrom"])
                sbp, ebp = int(r["start_bp"]), int(r["end_bp"])
                scm, ecm = norm_cm(r["start_cm"]), norm_cm(r["end_cm"])
                assert 0 < sbp < ebp and float(scm) < float(ecm), f"Bad span for {pk}: {r}"
                key = (a, b, chrom, sbp, ebp, scm, ecm)
                if key in seen_spans:
                    continue
                seen_spans.add(key)
                link_rows.append(dict(
                    kind="link", a=a, b=b,
                    span=[chrom, sbp, ebp, scm, ecm],
                    ref=f"{ref_prefix}/{a}_{b}_c{chrom}_t{idx}",
                ))
            arm_map[pk] = (arm_ev, arm_src)

    emit_measured_group(LOCAL_MEASURED_SPECS, tracts_local)
    emit_measured_group(PHASE2_JEWISH_SEAMS, tracts_p2)
    emit_measured_group(PHASE3_JEWISH_SEAMS, tracts_p3)

    for a_raw, b_raw, arm_ev, arm_src in ARM_ONLY_SPECS:
        a, b = sorted((a_raw, b_raw))
        pk = (a, b)
        assert pk not in holds and pk not in existing_arms and pk not in arm_map
        for who in pk:
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            touched_people.add(who)
        arm_map[pk] = (arm_ev, arm_src)

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows = []
    for (a, b), (ev, src) in sorted(arm_map.items()):
        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence=ev, copy="unknown",
            markers=ov_all.get((a, b), 0), parent="unknown", detection=None, source=src,
        ))

    records = [header, *check_rows, *link_rows, *arm_rows]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")
    n_pairs = len({(r["a"], r["b"]) for r in link_rows})
    print(
        f"Wrote {args.out}: {len(check_rows)} person_check, "
        f"{len(link_rows)} links across {n_pairs} pairs, {len(arm_rows)} arms"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
