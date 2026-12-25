#!/usr/bin/env python3
"""Export the validated Eurasian Steppe, Altai, Xinjiang, Sarmatian, and Carpathian
cross-panel bridges from Studies 46, 48, 51, and 53 as a canonical-registry-v1
role=evidence layer (`outputs/evidence_layer.jsonl`, map_id=grch37_1240k_std).

Sources (all public tracked tables inside adna-cross-site-kinship):
  - Study 48 main_windows.tsv: 5 cross-panel Adaptive Kinship >=15/20 12 cM windows
  - Study 53 cross_panel_tracts.tsv: 4 0/135-null 4-way pHMM tracts for ESZ001/ESZ003 x KOT002
  - Study 51 stage3_tract_audit.tsv: non-MHC >=12 cM >=220 SNP/cM diploid ancIBD tracts for
    the 10 Stage-3-validated cross-panel Berel/Sarmatian/Shilikty bridges
  - Study 48/51/53 seam_bridges & validated tables: 4 published Schuetz 2025 Sarmatian-Avar
    recorded controls + 6 genome-wide Stage-2 validated Steppe lead arms.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    s = f"{float(val):.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks/current release directory")
    args = ap.parse_args()

    people = {}
    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            people[r["id"]] = r
    mid2gid = {r["master_id"]: r["id"] for r in people.values() if r.get("master_id")}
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

    def resolve(x: str) -> str:
        return x if x in people else mid2gid[x]

    # Overlap counts from Study 53 cross_panel_validated.tsv for arm markers field
    s53_ov = {}
    for r in csv.DictReader((OUT / "cross_panel_validated.tsv").open(encoding="utf-8"), delimiter="\t"):
        p = tuple(sorted((r["a"], r["b"])))
        s53_ov[p] = int(r["ov_all"]) if r.get("ov_all") not in (None, "", "NA") else 0

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Eurasian Steppe and Danube cross-panel bridges (Studies 46-53)",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    seen_spans: set[tuple] = set()
    arm_map: dict[tuple[str, str], tuple[str, str]] = {}

    def add_link(a_raw: str, b_raw: str, chrom: int, sbp: int, ebp: int, scm: str, ecm: str, ref: str, arm_src: str) -> None:
        a, b = sorted((resolve(a_raw), resolve(b_raw)))
        pair = (a, b)
        assert pair not in holds, f"Held pair {pair}"
        for who in pair:
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            cur_map = mem[who].get("map_id", "")
            assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
            touched_people.add(who)
        assert 0 < sbp < ebp and float(scm) < float(ecm)
        key = (a, b, chrom, sbp, ebp, scm, ecm)
        if key in seen_spans:
            return
        seen_spans.add(key)
        link_rows.append(dict(kind="link", a=a, b=b, span=[chrom, sbp, ebp, scm, ecm], ref=ref))
        arm_map.setdefault(pair, ("screen_segment", arm_src))

    # 1. Five Study 48 cross-panel Adaptive Kinship reproducible 12 cM windows
    ak_pairs_done: set[tuple[str, str]] = set()
    for r in csv.DictReader((ROOT / "48_steppe_altai/outputs/main_windows.tsv").open(encoding="utf-8"), delimiter="\t"):
        a, b = sorted((resolve(r["a"]), resolve(r["b"])))
        pa = set(mem[a]["panels"].split(","))
        pb = set(mem[b]["panels"].split(","))
        if not pa.isdisjoint(pb):
            continue
        chrom_s, scm, ecm = r["window"].split(":")
        chrom, sbp, ebp = int(chrom_s), int(r["start_bp"]), int(r["end_bp"])
        vf = r["priority_votes_fwd"]
        add_link(
            a, b, chrom, sbp, ebp, norm_cm(scm), norm_cm(ecm),
            f"study48/ak_window/{a}_{b}_c{chrom}",
            f"Study 48 cross-panel Adaptive Kinship 12 cM window ({vf}/20 votes, both_alleles_excess=1)",
        )
        ak_pairs_done.add((a, b))

    # 2. Study 53 0/135-null 4-way pHMM tracts for ESZ001 x KOT002 & ESZ003 x KOT002
    s53_target_pairs = {("ESZ001.AG", "KOT002"), ("ESZ003.AG", "KOT002")}
    for r in csv.DictReader((OUT / "cross_panel_tracts.tsv").open(encoding="utf-8"), delimiter="\t"):
        a, b = sorted((resolve(r["a"]), resolve(r["b"])))
        if (a, b) not in s53_target_pairs:
            continue
        chrom, sbp, ebp = int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"])
        scm, ecm = norm_cm(r["start_cm"]), norm_cm(r["end_cm"])
        add_link(
            a, b, chrom, sbp, ebp, scm, ecm,
            f"study53/4way_phmm/{a}_{b}_c{chrom}",
            "Study 51/53 cross-panel Kazakhstan Saka bridge (0/135-null 4-way pHMM, 22/22 TV LOCO)",
        )

    # 3. Study 51 Stage-3 diploid ancIBD >=12 cM non-MHC >=220 SNP/cM tracts for Stage-3-only cross-panel bridges
    s51_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in csv.DictReader((ROOT / "51_poseidon_steppe_danube/outputs/stage3_tract_audit.tsv").open(encoding="utf-8"), delimiter="\t"):
        a, b = sorted((resolve(r["id1"]), resolve(r["id2"])))
        pa = set(mem[a]["panels"].split(","))
        pb = set(mem[b]["panels"].split(","))
        if not pa.isdisjoint(pb) or (a, b) in ak_pairs_done:
            continue
        if float(r["len_cm"]) >= 12.0 and r.get("in_mhc", "0") == "0" and float(r.get("snp_per_cm", 0)) >= 220.0:
            s51_by_pair[(a, b)].append(r)

    for (a, b), ts in sorted(s51_by_pair.items()):
        ts.sort(key=lambda x: (int(x["chrom"]), int(x["start_bp"])))
        tot_cm = sum(float(x["len_cm"]) for x in ts)
        for idx, r in enumerate(ts, 1):
            chrom, sbp, ebp = int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"])
            scm, ecm = norm_cm(r["start_cm"]), norm_cm(r["end_cm"])
            add_link(
                a, b, chrom, sbp, ebp, scm, ecm,
                f"study51/stage3_ancibd/{a}_{b}_t{idx}",
                f"Study 51 Stage-3 GLIMPSE2+ancIBD cross-panel bridge ({len(ts)} tracts >=12 cM, {tot_cm:.1f} cM total, raw-BAM verified)",
            )

    # 4. Published Schuetz 2025 Sarmatian-Avar recorded controls + Stage-2 genome-wide validated Steppe leads
    extra_arms = [
        ("OFU-168_MNT", "TMH-509.SG", "recorded", "Schuetz 2025 4th-degree Sarmatian-Avar control (506.2 cM ancIBD >=12 cM; Study 51/53 blind recovery, GK +100.8/+54.3 LL)"),
        ("OFU-168_MNT", "TMH-798.SG", "recorded", "Schuetz 2025 5th-degree Sarmatian-Avar control (258.8 cM ancIBD >=12 cM; Study 51 GK +31.9/+6.8 LL)"),
        ("OFU-422_MNT", "SZOD1-829.SG", "recorded", "Schuetz 2025 Sarmatian-Avar control (123.1 cM ancIBD >=12 cM; Study 51 GK +22.9/+11.7 LL)"),
        ("OFU-422_MNT", "TMH-199.SG", "recorded", "Schuetz 2025 4th-degree Sarmatian-Avar control (341.5 cM ancIBD >=12 cM; Study 51 14/20 votes, GK +45.2/+15.5 LL)"),
        ("C4255.AG.SG", "NUR002.AG", "lead", "Study 46/48 cross-border Tasmola-Xinjiang clan bridge (32.4 cM 4-way chr10, 0/135 null, GK +28.5/+8.3 LL)"),
        ("C4255.AG.SG", "KSH001.AG", "lead", "Study 46/48 cross-border Tasmola-Xinjiang clan bridge (TV trio AKB001:branches_3_2 +6.73 LL, 0/135-null tracts)"),
        ("AKB003", "NUR002.AG", "lead", "Study 51/53 cross-panel Tasmola bridge (pm TV 49.5 cM, GK onlyAB_4 +48.1/+20.6 LL, 22/22 LOCO)"),
        ("AKB003", "BDY003.AG", "lead", "Study 51/53 cross-panel Kazakhstan bridge (GK onlyAB_4 +57.6/+16.5 LL)"),
        ("BIR004", "DA17.SG", "lead", "Study 51/53 cross-panel Birlik-Kazakhstan bridge (GK onlyAB_3 +75.0/+19.6 LL)"),
        ("I19121.AG", "I33844.TW", "lead", "Study 49/53 ~600-yr diachronic Uralic ancestral haplotype bridge (pm 102.5/88.5 cM, GK +7.8/+11.5 LL, 22/22 LOCO)"),
    ]
    for a_raw, b_raw, ev, src in extra_arms:
        a, b = sorted((resolve(a_raw), resolve(b_raw)))
        pair = (a, b)
        assert pair not in holds and pair not in existing_arms and pair not in arm_map
        for who in pair:
            assert who in people and not people[who]["reserved"]
            touched_people.add(who)
        arm_map[pair] = (ev, src)

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows = []
    for (a, b), (ev, src) in sorted(arm_map.items()):
        assert (a, b) not in existing_arms, f"Existing arm conflict on {(a, b)}"
        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence=ev, copy="unknown",
            markers=s53_ov.get((a, b), 0), parent="unknown", detection=None, source=src,
        ))

    records = [header, *check_rows, *link_rows, *arm_rows]
    out_path = OUT / "evidence_layer.jsonl"
    out_path.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")
    print(f"Wrote {out_path}: {len(check_rows)} person_checks, {len(link_rows)} links across {len({(r['a'], r['b']) for r in link_rows})} pairs, {len(arm_rows)} arms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
