#!/usr/bin/env python3
"""Export Study 71 Stage-2 disposition tables and canonical-registry-v1 evidence layer.

Reads the global 45-panel and 5 regional ancestry-matched local-peer Stage-2 outputs
from `03_stage2_verification/work/` and produces:
  - outputs/final_disposition.tsv (all 121 evaluated pairs)
  - outputs/local_sensitivity_summary.tsv
  - outputs/local_sensitivity_tracts.tsv
  - outputs/evidence_layer.jsonl (role=evidence, map_id=grch37_1240k_std, 13 promoted pairs)
  - outputs/inputs.tsv (SHA-256 provenance)

All measured link spans come strictly from zero-null (0/135 all and 0/135 TV) regional
ancestry-matched local-peer Stage-2 4-way pHMM tracts >= 12 cM.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
S71 = HERE.parent
P1_OUT = S71 / "01_anatolia_levant_early_neolithic" / "outputs"
P2_OUT = S71 / "02_europe_paleo_meso" / "outputs"
WORK = HERE / "work"
OUT = HERE / "outputs"

DISCOVERY_PIN = "7bdeab9"
POOLS = (
    "local_anatolia_levant_nm",
    "local_anatolia_levant_all",
    "local_balkan_e_europe",
    "local_whg_w_europe",
    "local_eurasian_up",
)

# Locked calibrated promotion set (13 pairs passing zero-null all+TV >=12 cM, sub >=5/6,
# GK != unrelated, and unambiguous separation above same-site/regional small-deme background).
PROMOTED: dict[tuple[str, str], dict[str, str]] = {
    ("I0744.AG", "I1097.AG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/barcin_within_site_rescue",
        note="Barcin-Hoyuk Turkey (~8.3 ka) AADR 2.5d paternal relatives (Y=G-Y110003); parked on surface by small-pocket guard; 9/9 zero-null local Anatolia/Levant tracts",
    ),
    ("I5876.AG", "ukr102_d.SG"): dict(
        category="cross_panel_same_site_reunion",
        ref_prefix="study71/deriivka_cross_panel_reunion",
        note="Deriivka Ukraine (0.0 km, Grave 142 x Burial 141, 7960+/-30 vs 8080+/-30 BP; Mathieson 2018 pontic_volga_steppe_ba x Mattila 2023 europe_paleo_meso published 1st-degree brothers; apparent 228 yr gap reflects reservoir calibration offset)",
    ),
    ("NEO587.SG", "NEO932.SG"): dict(
        category="cross_site_mesolithic_bridge",
        ref_prefix="study71/zealand_kongemose_cross_site_bridge",
        note="Kongemose x Tudse Hage, Zealand Denmark (42.37 km, 5750-5500 BCE, 0 yr gap); extreme outlier among 36 Danish Mesolithic genomes (19/30 local peers Danish Mesolithic); unshared autosomes r=0.94-1.02, 6 balanced 6/6-sub zero-null tracts",
        min_tract_sub6="5",
    ),
    ("I5236.SG", "I5241.AG.BY"): dict(
        category="within_site_rescue_reservoir",
        ref_prefix="study71/padina_iron_gates_father_daughter",
        note="Padina Iron Gates Serbia (~10-11 ka) AADR 1.0d father-daughter (parked on surface by 874 yr Danube freshwater reservoir C14 offset); 22/22 zero-null autosomes on Iron Gates local peers",
    ),
    ("I4914.SG", "I5402.AG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/hajducka_vodenica_rescue",
        note="Hajducka-Vodenica Iron Gates Serbia (~8.1 ka, Akbari 2026 x Mathieson 2018, shared mt=U5a1c1); 7/7 zero-null tracts on 24 Iron Gates local peers",
    ),
    ("I4916.SG", "I5401.AG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/hajducka_vodenica_rescue",
        note="Hajducka-Vodenica Iron Gates Serbia (~8.8 ka, Akbari 2026 x Mathieson 2018, uncompressed site baseline 0.999); 63.6 cM chr5 zero-null tract (r=0.600/0.562 vs ep/pp >=0.90) on 24 Iron Gates local peers",
    ),
    ("hoe002.SG", "hoe003.SG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/hoedic_mesolithic_rescue",
        note="Hoedic Brittany France (~7.2-7.5 ka, Simoes 2024, shared Y=I-Y3104 and mt=U5b/U5b2b); 10/10 zero-null tracts on local WHG peers",
    ),
    ("UZZ096.AG", "UZZ5054.AG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/grotta_dell_uzzo_rescue",
        note="Grotta dell'Uzzo Sicily Italy (~10.7 ka, AADR 1.0d, shared mt=U2'3'4'7'8'9); 140.2 cM chr8 zero-null tract on local WHG/Sicily peers (GK onlyAB_1, 22/22 TV LOCO)",
    ),
    ("I4438.SG", "I4440.SG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/zvejnieki_mesolithic_rescue",
        note="Zvejnieki Latvia (~7.1-7.2 ka, shared Y=I-FTA37476, 0 yr gap); 2/2 zero-null tracts on local Baltic/Iron Gates peers",
    ),
    ("I0012.AG", "I0014.AG"): dict(
        category="within_site_rescue",
        ref_prefix="study71/kanaljorden_shg_rescue",
        note="Kanaljorden Motala Sweden (~7.6 ka, 0 yr gap, uncompressed site baseline 0.999); 3 zero-null tracts (121.6 cM) on local Eastern/Northern HG peers",
    ),
    ("RNI080.AG", "RNI085.AG"): dict(
        category="within_site_iup_pedigree",
        ref_prefix="study71/ranis_iup_nuclear_pedigree",
        note="Ranis Ilsenhohle Germany (~45.9 ka, Sumer 2024 IUP nuclear family); p0_tv=0.118 across all 22 autosomes vs same-cave RNI013.SG baseline 0.151; 13 zero-null tracts (1,830.3 cM), 6/6 sub, 22/22 TV LOCO",
    ),
    ("RNI081.AG", "RNI085.AG"): dict(
        category="within_site_iup_pedigree",
        ref_prefix="study71/ranis_iup_nuclear_pedigree",
        note="Ranis Ilsenhohle Germany (~45.9 ka, Sumer 2024 IUP nuclear family); p0_tv=0.109 across all 22 autosomes vs same-cave RNI013.SG baseline 0.151; 14 zero-null tracts (2,231.7 cM), 6/6 sub, 22/22 TV LOCO",
    ),
    ("RNI080.AG", "RNI081.AG"): dict(
        category="within_site_iup_pedigree",
        ref_prefix="study71/ranis_iup_nuclear_pedigree",
        note="Ranis Ilsenhohle Germany (~45.9 ka, Sumer 2024 IUP nuclear family, 2nd-degree pair closing RNI080-RNI081-RNI085 trio); p0_tv=0.121 vs same-cave RNI013.SG baseline 0.143; 2 zero-null tracts (341.7 cM), 6/6 sub, 22/22 TV LOCO",
    ),
}

CAVEATED_MESO = {
    ("AAT001.AG", "MPR001.AG"): "caveated_meso_lead_no_belgian_peers",
    ("NEO791.SG", "NEO932.SG"): "caveated_meso_diachronic_single_tract",
    ("I4439.SG", "I4553.SG"): "caveated_zvejnieki_diachronic_single_tract",
    ("I4551.SG", "I4553.SG"): "caveated_zvejnieki_diachronic_single_tract",
    ("I4553.SG", "I4595.SG"): "caveated_zvejnieki_diachronic_single_tract",
    ("I4553.SG", "I4626.AG"): "caveated_zvejnieki_diachronic_single_tract",
}

SMALL_DEME_UP_EXCL = {
    ("BB7-240.AG.BY.AA", "F6-620.AG.BY.AA"): "excluded_small_deme_up_diachronic_2121yr_sub2",
    ("ElMiron.AG", "HohleFels49.AG"): "excluded_small_deme_up_diachronic_3166yr",
    ("GoyetQ116-1.AG", "ORM001.AG"): "excluded_small_deme_up_diachronic_4308yr_zn0",
    ("HohleFels49.AG", "ORM001.AG"): "excluded_small_deme_up_diachronic_15291yr",
    ("I1577.AG", "I2483.TW"): "withheld_up_uncalibrated_gravettian_deme_sub4",
    ("I2483.TW", "Vestonice14.AG"): "excluded_small_deme_up_diachronic_769yr",
    ("MA1863.SG", "STO001.AG"): "excluded_sicily_island_bottleneck_diachronic_1250yr",
    ("MA1863.SG", "UZZ5054.AG"): "excluded_sicily_island_bottleneck_diachronic_1539yr",
    ("Ostuni1.AG", "PA12.AG"): "excluded_small_deme_up_diachronic_1277yr",
    ("RNI004.AG", "RNI085.AG"): "withheld_ranis_near_deme_baseline_sub4",
    ("Sunghir1.SG", "Sunghir2.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Sunghir1.SG", "Sunghir3.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Sunghir1.SG", "Sunghir4.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Sunghir2.SG", "Sunghir3.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Sunghir2.SG", "Sunghir4.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Sunghir3.SG", "Sunghir4.SG"): "excluded_sunghir_small_deme_no_local_peers",
    ("Vestonice13.AG", "Vestonice14.AG"): "withheld_up_uncalibrated_pavlovian_deme",
}


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--gn-current", type=Path, required=True)
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)

    # Load metadata (both new panels + existing registry + AADR)
    panel_of: dict[str, str] = {}
    for r in read_tsv(args.gn_current / "membership.tsv"):
        panel_of[r["id"]] = r["panels"].split(",")[0]
    for slug, pname in (("01_anatolia_levant_early_neolithic", "anatolia_levant_early_neolithic"), ("02_europe_paleo_meso", "europe_paleo_meso")):
        for r in read_tsv(S71 / slug / "outputs" / "people.tsv"):
            if r["group"] == "focal":
                panel_of[r["genetic_id"]] = pname

    anno: dict[str, dict[str, str]] = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for row in rd:
            if len(row) > 47:
                anno[row[0].strip()] = dict(
                    country=row[16].strip(),
                    site=row[15].split("(")[0].strip(),
                    bp=row[10].strip(),
                    fdate=row[12].strip(),
                    sex=row[30].strip(),
                    y=row[34].strip(),
                    mt=row[38].strip(),
                    udg=row[44].strip(),
                    fam=row[31].strip(),
                    pub=row[6].strip(),
                )

    targets = read_tsv(WORK / "stage2_targets.tsv")
    g_rows = {tuple(sorted((r["a"], r["b"]))): r for r in read_tsv(WORK / "stage2_global" / "validation_summary.tsv")}

    loc_rows: dict[tuple[str, str], tuple[str, dict[str, str]]] = {}
    loc_tracts_all: list[dict[str, str]] = []
    loc_tracts_by_pair: dict[tuple[str, str], list[dict[str, str]]] = {}
    loc_peers_by_pair: dict[tuple[str, str], list[dict[str, str]]] = {}
    loc_summary_rows: list[dict[str, str]] = []

    for pool in POOLS:
        pdir = WORK / f"stage2_{pool}"
        for r in read_tsv(pdir / "validation_summary.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            loc_rows[pk] = (pool, r)
            row_copy = dict(local_pool=pool, **r)
            loc_summary_rows.append(row_copy)
        for r in read_tsv(pdir / "tracts.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            rc = dict(local_pool=pool, **r)
            loc_tracts_all.append(rc)
            loc_tracts_by_pair.setdefault(pk, []).append(rc)
        for r in read_tsv(pdir / "peers.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            loc_peers_by_pair.setdefault(pk, []).append(r)

    # Save combined local sensitivity tables
    write_tsv(OUT / "local_sensitivity_summary.tsv", loc_summary_rows, list(loc_summary_rows[0].keys()))
    write_tsv(OUT / "local_sensitivity_tracts.tsv", loc_tracts_all, list(loc_tracts_all[0].keys()))

    # Build final_disposition.tsv and evidence_layer.jsonl
    disp_rows: list[dict] = []
    ev_links: list[dict] = []
    ev_arms: list[dict] = []
    ev_people: set[str] = set()

    for tr in targets:
        pk = tuple(sorted((tr["a"], tr["b"])))
        a, b = pk
        gr = g_rows[pk]
        pool, lr = loc_rows[pk]
        aa, ab = anno.get(a, {}), anno.get(b, {})
        tlist = [t for t in loc_tracts_by_pair.get(pk, []) if float(t["length_cm"]) >= 12.0]
        zn_tracts = [t for t in tlist if int(t["null_le_pair_all"]) == 0 and int(t["null_le_pair_tv"]) == 0]
        zn_cm = sum(float(t["length_cm"]) for t in zn_tracts)
        plist = loc_peers_by_pair.get(pk, [])
        top_ctry = ";".join(f"{c}:{n}" for c, n in Counter(anno.get(x["peer_id"], {}).get("country", "?") for x in plist).most_common(3))

        g12 = float(gr.get("total_4way_12cm") or 0)
        l12 = float(lr.get("total_4way_12cm") or 0)
        llr_tv = float(lr.get("gk_llr_tv") or 0)

        if pk in PROMOTED:
            meta = PROMOTED[pk]
            min_sub = int(meta.get("min_tract_sub6", "0"))
            kept_tracts = [t for t in zn_tracts if int(t["sub_both_6"]) >= min_sub]
            if not kept_tracts:
                raise RuntimeError(f"Promoted pair {pk} has 0 qualifying zero-null tracts!")
            kept_tracts.sort(key=lambda t: (int(t["chrom"]), float(t["start_cm"])))
            kept_cm = sum(float(t["length_cm"]) for t in kept_tracts)
            disp = "promoted_evidence_layer"
            reason = meta["category"]
            ev_people.add(a)
            ev_people.add(b)
            for idx_t, t in enumerate(kept_tracts, 1):
                ev_links.append(dict(
                    kind="link",
                    a=a,
                    b=b,
                    ref=f"{meta['ref_prefix']}/{a}/{b}/chr{t['chrom']}_{idx_t}",
                    span=[int(t["chrom"]), int(t["start_bp"]), int(t["end_bp"]), norm_cm(t["start_cm"]), norm_cm(t["end_cm"])],
                ))
            ev_arms.append(dict(
                kind="arm",
                a=a,
                b=b,
                evidence="screen_segment",
                parent="unknown",
                copy="unknown",
                detection=None,
                markers=int(lr["ov_all"]),
                source=(
                    f"Study 71 Stage-2 {meta['category']} ({kept_cm:.2f} cM 4-way across {len(kept_tracts)} "
                    f"zero-null tract(s) on {pool} peers; {lr['common_4way_sub_both6']}/6 sub; "
                    f"GK {lr['gk_best_tv']} ({lr['gk_llr_tv']} TV); {lr['loco_tv']} TV LOCO; {meta['note']})"
                ),
            ))
        elif pk in CAVEATED_MESO:
            disp = "caveated_lead_withheld"
            reason = CAVEATED_MESO[pk]
            kept_tracts = []
            kept_cm = 0.0
        elif pk in SMALL_DEME_UP_EXCL:
            disp = "excluded_small_deme_up_or_bottleneck"
            reason = SMALL_DEME_UP_EXCL[pk]
            kept_tracts = []
            kept_cm = 0.0
        elif g12 >= 12.0 and l12 < 12.0:
            disp = "collapsed_under_local_peers"
            reason = "global_positive_collapsed_to_0cm_local"
            kept_tracts = []
            kept_cm = 0.0
        elif pk == ("I1293.AG", "I2312_d.AG"):
            disp = "audited_not_duplicate_sparse_lead"
            reason = "distinct_y_mt_hotu_belt_low_overlap_5908"
            kept_tracts = []
            kept_cm = 0.0
        elif llr_tv >= 25.0:
            disp = "genome_wide_sparse_lead_no_12cm_4way"
            reason = "sub_12cm_or_sparse_overlap_gw_signal"
            kept_tracts = []
            kept_cm = 0.0
        else:
            disp = "null_no_12cm_4way"
            reason = "no_qualifying_4way_segment"
            kept_tracts = []
            kept_cm = 0.0

        disp_rows.append(dict(
            a=a, b=b,
            panel_a=panel_of.get(a, ""), panel_b=panel_of.get(b, ""),
            country_a=aa.get("country", ""), site_a=aa.get("site", ""),
            country_b=ab.get("country", ""), site_b=ab.get("site", ""),
            bp_a=aa.get("bp", ""), bp_b=ab.get("bp", ""),
            target_group=tr["target_group"],
            local_pool=pool,
            ov_all=lr["ov_all"], ov_tv=lr["ov_tv"],
            global_4way_12cm=f"{g12:.2f}",
            local_4way_12cm=f"{l12:.2f}",
            local_zn_tracts=len(zn_tracts),
            local_zn_cm=f"{zn_cm:.2f}",
            promoted_tracts=len(kept_tracts),
            promoted_cm=f"{kept_cm:.2f}",
            common_4way_sub_both6=lr["common_4way_sub_both6"],
            gk_best_tv=lr["gk_best_tv"],
            gk_llr_tv=lr["gk_llr_tv"],
            loco_tv=lr["loco_tv"],
            local_peer_countries=top_ctry,
            disposition=disp,
            reason=reason,
        ))

    disp_fields = [
        "a", "b", "panel_a", "panel_b", "country_a", "site_a", "country_b", "site_b",
        "bp_a", "bp_b", "target_group", "local_pool", "ov_all", "ov_tv",
        "global_4way_12cm", "local_4way_12cm", "local_zn_tracts", "local_zn_cm",
        "promoted_tracts", "promoted_cm", "common_4way_sub_both6",
        "gk_best_tv", "gk_llr_tv", "loco_tv", "local_peer_countries",
        "disposition", "reason",
    ]
    write_tsv(OUT / "final_disposition.tsv", disp_rows, disp_fields)

    # Provenance inputs.tsv
    in_rows = [
        dict(input_id="stage2_targets.tsv", public_source_accession="Study 71 pre-registered Stage-2 target roster", size_bytes=(WORK / "stage2_targets.tsv").stat().st_size, sha256=file_sha256(WORK / "stage2_targets.tsv")),
        dict(input_id="local_sensitivity_summary.tsv", public_source_accession="Study 71 5-pool regional local-peer Stage-2 summary", size_bytes=(OUT / "local_sensitivity_summary.tsv").stat().st_size, sha256=file_sha256(OUT / "local_sensitivity_summary.tsv")),
        dict(input_id="local_sensitivity_tracts.tsv", public_source_accession="Study 71 5-pool regional local-peer Stage-2 tracts", size_bytes=(OUT / "local_sensitivity_tracts.tsv").stat().st_size, sha256=file_sha256(OUT / "local_sensitivity_tracts.tsv")),
        dict(input_id="final_disposition.tsv", public_source_accession="Study 71 121-pair calibrated disposition audit", size_bytes=(OUT / "final_disposition.tsv").stat().st_size, sha256=file_sha256(OUT / "final_disposition.tsv")),
        dict(input_id="anatolia_levant_early_neolithic_panel.jsonl", public_source_accession="Study 71 Panel 1 standalone surface panel", size_bytes=(P1_OUT / "panel.jsonl").stat().st_size, sha256=file_sha256(P1_OUT / "panel.jsonl")),
        dict(input_id="europe_paleo_meso_panel.jsonl", public_source_accession="Study 71 Panel 2 standalone surface panel", size_bytes=(P2_OUT / "panel.jsonl").stat().st_size, sha256=file_sha256(P2_OUT / "panel.jsonl")),
    ]
    write_tsv(OUT / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    # Export canonical-registry-v1 evidence_layer.jsonl
    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 71 West Eurasian Ancient Roots Stage-2 Local-Peer Evidence Layer",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
        toolkit=DISCOVERY_PIN,
        inputs=file_sha256(OUT / "inputs.tsv"),
        measurements=file_sha256(OUT / "local_sensitivity_tracts.tsv"),
        protocol="study71-west-eurasian-roots-stage2-local-peer-4way-zeronull-v1",
    )
    records = [header]
    for gid in sorted(ev_people):
        records.append(dict(kind="person_check", id=gid, map_id="grch37_1240k_std"))
    ev_links.sort(key=lambda r: (r["a"], r["b"], r["span"][0], float(r["span"][3])))
    ev_arms.sort(key=lambda r: (r["a"], r["b"]))
    records.extend(ev_links)
    records.extend(ev_arms)

    ev_path = OUT / "evidence_layer.jsonl"
    ev_path.write_text("\n".join(encode(r) for r in records) + "\n", encoding="utf-8")

    # Summary stats
    disp_counts = Counter(r["disposition"] for r in disp_rows)
    print(f"Exported {ev_path}: people={len(ev_people)}, pairs={len(ev_arms)}, links={len(ev_links)}")
    print("Dispositions across 121 targets:", dict(disp_counts))


if __name__ == "__main__":
    main()
