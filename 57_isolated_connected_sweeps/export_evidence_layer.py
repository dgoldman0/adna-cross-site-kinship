#!/usr/bin/env python3
"""Export Study 57 (57_isolated_connected_sweeps) validated cross-site discoveries,
cross-panel seams, and local-peer-audited within-site rescues as a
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
  - within_site_audit/withinsite_local_tracts.tsv & withinsite_local_sensitivity.tsv:
      37 high-coverage, regional local-peer-audited within-site pairs
      (18 non-minus across Carpathian, NW Europe, Mtwapa, Lasithi, Hatherdene,
      and Roman Balkans; 17 higher-coverage UDG=minus slavic_period rescues
      audited on 30 Central EU non-minus peers; 2 high-coverage ss.minus
      Kilteasheen pairs audited on 30 NW EU non-minus peers).
  - Arm-only bridges (6 pairs withheld from grch37_1240k_std measured links):
      2 legacy map-isolated seams/merges (QED-2 x QED-4 on grch37_mediterranean_legacy;
      I18470 x I18481 on grch37_armenia_offset) plus 4 caveat pairs kept as
      pedigree arms without claiming dense segment breakpoint precision
      (low-coverage UDG=minus NDW015 x NDW079 and NDW015 x NDW195; ds.minus
      17/22 TV LOCO DA57 x DA58; Mtwapa 14/22 TV LOCO / C14-offset I17409 x I19401).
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
    # Clamp rare negative telomeric extrapolated cM values (e.g. chr17:6115 at -0.03 cM)
    # to 0 to match genetic-networks schema_v1 (0 <= start_cm < end_cm) and merged.jsonl.
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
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

# 18 regional local-peer-audited non-minus within-site pairs
# (tracts from outputs/within_site_audit/withinsite_local_tracts.tsv)
WITHINSITE_NONMINUS_SPECS: list[tuple[str, str, str, str, str]] = [
    ("KK2-429.SG", "KK2-445.SG", "study57/within_site", "screen_segment",
     "Study 57 Kiskundorozsma-2 within-site rescue (441.1 cM 4-way on Central EU peers, 5/5 zero-null, 6/6 sub, 22/22 TV LOCO; Study 37 single-window both_alleles_excess rescue)"),
    ("Anapa-10.SG", "Anapa-9.SG", "study57/within_site", "screen_segment",
     "Study 57 Anapa within-site rescue (411.3 cM 4-way on Central EU peers, 6/6 zero-null, 6/6 sub, 22/22 TV LOCO, trio centers Anapa-10 +31.8 TV; Study 37 32 yr C14 CI gap rescue)"),
    ("ARK-36.SG", "ARK-50.SG", "study57/within_site", "screen_segment",
     "Study 57 Arkus within-site merge (158.9 cM 4-way on Central EU peers, 2/2 zero-null, 6/6 sub, 21/22 TV LOCO, trio centers ARK-36 +48.2 TV)"),
    ("KUP017.AG", "KUP018.AG", "study57/within_site", "screen_segment",
     "Study 57 Kunpeszer within-site merge (119.7 cM 4-way on Central EU peers, 2/2 zero-null, 6/6 sub, 22/22 TV LOCO, trios +30.1/+31.7 TV)"),
    ("I18222.AG", "I18744.AG", "study57/within_site", "screen_segment",
     "Study 57 Albertirsa within-site pair (98.4 cM 4-way chr6 on Central EU peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, shared Y N-F4205/CTS6967)"),
    ("MT-23.SG", "MT-29.SG", "study57/within_site", "screen_segment",
     "Study 57 Madaras-Teglaveto within-site pair (66.8 cM 4-way chr5 on Central EU peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO)"),
    ("RKF063.AG", "RKF223.AG", "study57/within_site", "screen_segment",
     "Study 57 Rakoczifalva within-site pair (55.4 cM 4-way chr9 on Central EU peers, 1/1 zero-null, all 6 sub ratios 0.45-0.84, 22/22 TV LOCO)"),
    ("MGS220.AG", "MGS261.AG", "study57/within_site", "screen_segment",
     "Study 57 Modling within-site merge (23.4 cM 4-way chr5 on Central EU peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, trio centers MGS220 +17.8 TV)"),
    ("PCA0031.SG", "PCA0059.SG", "study57/within_site", "screen_segment",
     "Study 57 Kowalewko 1st-degree rescue (2290.7 cM 4-way on NW EU peers, 14/14 zero-null, 6/6 sub, 22/22 TV LOCO, shared mt K2a, trios +74.3/+15.2 TV; Study 42 48 yr contextual-vs-C14 gap rescue)"),
    ("CGG_2_022424.SG", "CGG_2_022452.SG", "study57/within_site", "screen_segment",
     "Study 57 Bucy-le-Long 2nd-degree rescue (1211.7 cM 4-way on NW EU peers, 10/10 zero-null, 6/6 sub, 22/22 TV LOCO, trio centers BLH447 +17.0 TV; Study 42 Hallstatt-plateau C14 gap rescue)"),
    ("CGG_2_022426.SG", "CGG_2_022436.SG", "study57/within_site", "screen_segment",
     "Study 57 Bucy-le-Long 2nd-degree rescue (1053.1 cM 4-way on NW EU peers, 13/13 zero-null, 6/6 sub, 22/22 TV LOCO, trio centers CGG_2_022426 +132.8 TV; Study 42 30 yr C14 gap rescue)"),
    ("WBK18.SG", "WBK20.SG", "study57/within_site", "screen_segment",
     "Study 57 Winterbourne Kingston within-site merge (159.5 cM 4-way chr11 on NW EU peers, 1/1 zero-null, all 6 sub ratios 0.75-0.85, 22/22 TV LOCO, trio centers WBK18 +30.3 TV)"),
    ("I20583.AG", "I21275.AG", "study57/within_site", "screen_segment",
     "Study 57 Gravelly Guy within-site pair (141.1 cM 4-way on NW EU peers, 2/2 zero-null, 6/6 sub, 22/22 TV LOCO, shared mt K1a4a1, matching C14 2231+/-30 vs 2229+/-24 BP)"),
    ("I17412.AG", "I19384.AG", "study57/within_site", "screen_segment",
     "Study 57 Mtwapa within-site merge (574.6 cM 4-way on 22 local Swahili peers, 7/7 zero-null, all 6 sub ratios 0.77-0.91, 22/22 TV LOCO, trio centers I19384 +73.3 TV)"),
    ("I17409.AG", "I23558.AG", "study57/within_site", "screen_segment",
     "Study 57 Mtwapa within-site merge (360.3 cM 4-way on 23 local Swahili peers, 5/6 zero-null all+TV, 6/6 sub, 22/22 TV LOCO, trios +65.7/+19.1 TV)"),
    ("HGC011.AG", "HGC017-023-029.AG", "study57/within_site", "screen_segment",
     "Study 57 Lasithi within-site merge (282.1 cM 4-way on Aegean peers, 2/2 zero-null, all 6 sub ratios 0.76-0.86, 22/22 TV LOCO, trios +31.5/+32.0 TV)"),
    ("HAD008.SG", "HAD015.SG", "study57/within_site", "screen_segment",
     "Study 57 Hatherdene within-site pair (181.4 cM 4-way chr2 on NW EU peers, 1/1 zero-null, all 6 sub ratios 0.77-0.84, 22/22 TV LOCO)"),
    ("R6693.SG", "R6701.SG", "study57/within_site", "screen_segment",
     "Study 04/57 Svilos-Krusevlje within-site pair (65.7 cM 4-way chr11 on Central EU peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, burials 40 and 45)"),
]

# 19 higher-coverage UDG=minus / ss.minus within-site pairs audited on 30 local non-minus peers
# (17 slavic_period + 2 Kilteasheen; tracts from outputs/within_site_audit/withinsite_local_tracts.tsv)
WITHINSITE_UDG_MINUS_SPECS: list[tuple[str, str, str, str, str]] = [
    ("BRC023_Brucken", "BRC024_Brucken", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Brucken 1st-degree UDG=minus rescue (2824.4 cM 4-way on 30 Central EU non-minus peers, 18/18 zero-null, 6/6 sub, 22/22 TV LOCO; Study 54 single-window r00_excess rescue)"),
    ("NDW044", "NDW082", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch 1st-degree UDG=minus rescue (3060.0 cM 4-way on 30 Central EU non-minus peers, 19/19 zero-null, 6/6 sub, 22/22 TV LOCO, shared mt U5a2e, trio NDW044 +49.8 TV; Study 54 r00_excess rescue)"),
    ("NDW047", "NDW107", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch UDG=minus merge (86.2 cM 4-way chr18 on 30 Central EU non-minus peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, trio NDW047 +49.1 TV; bridges NDW004[61] and NDW011[9])"),
    ("NDW015", "NDW158", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (2419.3 cM 4-way on 30 Central EU non-minus peers, 19/19 zero-null, 6/6 sub, 20/22 TV LOCO, 3-way siblings trio +1000.8 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW084", "NDW158", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (2368.7 cM 4-way on 30 Central EU non-minus peers, 20/20 zero-null, 6/6 sub, 20/22 TV LOCO, 3-way siblings trio +1000.8 TV; bridges NDW012[17] and NDW013[3])"),
    ("NDW025", "NDW040", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus father-son rescue (2537.5 cM 4-way on 30 Central EU non-minus peers, 17/17 zero-null, 6/6 sub, 22/22 TV LOCO, trio NDW025:parent_siblings +56.4 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW009", "NDW158", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (2185.7 cM 4-way on 30 Central EU non-minus peers, 16/16 zero-null, 6/6 sub, 21/22 TV LOCO, 3-way siblings trio +604.6 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW009", "NDW084", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (2094.9 cM 4-way on 30 Central EU non-minus peers, 15/16 zero-null all+TV, 6/6 sub, 21/22 TV LOCO; Study 54 fold-2 R101 rescue)"),
    ("NDW015", "NDW040", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (1862.5 cM 4-way on 30 Central EU non-minus peers, 17/17 zero-null, 6/6 sub, 22/22 TV LOCO, 3-way siblings trio +494.1 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW015", "NDW084", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (1911.6 cM 4-way on 30 Central EU non-minus peers, 19/19 zero-null, 6/6 sub, 22/22 TV LOCO, 3-way siblings trio +1000.8 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW015", "NDW128", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c UDG=minus mother-son rescue (1713.0 cM 4-way on 30 Central EU non-minus peers, 10/10 zero-null, 6/6 sub, 22/22 TV LOCO, trio NDW128:parent_siblings +18.1 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW009", "NDW040", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (1748.7 cM 4-way on 30 Central EU non-minus peers, 13/13 zero-null, 6/6 sub, 22/22 TV LOCO, 3-way siblings trio +494.1 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW009", "NDW015", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus full-brother rescue (1456.4 cM 4-way on 30 Central EU non-minus peers, 12/12 zero-null, 6/6 sub, 22/22 TV LOCO, 3-way siblings trio +604.6 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW040", "NDW128", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c UDG=minus mother-son rescue (517.0 cM 4-way on 30 Central EU non-minus peers, 4/4 zero-null, 6/6 sub, 22/22 TV LOCO; Study 54 fold-2 R101 rescue)"),
    ("NDW009", "NDW128", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c UDG=minus mother-son rescue (382.1 cM 4-way on 30 Central EU non-minus peers, 3/3 zero-null, 22/22 TV LOCO, trio NDW128:parent_siblings +18.1 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW003", "NDW015", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch H1c/R1a UDG=minus rescue (431.4 cM 4-way on 30 Central EU non-minus peers, 7/7 zero-null, 6/6 sub, 22/22 all / 13/22 TV LOCO, trio centers NDW025 +79.1 TV; Study 54 fold-2 R101 rescue)"),
    ("NDW003", "NDW025", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Niederwuensch R1a UDG=minus rescue (334.9 cM 4-way on 30 Central EU non-minus peers, 5/5 zero-null, all 6 sub ratios 0.74-0.89, 22/22 TV LOCO, trio centers NDW025 +79.1 TV; Study 54 fold-2 R101 rescue)"),
    ("KIL004.AG", "KIL047.AG", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Kilteasheen ss.minus within-site pair (79.7 cM 4-way chr4 on 30 NW EU non-minus peers, 1/1 zero-null, all 6 sub ratios 0.53-0.87, 22/22 TV LOCO, adjacent burials BL 135/134, trio centers KIL047 +23.5 TV)"),
    ("KIL034.AG", "KIL047.AG", "study57/within_site_udg_minus", "screen_segment",
     "Study 57 Kilteasheen ss.minus within-site pair (33.3 cM 4-way chr15 on 30 NW EU non-minus peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, trio centers KIL047 +23.5 TV)"),
]

# Arm-only bridges (withheld from grch37_1240k_std measured links due to legacy map isolation
# or low-coverage / partial-LOCO / C14-offset caveats)
ARM_ONLY_SPECS: list[tuple[str, str, str, str]] = [
    ("QED-2.SG", "QED-4.SG", "lead",
     "Study 04/57 cross-panel Qornet ed-Deir Mount Lebanon seam (mediterranean x roman_anatolia, 152.8 cM 4-way chr10+chr11, 6/6 sub despite ds.minus, 22/22 TV LOCO; arm-only because QED-2.SG carries grch37_mediterranean_legacy)"),
    ("I18470.AG", "I18481.AG", "lead",
     "Study 57 Noratus within-site merge (lake_sevan, 364.6 cM 4-way on 30 local Armenian/Caucasus peers, 4/4 zero-null, 6/6 sub, 22/22 TV LOCO, shared Y I-L596, burials 1/3 and 1/4, trio centers I18470 +88.9 TV; arm-only because I18470.AG carries grch37_armenia_offset)"),
    ("NDW015", "NDW079", "lead",
     "Study 57 Niederwuensch UDG=minus parent-child rescue (NDW015 -> daughter NDW079, 176.2 cM 4-way chr3 on 30 Central EU non-minus peers, 1/1 zero-null, 6/6 sub, 22/22 TV LOCO, trio NDW015:branches_1_1 with NDW025 +68.0 TV; arm-only due to sparse 24.3k/8.9k SNP overlap)"),
    ("NDW015", "NDW195", "lead",
     "Study 57 Niederwuensch UDG=minus father-son rescue (NDW015 -> son NDW195, 896.8 cM 4-way on 30 Central EU non-minus peers, 6/6 zero-null, 22/22 TV LOCO, trio NDW015:descent_1_1 with NDW025 +135.2 TV; arm-only due to sparse 43.2k/15.8k SNP overlap)"),
    ("DA57.SG", "DA58.SG", "lead",
     "Study 57 Kuibysheva 2 ds.minus within-site pair (steppe_altai, 95.0 cM 4-way on 30 local Steppe/XJ non-minus peers, 2/2 zero-null, 6/6 sub, 17/22 TV LOCO, shared Y J-Z37595, matching C14 2099+/-32 vs 2094+/-33 BP; arm-only due to ds.minus 17/22 TV LOCO without 3rd relative)"),
    ("I17409.AG", "I19401.AG", "lead",
     "Study 57 Mtwapa within-site merge (swahili_coast, 303.6 cM 4-way on 23 local Swahili peers, 4/4 all and 3/4 TV zero-null, 6/6 sub, 14/22 TV LOCO, shared Y J-Y15152, trios +102.7/+48.1 TV; arm-only due to 14/22 TV LOCO and 138-253 yr raw C14 offset)"),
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
        OUT / "within_site_audit/withinsite_local_sensitivity.tsv",
        OUT / "phase2_bipartite/phase2_stage2_summary.tsv",
        OUT / "phase3_connected/phase3_stage2_summary.tsv",
    ):
        ov_all.update(load_summary_ov(sp))

    tracts_local = load_zero_null_tracts(OUT / "deep_dive/deepdive_local_tracts.tsv")
    tracts_withinsite = load_zero_null_tracts(OUT / "within_site_audit/withinsite_local_tracts.tsv")
    tracts_p2 = load_zero_null_tracts(OUT / "phase2_bipartite/phase2_stage2_tracts.tsv")
    tracts_p3 = load_zero_null_tracts(OUT / "phase3_connected/phase3_stage2_tracts.tsv")

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 57 topology-partitioned cross-site bridges, cross-panel seams, and local-peer within-site rescues",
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
    emit_measured_group(WITHINSITE_NONMINUS_SPECS, tracts_withinsite)
    emit_measured_group(WITHINSITE_UDG_MINUS_SPECS, tracts_withinsite)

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
