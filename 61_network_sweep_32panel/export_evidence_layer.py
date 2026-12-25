#!/usr/bin/env python3
"""Export Study 61 (61_network_sweep_32panel) locally audited cross-site discoveries,
pedigree merges, and rescues as a canonical-registry-v1 role=evidence layer
(`outputs/evidence_layer.jsonl`, map_id=grch37_1240k_std).

All measured link coordinates come strictly from regional non-minus local-peer
Stage-2 4-way pHMM tracts (`>= 12 cM`, `0/135`-null on both all-SNP and TV) in
`outputs/local_sensitivity/local_sensitivity_tracts.tsv`.

Exported structure:
  - 32 locally validated grch37_1240k_std measured pairs:
      * 6 cross-site bridges (Ostorf <-> Tangermunde 125.2 km, Atsyn-Am <-> Gol Mod 2
        348.4 km, Uelgi <-> Karanayevo 205.1 km, and 3 Hallstatt Jura Les Moidons <->
        Parancot 2.1 km attachments extending Study 57's 20-person kindred).
      * 16 within-site Studies 58-60 pedigree merges & rescues (Brandýsek, Radovesice,
        Aesch dolmen, Polgar-Ferenci-hat, Polgar-Basatanya, Niedertiefenbach, Evdyk-1,
        Ekaterinovskiy-Mys, Sakhtysh-2/2a, Murzikha-2).
      * 10 within-site older-panel rescues & merges (Caishichang 1st-degree, Arkus,
        Rakoczifalva, Csokorgasse, Kowalewko 3-sibling triad, Bucy-le-Long, Parancot,
        and Brucken UDG=minus).
  - 4 conservative arm-only `lead` records (withheld from measured grch37_1240k_std
    links):
      * 2 legacy grch37_armenia_offset pairs (Bagheri-Tchala I14618 x I14620;
        Noratus <-> Beniamin I19323 x R11536 across 203 yr date gap).
      * 1 diachronic 500-800 yr Uralic ancestral chr12 lead (I19117 x I32779, 83.0 cM).
      * 1 ss.minus 149-yr-gap single-tract Maykop cross-site lead (MK5001 x VS5001, 25.2 cM).
  - 1 local-peer collapse excluded completely: Barc I13833.AG.TW x I13836.AG.TW (27.6 -> 0.0 cM).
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
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def load_local_summary_ov(path: Path) -> dict[tuple[str, str, str], int]:
    out: dict[tuple[str, str, str], int] = {}
    with path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a, b = sorted((r["a"], r["b"]))
            out[(r["local_pool"], a, b)] = int(r["ov_all"])
    return out


def load_local_zero_null_tracts(path: Path) -> dict[tuple[str, str, str], list[dict]]:
    by_key: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("source") != "4way_phmm":
                continue
            if float(r["length_cm"]) < 12.0:
                continue
            if int(r["null_le_pair_all"]) != 0 or int(r["null_le_pair_tv"]) != 0:
                continue
            a, b = sorted((r["a"], r["b"]))
            by_key[(r["local_pool"], a, b)].append(r)
    for k in by_key:
        by_key[k].sort(key=lambda x: (int(x["chrom"]), int(x["start_bp"])))
    return by_key


# (local_pool, a, b, ref_prefix, arm_evidence, arm_source)
MEASURED_SPECS: list[tuple[str, str, str, str, str, str]] = [
    # Cross-site bridges (6)
    ("local_pure_whg", "OST003.AG", "TGM009.AG", "study61/ostorf_tangermunde", "screen_segment",
     "Study 61 cross-pub Late Neolithic/WHG bridge (Ostorf x Tangermunde 125.2 km, Posth 2023 x Rivollat 2020, 62.5 cM chr11 on 30 pre-4800 BCE HG peers [sub=0.987] and 119.3 cM on 30 CE-WHG peers, overlapping direct C14 3364-3102 vs 3483-3104 calBCE, 22/22 TV LOCO, trios center OST003 +27.5/+41.0 TV)"),
    ("local_steppe_east", "ATS001.AG", "DA39.SG", "study61/cross_site_udg_minus", "screen_segment",
     "Study 61 Xiongnu imperial elite bridge (Atsyn-Am x Gol Mod 2/Ikh-Tamir 348.4 km, Jeong 2020 x Damgaard 2018, Lee et al. 2023 published elite tie, 129.7 cM 4-way across 3 zero-null tracts on 30 East Steppe/Xiongnu non-minus peers, 6/6 sub, 21/22 TV LOCO, overlapping IntCal20 C14; DA39.SG ds.minus)"),
    ("local_steppe_east", "I19117.AG", "I25535.AG", "study61/uralic_xsite", "screen_segment",
     "Study 61 Southern Ural cross-site bridge (Uelgi x Karanayevo 205.1 km, Gyuris 2025, 40.0 cM chr1 on 30 East Steppe/Uralic peers, all 6 sub ratios 0.70-0.93, 22/22 TV LOCO, shared mt N1a1a1a1a, trio centers I19117 +13.7 TV)"),
    ("local_nw_eu", "CGG_2_023678.SG", "CGG_2_023691.SG", "study61/jura_expand", "screen_segment",
     "Study 61 Hallstatt Jura expansion (Parancot Tumulus 7 x Les Moidons 2.1 km, 134.1 cM 4-way across 3 zero-null TV tracts on 30 NW EU peers, 6/6 sub, 20/22 TV LOCO, trio centers CGG_2_023678 +85.0 TV)"),
    ("local_nw_eu", "CGG_2_023691.SG", "CGG_2_023700.SG", "study61/jura_expand", "screen_segment",
     "Study 61 Hallstatt Jura expansion (Les Moidons x Parancot Tumulus 1 2.1 km, 45.1 cM chr4 on 30 NW EU peers, 6/6 sub, trio +10.1 TV)"),
    ("local_nw_eu", "CGG_2_023691.SG", "CGG_2_023698.SG", "study61/jura_expand", "screen_segment",
     "Study 61 Hallstatt Jura expansion (Les Moidons x Parancot_85 2.1 km, 32.8 cM chr2 on 30 NW EU peers, all 6 sub ratios 0.56-0.87, 22/22 TV LOCO, trio centers CGG_2_023698 +25.3 TV)"),

    # Studies 58-60 within-site pedigree merges & rescues (16)
    ("local_ce_ba_neo", "I7249.SG", "I7278.SG", "study61/within_site_ce_ba", "screen_segment",
     "Study 61 Brandýsek rescue (271.3 cM 4-way across 4 zero-null tracts on 30 CE BA peers, 6/6 sub, 22/22 TV LOCO, shared Y R-L2, trio with brother I7271 +61.3 TV; 3rd-deg multi-gen descent across 160 yr direct C14 span)"),
    ("local_ce_ba_neo", "I7286.SG", "I7290.AG", "study61/within_site_ce_ba", "screen_segment",
     "Study 61 cross-pub Radovesice rescue (Akbari 2026 x Olalde 2018, 163.4 cM 4-way across 3 zero-null tracts on 30 CE BA peers, 6/6 sub, 22/22 TV LOCO)"),
    ("local_pure_presteppe_neo", "Aes1.AG", "Aes12.AG", "study61/within_site_aesch", "screen_segment",
     "Study 61 Aesch dolmen component merge (255.9 cM 4-way across 2 zero-null tracts on 30 pre-Steppe Neolithic peers, 6/6 sub, 22/22 TV LOCO, shared Y G-PF3239, trio with Aes24 centers Aes12 +67.7 TV)"),
    ("local_pure_presteppe_neo", "Aes18.AG", "Aes4.AG", "study61/within_site_aesch", "screen_segment",
     "Study 61 Aesch dolmen rescue (125.4 cM chr6 on 30 pre-Steppe Neolithic peers, 6/6 sub, 22/22 TV LOCO, shared mt H3, trio with Aes13 +46.1 TV, AADR 2.5d)"),
    ("local_pure_presteppe_neo", "Aes10.AG", "Aes23.AG", "study61/within_site_aesch", "screen_segment",
     "Study 61 Aesch dolmen rescue (98.4 cM across 2 zero-null chr6 tracts on 30 pre-Steppe Neolithic peers, 22/22 TV LOCO, trio with Aes12 uniquely centers Aes23 +100.3 TV, AADR 2.5d)"),
    ("local_pure_presteppe_neo", "I11933.AG", "I21843.AG", "study61/within_site_polgar", "screen_segment",
     "Study 61 cross-pub Polgar-Ferenci-hat component merge (Harney 2021 x Gelabert 2024, 179.7 cM across 2 zero-null tracts on 30 CE Neolithic peers, 6/6 sub, 22/22 TV LOCO)"),
    ("local_pure_presteppe_neo", "I10010.AG", "I8795.AG", "study61/within_site_polgar", "screen_segment",
     "Study 61 Polgar-Basatanya component merge (174.3 cM across 2 zero-null tracts on 30 CE Neolithic peers, 6/6 sub, 22/22 TV LOCO)"),
    ("local_pure_presteppe_neo", "I21896.AG", "I5107.SG", "study61/within_site_polgar", "screen_segment",
     "Study 61 cross-pub Polgar-Basatanya component merge (Szecsenyi-Nagy 2025 x Akbari 2026, 102.5 cM across 2 zero-null tracts on 30 CE Neolithic peers, 6/6 sub)"),
    ("local_pure_presteppe_neo", "KH150189_KH150632_KH150636.SG", "KH150627.SG", "study61/within_site_ce_neo", "screen_segment",
     "Study 61 Niedertiefenbach rescue (19.3 cM chr11 on 30 CE Neolithic peers, all 6 sub ratios 0.54-0.82, 22/22 TV LOCO, overlapping direct C14)"),
    ("local_pv_steppe", "I32851.TW", "I32868.TW", "study61/within_site_pv", "screen_segment",
     "Study 61 Evdyk-1 Yamnaya rescue (324.5 cM across 5 zero-null tracts on 30 Pontic-Volga peers, 6/6 sub, trio uniquely centers I32851 +54.6 TV)"),
    ("local_pv_steppe", "I32851.TW", "I32871.TW", "study61/within_site_pv", "screen_segment",
     "Study 61 Evdyk-1 Yamnaya rescue (210.8 cM across 3 zero-null tracts on 30 Pontic-Volga peers, 6/6 sub, 22/22 TV LOCO, shared Y R-KMS67, trio uniquely centers I32851 +54.6 TV)"),
    ("local_pv_steppe", "I8282.TW", "I8286.TW", "study61/within_site_pv", "screen_segment",
     "Study 61 Ekaterinovskiy-Mys component merge (250.6 cM across 5 zero-null tracts on 30 Pontic-Volga peers, 6/6 sub, shared Y Q-M930, overlapping direct C14)"),
    ("local_pv_steppe", "I12962.AG", "I8437.AG", "study61/within_site_pv", "screen_segment",
     "Study 61 Sakhtysh-2/2a rescue (184.8 cM across 2 zero-null tracts on 30 Pontic-Volga peers, all 6 sub ratios 0.62-0.93, 22/22 TV LOCO, trio with NEO193 uniquely centers I8437 +31.3 TV)"),
    ("local_pv_steppe", "I11030.AG", "I8448.AG", "study61/within_site_pv", "screen_segment",
     "Study 61 cross-pub Murzikha-2 component merge (Lazaridis 2025 x Zeng 2025, 43.4 cM chr22 on 30 Pontic-Volga peers, shared Y Q-Y570 + mt U2e2a, trio with I8450 uniquely centers I8450 +75.8 TV)"),
    ("local_pv_steppe", "I8448.AG", "I8450.AG", "study61/within_site_pv", "screen_segment",
     "Study 61 Murzikha-2 component merge (52.9 cM chr2 on 30 Pontic-Volga peers, all 6 sub ratios 0.61-0.75, 22/22 TV LOCO, shared Y Q-Y570 + mt U2e2a, Kama riverine FRE offset, trios +75.8/+62.3 TV, AADR 2.5d)"),
    ("local_pv_steppe", "I8450.AG", "I8455.AG", "study61/within_site_pv", "screen_segment",
     "Study 61 Murzikha-2 component merge (43.2 cM chr7 on 30 Pontic-Volga peers, all 6 sub ratios 0.69-0.81, 22/22 TV LOCO, shared Y Q-Y570, trio with I8448 uniquely centers I8448 +62.3 TV, AADR 2.5d)"),

    # Older 29 panels within-site rescues & component merges (10)
    ("local_steppe_east", "C3314.AG", "C3315.AG", "study61/within_site_xinjiang", "screen_segment",
     "Study 61 Caishichang 1st-degree rescue (Kumar 2022 CSC_M2_1_Kin, 727.8 cM across 4 zero-null tracts on 30 East Steppe/Xinjiang peers, 6/6 sub, 22/22 TV LOCO, shared mt M3)"),
    ("local_central_eu_med", "ARK-17.SG", "ARK-36.SG", "study61/within_site_carpathian", "screen_segment",
     "Study 61 Arkus-Homokbanya rescue (569.7 cM across 5 zero-null tracts on 30 Central EU peers, 6/6 sub, 22/22 TV LOCO, trios with ARK-29/ARK-50 uniquely center ARK-36 +149.0/+53.3 TV)"),
    ("local_central_eu_med", "ARK-17.SG", "ARK-29.SG", "study61/within_site_carpathian", "screen_segment",
     "Study 61 Arkus-Homokbanya rescue (167.4 cM across 3 zero-null tracts on 30 Central EU peers, 6/6 sub, 22/22 TV LOCO, shared Y Q-PRX42, trio centers ARK-36 +149.0 TV)"),
    ("local_central_eu_med", "RKC022.AG", "RKF150.AG", "study61/within_site_carpathian", "screen_segment",
     "Study 61 Rakoczifalva dynasty attachment (365.1 cM across 4 zero-null tracts on 30 Central EU peers, 6/6 sub, trio with RKC044 uniquely centers RKF150 +64.2 TV)"),
    ("local_central_eu_med", "CSK022.AG", "CSK035.AG", "study61/within_site_carpathian", "screen_segment",
     "Study 61 Csokorgasse dynasty attachment (135.9 cM across 2 zero-null tracts on 30 Central EU peers, 6/6 sub, 22/22 TV LOCO, trio with CSK039 uniquely centers CSK035 +31.7 TV)"),
    ("local_central_eu_med", "RKF007.AG", "RKF047.AG", "study61/within_site_carpathian", "screen_segment",
     "Study 61 Rakoczifalva within-site pair (42.4 cM chr1 on 30 Central EU peers, 5/6 sub, 22/22 TV LOCO)"),
    ("local_nw_eu", "PCA0051.SG", "PCA0059.SG", "study61/within_site_nw_eu", "screen_segment",
     "Study 61 Kowalewko 3-sibling triad rescue (456.0 cM across 3 zero-null tracts on 30 NW EU peers, all 6 sub ratios 0.63-0.88, 22/22 TV LOCO, shared mt K2a, trio with PCA0031 uniquely fits full siblings +95.8 TV)"),
    ("local_nw_eu", "CGG_2_022421.SG", "CGG_2_022461.SG", "study61/within_site_nw_eu", "screen_segment",
     "Study 61 Bucy-le-Long rescue (308.5 cM across 4 zero-null tracts on 30 NW EU peers, 6/6 sub, 22/22 TV LOCO)"),
    ("local_nw_eu", "CGG_2_023676.SG", "CGG_2_023707.SG", "study61/within_site_nw_eu", "screen_segment",
     "Study 61 Hallstatt Jura Parancot rescue (234.3 cM across 5 zero-null tracts on 30 NW EU peers, 6/6 sub)"),
    ("local_central_eu_med", "BRC004_Brucken", "BRC025_Brucken", "study61/within_site_udg_minus", "screen_segment",
     "Study 61 Brucken UDG=minus rescue (217.8 cM across 2 zero-null tracts on 30 non-minus Central EU peers, all 6 sub ratios 0.68-0.87, 20/22 TV LOCO, shared Y R-Z331, overlapping dates 482-569 vs 420-531 CE)"),
]

# 4 conservative arm-only lead records (legacy map or chronological/ss.minus caveat)
ARM_ONLY_SPECS: list[tuple[str, str, str, str, str]] = [
    ("local_steppe_east", "I19117.AG", "I32779.TW", "lead",
     "Study 61 diachronic Uralic ancestral chr12 lead (Uelgi 800-900 CE x Starolybaevo-4 1-300 CE, 303.0 km, 83.0 cM chr12 on 30 East Steppe peers, 6/6 sub, 22/22 TV LOCO, trio centers I19117 +13.7 TV; arm-only due to 500-800 yr contextual offset)"),
    ("local_pv_steppe", "MK5001.AG", "VS5001.AG", "lead",
     "Study 61 cross-pub Maykop lead (Maryinskaya-5 x Vinsady-5 48.0 km, Wang 2019 x Ghalichi 2024, 25.2 cM chr5 across global/PV/Caucasus/PV-allUDG peers, 21/22 TV LOCO, trio with ESY005 centers ESY005 +17.9 TV; arm-only due to ss.minus + 149 yr contextual-vs-C14 gap)"),
    ("local_caucasus_maykop", "I14618.AG", "I14620.AG", "lead",
     "Study 61 Bagheri-Tchala within-site lead (74.8 cM chr6 on 30 Caucasus peers, 6/6 sub, shared Y R-Y159888, overlapping direct C14; arm-only due to grch37_armenia_offset map_id)"),
    ("local_caucasus_maykop", "I19323.AG", "R11536.SG", "lead",
     "Study 61 Noratus x Beniamin cross-site lead (117.9 km, 79.4 cM chr11 on 30 Caucasus peers, 22/22 TV LOCO; Study 24 Tomb 18/19 x Burial 17 review, arm-only due to grch37_armenia_offset map_id + 203 yr date gap)"),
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

    ov_local = load_local_summary_ov(OUT / "local_sensitivity/local_sensitivity_summary.tsv")
    tracts_local = load_local_zero_null_tracts(OUT / "local_sensitivity/local_sensitivity_tracts.tsv")

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 61 32-panel topology-partitioned global sweep cross-site bridges, pedigree merges, and local-peer rescues",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    seen_spans: set[tuple] = set()
    arm_map: dict[tuple[str, str], tuple[str, str, int]] = {}

    for pool, a_raw, b_raw, ref_prefix, arm_ev, arm_src in MEASURED_SPECS:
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
        ts = tracts_local.get((pool, a, b), [])
        assert ts, f"No qualifying >=12 cM 0/135-null 4-way tracts for {(pool, a, b)}"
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
        arm_map[pk] = (arm_ev, arm_src, ov_local.get((pool, a, b), 0))

    for pool, a_raw, b_raw, arm_ev, arm_src in ARM_ONLY_SPECS:
        a, b = sorted((a_raw, b_raw))
        pk = (a, b)
        assert pk not in holds and pk not in existing_arms and pk not in arm_map, f"Conflict on arm-only {pk}"
        for who in pk:
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            touched_people.add(who)
        arm_map[pk] = (arm_ev, arm_src, ov_local.get((pool, a, b), 0))

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows = []
    for (a, b), (ev, src, mk) in sorted(arm_map.items()):
        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence=ev, copy="unknown",
            markers=mk, parent="unknown", detection=None, source=src,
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
