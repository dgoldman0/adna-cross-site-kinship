#!/usr/bin/env python3
"""Study 66 Track B1 — Strictly Zero-Compute Audit of Out-of-Network Historical AADR Genomes.

Audits all 685 `unscreened_historical_candidate` rows from
`outputs/out_of_network_historical_aadr.tsv` (Pass >=20k AADR v66.p1 profiles dated
>=1200 BCE outside `genetic-networks`), tracing:
  1. Prior study `outputs/excluded.tsv` and `outputs/duplicate_clusters.tsv` across
     Studies 01–65 (separating previously audited coverage/damage/duplicate exclusions
     from genuinely unscreened cohorts).
  2. Unowned anchor rows appearing in `genetic-networks/context/*/people.tsv` (e.g.,
     `SB606.SG`/`SB671.SG` Norwich `jewish_anchor`, `iron_age_kazakhstan` external
     steppe anchors, `mediterranean` `panel=0` rows) and the `jewish`-panel Erfurt gap.
  3. Read-only `AADR v66.p1` library type (`ds.minus`/`ss.minus` vs. UDG-treated),
     data type (`Shotgun` vs. `1240k`), damage rate, and SNP coverage bands.
  4. Coherent candidate cohort groupings ranked by Track B2 dynastic synergy and
     panel-intake readiness.

All external paths pass via CLI flags; zero private local paths are hardcoded.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import glob
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

NORDIC_COUNTRIES = {"Denmark", "Sweden", "Norway", "Faroe Islands", "Iceland", "Finland"}
EAST_CENTRAL_POST1200_COUNTRIES = {
    "Russia", "Ukraine", "Poland", "Belarus", "Lithuania", "Latvia", "Estonia",
    "Hungary", "Romania", "Moldova", "Czechia", "Slovakia", "Bosnia-Herzegovina",
    "Croatia", "Serbia", "Slovenia", "Bulgaria", "North Macedonia", "Montenegro",
}
BALKANS_ADRIATIC_COUNTRIES = {
    "Croatia", "Slovenia", "North Macedonia", "Bulgaria", "Montenegro",
    "Bosnia-Herzegovina", "Serbia", "Albania", "Greece", "Romania", "Moldova",
}
WEST_CENTRAL_LBA_COUNTRIES = {
    "Italy", "Spain", "United Kingdom", "Channel Islands", "France",
    "Germany", "Austria", "Switzerland", "Netherlands", "Ireland", "Portugal",
    "Denmark", "Sweden", "Norway",
}
ARCTIC_SIBERIA_KEYS = (
    "ekven", "uelen", "chukotka", "yakutia", "kamchatka", "sakha",
    "krasnoyarsk", "altai", "tuva", "buryatia", "magadan", "yamal",
)
NORTH_EAST_EUR_COUNTRIES = {
    "Russia", "Finland", "Estonia", "Lithuania", "Latvia", "Ukraine",
    "Sweden", "Norway", "Denmark", "Crimea", "Serbia", "Poland", "Belarus",
}


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def snp_band(snps: int) -> str:
    if snps >= 200_000:
        return ">=200k"
    if snps >= 100_000:
        return "100k-200k"
    if snps >= 50_000:
        return "50k-100k"
    return "20k-50k"


def is_damage_restricted_id(gid: str) -> bool:
    return bool(re.search(r"_d(?:\.|$)", gid))


def has_family_info(raw: str) -> bool:
    s = (raw or "").strip().lower()
    return bool(s) and s not in ("..", "n/a", "n/a (no relatives detected)", "none", "unknown")


def load_aadr_meta(anno_path: Path, target_gids: set[str]) -> dict[str, dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    with anno_path.open(encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for row in rd:
            if len(row) <= 47:
                continue
            gid = row[0].strip()
            if gid not in target_gids:
                continue
            meta[gid] = {
                "data_type": row[21].strip(),
                "library_type": row[44].strip(),
                "damage_rate": row[40].strip(),
                "assessment": row[47].strip(),
                "snps_compat": row[28].strip(),
                "lat": row[17].strip(),
                "lon": row[18].strip(),
            }
    return meta


def scan_prior_exclusions(repo_root: Path, target_gids: set[str]) -> tuple[dict[str, list[tuple[str, str]]], dict[str, list[tuple[str, str]]]]:
    excl_map: dict[str, list[tuple[str, str]]] = defaultdict(list)
    dup_map: dict[str, list[tuple[str, str]]] = defaultdict(list)

    # Scan canonical outputs/excluded.tsv across Studies 01..65 (including nested panel subdirs, excluding work/)
    for p_str in sorted(glob.glob(str(repo_root / "[0-6][0-9]_*/**/outputs/*excluded*.tsv"), recursive=True)):
        p = Path(p_str)
        rel = p.relative_to(repo_root)
        if rel.parts[0].startswith("66_") or "work" in rel.parts:
            continue
        study_label = "/".join(rel.parts[:-2])  # e.g. 37_carpathian_migration or 64_global_coverage_expansion/04_south_caucasus
        with p.open(encoding="utf-8", errors="replace", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                gid = (row.get("genetic_id") or row.get("id") or row.get("sample_id") or "").strip()
                if gid in target_gids:
                    rsn = (
                        row.get("reason")
                        or row.get("exclusion_reason")
                        or row.get("status")
                        or row.get("drop_reason")
                        or "excluded"
                    ).strip()
                    excl_map[gid].append((study_label, rsn))

    # Scan canonical outputs/duplicate_clusters.tsv across Studies 01..65
    for p_str in sorted(glob.glob(str(repo_root / "[0-6][0-9]_*/**/outputs/duplicate_clusters.tsv"), recursive=True)):
        p = Path(p_str)
        rel = p.relative_to(repo_root)
        if rel.parts[0].startswith("66_") or "work" in rel.parts:
            continue
        study_label = "/".join(rel.parts[:-2])
        with p.open(encoding="utf-8", errors="replace", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                rep = (row.get("representative") or "").strip()
                dropped_raw = (row.get("dropped") or "").strip()
                for tok in re.split(r"[;,\s]+", dropped_raw):
                    tok = tok.strip()
                    if tok in target_gids:
                        dup_map[tok].append((study_label, f"dup_of:{rep}"))

    return excl_map, dup_map


def scan_network_context_anchors(gn_dir: Path, target_gids: set[str]) -> dict[str, list[str]]:
    anchors: dict[str, list[str]] = defaultdict(list)
    for p in sorted((gn_dir / "context").glob("*/people.tsv")):
        panel = p.parent.name
        with p.open(encoding="utf-8", errors="replace", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                gid = (row.get("genetic_id") or row.get("id") or "").strip()
                if gid in target_gids:
                    role = (row.get("group") or row.get("role") or f"panel={row.get('panel', '')}").strip()
                    anchors[gid].append(f"{panel}:{role}")
    return anchors


def classify_candidate_cohort(row: dict[str, str], audit_status: str) -> str:
    if audit_status in (
        "PRIOR_DUPLICATE_DROPPED",
        "PRIOR_EXCLUDED_DAMAGE_RESTRICTED",
        "PRIOR_EXCLUDED_COVERAGE",
        "UNAUDITED_DAMAGE_RESTRICTED",
    ):
        return "NOT_APPLICABLE_PRIOR_EXCLUDED_OR_D"

    gid = row["genetic_id"]
    pub = row["publication"]
    country = row["country"]
    loc = row["locality"].lower()
    ce = float(row["mean_ce"])

    if gid in ("SB606.SG", "SB671.SG") or pub == "WaldmanReichCell2022":
        return "B1G_JEWISH_PANEL_UNOWNED_GAP"
    if country == "Russia" and any(k in loc for k in ARCTIC_SIBERIA_KEYS):
        return "B1F_ARCTIC_SIBERIA_BERING_SEA"
    if country in NORDIC_COUNTRIES and ce > 1200:
        return "B1A_NORDIC_POST1200_LATE_MED_EARLY_MOD"
    if country in EAST_CENTRAL_POST1200_COUNTRIES and ce > 1200:
        return "B1B_EAST_EUR_VOLGA_POST1200"
    if country in BALKANS_ADRIATIC_COUNTRIES and ce <= 0:
        return "B1C_BALKANS_ADRIATIC_IRON_AGE_LBA"
    if country in WEST_CENTRAL_LBA_COUNTRIES and ce <= 0:
        return "B1D_WEST_CENTRAL_EUR_LBA_EIA_SEAM"
    if country in NORTH_EAST_EUR_COUNTRIES:
        return "B1E_NORTH_EAST_EUR_PRE1200_SEAM"
    return "B1H_NON_EUROPE_SCATTERED_SEAMS"


COHORT_NOTES = {
    "B1A_NORDIC_POST1200_LATE_MED_EARLY_MOD": (
        "Direct peer background for Track B2 Bishop Peder Winstrup (PRJEB43107, 1679 CE Lund/Skane — Danish until 1658)",
        "HIGH_PRIORITY_PANEL_CORE: combine with B1B (and optionally Track B2 pilots) into a Late Medieval / Early Modern Europe panel (>1200 CE)",
    ),
    "B1B_EAST_EUR_VOLGA_POST1200": (
        "Direct regional background for Track B2 Bela Duke of Macso (PRJEB92396, 1245-1272 CE), Arpad (PRJEB96153), Hunyadi (PRJEB47418), and Piast (PRJEB78346)",
        "HIGH_PRIORITY_PANEL_CORE: combine with B1A into a Late Medieval / Early Modern Europe & Volga-Steppe panel (>1200 CE)",
    ),
    "B1C_BALKANS_ADRIATIC_IRON_AGE_LBA": (
        "None (pre-Roman 1150-275 BCE); bridges the Adriatic/Balkan IA seam between aegean_anatolia_ba, iron_age_nw_europe, and roman_balkans",
        "OPTIONAL_SEPARATE_PANEL: strong coherent Balkan/Adriatic LBA-IA cohort (incl. Bezdanjaka Cave, Dolge njive, Marvinci, Plaosnik-Ohrid) for a dedicated follow-up study",
    ),
    "B1D_WEST_CENTRAL_EUR_LBA_EIA_SEAM": (
        "None (1200-40 BCE); mostly fell in the 1200-950 BCE date gap before iron_age_nw_europe / punic_greek_med",
        "DEFER_OR_REGIONAL_BACKFILL: scattered LBA Sardinia/UK/Balearics + 4 Channel Islands IA; low Track B2 priority",
    ),
    "B1E_NORTH_EAST_EUR_PRE1200_SEAM": (
        "Secondary background for Viking/Slavic/Steppe continuity (Levanluhta Finland, Marvele Lithuania, Bolshoye-Davydovskoye-2 Russia, Sarmatian DA139/141/145)",
        "DEFER_OR_BACKFILL: mixed 1099 BCE-562 CE Baltic/Finno-Ugric/Steppe/North-Caucasus seam",
    ),
    "B1F_ARCTIC_SIBERIA_BERING_SEA": (
        "None (Chukotka Old Bering Sea Ekven/Uelen -786 to 1340 CE)",
        "DEFER: geographically distinct Arctic/Beringia cohort outside European dynastic scope",
    ),
    "B1G_JEWISH_PANEL_UNOWNED_GAP": (
        "High historical Jewish-cemetery relevance (6 Erfurt Waldman 2022 + 2 Norwich Well Brace 2022 SB606/SB671 not owned by jewish or medieval_nw_europe)",
        "TARGETED_DECISION: coordinate with jewish-genetics before claiming ownership (SB606/SB671 were screened as jewish_anchor in Study 45)",
    ),
    "B1H_NON_EUROPE_SCATTERED_SEAMS": (
        "None (2 low-SNP Soqotra Yemen middle_east:lower rows, 1 Puerto Rico PI-51.WGC)",
        "SKIP_OR_DEFER: tiny scattered non-European remnants",
    ),
}


def main() -> int:
    ap = argparse.ArgumentParser(description="Study 66 Track B1 zero-compute AADR historical gap audit.")
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Read-only path to v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--genetic-networks", type=Path, required=True, help="Path to genetic-networks/current release directory")
    ap.add_argument("--repo-root", type=Path, default=HERE.parent, help="Path to adna-cross-site-kinship repository root")
    args = ap.parse_args()

    oon_path = OUT / "out_of_network_historical_aadr.tsv"
    with oon_path.open(encoding="utf-8", newline="") as f:
        oon_rows = list(csv.DictReader(f, delimiter="\t"))
    unscr = [r for r in oon_rows if r["intake_status"] == "unscreened_historical_candidate"]
    target_gids = {r["genetic_id"] for r in unscr}

    aadr_meta = load_aadr_meta(args.aadr_anno, target_gids)
    excl_map, dup_map = scan_prior_exclusions(args.repo_root, target_gids)
    anchor_map = scan_network_context_anchors(args.genetic_networks, target_gids)

    audit_rows: list[dict[str, str | int]] = []
    for r in unscr:
        gid = r["genetic_id"]
        snps = int(float(r["snps_1240k"]))
        meta = aadr_meta.get(gid, {})
        excls = excl_map.get(gid, [])
        dups = dup_map.get(gid, [])
        anchors = anchor_map.get(gid, [])

        traces: list[str] = []
        for st, rsn in dups:
            traces.append(f"{st}:dup_cluster({rsn})")
        for st, rsn in excls:
            traces.append(f"{st}:excluded({rsn})")
        for anc in anchors:
            traces.append(f"gn_context:{anc}")
        trace_str = ";".join(dict.fromkeys(traces)) if traces else "none"

        excl_reasons_l = " ".join(rsn.lower() for _, rsn in excls)
        if dups or "duplicate" in excl_reasons_l:
            status = "PRIOR_DUPLICATE_DROPPED"
        elif "damage" in excl_reasons_l:
            status = "PRIOR_EXCLUDED_DAMAGE_RESTRICTED"
        elif "coverage" in excl_reasons_l:
            status = "PRIOR_EXCLUDED_COVERAGE"
        elif is_damage_restricted_id(gid):
            status = "UNAUDITED_DAMAGE_RESTRICTED"
        elif anchors or r["publication"] == "WaldmanReichCell2022":
            status = "UNOWNED_ANCHOR_OR_JEWISH_GAP"
        else:
            status = "GENUINELY_UNSCREENED_CANDIDATE"

        cohort_grp = classify_candidate_cohort(r, status)
        audit_rows.append({
            "genetic_id": gid,
            "master_id": r["master_id"],
            "era": r["era"],
            "mean_ce": r["mean_ce"],
            "country": r["country"],
            "locality": r["locality"],
            "aadr_group": r["aadr_group"],
            "publication": r["publication"],
            "doi": r["doi"],
            "snps_1240k": snps,
            "snps_compat": meta.get("snps_compat", ""),
            "snp_band": snp_band(snps),
            "data_type": meta.get("data_type", ""),
            "library_type": meta.get("library_type", ""),
            "damage_rate": meta.get("damage_rate", ""),
            "assessment": meta.get("assessment", ""),
            "sex": r["sex"],
            "y": r["y"],
            "mt": r["mt"],
            "skeletal_code": r["skeletal_code"],
            "family_raw": r["family_raw"],
            "has_family_raw": "yes" if has_family_info(r["family_raw"]) else "no",
            "prior_study_trace": trace_str,
            "audit_status": status,
            "candidate_cohort_group": cohort_grp,
        })

    audit_cols = [
        "genetic_id", "master_id", "era", "mean_ce", "country", "locality", "aadr_group",
        "publication", "doi", "snps_1240k", "snps_compat", "snp_band", "data_type",
        "library_type", "damage_rate", "assessment", "sex", "y", "mt", "skeletal_code",
        "family_raw", "has_family_raw", "prior_study_trace", "audit_status",
        "candidate_cohort_group",
    ]
    write_tsv(OUT / "track_b1_aadr_cohort_audit.tsv", audit_rows, audit_cols)

    # Summarize candidate cohorts
    by_grp: dict[str, list[dict]] = defaultdict(list)
    for row in audit_rows:
        grp = str(row["candidate_cohort_group"])
        if grp != "NOT_APPLICABLE_PRIOR_EXCLUDED_OR_D":
            by_grp[grp].append(row)

    summary_rows: list[dict] = []
    for grp in sorted(by_grp.keys()):
        lst = by_grp[grp]
        ces = [int(float(str(x["mean_ce"]))) for x in lst]
        n_ge100 = sum(1 for x in lst if int(x["snps_1240k"]) >= 100_000)
        n_50_100 = sum(1 for x in lst if 50_000 <= int(x["snps_1240k"]) < 100_000)
        n_20_50 = sum(1 for x in lst if int(x["snps_1240k"]) < 50_000)
        n_fam = sum(1 for x in lst if x["has_family_raw"] == "yes")
        n_udg_m = sum(1 for x in lst if "minus" in str(x["library_type"]).lower())
        ctrys = ", ".join(f"{k} ({v})" for k, v in Counter(str(x["country"]) for x in lst).most_common(6))
        pubs = ", ".join(f"{k} ({v})" for k, v in Counter(str(x["publication"]) for x in lst).most_common(5))
        sites = "; ".join(f"{k.split(' (')[0]} ({v})" for k, v in Counter(str(x["locality"]) for x in lst).most_common(4))
        syn, disp = COHORT_NOTES[grp]
        summary_rows.append({
            "candidate_cohort_group": grp,
            "n_total": len(lst),
            "n_ge100k": n_ge100,
            "n_50k_100k": n_50_100,
            "n_20k_50k": n_20_50,
            "n_with_family_raw": n_fam,
            "n_udg_minus": n_udg_m,
            "min_ce": min(ces),
            "max_ce": max(ces),
            "top_countries": ctrys,
            "top_publications": pubs,
            "top_sites": sites,
            "track_b2_synergy": syn,
            "recommended_disposition": disp,
        })

    sum_cols = [
        "candidate_cohort_group", "n_total", "n_ge100k", "n_50k_100k", "n_20k_50k",
        "n_with_family_raw", "n_udg_minus", "min_ce", "max_ce", "top_countries",
        "top_publications", "top_sites", "track_b2_synergy", "recommended_disposition",
    ]
    write_tsv(OUT / "track_b1_candidate_cohorts.tsv", summary_rows, sum_cols)

    # Print crisp audit summary
    st_counts = Counter(r["audit_status"] for r in audit_rows)
    print(f"Audited {len(audit_rows)} unscreened historical AADR candidates:")
    for k, v in st_counts.most_common():
        print(f"  {k}: {v}")
    print("\nCandidate cohort summary (non-excluded, non-_d):")
    for s in summary_rows:
        print(
            f"  {s['candidate_cohort_group']:38s} | n={s['n_total']:3d} (>=100k:{s['n_ge100k']:2d}, 50-100k:{s['n_50k_100k']:2d}, 20-50k:{s['n_20k_50k']:2d}) | "
            f"{s['min_ce']:5d}..{s['max_ce']:4d} CE | fam={s['n_with_family_raw']:2d} | udg-={s['n_udg_minus']:2d} | {s['top_countries']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
