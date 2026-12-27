#!/usr/bin/env python3
"""Prepare Study 66 Track B AADR candidate tables in Study 64's exact schema.

Selects exact GIDs from outputs/track_b1_aadr_cohort_audit.tsv matching `cohort_groups`
in cohort.json, enforces zero overlap with genetic-networks/current (by both genetic_id
and master_id), applies explicit_exclude_gids (e.g., documented Norwich archived
duplicates SB606.SG/SB671.SG), repairs calendar typos, extracts within-cohort AADR
Family relations controls, and writes:
  - <out_dir>/candidates_pre_dup.tsv
  - <out_dir>/excluded_pre_dup.tsv
  - <out_dir>/aadr_family_edges.tsv
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "64_global_coverage_expansion" / "common"))
from prepare_aadr_cohort import (  # noqa: E402
    PASS_ASSESSMENTS,
    is_damage_restricted,
    is_udg_minus,
    parse_date_bounds,
    parse_float,
    parse_int,
    short_site,
    write_tsv,
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spec", type=Path, required=True)
    ap.add_argument("--audit-tsv", type=Path, default=HERE / "outputs" / "track_b1_aadr_cohort_audit.tsv")
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--gn-current", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    spec = json.loads(args.spec.read_text(encoding="utf-8"))
    target_groups = set(spec["cohort_groups"])
    explicit_excl: dict[str, str] = spec.get("explicit_exclude_gids", {})
    min_snps = int(spec.get("min_snps", 20000))
    args.out_dir.mkdir(parents=True, exist_ok=True)

    with args.audit_tsv.open("r", encoding="utf-8", newline="") as f:
        target_gids = {
            r["genetic_id"].strip()
            for r in csv.DictReader(f, delimiter="\t")
            if r["candidate_cohort_group"] in target_groups
        }

    ind_idx: dict[str, int] = {}
    with args.aadr_ind.open("r", encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.strip().split()
            if parts:
                ind_idx[parts[0]] = i

    owned_gid: dict[str, str] = {}
    with (args.gn_current / "membership.tsv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            owned_gid[r["id"]] = r["panels"]

    owned_mid: dict[str, list[tuple[str, str]]] = defaultdict(list)
    with (args.gn_current / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person" and r.get("master_id"):
                owned_mid[r["master_id"]].append((r["id"], owned_gid.get(r["id"], "")))

    pre_excluded: list[dict[str, str]] = []
    passing_by_mid: dict[str, list[dict[str, str]]] = defaultdict(list)

    with args.aadr_anno.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fnames = rd.fieldnames or []
        c_gid, c_mid, c_skel = fnames[0], fnames[2], fnames[3]
        c_pub, c_doi, c_acc = fnames[6], fnames[7], fnames[8]
        c_bp, c_sd, c_fdate = fnames[10], fnames[11], fnames[12]
        c_grp, c_loc, c_ctry, c_lat, c_lon = fnames[14], fnames[15], fnames[16], fnames[17], fnames[18]
        c_dtype, c_snps, c_sex, c_fam = fnames[21], fnames[26], fnames[30], fnames[31]
        c_y, c_yiso, c_mt, c_dmg, c_udg, c_ass, c_warn = (
            fnames[34], fnames[35], fnames[38], fnames[40], fnames[44], fnames[47], fnames[48]
        )

        all_rows = list(rd)
        for row in all_rows:
            g = row[c_gid].strip()
            if g in owned_gid:
                m = row[c_mid].strip()
                if m and m not in ("", ".."):
                    owned_mid[m].append((g, owned_gid[g]))

        for row in all_rows:
            gid = row[c_gid].strip()
            if gid not in target_gids:
                continue
            mid = row[c_mid].strip()
            ctry = row[c_ctry].strip()
            bp = parse_float(row[c_bp].strip())
            mean_ce = 1950.0 - bp if bp is not None else 0.0
            loc = row[c_loc].strip()
            grp = row[c_grp].strip()
            snps = parse_int(row[c_snps].strip())
            ass = row[c_ass].strip()
            pub = row[c_pub].strip()

            def log_exc(reason: str, detail: str) -> None:
                pre_excluded.append(dict(
                    genetic_id=gid, master_id=mid, country=ctry, site=short_site(loc),
                    mean_ce=str(int(round(mean_ce))), snps_1240k=str(snps),
                    assessment=ass, publication=pub, reason=reason, detail=detail,
                ))

            if gid in explicit_excl:
                log_exc("documented_archived_duplicate", explicit_excl[gid])
                continue
            if gid not in ind_idx:
                log_exc("not_in_2m_ind", "absent_from_2M_compatibility_ind")
                continue
            if is_damage_restricted(gid):
                log_exc("damage_restricted_d", "excluded_damage_restricted_suffix")
                continue
            if gid in owned_gid:
                log_exc("already_owned_genetic_id", f"panels={owned_gid[gid]}")
                continue
            if mid in owned_mid:
                detail = ";".join(f"{i}({p})" for i, p in owned_mid[mid][:5])
                log_exc("already_owned_master_id", detail)
                continue
            if ass.upper() not in PASS_ASSESSMENTS:
                log_exc("non_pass_assessment", f"assessment={ass}")
                continue
            if snps < min_snps:
                log_exc(f"below_min_snps_{min_snps}", f"snps_1240k={snps}")
                continue

            passing_by_mid[mid].append({
                "aadr_row_idx": str(ind_idx[gid]),
                "genetic_id": gid,
                "master_id": mid,
                "skeletal_code": row[c_skel].strip(),
                "aadr_group": grp,
                "country": ctry,
                "site": short_site(loc),
                "locality": loc,
                "lat": row[c_lat].strip(),
                "lon": row[c_lon].strip(),
                "bp": row[c_bp].strip(),
                "sd_bp": row[c_sd].strip(),
                "full_date": row[c_fdate].strip(),
                "mean_ce_float": str(mean_ce),
                "sex": row[c_sex].strip(),
                "assay": row[c_dtype].strip(),
                "udg": row[c_udg].strip(),
                "tv_only_guard": str(is_udg_minus(row[c_udg].strip())),
                "snps_1240k": str(snps),
                "y": row[c_y].strip(),
                "y_isogg": row[c_yiso].strip(),
                "mt": row[c_mt].strip(),
                "damage": row[c_dmg].strip(),
                "assessment": ass,
                "warnings": row[c_warn].strip(),
                "family_labels": row[c_fam].strip(),
                "publication": pub,
                "doi": row[c_doi].strip(),
                "accession": row[c_acc].strip(),
            })

    def lib_rank(rec: dict[str, str]) -> tuple[int, int, int, int, str]:
        non_diploid = 0 if (rec["genetic_id"].endswith(".DG") or "diploid" in rec["assay"].lower()) else 1
        a = rec["assessment"].upper()
        ar = 3 if a == "PASS" else (2 if a == "PROVISIONAL_PASS" else 1)
        snps = int(rec["snps_1240k"])
        treated_100k = 1 if (rec["tv_only_guard"] == "0" and snps >= 100000) else 0
        return (non_diploid, ar, treated_100k, snps, rec["genetic_id"])

    cand_rows: list[dict[str, str]] = []
    for mid, recs in sorted(passing_by_mid.items()):
        recs_sorted = sorted(recs, key=lib_rank, reverse=True)
        best = recs_sorted[0]
        for dropped in recs_sorted[1:]:
            pre_excluded.append(dict(
                genetic_id=dropped["genetic_id"], master_id=mid, country=dropped["country"],
                site=dropped["site"], mean_ce=str(int(round(float(dropped["mean_ce_float"])))),
                snps_1240k=dropped["snps_1240k"], assessment=dropped["assessment"],
                publication=dropped["publication"], reason="same_master_id_replicate",
                detail=f"kept={best['genetic_id']}(snps={best['snps_1240k']},udg={best['udg']})",
            ))

        mean_ce = float(best["mean_ce_float"])
        sd_bp = parse_float(best["sd_bp"])
        early, late, rep_mean_ce, direct, date_note = parse_date_bounds(best["full_date"], mean_ce, sd_bp)
        if early > late:
            raise RuntimeError(f"Inverted calendar bounds for {best['genetic_id']}: {early} > {late}")

        qc_flags: list[str] = []
        if "minus" in best["udg"].lower():
            qc_flags.append("udg_minus_tv_only")
        elif best["udg"] in ("", "..", "n/a"):
            qc_flags.append("udg_unrecorded_tv_guard")
        if best["assessment"] != "Pass":
            qc_flags.append(f"assessment:{best['assessment']}")
        if best["warnings"] not in ("", "..", "n/a"):
            qc_flags.append("aadr_warning")
        if date_note:
            qc_flags.append(date_note)

        cand_rows.append(dict(
            aadr_row_idx=best["aadr_row_idx"],
            genetic_id=best["genetic_id"],
            master_id=best["master_id"],
            skeletal_code=best["skeletal_code"],
            aadr_group=best["aadr_group"],
            country=best["country"],
            site=best["site"],
            locality=best["locality"],
            lat=best["lat"],
            lon=best["lon"],
            date=best["full_date"],
            early=str(early),
            late=str(late),
            mean_ce=str(rep_mean_ce),
            direct=str(direct),
            sex=best["sex"],
            assay=best["assay"],
            udg=best["udg"],
            tv_only_guard=best["tv_only_guard"],
            snps_1240k=best["snps_1240k"],
            y=best["y"],
            y_isogg=best["y_isogg"],
            mt=best["mt"],
            damage=best["damage"],
            assessment=best["assessment"],
            warnings=best["warnings"],
            family_labels=best["family_labels"],
            qc_flags=";".join(qc_flags),
            publication=best["publication"],
            doi=best["doi"],
            accession=best["accession"],
        ))

    cand_rows.sort(key=lambda x: (x["country"], x["site"], x["genetic_id"]))

    mid_to_row = {r["master_id"]: r for r in cand_rows}
    fam_edges: dict[tuple[str, str], dict[str, str]] = {}
    for r in cand_rows:
        fl = r["family_labels"]
        if fl in ("", "..", "n/a (no relatives detected)", "none"):
            continue
        for token in re.split(r"[,;]+", fl):
            token = token.strip()
            if not token:
                continue
            parts = [p.strip() for p in token.split(":")]
            matched_mids = [p for p in parts if p in mid_to_row]
            rel_label = parts[0] if parts else token
            if r["master_id"] not in matched_mids:
                matched_mids.append(r["master_id"])
            for i in range(len(matched_mids)):
                for j in range(i + 1, len(matched_mids)):
                    ma, mb = matched_mids[i], matched_mids[j]
                    if ma == mb:
                        continue
                    ra, rb = mid_to_row[ma], mid_to_row[mb]
                    ga, gb = sorted((ra["genetic_id"], rb["genetic_id"]))
                    if (ga, gb) not in fam_edges:
                        fam_edges[(ga, gb)] = dict(
                            a=ga, b=gb,
                            master_a=ra["master_id"] if ga == ra["genetic_id"] else rb["master_id"],
                            master_b=rb["master_id"] if ga == ra["genetic_id"] else ra["master_id"],
                            site_a=ra["site"] if ga == ra["genetic_id"] else rb["site"],
                            site_b=rb["site"] if ga == ra["genetic_id"] else ra["site"],
                            country_a=ra["country"] if ga == ra["genetic_id"] else rb["country"],
                            country_b=rb["country"] if ga == ra["genetic_id"] else ra["country"],
                            aadr_relation=rel_label,
                            raw_token=token,
                        )

    cand_fields = [
        "aadr_row_idx", "genetic_id", "master_id", "skeletal_code", "aadr_group",
        "country", "site", "locality", "lat", "lon", "date", "early", "late", "mean_ce",
        "direct", "sex", "assay", "udg", "tv_only_guard", "snps_1240k", "y", "y_isogg",
        "mt", "damage", "assessment", "warnings", "family_labels", "qc_flags",
        "publication", "doi", "accession",
    ]
    exc_fields = [
        "genetic_id", "master_id", "country", "site", "mean_ce", "snps_1240k",
        "assessment", "publication", "reason", "detail",
    ]
    fam_fields = [
        "a", "b", "master_a", "master_b", "site_a", "site_b", "country_a", "country_b",
        "aadr_relation", "raw_token",
    ]
    write_tsv(args.out_dir / "candidates_pre_dup.tsv", cand_rows, cand_fields)
    write_tsv(args.out_dir / "excluded_pre_dup.tsv", pre_excluded, exc_fields)
    write_tsv(args.out_dir / "aadr_family_edges.tsv", [fam_edges[k] for k in sorted(fam_edges)], fam_fields)

    print(f"[{spec['panel_name']}] Prepared {len(cand_rows)} AADR candidates (>= {min_snps} SNPs), {len(pre_excluded)} pre-excluded.")
    print(f"  AADR Family relations pairs: {len(fam_edges)} ({sum(1 for e in fam_edges.values() if e['site_a'] != e['site_b'])} cross-site)")
    print("  By country:", Counter(r["country"] for r in cand_rows).most_common())
    print("  Pre-excluded:", Counter(r["reason"] for r in pre_excluded).most_common())
    print("  tv_only_guard:", Counter(r["tv_only_guard"] for r in cand_rows))
    if cand_rows:
        print("  Date range (mean_ce):", min(int(r["mean_ce"]) for r in cand_rows), "..", max(int(r["mean_ce"]) for r in cand_rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
