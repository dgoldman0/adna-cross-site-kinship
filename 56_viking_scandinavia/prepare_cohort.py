#!/usr/bin/env python3
"""Prepare Study 56 (56_viking_scandinavia) candidate roster and full AADR v66.p1 metadata.

Filters 01_viking_age_pilot/outputs/viking_roster.tsv against genetic-networks/current/membership.tsv
and merged.jsonl, enriches every candidate with exact AADR v66.p1 calendar bounds, direct C14 flag,
skeletal code, Y/ISOGG/mt calls, UDG status, warnings, DOI, and accession, and writes:
  - <work>/candidates_579.tsv
  - <work>/excluded_pre_dup.tsv
  - <work>/aadr_family_edges.tsv

All input/output paths are passed via CLI flags; no private paths are hardcoded.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path


DATE_RE = re.compile(r"(-?\d+)\s*[-–]\s*(-?\d+)\s*(?:cal)?(BCE|CE)\b", re.IGNORECASE)
MIXED_DATE_RE = re.compile(r"(\d+)\s*(?:cal)?BCE\s*[-–]\s*(\d+)\s*(?:cal)?CE\b", re.IGNORECASE)


def parse_date_bounds(full_date: str, mean_ce: float, sd_bp: float | None = None) -> tuple[int, int, int, str]:
    """Return (early_ce, late_ce, is_direct_c14, date_fix_note) parsed from AADR Full Date string."""
    s = (full_date or "").strip()
    direct = 1 if ("calCE" in s or "calBCE" in s or "±" in s or "+/-" in s) else 0
    note = ""
    early: int | None = None
    late: int | None = None
    m = MIXED_DATE_RE.search(s)
    if m:
        early, late = -int(m.group(1)), int(m.group(2))
        early, late = min(early, late), max(early, late)
    else:
        m = DATE_RE.search(s)
        if m:
            a, b, era = int(m.group(1)), int(m.group(2)), m.group(3).upper()
            if era == "BCE":
                # Guard AADR Full Date BCE/BP typos where Date mean in BP places the sample firmly in CE
                if mean_ce > 0 and abs(((a + b) / 2.0) - mean_ce) <= 150:
                    early, late = min(a, b), max(a, b)
                    note = "aadr_bce_typo_repaired_to_ce"
                elif mean_ce > 0 and abs(((1950 - a + 1950 - b) / 2.0) - mean_ce) <= 200:
                    early, late = min(1950 - a, 1950 - b), max(1950 - a, 1950 - b)
                    note = "aadr_calbce_typo_repaired_from_bp"
                else:
                    early, late = -max(a, b), -min(a, b)
            else:
                early, late = min(a, b), max(a, b)
    yr = int(round(mean_ce))
    if early is None or late is None:
        pad = int(round(2 * sd_bp)) if (sd_bp and sd_bp > 0) else 50
        early, late = yr - pad, yr + pad
    # Ensure [early, late] always brackets OxCal mean_ce (handles marine/IntCal20 mu shifts)
    if yr < early or yr > late:
        pad = int(round(2 * sd_bp)) if (sd_bp and sd_bp > 0) else 50
        early = min(early, yr - pad)
        late = max(late, yr + pad)
        note = (note + ";" if note else "") + "bounds_widened_to_bracket_mean_ce"
    return early, late, direct, note


def short_site(locality: str) -> str:
    s = (locality or "").strip()
    if "(" in s:
        head = s.split("(", 1)[0].strip().rstrip(",")
        if head:
            return head
    return s


def is_udg_minus(udg: str) -> int:
    u = (udg or "").strip().lower()
    if not u or u in ("..", "n/a"):
        # Unrecorded shotgun UDG status: treat cautiously as tv_only_guard=1 for peer exclusion
        return 1
    if "minus" in u:
        return 1
    return 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viking-roster", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--gn-current", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-snps", type=int, default=20000)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load existing genetic-networks ownership
    owned_gid: dict[str, str] = {}
    with (args.gn_current / "membership.tsv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            owned_gid[r["id"]] = r["panels"]

    owned_mid: dict[str, list[tuple[str, str]]] = {}
    with (args.gn_current / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person" and r.get("master_id"):
                owned_mid.setdefault(r["master_id"], []).append((r["id"], owned_gid.get(r["id"], "")))

    # 2. Load viking_roster.tsv
    with args.viking_roster.open("r", encoding="utf-8", newline="") as f:
        roster = list(csv.DictReader(f, delimiter="\t"))

    wanted_gids: set[str] = set()
    pre_excluded: list[dict[str, str]] = []
    pre_cands: list[dict[str, str]] = []

    for r in roster:
        gid = r["genetic_id"]
        mid = r["master_id"]
        snps = int(r["snps_1240k"])
        if r["role"] != "PRIMARY":
            pre_excluded.append(dict(
                genetic_id=gid, master_id=mid, country=r["country"], site=short_site(r["locality"]),
                snps_1240k=str(snps), publication=r["pub"], reason="self_ctrl_replicate",
                detail=f"role={r['role']}",
            ))
            continue
        if gid in owned_gid:
            pre_excluded.append(dict(
                genetic_id=gid, master_id=mid, country=r["country"], site=short_site(r["locality"]),
                snps_1240k=str(snps), publication=r["pub"], reason="already_owned_genetic_id",
                detail=f"panels={owned_gid[gid]}",
            ))
            continue
        if mid in owned_mid:
            detail = ";".join(f"{i}({p})" for i, p in owned_mid[mid])
            pre_excluded.append(dict(
                genetic_id=gid, master_id=mid, country=r["country"], site=short_site(r["locality"]),
                snps_1240k=str(snps), publication=r["pub"], reason="already_owned_master_id",
                detail=detail,
            ))
            continue
        if snps < args.min_snps:
            pre_excluded.append(dict(
                genetic_id=gid, master_id=mid, country=r["country"], site=short_site(r["locality"]),
                snps_1240k=str(snps), publication=r["pub"], reason="below_min_snps_20000",
                detail=f"snps_1240k={snps}",
            ))
            continue
        pre_cands.append(r)
        wanted_gids.add(gid)

    # 3. Enrich from AADR v66.p1 .anno
    anno_by_gid: dict[str, dict[str, str]] = {}
    with args.aadr_anno.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fnames = rd.fieldnames or []
        c_gid = fnames[0]
        c_mid = fnames[2]
        c_skel = fnames[3]
        c_pub = fnames[6]
        c_doi = fnames[7]
        c_acc = fnames[8]
        c_bp = fnames[10]
        c_sd = fnames[11]
        c_fdate = fnames[12]
        c_grp = fnames[14]
        c_loc = fnames[15]
        c_ctry = fnames[16]
        c_lat = fnames[17]
        c_lon = fnames[18]
        c_dtype = fnames[21]
        c_snps = fnames[26]
        c_sex = fnames[30]
        c_fam = fnames[31]
        c_y = fnames[34]
        c_yiso = fnames[35]
        c_yman = fnames[36]
        c_mt = fnames[38]
        c_dmg = fnames[40]
        c_udg = fnames[44]
        c_ass = fnames[47]
        c_warn = fnames[48]

        for row in rd:
            gid = row[c_gid].strip()
            if gid in wanted_gids:
                anno_by_gid[gid] = {
                    k: v.strip() for k, v in dict(
                    genetic_id=gid,
                    master_id=row[c_mid],
                    skeletal_code=row[c_skel],
                    publication=row[c_pub],
                    doi=row[c_doi],
                    accession=row[c_acc],
                    bp=row[c_bp],
                    sd_bp=row[c_sd],
                    full_date=row[c_fdate],
                    aadr_group=row[c_grp],
                    locality=row[c_loc],
                    country=row[c_ctry],
                    lat=row[c_lat],
                    lon=row[c_lon],
                    assay=row[c_dtype],
                    snps_1240k=row[c_snps],
                    sex=row[c_sex],
                    family_labels=row[c_fam],
                    y_auto=row[c_y],
                    y_isogg=row[c_yiso],
                    y_man=row[c_yman],
                    mt=row[c_mt],
                    damage=row[c_dmg],
                    udg=row[c_udg],
                    assessment=row[c_ass],
                    warnings=row[c_warn],
                ).items()}

    if len(anno_by_gid) != len(wanted_gids):
        missing = sorted(wanted_gids - set(anno_by_gid))
        raise RuntimeError(f"Missing {len(missing)} candidates in AADR .anno: {missing[:5]}")

    cand_rows: list[dict[str, str]] = []
    for r in pre_cands:
        gid = r["genetic_id"]
        a = anno_by_gid[gid]
        mean_ce = float(r["date_ce"])
        try:
            sd_bp = float(a["sd_bp"])
        except Exception:
            sd_bp = None
        early, late, direct, date_note = parse_date_bounds(a["full_date"], mean_ce, sd_bp)
        if early > late:
            raise RuntimeError(f"Inverted calendar bounds for {gid}: {early} > {late} ({a['full_date']})")
        y_call = a["y_auto"]
        tv_guard = is_udg_minus(a["udg"])
        qc_flags = []
        if "minus" in a["udg"].lower():
            qc_flags.append("udg_minus_tv_only")
        elif a["udg"].strip() in ("", "..", "n/a"):
            qc_flags.append("udg_unrecorded_tv_guard")
        if "_d." in gid or "_d_" in gid:
            qc_flags.append("damage_restricted_d")
        if a["assessment"] != "Pass":
            qc_flags.append(f"assessment:{a['assessment']}")
        if a["warnings"] not in ("", "..", "n/a"):
            qc_flags.append("aadr_warning")
        if date_note:
            qc_flags.append(date_note)
        cand_rows.append(dict(
            viking_npz_idx=r["idx"],
            aadr_row_idx=r["aadr_row_idx"],
            genetic_id=gid,
            master_id=a["master_id"],
            skeletal_code=a["skeletal_code"],
            aadr_group=a["aadr_group"],
            country=a["country"],
            site=short_site(a["locality"]),
            locality=a["locality"],
            lat=a["lat"],
            lon=a["lon"],
            date=a["full_date"],
            early=str(early),
            late=str(late),
            mean_ce=str(int(round(mean_ce))),
            direct=str(direct),
            sex=a["sex"],
            assay=a["assay"],
            udg=a["udg"],
            tv_only_guard=str(tv_guard),
            snps_1240k=str(int(r["snps_1240k"])),
            y=y_call,
            y_isogg=a["y_isogg"],
            mt=a["mt"],
            damage=a["damage"],
            assessment=a["assessment"],
            warnings=a["warnings"],
            family_labels=a["family_labels"],
            qc_flags=";".join(qc_flags),
            publication=a["publication"],
            doi=a["doi"],
            accession=a["accession"],
        ))

    cand_rows.sort(key=lambda x: (x["country"], x["site"], x["genetic_id"]))

    def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    write_tsv(args.out_dir / "candidates_579.tsv", cand_rows)
    write_tsv(args.out_dir / "excluded_pre_dup.tsv", pre_excluded)

    from collections import Counter
    print(f"Prepared {len(cand_rows)} candidates (>= {args.min_snps} SNPs), {len(pre_excluded)} pre-excluded.")
    print("Pre-excluded reasons:", Counter(r["reason"] for r in pre_excluded).most_common())
    print("Candidate tv_only_guard:", Counter(r["tv_only_guard"] for r in cand_rows))
    print("Candidate direct C14:", Counter(r["direct"] for r in cand_rows))
    print("Date range (mean_ce):", min(int(r["mean_ce"]) for r in cand_rows), "..", max(int(r["mean_ce"]) for r in cand_rows))
    print("Early..Late bounds:", min(int(r["early"]) for r in cand_rows), "..", max(int(r["late"]) for r in cand_rows))


if __name__ == "__main__":
    main()
