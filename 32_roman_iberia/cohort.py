#!/usr/bin/env python3
"""Freeze public Roman & Visigothic Iberia cohort (Carrión et al. Cell 2026 + AADR v66.p1),
published positive controls, coverage-expansion audit, and provenance manifest for Study 32.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "03_adaptive_kinship"),
]
from cohort import (
    ANNO, IND, SNP, GENO, PILOT_FILE, PILOT_HASH,
    assign_families, extract_relationships, is_damage_restricted, is_pass,
    load_anno_and_ind, parse_bp, parse_dates, require,
)
from panels import digest, write

# Exact public reference Master IDs for Lucena f4 & Mediterranean adaptive background
IBERIA_IA_IDS = {
    "I12561", "I12640", "I12641", "I12877", "I12878", "I12879", "I19722", "I19987",
    "I19989", "I19990", "I19991", "I2469", "I27836", "I3320", "I3321", "I3322",
    "I3323", "I3327", "I4556",
}
WEST_ANATOLIA_IDS = {
    "I10546", "I14833", "I14839", "I14842", "I14843", "I19539", "I20141", "I20142",
    "I20144", "I20145", "I20146", "I20147", "I20187", "I20259", "I20260", "I20261",
    "I20265", "I20266", "I20320", "I20574", "I8366", "I8370", "I8371", "I8373",
}
ITALY_OLEVANT_IDS = {"R1547", "R1550", "R42", "R70"}
ITALY_OANAT_IDS = {"R1551", "R67", "R68"}


def read_xlsx_sheet(path: Path, sheet_idx: int) -> list[list[str]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                ss.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        sroot = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet_idx}.xml"))
        out = []
        for r in sroot.findall(".//m:sheetData/m:row", ns):
            row = {}
            for c in r.findall("m:c", ns):
                ref = "".join(ch for ch in c.attrib["r"] if ch.isalpha())
                col_i = 0
                for ch in ref:
                    col_i = col_i * 26 + (ord(ch) - 64)
                t = c.attrib.get("t", "")
                v = c.find("m:v", ns)
                if v is None:
                    val = ""
                elif t == "s":
                    val = ss[int(v.text)]
                else:
                    val = v.text or ""
                row[col_i - 1] = val
            if row:
                mx = max(row) + 1
                out.append([row.get(k, "") for k in range(mx)])
        return out


def count_carrion_autosomal(carrion_dir: Path) -> tuple[list[tuple[str, str, str]], np.ndarray]:
    ind_rows = [tuple(l.split()[:3]) for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_ind = len(ind_rows)
    chrs = np.array([int(l.split()[1]) for l in (carrion_dir / "Roman_Visigoth_Iberia.snp").open()], dtype=np.int8)
    aut_mask = (chrs >= 1) & (chrs <= 22)
    rlen = max(48, (n_ind + 3) // 4)
    raw = np.fromfile(carrion_dir / "Roman_Visigoth_Iberia.geno", dtype=np.uint8)
    require(bytes(raw[:4]) == b"GENO", "Unexpected Carrión GENO header")
    mat = raw[rlen:].reshape(len(chrs), rlen)[aut_mask]
    b_idx = np.arange(n_ind) // 4
    b_shf = (6 - 2 * (np.arange(n_ind) % 4)).astype(np.uint8)
    called = np.zeros(n_ind, dtype=np.int64)
    for s0 in range(0, mat.shape[0], 50000):
        sub = mat[s0:s0 + 50000][:, b_idx]
        codes = (sub >> b_shf[None, :]) & 3
        called += (codes != 3).sum(axis=0)
    return ind_rows, called


def safe_int(v: str, default: int | None = None) -> int | None:
    try:
        return int(round(float(v)))
    except Exception:
        return default


def clean_str(v: str) -> str:
    s = v.strip()
    return ".." if s in ("", ".", "NA", "n/a", "None") else s


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True, help="Dir with Roman_Visigoth_Iberia.{geno,snp,ind} & I36197.bam")
    ap.add_argument("--supp-dir", type=Path, required=True, help="Dir with mmc2.xlsx and mmc3.xlsx")
    args = ap.parse_args()

    # 1. Load AADR v66.p1 metadata and .ind
    aadr_rows, aadr_ind = load_anno_and_ind(args.aadr_dir)
    aadr_by_master: dict[str, list[list[str]]] = defaultdict(list)
    for r in aadr_rows:
        if r[0] in aadr_ind:
            aadr_by_master[r[2]].append(r)

    # 2. Load Carrión et al. 2026 .ind, actual autosomal call counts, and Table_S1A (mmc3.xlsx)
    c_ind, c_called = count_carrion_autosomal(args.carrion_dir)
    c_ind_map = {r[0]: (idx, r[1], r[2], int(c_called[idx])) for idx, r in enumerate(c_ind)}
    c_base_map = {r[0].removesuffix("_enhanced"): r[0] for r in c_ind}

    s1a = read_xlsx_sheet(args.supp_dir / "mmc3.xlsx", 1)
    s1a_by_base = {}
    for row in s1a[2:]:
        if not row or not row[0].strip():
            continue
        gid = row[0].strip()
        base = gid.split(".")[0].removesuffix("_d").removesuffix("_enhanced")
        s1a_by_base[base] = row

    # 3. Audit all 243 Carrión rows: published (mmc3) vs released (Roman_Visigoth_Iberia.geno) autosomal SNP counts
    cov_audit_rows = []
    carrion_kept: dict[str, dict] = {}
    excluded: list[dict] = []
    carrion_families: dict[str, list[str]] = defaultdict(list)

    for idx, (ind_id, ind_sex, ind_grp) in enumerate(c_ind):
        mid = ind_id.removesuffix("_enhanced")
        rel_snps = int(c_called[idx])
        srow = s1a_by_base.get(mid)
        pub_gid = srow[0].strip() if srow else ind_id
        pub_snps = safe_int(srow[21]) if (srow and len(srow) > 21) else None
        loc = srow[11].strip() if (srow and len(srow) > 11) else "Iberia"
        fam_label = srow[22].strip() if (srow and len(srow) > 22) else ""
        if fam_label in ("", ".", "..", "No", "none", "n/a (no relatives detected)"):
            fam_label = ""
        ds_flag = srow[31].strip() if (srow and len(srow) > 31) else ""
        rsn_str = srow[32].strip() if (srow and len(srow) > 32) else ""
        ratio = round(rel_snps / pub_snps, 4) if (pub_snps and pub_snps > 0) else "NA"
        flag_exp = int(pub_snps is not None and pub_snps > 0 and rel_snps >= 1.5 * pub_snps)
        cov_audit_rows.append(dict(
            master_id=mid, release_id=ind_id, published_id=pub_gid, release_group=ind_grp,
            locality=loc, family_id=fam_label or "..",
            published_1240k_snps=pub_snps if pub_snps is not None else "NA",
            released_autosomal_snps=rel_snps, ratio_rel_to_pub=ratio,
            expanded_ge_1p5x=flag_exp, table_dataset=ds_flag, table_reason=rsn_str or "..",
        ))

        if ind_grp != "Roman_Visigoth":
            excluded.append(dict(
                genetic_id=ind_id, master_id=mid, group="focal", site=loc,
                date=srow[4].strip() if (srow and len(srow) > 4) else "..",
                markers=str(rel_snps), assessment="Carrión_exclude", reason=rsn_str or "release_exclude",
            ))
            continue
        if rel_snps < 50000:
            excluded.append(dict(
                genetic_id=ind_id, master_id=mid, group="focal", site=loc,
                date=srow[4].strip() if (srow and len(srow) > 4) else "..",
                markers=str(rel_snps), assessment="Pass", reason="coverage_lt_50k",
            ))
            continue

        lo = safe_int(srow[5]) if (srow and len(srow) > 5) else None
        hi = safe_int(srow[6]) if (srow and len(srow) > 6) else None
        mid_ce = float(srow[7]) if (srow and len(srow) > 7 and srow[7].strip() not in ("", "..")) else (
            0.5 * (lo + hi) if (lo is not None and hi is not None) else 450.0
        )
        if lo is None:
            lo = int(round(mid_ce - 100))
        if hi is None:
            hi = int(round(mid_ce + 100))
        full_date = srow[4].strip() if (srow and len(srow) > 4 and srow[4].strip()) else f"{lo}-{hi} CE"
        lat = srow[12].strip().replace(",", ".") if (srow and len(srow) > 12 and srow[12].strip()) else ".."
        lon = srow[13].strip().replace(",", ".") if (srow and len(srow) > 13 and srow[13].strip()) else ".."
        sex = (srow[17].strip() if (srow and len(srow) > 17 and srow[17].strip() in ("M", "F")) else ind_sex)
        if sex not in ("M", "F"):
            sex = "U"
        mt = clean_str(srow[19]) if (srow and len(srow) > 19) else ".."
        y_term = clean_str(srow[25]) if (srow and len(srow) > 25) else ("n/a (female)" if sex == "F" else "..")
        y_isogg = clean_str(srow[26]) if (srow and len(srow) > 26) else ("n/a (female)" if sex == "F" else "..")
        assay = clean_str(srow[14]) if (srow and len(srow) > 14) else "Twist1.4M"
        skel = clean_str(srow[1]) if (srow and len(srow) > 1) else ".."
        site_short = loc.split(",")[0].strip() if "," in loc else loc
        # Use locality full name (more informative when multiple sites share a province like Tarragona/Cordoba)
        site_label = loc.strip() if loc.strip() else site_short
        warn = "release_expanded_ge1.5x" if flag_exp else ".."

        carrion_kept[mid] = dict(
            master_id=mid,
            genetic_id=pub_gid,
            source_dataset="CarrionCell2026",
            source_row=str(idx),
            role="PRIMARY",
            group="focal",
            in_core_window="1",
            aadr_group="Spain_Roman_Visigoth_Carrion2026",
            country="Spain",
            site=site_label,
            locality=site_label,
            lat=lat,
            lon=lon,
            date=full_date,
            early=str(lo),
            late=str(hi),
            mean_ce=str(round(mid_ce, 1)),
            direct=str(int("calCE" in full_date or "calBCE" in full_date or "BP" in full_date)),
            sex=sex,
            skeletal_code=skel,
            mt=mt,
            y=y_term,
            y_isogg=y_isogg,
            assay=assay,
            markers=str(rel_snps),
            library_type="Twist/1240k",
            damage="0",
            assessment="Pass",
            warnings=warn,
            publication="CarrionCell2026",
            doi="https://doi.org/10.1016/j.cell.2026.09.052",
            accession="doi:10.7910/DVN/GWLYLA",
            family_labels=fam_label or "n/a (no relatives detected)",
            family="",
            representative="1",
        )
        if fam_label:
            carrion_families[fam_label].append(mid)

    write(OUT / "carrion_coverage_audit.tsv", cov_audit_rows)

    # 4. Select AADR v66.p1 Roman/Late Antique/Early Med Iberia focal + Mediterranean references
    aadr_kept: dict[str, tuple[str, list[str]]] = {}
    italy_imp_cands = []
    for r in aadr_rows:
        gid, mid = r[0], r[2]
        if gid not in aadr_ind:
            continue
        cnt, grp = r[16], r[14]
        bp = parse_bp(r)
        is_iberia_focal = (
            cnt in ("Spain", "Portugal")
            and bp is not None
            and (950.0 <= bp <= 2150.0)  # -200 CE to 1000 CE
        )
        ref_tag = None
        if mid in IBERIA_IA_IDS:
            ref_tag = "ref_iberia_ia"
        elif mid in WEST_ANATOLIA_IDS:
            ref_tag = "ref_west_anatolia"
        elif mid in ITALY_OLEVANT_IDS:
            ref_tag = "ref_italy_olevant"
        elif mid in ITALY_OANAT_IDS:
            ref_tag = "ref_italy_oanat"
        elif grp in ("Italy_Lazio_ImperialRoman_Roman", "Italy_Lazio_LateAntiquity_ImperialRoman_Roman"):
            ref_tag = "ref_italy_rome"

        matched_g = "focal" if is_iberia_focal else ref_tag
        if matched_g is None:
            continue
        min_snps = 50000 if matched_g == "focal" else 100000
        if not is_pass(r):
            if matched_g == "focal":
                excluded.append(dict(genetic_id=gid, master_id=mid, group="focal", site=r[15], date=r[12], markers=r[26], assessment=r[47], reason="assessment"))
            continue
        if is_damage_restricted(r):
            if matched_g == "focal":
                excluded.append(dict(genetic_id=gid, master_id=mid, group="focal", site=r[15], date=r[12], markers=r[26], assessment=r[47], reason="damage_restricted"))
            continue
        if not r[26].isdigit() or int(r[26]) < min_snps:
            if matched_g == "focal":
                excluded.append(dict(genetic_id=gid, master_id=mid, group="focal", site=r[15], date=r[12], markers=r[26], assessment=r[47], reason="coverage_lt_50k"))
            continue
        if bp is None:
            continue

        if matched_g == "ref_italy_rome":
            italy_imp_cands.append((int(r[26]), mid, r))
            continue

        prev = aadr_kept.get(mid)
        if prev is None or (matched_g == "focal" and prev[0] != "focal") or (matched_g == prev[0] and int(r[26]) > int(prev[1][26])):
            aadr_kept[mid] = (matched_g, r)

    # Add top 25 highest-coverage unique Italy_Imperial_Rome background references (not already included)
    italy_imp_cands.sort(key=lambda x: (-x[0], x[1]))
    added_rome = 0
    for _snps, mid, r in italy_imp_cands:
        if mid in aadr_kept:
            continue
        aadr_kept[mid] = ("ref_italy_rome", r)
        added_rome += 1
        if added_rome >= 25:
            break

    # 5. Merge Carrión 2026 + AADR v66.p1 strictly deduplicated by Master ID (higher-coverage row wins)
    people: dict[str, dict] = {}
    overlap_masters = []
    for mid, crec in carrion_kept.items():
        if mid in aadr_kept:
            ag, ar = aadr_kept[mid]
            a_snps = int(ar[26])
            c_snps = int(crec["markers"])
            overlap_masters.append((mid, c_snps, a_snps, ar[0]))
            if c_snps > a_snps:
                # Keep Carrión row when strictly higher coverage; preserve AADR family_labels if Carrión had none
                if crec["family_labels"].startswith("n/a") and ar[31] not in ("", "..", "n/a (no relatives detected)"):
                    crec["family_labels"] = ar[31]
                people[mid] = crec
                excluded.append(dict(
                    genetic_id=ar[0], master_id=mid, group="focal", site=ar[15], date=ar[12],
                    markers=ar[26], assessment=ar[47], reason="dedup_prefer_higher_cov_carrion",
                ))
            else:
                # Keep canonical AADR row on higher coverage or exact SNP tie
                excluded.append(dict(
                    genetic_id=crec["genetic_id"], master_id=mid, group="focal", site=crec["site"],
                    date=crec["date"], markers=crec["markers"], assessment="Pass", reason="dedup_prefer_aadr_tie_or_higher",
                ))
        else:
            people[mid] = crec

    for mid, (glabel, r) in sorted(aadr_kept.items()):
        if mid in people:
            continue
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        people[mid] = dict(
            master_id=mid,
            genetic_id=r[0],
            source_dataset="AADR_v66p1",
            source_row=str(aadr_ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_core_window=str(int(glabel == "focal")),
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            date=r[12],
            early=str(lo),
            late=str(hi),
            mean_ce=str(round(1950.0 - bp, 1)),
            direct=str(int(r[9].startswith("Direct"))),
            sex=r[30],
            skeletal_code=r[3],
            mt=r[38],
            y=r[34],
            y_isogg=r[35],
            assay=r[21],
            markers=r[26],
            library_type=r[44],
            damage="0",
            assessment=r[47],
            warnings=r[48],
            publication=r[6],
            doi=r[7],
            accession=r[8],
            family_labels=r[31],
            family="",
            representative="1",
        )

    # 6. Extract ALL published relationships (AADR Family relations + Carrión Table_S1A Family ID clusters)
    rels_aadr = extract_relationships(people)
    rel_map: dict[tuple[str, str], dict] = {}
    for rec in rels_aadr:
        pk = tuple(sorted((rec["a"], rec["b"])))
        rel_map[pk] = rec
    for fname, members in sorted(carrion_families.items()):
        inc = sorted(m for m in members if m in people)
        for a, b in combinations(inc, 2):
            pk = (a, b)
            if pk not in rel_map:
                rel_map[pk] = dict(
                    a=a, b=b,
                    group_a=people[a]["group"], group_b=people[b]["group"],
                    archive_relation=f"Carrion2026:{fname}",
                )
    rels = [rel_map[k] for k in sorted(rel_map)]
    assign_families(people, rels)

    people_sorted = [people[m] for m in sorted(people)]
    write(OUT / "people.tsv", people_sorted)
    write(
        OUT / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["group"] != "focal", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(OUT / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

    # 7. Record strictly public provenance manifest
    inputs = []
    for fname in (ANNO, IND, SNP, GENO):
        p = args.aadr_dir / fname
        inputs.append(dict(
            input_id=fname,
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes=p.stat().st_size,
            sha256=digest(p),
        ))
    for fname, acc in [
        ("Roman_Visigoth_Iberia.ind", "Carrión et al. Cell 2026 doi:10.7910/DVN/GWLYLA"),
        ("Roman_Visigoth_Iberia.snp", "Carrión et al. Cell 2026 doi:10.7910/DVN/GWLYLA"),
        ("Roman_Visigoth_Iberia.geno", "Carrión et al. Cell 2026 doi:10.7910/DVN/GWLYLA"),
        ("I36197.bam", "ENA ERR18053091 (Carrión et al. Cell 2026)"),
    ]:
        p = args.carrion_dir / fname
        inputs.append(dict(input_id=fname, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    for fname in ("mmc2.xlsx", "mmc3.xlsx"):
        p = args.supp_dir / fname
        inputs.append(dict(
            input_id=fname,
            public_source_accession="Carrión et al. Cell 2026 doi:10.1016/j.cell.2026.09.052",
            size_bytes=p.stat().st_size,
            sha256=digest(p),
        ))
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")
    inputs.append(dict(
        input_id=PILOT_FILE.name,
        public_source_accession="01_viking_age_pilot",
        size_bytes=PILOT_FILE.stat().st_size,
        sha256=PILOT_HASH,
    ))
    write(OUT / "inputs.tsv", inputs)

    gcnt = Counter(p["group"] for p in people_sorted)
    scnt = Counter(p["source_dataset"] for p in people_sorted if p["group"] == "focal")
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    n_exp = sum(r["expanded_ge_1p5x"] for r in cov_audit_rows)
    print(f"Study 32 cohort frozen: groups={dict(gcnt)} | focal_sources={dict(scnt)} | overlap_dedup={len(overlap_masters)}")
    print(f"Published positive controls: focal_pairs={len(f_rels)} (total={len(rels)}) | Carrión expanded>=1.5x={n_exp}/243 | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
