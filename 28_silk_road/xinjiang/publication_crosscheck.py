#!/usr/bin/env python3
"""
Cross-check all Substudy 28C (Xinjiang) ordinary-screen leads, distant-kinship
follow-up leads, and third-edge audits against Kumar et al. (2022, Science,
doi:10.1126/science.abk1534) Supplementary Tables S1 and S2
(science.abk1534_tables_s1_to_s16.zip).

Uses only the Python standard library (zipfile + xml.etree.ElementTree).
Writes outputs/kumar2022_crosscheck.tsv and outputs/kumar2022_s2_summary.tsv
without modifying inputs.tsv or panel.jsonl.
"""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re
import zipfile
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

EXPECTED_ZIP_SHA256 = "6d337cb52b0445d0c7fc7048ee58e18813ea8b46c067f3c07977980631c3b897"
EXPECTED_XLSX_SHA256 = "aa406687affc3532b48d767963a30a1cb36b800562d87af31b2dbe9cd9a0caa9"

NS = {
    "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}

DISTANT_AND_AUDIT_PAIRS = [
    ("C388", "C392", "distant_followup", "Hetian ~4th-degree candidate (90.8 cM chr5 + chr8; 22/22 LOCO)"),
    ("C1646", "C1647", "distant_followup", "Wutulan XJ_D01 arm A (305 cM all / 292 cM TV c=6; 22/22 LOCO)"),
    ("C1647", "C1649", "distant_followup", "Wutulan XJ_D01 arm B (318 cM all / 259 cM TV c=6; 22/22 LOCO)"),
    ("C3671", "C830", "distant_followup", "Zhagunluke XJ_C10 third edge (316 cM all / 312 cM TV c=6; R-Y81807)"),
    ("C1678", "C1679", "distant_followup", "Simutasi distant pair (145 cM all; R-S21872 < R-Z2124)"),
    ("C627", "C785", "distant_followup", "Tangbalesayi XJ_D03 distant arm (190 cM / 136 cM TV; PROVISIONAL_PASS)"),
    ("C1227", "C1230", "distant_followup", "Jierzankale single-segment chr1 lead (0 cM TV c=6; 0 trio gain)"),
    ("C627", "C787", "third_edge_audit", "Tangbalesayi XJ_D03 third edge (42-71 cM all / 64.5 cM TV c=6)"),
    ("C1646", "C1649", "third_edge_audit", "Wutulan XJ_D01 third edge (unrelated, LLR=0.0)"),
    ("C1220", "C1230", "third_edge_audit", "Jierzankale XJ_D02 third edge (weak/unrelated, +0.1-1.0 TV)"),
    ("C814", "C822", "third_edge_audit", "Zhagunluke XJ_C15 third edge (unrelated, LLR=0.0)"),
    ("C1701", "C3349", "cross_site_audit", "Bronze Age cross-site 80 km (collapses to 0 cM on ba_only)"),
]


def col_idx(ref):
    m = re.match(r"([A-Z]+)", ref)
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx_sheets(xlsx_bytes, target_names):
    with zipfile.ZipFile(io.BytesIO(xlsx_bytes)) as x:
        ss = [
            "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
            for si in ET.fromstring(x.read("xl/sharedStrings.xml")).findall("m:si", NS)
        ]
        wb = ET.fromstring(x.read("xl/workbook.xml"))
        rels = {el.get("Id"): el.get("Target") for el in ET.fromstring(x.read("xl/_rels/workbook.xml.rels"))}
        sheets = {
            sh.get("name"): "xl/" + rels[sh.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")].lstrip("/")
            for sh in wb.findall(".//m:sheet", NS)
        }
        out = {}
        for name in target_names:
            root = ET.fromstring(x.read(sheets[name]))
            rows = []
            for row in root.findall(".//m:sheetData/m:row", NS):
                vals = {}
                for c in row.findall("m:c", NS):
                    idx = col_idx(c.get("r"))
                    t = c.get("t")
                    v = c.find("m:v", NS)
                    if t == "s" and v is not None:
                        vals[idx] = ss[int(v.text)]
                    elif t == "inlineStr":
                        vals[idx] = "".join(el.text or "" for el in c.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
                    elif v is not None:
                        vals[idx] = v.text
                if vals:
                    rows.append([vals.get(i, "") for i in range(max(vals) + 1)])
            out[name] = rows
        return out


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--supplement", type=Path, required=True, help="Path to science.abk1534_tables_s1_to_s16.zip")
    args = ap.parse_args()

    zip_bytes = args.supplement.read_bytes()
    zip_sha = hashlib.sha256(zip_bytes).hexdigest()
    if zip_sha != EXPECTED_ZIP_SHA256:
        raise ValueError(f"Unexpected supplement zip SHA-256: {zip_sha}")
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as z:
        xlsx_bytes = z.read("science.abk1534_tables_s1_to_s16.xlsx")
    xlsx_sha = hashlib.sha256(xlsx_bytes).hexdigest()
    if xlsx_sha != EXPECTED_XLSX_SHA256:
        raise ValueError(f"Unexpected supplement xlsx SHA-256: {xlsx_sha}")

    sheets = read_xlsx_sheets(xlsx_bytes, ("TableS1_SampleInfo", "TableS2_Kinship"))
    s1_by_id = {r[0].strip(): r for r in sheets["TableS1_SampleInfo"][2:] if r and r[0].strip()}
    s2_rows = [r for r in sheets["TableS2_Kinship"][2:] if len(r) >= 12 and r[1].strip() and r[5].strip()]
    s2_by_pair = {}
    for r in s2_rows:
        k = tuple(sorted((r[1].strip(), r[5].strip())))
        s2_by_pair[k] = r

    roster = {r["master_id"]: r for r in csv.DictReader((OUT / "people.tsv").open(), delimiter="\t")}
    main_leads = list(csv.DictReader((OUT / "main_leads.tsv").open(), delimiter="\t"))
    ord_trigs = {tuple(sorted((r["a"], r["b"]))): r for r in main_leads if r["trigger"] == "1"}

    def s1_info(mid):
        r = s1_by_id.get(mid, [])
        used = r[11].strip() if len(r) > 11 else "missing"
        grp = r[9].strip() if len(r) > 9 else ""
        mt_c = r[20].strip() if len(r) > 20 else ""
        return used, grp, mt_c

    out_rows = []
    seen = set()

    # 1. All 19 ordinary screen triggers
    for k, lr in sorted(ord_trigs.items(), key=lambda kv: -float(kv[1]["z"])):
        a, b = k
        seen.add(k)
        s2 = s2_by_pair.get(k)
        ua, ga, _ = s1_info(a)
        ub, gb, _ = s1_info(b)
        cat = "ordinary_repro_within" if (lr["geography"] == "within_site" and lr["joint"] == "1") else (
            "ordinary_genome_within" if lr["geography"] == "within_site" else "ordinary_cross_site_rejected"
        )
        out_rows.append(dict(
            a=a, b=b, site_a=lr["site_a"], site_b=lr["site_b"], geography=lr["geography"],
            date_gap_yr=lr["date_gap_yr"], study28_category=cat,
            aadr_col31=lr["recorded"],
            in_kumar_table_s2=int(s2 is not None),
            kumar_s2_rel=s2[8].strip() if s2 else "absent",
            kumar_s2_norm_p0=f"{float(s2[11]):.4f}" if s2 else "NA",
            kumar_s2_z_upper=f"{float(s2[9]):.2f}" if s2 else "NA",
            kumar_s1_used_a=ua, kumar_s1_used_b=ub,
            kumar_s1_group_a=ga, kumar_s1_group_b=gb,
            both_included_in_kumar_s1=int(ua == "Included" and ub == "Included"),
            note=f"z={lr['z']}, z_tv={lr['z_tv']}, votes={lr['priority_votes_fwd']}",
        ))

    # 2. All 12 distant-followup / third-edge / cross-site audit pairs
    for a, b, cat, note in DISTANT_AND_AUDIT_PAIRS:
        k = tuple(sorted((a, b)))
        if k in seen:
            continue
        seen.add(k)
        a, b = k
        pa, pb = roster[a], roster[b]
        s2 = s2_by_pair.get(k)
        ua, ga, _ = s1_info(a)
        ub, gb, _ = s1_info(b)
        geo = "within_site" if pa["site"] == pb["site"] else "cross_site"
        dgap = max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))
        out_rows.append(dict(
            a=a, b=b, site_a=pa["site"], site_b=pb["site"], geography=geo,
            date_gap_yr=str(dgap), study28_category=cat,
            aadr_col31="-",
            in_kumar_table_s2=int(s2 is not None),
            kumar_s2_rel=s2[8].strip() if s2 else "absent",
            kumar_s2_norm_p0=f"{float(s2[11]):.4f}" if s2 else "NA",
            kumar_s2_z_upper=f"{float(s2[9]):.2f}" if s2 else "NA",
            kumar_s1_used_a=ua, kumar_s1_used_b=ub,
            kumar_s1_group_a=ga, kumar_s1_group_b=gb,
            both_included_in_kumar_s1=int(ua == "Included" and ub == "Included"),
            note=note,
        ))

    write_tsv(
        OUT / "kumar2022_crosscheck.tsv",
        out_rows,
        ["a", "b", "site_a", "site_b", "geography", "date_gap_yr", "study28_category", "aadr_col31",
         "in_kumar_table_s2", "kumar_s2_rel", "kumar_s2_norm_p0", "kumar_s2_z_upper",
         "kumar_s1_used_a", "kumar_s1_used_b", "kumar_s1_group_a", "kumar_s1_group_b",
         "both_included_in_kumar_s1", "note"],
    )

    # 3. Full accounting of all 87 Table S2 pairs (and 48 pairs inside our 153-person PASS roster)
    in_roster = {k: r for k, r in s2_by_pair.items() if k[0] in roster and k[1] in roster}
    s2_untriggered = {k: r for k, r in in_roster.items() if k not in ord_trigs}
    untrig_xsite = [k for k in s2_untriggered if roster[k[0]]["site"] != roster[k[1]]["site"]]
    untrig_within = [k for k in s2_untriggered if roster[k[0]]["site"] == roster[k[1]]["site"]]
    max_xsite_gap = max(
        max(0, max(int(roster[a]["early"]), int(roster[b]["early"])) - min(int(roster[a]["late"]), int(roster[b]["late"])))
        for a, b in untrig_xsite
    )
    summary_rows = [
        dict(metric="supplement_zip_sha256", value=zip_sha, note="science.abk1534_tables_s1_to_s16.zip (doi:10.1126/science.abk1534)"),
        dict(metric="supplement_xlsx_sha256", value=xlsx_sha, note="science.abk1534_tables_s1_to_s16.xlsx"),
        dict(metric="kumar_table_s2_total_pairs", value=str(len(s2_rows)), note="26 First, 55 Second, 6 Identical/SameIndividual across 201 sequenced genomes"),
        dict(metric="kumar_table_s2_in_153_pass_roster", value=str(len(in_roster)), note="Both individuals retained in Study 28C 153-person PASS roster"),
        dict(metric="s2_recovered_ordinary_within_repro", value=str(sum(1 for r in out_rows if r["study28_category"] == "ordinary_repro_within" and r["in_kumar_table_s2"] == 1)), note="Within-site Table S2 pairs recovered with 12/20-20/20 reproducible segments"),
        dict(metric="s2_recovered_ordinary_within_genome", value=str(sum(1 for r in out_rows if r["study28_category"] == "ordinary_genome_within" and r["in_kumar_table_s2"] == 1)), note="C2043 x C2045 (Chaganguole BA genome-only)"),
        dict(metric="s2_ordinary_cross_site_rejected", value=str(sum(1 for r in out_rows if r["study28_category"] == "ordinary_cross_site_rejected" and r["in_kumar_table_s2"] == 1)), note="C2032 x C2043 (1700 yr gap) and C1235 x C1633 (378 yr gap); joint=0, 0 cM IBD"),
        dict(metric="s2_untriggered_cross_site", value=str(len(untrig_xsite)), note=f"Cross-site READ calls not triggered by adaptive screen (date gaps up to {max_xsite_gap} yr)"),
        dict(metric="s2_untriggered_within_site_low_overlap", value=str(len(untrig_within)), note="7 low-SNP-overlap Shanpula/Zhagunluke READ pairs below adaptive coverage floor"),
        dict(metric="study28_ordinary_repro_absent_from_s2", value=str(sum(1 for r in out_rows if r["study28_category"] == "ordinary_repro_within" and r["in_kumar_table_s2"] == 0)), note="C1673xC1675 (Kuokesuxi), C830xC833 (Zhagunluke), C1633xC1635 (Wutulan)"),
        dict(metric="study28_distant_followup_absent_from_s2", value=str(sum(1 for r in out_rows if r["study28_category"] == "distant_followup" and r["in_kumar_table_s2"] == 0)), note="All 7 scoped distant-kinship leads absent from Kumar Table S2"),
    ]
    write_tsv(OUT / "kumar2022_s2_summary.tsv", summary_rows, ["metric", "value", "note"])
    print(f"Wrote {len(out_rows)} rows to kumar2022_crosscheck.tsv and {len(summary_rows)} rows to kumar2022_s2_summary.tsv")


if __name__ == "__main__":
    main()
