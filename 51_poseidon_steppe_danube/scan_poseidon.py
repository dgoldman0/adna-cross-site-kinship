#!/usr/bin/env python3
"""Study 51 (51_poseidon_steppe_danube):
Harmonize three non-AADR Poseidon 1240K packages via tools/experimental/pack_panel.py:
  - 2025_Schuetz_Sarmatians (n=156, Hungary/Romania, 100% UDG=half Shotgun)
  - 2026_Ghalichi_IAEliteNomads (n=45 scorable >=20k SNPs, Kazakhstan, 25 half + 20 minus)
  - 2026_Golubinski_Maslomecz (n=37, Poland Wielbark, 26 mixed + 11 plus)
and run:
  1. Complete 22-autosome duplicate-skeleton guard across all 238 Poseidon profiles
     (within-Poseidon, cross-Poseidon, and Poseidon x all 24-panel AADR + overlapping seam burials).
  2. Single-pass 22-chromosome exact BLAS GEMM + 3-fold OOF rank-25 symmetric SVD
     (all SNPs and transversions, MAD-calibrated) across N ~ 7,650 profiles.
  3. Full Stage-2 nearest-30-peer validation (ungated 4-way pHMM, pedigree_model all_c10/tv_c6,
     genetic_kinship pairwise ladders + 152-history unordered trios, 15-peer 135-interval
     segment null tests, 6-class substitution balance, 22-chr LOCO jackknifes) with automatic
     published-control tagging against Schuetz Tables S1d/S6a, Ghalichi .janno, Golubinski
     PMC12924530, and AADR Family relations.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
    str(ROOT / "46_network_sweep"),
]
from cohort import ANNO, GENO, IND, SNP
from prepare import stream_aadr
from panels import digest, read, write
import pedigree_model as pm
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit
from scan_autosomal import RANK_K, km_dist, rand_sym_lowrank, ungated_pair_phmm_4way
from relaxed_cross_site_scan import parse_date_bounds, rand_sym_embedding

RELEASE = "d677899aeffd7e57a05ae9912dbf13b41a747791e225982a9c20bbf8ea033fdf"

EXTRA_AADR_IDS = [
    "DA139.SG", "DA141.SG", "DA145.SG", "DA202.SG", "MJ-38.SG",
    "PCA0083.SG", "PCA0090.SG", "PCA0105.SG", "PCA0113.SG",
    "PCA0115.SG", "PCA0117.SG", "PCA0119.SG",
    "CGG_2_017682.SG", "CGG_2_021902.SG",
]

SCHUETZ_CTX_BOUNDS = {
    "Carpathian Basin Early Sarmatian Period": (50, 200),
    "Carpathian Basin Early-Middle Sarmatian Period": (50, 280),
    "Carpathian Basin Middle-Late Sarmatian Period": (150, 400),
    "Carpathian Basin Late Sarmatian Period": (250, 430),
    "Carpathian Basin Late Sarmatian-Hun Period": (300, 460),
    "Carpathian Basin Hun Period": (370, 490),
    "Carpathian Basin Sarmatian Unkown Period": (50, 450),
    "Western Steppe Sarmatian Period": (-150, 450),
    "Western Steppe Iron Age": (-800, -400),
}

# Published Golubinski et al. Genome Biology 2026 (PMC12924530) kinship & duplicate controls
GOLUBINSKI_PUB_CONTROLS = {
    ("PCA0113.SG", "PL085"): "Golubinski2026_PMC12924530_duplicate_grave260",
    ("PCA0105.SG", "PL076"): "Golubinski2026_PMC12924530_1st_or_halfsib",
    ("PL067", "PL083"): "Golubinski2026_PMC12924530_ancIBD_ge2x12cM",
    ("PL062", "PL063"): "Golubinski2026_PMC12924530_ancIBD_ge2x12cM",
    ("PL060", "PL063"): "Golubinski2026_PMC12924530_ancIBD_ge2x12cM",
    ("PL054", "PL060"): "Golubinski2026_PMC12924530_ancIBD_ge2x12cM",
    ("PL048", "PL070"): "Golubinski2026_PMC12924530_ancIBD_1x12cM",
    ("PL040", "PL042"): "Golubinski2026_PMC12924530_READv2_3rd_grave20",
    ("PL041", "PL042"): "Golubinski2026_PMC12924530_READv2_3rd_grave20",
}

FORCED_CONTROLS = [
    ("PCA0113.SG", "PL085", "ctrl_golubinski_dup_grave260"),
    ("PCA0105.SG", "PL076", "ctrl_golubinski_1st_crossarchive"),
    ("PL067", "PL083", "ctrl_golubinski_ibd"),
    ("PL062", "PL063", "ctrl_golubinski_ibd"),
    ("PL060", "PL063", "ctrl_golubinski_ibd"),
    ("PL054", "PL060", "ctrl_golubinski_ibd"),
    ("OFU-168_MNT", "TMH-509.SG", "ctrl_schuetz_ibd506"),
    ("OFU-422_MNT", "TMH-199.SG", "ctrl_schuetz_ibd342"),
    ("OFU-168_MNT", "TMH-798.SG", "ctrl_schuetz_ibd259"),
    ("OFU-422_MNT", "SZOD1-829.SG", "ctrl_schuetz_ibd123"),
    ("POG-10_MNT", "chy001.SG", "ctrl_schuetz_ibd56"),
    ("MDH-209_MNT", "R10658.SG", "ctrl_schuetz_ibd35"),
    ("MDH-82_MNT", "R6759.SG", "ctrl_schuetz_ibd31"),
    ("DA139.SG", "POG-10_MNT", "ctrl_schuetz_ibd30"),
    ("BIR002", "SHI002", "ctrl_ghalichi_2nd_crosssite"),
    ("BIR012", "SHI002", "ctrl_ghalichi_2nd_crosssite"),
    ("ESZ011", "ESZ012", "ctrl_ghalichi_1st"),
]

LOW_OV_WATCH = {
    "GOM001", "URD002", "SRK005", "BKB001",
    "PCA0105.SG", "PCA0113.SG", "PCA0090.SG", "CGG_2_021902.SG",
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def read_xlsx_sheet(path: Path, sheet_idx: int) -> list[dict[str, str]]:
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            ss = ["".join(t.text or "" for t in si.findall(".//{*}t"))
                  for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        s = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet_idx}.xml"))
        rows = []
        for row in s.findall(".//{*}sheetData/{*}row"):
            rdict = {}
            for c in row:
                col = "".join(ch for ch in c.attrib["r"] if ch.isalpha())
                v = c.findtext("{*}v")
                if v is None:
                    t = c.find(".//{*}t")
                    rdict[col] = (t.text or "").strip() if t is not None else ""
                else:
                    rdict[col] = (ss[int(v)] if c.attrib.get("t") == "s" else v).strip()
            rows.append(rdict)
        return rows


def parse_schuetz_cal_range(cal_str: str, ctx: str, bp_str: str) -> tuple[int, int, str]:
    s = (cal_str or "").strip()
    if s and s not in ("-", "None", "n/a"):
        # Extract all numeric ranges; handle BCE/CE suffixes
        nums = []
        for part in s.split(";"):
            part = part.strip()
            m_mix = re.match(r"(\d+)\s*BCE\s*[-–]\s*(\d+)\s*CE", part, re.I)
            if m_mix:
                nums.extend([-int(m_mix.group(1)), int(m_mix.group(2))])
                continue
            is_bce = "BCE" in part.upper()
            is_ce = "CE" in part.upper() and not is_bce
            for m in re.finditer(r"(\d+)\s*[-–]\s*(\d+)", part):
                a, b = int(m.group(1)), int(m.group(2))
                if is_bce:
                    nums.extend([-a, -b])
                elif is_ce:
                    nums.extend([a, b])
                else:
                    # Inherit era from full string
                    if "BCE" in s.upper() and "CE" not in s.upper().replace("BCE", ""):
                        nums.extend([-a, -b])
                    else:
                        nums.extend([a, b])
        if nums:
            lo, hi = min(nums), max(nums)
            return lo, hi, f"{s} (S1a C14)"
    if bp_str and bp_str not in ("-", "None", "n/a"):
        try:
            ce = round(1950.0 - float(bp_str))
            return ce - 100, ce + 100, f"{ce - 100}-{ce + 100} CE (S1a BP={bp_str})"
        except Exception:
            pass
    lo, hi = SCHUETZ_CTX_BOUNDS.get(ctx, (50, 450))
    return lo, hi, f"{lo}-{hi} CE ({ctx})"


def ensure_packed(work: Path, stem: str, target_snp: Path, packer: Path) -> Path:
    out_dir = work / f"packed_{stem}"
    if (out_dir / "panel.npz").is_file() and (out_dir / "pack_manifest.tsv").is_file():
        return out_dir
    bed = list((work / stem).rglob("*.bed"))[0]
    prefix = bed.with_suffix("")
    cmd = [sys.executable, "-B", str(packer), "--plink", str(prefix), "--target-snp", str(target_snp), "--out", str(out_dir)]
    log(f"Running pack_panel.py on {stem}...")
    subprocess.run(cmd, check=True)
    return out_dir


def load_poseidon_cohorts(work: Path, target_snp: Path, packer: Path):
    """Load and audit all 238 scorable Poseidon profiles + published control lookup tables."""
    # Parse Schuetz supplements
    s1a_raw = read_xlsx_sheet(work / "supps/schuetz_mmc2.xlsx", 1)
    s1a_hdr = s1a_raw[1]
    s1a_by_mid = {r["B"]: {s1a_hdr[k]: r.get(k, "") for k in s1a_hdr} for r in s1a_raw[2:] if r.get("B")}

    s1d_raw = read_xlsx_sheet(work / "supps/schuetz_mmc2.xlsx", 4)
    schuetz_correctkin: dict[tuple[str, str], str] = {}
    for r in s1d_raw[2:]:
        a, b = r.get("B", "").strip(), r.get("D", "").strip()
        if a and b:
            schuetz_correctkin[tuple(sorted((a, b)))] = f"Schuetz2025_S1d_correctKin:{r.get('K', '')}"

    s6a_raw = read_xlsx_sheet(work / "supps/schuetz_mmc7.xlsx", 1)
    schuetz_ancibd: dict[tuple[str, str], tuple[float, float, float]] = {}
    for r in s6a_raw[2:]:
        a, b = r.get("A", "").strip(), r.get("B", "").strip()
        if a and b:
            mx = float(r.get("C", "0") or "0")
            s8 = float(r.get("D", "0") or "0")
            s12 = float(r.get("F", "0") or "0")
            if s8 >= 8.0:
                schuetz_ancibd[tuple(sorted((a, b)))] = (mx, s8, s12)

    specs = [
        ("schuetz", "schuetz_sarmatians", "schuetz_sarmatians.zip",
         "Poseidon minotaur-archive 2025_Schuetz_Sarmatians 0.2.7 doi:10.1016/j.cell.2025.05.009", "SchutzCell2025"),
        ("ghalichi", "ghalichi_nomads", "ghalichi_nomads.zip",
         "Poseidon community-archive 2026_Ghalichi_IAEliteNomads 1.0.1 doi:10.1126/sciadv.aef0108", "GhalichiSciAdv2026"),
        ("golubinski", "golubinski_maslomecz", "golubinski_maslomecz.zip",
         "Poseidon community-archive 2026_Golubinski_Maslomecz 1.0.2 doi:10.1186/s13059-026-03969-4", "GolubinskiGenomeBiol2026"),
    ]

    people_rows: list[dict] = []
    packed_arrays: dict[str, np.ndarray] = {}
    pack_audit_rows: list[dict] = []
    input_rows: list[dict] = []
    ghalichi_rel: dict[tuple[str, str], str] = {}

    for stem, cohort_name, zname, acc, pub_tag in specs:
        zpath = work / zname
        input_rows.append(dict(input_id=zname, public_source_accession=acc, size_bytes=zpath.stat().st_size, sha256=digest(zpath)))
        pdir = ensure_packed(work, stem, target_snp, packer)
        z_npz = np.load(pdir / "panel.npz")
        snp_sha = str(z_npz["snp_sha256"])
        assert snp_sha == digest(target_snp), f"{stem} snp_sha256 mismatch!"
        gids_npz = list(z_npz["genetic_id"])
        pmat = z_npz["packed_mat"]
        gid_to_row = {g: i for i, g in enumerate(gids_npz)}

        mf_rows = list(csv.DictReader((pdir / "pack_manifest.tsv").open(encoding="utf-8"), delimiter="\t"))
        mf_align = {r["name"]: int(r["size_bytes"]) for r in mf_rows if r["kind"] in ("alignment", "genotypes")}
        pack_audit_rows.append(dict(
            cohort=cohort_name, n_packed=len(gids_npz), snp_sha256=snp_sha,
            matched_direct=mf_align.get("matched_direct", 0),
            matched_polarity_flip=mf_align.get("matched_polarity_flip", 0),
            allele_mismatch=mf_align.get("allele_mismatch", 0),
            raw_heterozygotes=mf_align.get("raw_heterozygotes", 0),
            out_hom_alt_2=mf_align.get("out_hom_alt_2", 0),
            out_hom_ref_0=mf_align.get("out_hom_ref_0", 0),
            out_missing_3=mf_align.get("out_missing_3", 0),
        ))

        janno = list((work / stem).rglob("*.janno"))[0]
        for r in csv.DictReader(janno.open(encoding="utf-8"), delimiter="\t"):
            gid = r["Poseidon_ID"].strip()
            snps_1240k = int(r["Nr_SNPs"]) if r.get("Nr_SNPs", "").isdigit() else 0
            if snps_1240k < 20000:
                log(f"  Excluding ultra-low-coverage {cohort_name} profile {gid} (Nr_SNPs={snps_1240k} < 20,000)")
                continue
            sex = r.get("Genetic_Sex", "U").strip()
            udg = r.get("UDG", "n/a").strip()
            cap = r.get("Capture_Type", "n/a").strip()
            country = r.get("Country", "").strip()
            site = r.get("Site", "").strip() or r.get("Location", "").strip()
            lat = float(r["Latitude"]) if r.get("Latitude", "n/a") not in ("", "n/a", "NA") else None
            lon = float(r["Longitude"]) if r.get("Longitude", "n/a") not in ("", "n/a", "NA") else None
            warns = []

            if stem == "schuetz":
                mid = r["Individual_ID"].strip()
                s1 = s1a_by_mid[mid]
                early, late, dstr = parse_schuetz_cal_range(
                    s1.get("Calibrated radiocarbon dating (BCE/CE)", ""),
                    s1.get("Archaeologocal context", ""),
                    s1.get("Median BP", ""),
                )
                skel = s1.get("Grave no.", "").strip()
                if not skel or skel == "-":
                    skel = mid
                y_iso = r.get("Y_Haplogroup_ISOGG", "n/a").strip()
                y_mk = s1.get("Y Hg marker", "").strip() or ".."
                mt = r.get("MT_Haplogroup", "n/a").strip()
                if sex == "M" and r.get("Contamination", "n/a") not in ("", "n/a") and float(r["Contamination"]) > 0.05:
                    warns.append(f"ANGSD={float(r['Contamination']):.4f}")
                mt_c = s1.get("Estimated MT contamination (%, Schmutzi)", "").strip()
                if mt_c and mt_c not in ("-", "NA", "n/a"):
                    try:
                        if float(mt_c) >= 5.0:
                            warns.append(f"Schmutzi_mt={mt_c}%")
                    except Exception:
                        pass
                if r.get("Date_Note", "n/a") not in ("", "n/a"):
                    warns.append(f"DateNote:{r['Date_Note'][:60]}")
            elif stem == "ghalichi":
                mid = gid
                early = int(round(float(r["Date_BC_AD_Start"])))
                late = int(round(float(r["Date_BC_AD_Stop"])))
                dstr = f"{early}..{late} CE ({r.get('Date_Type', '')})"
                skel = r.get("Collection_ID", "").strip()
                if not skel or skel == "n/a":
                    skel = gid
                y_iso = r.get("Y_Haplogroup", "n/a").strip()
                y_mk = y_iso
                mt = r.get("MT_Haplogroup", "n/a").strip()
                if r.get("Contamination_Note", "n/a") not in ("", "n/a"):
                    warns.append(r["Contamination_Note"])
                for cv in r.get("Contamination", "").split(";"):
                    if cv not in ("", "n/a", "NA"):
                        try:
                            if float(cv) > 0.05:
                                warns.append(f"contam={cv}")
                        except Exception:
                            pass
                if r.get("Relation_To", "n/a") not in ("", "n/a"):
                    degs = r.get("Relation_Degree", "").split(";")
                    for idx_t, other in enumerate(r["Relation_To"].split(";")):
                        other = other.strip()
                        if other:
                            d_lbl = degs[idx_t].strip() if idx_t < len(degs) else "rel"
                            ghalichi_rel[tuple(sorted((gid, other)))] = f"Ghalichi2026_janno:{d_lbl}"
            else:  # golubinski
                mid = gid
                early = int(round(float(r["Date_BC_AD_Start"])))
                late = int(round(float(r["Date_BC_AD_Stop"])))
                dstr = f"{early}..{late} CE ({r.get('Date_Type', '')})"
                skel = r.get("Collection_ID", "").strip()
                if not skel or skel == "n/a":
                    skel = gid
                y_iso = r.get("Y_Haplogroup", "n/a").strip()
                y_mk = y_iso
                mt = r.get("MT_Haplogroup", "n/a").strip()
                if r.get("Contamination", "n/a") not in ("", "n/a", "NA"):
                    try:
                        if float(r["Contamination"]) > 0.05:
                            warns.append(f"Schmutzi={r['Contamination']}")
                    except Exception:
                        pass

            packed_arrays[gid] = pmat[gid_to_row[gid]]
            people_rows.append(dict(
                cohort=cohort_name, genetic_id=gid, master_id=mid,
                country=country, site=site, lat=lat, lon=lon,
                early=early, late=late, mean_ce=round(0.5 * (early + late), 1), date=dstr,
                sex=sex, udg=udg, capture_type=cap, snps_1240k=snps_1240k,
                y=y_iso, y_marker=y_mk, mt=mt, skeletal_code=skel,
                warnings="; ".join(warns) if warns else "..",
                publication=pub_tag,
            ))

    for fn, acc in [
        ("schuetz_mmc2.xlsx", "Schuetz et al. Cell 2025 doi:10.1016/j.cell.2025.05.009 mmc2 Tables S1a-f"),
        ("schuetz_mmc7.xlsx", "Schuetz et al. Cell 2025 doi:10.1016/j.cell.2025.05.009 mmc7 Tables S6a-c"),
    ]:
        p = work / "supps" / fn
        input_rows.append(dict(input_id=fn, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))

    return people_rows, packed_arrays, pack_audit_rows, input_rows, schuetz_correctkin, schuetz_ancibd, ghalichi_rel


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="AADR v66.p1 2M directory")
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks repo")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    ap.add_argument("--work", type=Path, default=HERE / "work", help="Working directory containing Poseidon ZIPs/supps")
    ap.add_argument("--max-stage2", type=int, default=250, help="Hard cap on Stage-2 pairs")
    args = ap.parse_args()

    t0 = monotonic()
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_kinship import fit_trio, fit_unordered_trio
    from genetic_network.pedigrees.families import families as trio_families

    packer = args.builder / "tools/experimental/pack_panel.py"
    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    n_snp = sum(1 for _ in snp_path.open())
    n_auto = len(smap.idx)

    # 1. Load & harmonize all 238 Poseidon profiles via pack_panel.py
    pos_rows, pos_packed, pack_audit, input_rows, sch_ck, sch_ibd, gh_rel = load_poseidon_cohorts(args.work, snp_path, packer)
    pos_by_id = {r["genetic_id"]: r for r in pos_rows}
    pos_ids = [r["genetic_id"] for r in pos_rows]
    n_pos = len(pos_ids)
    write(OUT / "pack_audit.tsv", pack_audit)
    log(f"Loaded {n_pos} scorable Poseidon profiles via pack_panel.py (schuetz={sum(r['cohort']=='schuetz_sarmatians' for r in pos_rows)}, ghalichi={sum(r['cohort']=='ghalichi_nomads' for r in pos_rows)}, golubinski={sum(r['cohort']=='golubinski_maslomecz' for r in pos_rows)})")

    # 2. Load 24-panel registry + 14 unowned overlapping AADR profiles
    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")
    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif r["kind"] == "arm" and r["evidence"] == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))
    known_links = {tuple(sorted((lk.a, lk.b))) for lk in panel.links}
    link_adj = defaultdict(set)
    for a, b in known_links:
        link_adj[a].add(b); link_adj[b].add(a)

    ind_row: dict[str, int] = {}
    with (args.archive / IND).open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    aadr_ids = sorted(
        (pid for pid in (set(panel.people) | set(EXTRA_AADR_IDS)) if pid in ind_row)
    )
    aadr_set = set(aadr_ids)
    assert aadr_set.isdisjoint(pos_by_id), f"ID overlap: {aadr_set & set(pos_by_id)}"
    all_ids = pos_ids + aadr_ids
    N = len(all_ids)
    pid_to_idx = {pid: i for i, pid in enumerate(all_ids)}
    log(f"Unified matrix: {n_pos} Poseidon + {len(aadr_ids)} AADR (24-panel + {len(set(EXTRA_AADR_IDS) - set(panel.people))} unowned seam) = {N} total")

    for fn in (ANNO, IND, SNP, GENO):
        p = args.archive / fn
        input_rows.append(dict(input_id=fn, public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW", size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "inputs.tsv", input_rows)

    anno_meta = {}
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) < 48 or r[0] not in aadr_set:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            anno_meta[r[0]] = dict(
                master_id=r[2].strip(), country=r[16].strip(), site=r[14].strip(),
                lat=lat, lon=lon, pub=r[6].strip(), skel=r[3].strip(),
                lib=r[44].strip(), fam=r[31].strip(),
                markers=int(r[26]) if r[26].isdigit() else 0,
                y=r[34].strip(), mt=r[38].strip(), sex=r[30].strip(),
                date=r[10].strip(), bp_mean=r[8].strip(), bp_sd=r[9].strip(),
            )

    # Unified metadata & date bounds across all N profiles
    birth_early = np.empty(N, dtype=np.int32)
    birth_late = np.empty(N, dtype=np.int32)
    meta_all: dict[str, dict] = {}
    for i, pid in enumerate(all_ids):
        if i < n_pos:
            pr = pos_by_id[pid]
            birth_early[i], birth_late[i] = int(pr["early"]) - 100, int(pr["late"])
            meta_all[pid] = dict(
                master_id=pr["master_id"], panel=pr["cohort"], country=pr["country"],
                site=pr["site"], lat=pr["lat"], lon=pr["lon"], date=pr["date"],
                pub=pr["publication"], skel=pr["skeletal_code"],
                lib=f"{pr['capture_type']}.{pr['udg']}", udg=pr["udg"],
                fam="..", markers=pr["snps_1240k"], y=pr["y"], mt=pr["mt"], sex=pr["sex"],
            )
        else:
            am = anno_meta.get(pid, {})
            if pid in births:
                e_y, l_y = births[pid]
            else:
                d_s = panel.people[pid].get("date", "") if pid in panel.people else am.get("date", "")
                e_y, l_y = parse_date_bounds(d_s, am.get("bp_mean", ""), am.get("bp_sd", ""))
            birth_early[i], birth_late[i] = e_y, l_y
            p_lbl = ",".join(sorted(panel.people[pid]["networks"])) if pid in panel.people else "aadr_unowned_seam"
            s_lbl = panel.people[pid].get("site", am.get("site", "")) if pid in panel.people else am.get("site", "")
            d_lbl = panel.people[pid].get("date", am.get("date", "")) if pid in panel.people else am.get("date", "")
            meta_all[pid] = dict(
                master_id=am.get("master_id", pid), panel=p_lbl, country=am.get("country", ""),
                site=s_lbl, lat=am.get("lat"), lon=am.get("lon"), date=d_lbl,
                pub=am.get("pub", ""), skel=am.get("skel", ""),
                lib=am.get("lib", ""), udg="minus" if "minus" in am.get("lib", "").lower() else "treated",
                fam=am.get("fam", ".."), markers=am.get("markers", 0),
                y=am.get("y", ".."), mt=am.get("mt", ".."), sex=am.get("sex", "U"),
            )

    # Stream AADR 2M.geno.zst and combine with pack_panel.py packed Poseidon arrays
    log(f"Streaming {len(aadr_ids)} AADR genomes from {GENO} ({n_snp} SNPs)...")
    targets = [dict(source_row=ind_row[pid], genetic_id=pid) for pid in aadr_ids]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    G = np.full((N, n_auto), 2, dtype=np.uint8)
    rng_het = np.random.default_rng(2026)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    for i, pid in enumerate(all_ids):
        packed = pos_packed[pid] if i < n_pos else raw_dict[pid]
        arr = ((packed[:, None] >> shifts) & 3).ravel()[smap.idx]
        row = np.full(n_auto, 2, dtype=np.uint8)
        row[arr == 0] = 0
        row[arr == 2] = 1
        het = (arr == 1)
        if het.any():
            row[het] = rng_het.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
        G[i] = row
        if i < n_pos:
            pos_by_id[pid]["snps_2m_matched"] = int((row != 2).sum())
    del raw_dict, pos_packed
    write(OUT / "poseidon_people.tsv", pos_rows)
    log(f"Packed unified G={G.shape} ({G.nbytes / 1e9:.2f} GB) in {monotonic()-t0:.1f}s")

    # 3. Single-pass 22-chromosome exact BLAS GEMM + 22-autosome duplicate guard on Poseidon pairs
    log("Running 22-chromosome exact BLAS GEMM (3 folds x all/tv + Poseidon duplicate guard)...")
    fold_ov_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_ov_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]

    # Duplicate guard tracks all (n_pos x N) pairs!
    dup_obs = np.zeros((n_pos, N), dtype=np.int8)
    dup_le65 = np.zeros((n_pos, N), dtype=np.int8)
    dup_max = np.zeros((n_pos, N), dtype=np.float32)
    dup_sum_ratio = np.zeros((n_pos, N), dtype=np.float32)
    chr_centers = []

    CHUNK = 16384
    tv_bool = smap.tv
    for c in range(1, 23):
        f_idx = c % 3
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        ov_c = np.zeros((N, N), dtype=np.float32)
        d_c = np.zeros((N, N), dtype=np.float32)
        for s in range(lo, hi, CHUNK):
            e = min(s + CHUNK, hi)
            sub = G[:, s:e]
            m = (sub != 2).astype(np.float32)
            g_arr = (sub == 1).astype(np.float32)
            ov_c += m @ m.T
            d_c += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
        fold_ov_all[f_idx] += ov_c
        fold_d_all[f_idx] += d_c

        # Compute per-chromosome baseline strictly on Poseidon-involved pairs (the exact 1240K x 2M SNP overlap!)
        # rather than all-AADR 2M pairs (whose lower-MAF 2M-only sites pull the global median down from ~0.22 to ~0.155).
        rng_c = np.random.default_rng(100 + c)
        ri = rng_c.integers(0, n_pos, size=100000)
        rj = rng_c.integers(0, N, size=100000)
        ok_s = (ri != rj) & (ov_c[ri, rj] >= 100)
        center = float(np.median(d_c[ri[ok_s], rj[ok_s]] / ov_c[ri[ok_s], rj[ok_s]]))
        chr_centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))

        ov_p = ov_c[:n_pos, :]
        d_p = d_c[:n_pos, :]
        has_ov = ov_p >= 30
        with np.errstate(divide="ignore", invalid="ignore"):
            rat_p = np.where(has_ov, (d_p / ov_p) / center, np.nan)
        dup_obs += has_ov.astype(np.int8)
        dup_le65 += (has_ov & (rat_p <= 0.65)).astype(np.int8)
        dup_max = np.where(has_ov, np.maximum(dup_max, np.nan_to_num(rat_p, nan=0.0)), dup_max)
        dup_sum_ratio += np.where(has_ov, np.nan_to_num(rat_p, nan=0.0), 0.0)

        tv_idx = np.flatnonzero(tv_bool[lo:hi]) + lo
        if len(tv_idx) > 0:
            ov_t = np.zeros((N, N), dtype=np.float32)
            d_t = np.zeros((N, N), dtype=np.float32)
            for s in range(0, len(tv_idx), CHUNK):
                sub = G[:, tv_idx[s:s + CHUNK]]
                m = (sub != 2).astype(np.float32)
                g_arr = (sub == 1).astype(np.float32)
                ov_t += m @ m.T
                d_t += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
            fold_ov_tv[f_idx] += ov_t
            fold_d_tv[f_idx] += d_t
        if c % 5 == 0 or c == 22:
            log(f"  Chromosome {c}/22 complete ({monotonic()-t0:.1f}s)")

    write(OUT / "identity_centers.tsv", chr_centers)

    # Duplicate-skeleton audit across all Poseidon pairs (within, cross-Poseidon, and Poseidon x AADR)
    dup_mean = np.where(dup_obs > 0, dup_sum_ratio / np.maximum(dup_obs, 1), 9.9)
    dup_rows = []
    held_pairs = set()
    for a_i in range(n_pos):
        for b_i in range(N):
            if b_i == a_i or (b_i < n_pos and b_i < a_i):
                continue
            obs_c = int(dup_obs[a_i, b_i])
            if obs_c < 15:
                continue
            mx = float(dup_max[a_i, b_i])
            mn = float(dup_mean[a_i, b_i])
            le = int(dup_le65[a_i, b_i])
            if not (mx <= 0.68 or (mn <= 0.60 and le >= max(15, obs_c - 3))):
                continue
            pa_id, pb_id = sorted((all_ids[a_i], all_ids[b_i]))
            is_hold = bool(mx <= 0.65 or (mn <= 0.58 and le >= max(18, obs_c - 2)))
            if is_hold:
                held_pairs.add((pa_id, pb_id))
            ma, mb = meta_all[pa_id], meta_all[pb_id]
            dist = km_dist(ma["lat"], ma["lon"], mb["lat"], mb["lon"])
            dup_rows.append(dict(
                a=pa_id, b=pb_id, master_a=ma["master_id"], master_b=mb["master_id"],
                panel_a=ma["panel"], panel_b=mb["panel"],
                country_a=ma["country"], country_b=mb["country"],
                site_a=ma["site"], site_b=mb["site"],
                km=dist if dist is not None else "NA",
                date_a=ma["date"], date_b=mb["date"],
                pub_a=ma["pub"], pub_b=mb["pub"],
                skel_a=ma["skel"], skel_b=mb["skel"],
                sex_a=ma["sex"], sex_b=mb["sex"],
                y_a=ma["y"], y_b=mb["y"], mt_a=ma["mt"], mt_b=mb["mt"],
                autosomes=obs_c, mean_ratio=round(mn, 5), max_ratio=round(mx, 5),
                n_le65=le, status="hold" if is_hold else "close_usable",
            ))
    dup_rows.sort(key=lambda r: (r["status"] != "hold", r["mean_ratio"], r["a"], r["b"]))
    write(OUT / "poseidon_identity.tsv", dup_rows, [
        "a", "b", "master_a", "master_b", "panel_a", "panel_b",
        "country_a", "country_b", "site_a", "site_b", "km", "date_a", "date_b",
        "pub_a", "pub_b", "skel_a", "skel_b", "sex_a", "sex_b", "y_a", "y_b",
        "mt_a", "mt_b", "autosomes", "mean_ratio", "max_ratio", "n_le65", "status",
    ])
    del dup_obs, dup_le65, dup_max, dup_sum_ratio, dup_mean
    log(f"22-autosome duplicate-skeleton audit: {len(held_pairs)} holds, {len(dup_rows)} total flagged rows")
    for r in dup_rows:
        log(f"  DUP [{r['status']}]: {r['a']} ({r['panel_a']}) x {r['b']} ({r['panel_b']}) km={r['km']} chr={r['autosomes']} mean={r['mean_ratio']} max={r['max_ratio']} le65={r['n_le65']}")

    # 4. Out-of-fold 3-chromosome-fold rank-25 symmetric SVD + 25D embedding
    def fit_oof(fold_ov, fold_d, label, make_emb=False):
        tot_ov = fold_ov[0] + fold_ov[1] + fold_ov[2]
        tot_d = fold_d[0] + fold_d[1] + fold_d[2]
        tot_e = np.zeros((N, N), dtype=np.float32)
        global_means = []
        for f in range(3):
            ok_f = fold_ov[f] >= 200
            global_means.append(float(np.sum(fold_d[f][ok_f]) / np.maximum(np.sum(fold_ov[f][ok_f]), 1.0)))
        for f in range(3):
            ov_out = tot_ov - fold_ov[f]
            d_out = tot_d - fold_d[f]
            ok = ov_out >= 100
            gmean_out = float(np.sum(d_out[ok]) / np.maximum(np.sum(ov_out[ok]), 1.0))
            with np.errstate(divide="ignore", invalid="ignore"):
                P = np.where(ok, d_out / ov_out, np.nan).astype(np.float32)
            row_med = np.nanmedian(P, axis=1)
            row_med = np.where(np.isfinite(row_med), row_med, gmean_out).astype(np.float32)
            np.fill_diagonal(P, row_med)
            miss = ~np.isfinite(P)
            if miss.any():
                P[miss] = (0.5 * (row_med[:, None] + row_med[None, :]))[miss]
            P_hat = rand_sym_lowrank(P, RANK_K, n_iter=3, seed=42 + f)
            scale = global_means[f] / max(gmean_out, 1e-6)
            tot_e += fold_ov[f] * np.clip(P_hat * scale, 0.02, 0.499)
            del P, P_hat
        emb = None
        if make_emb:
            ok_full = tot_ov >= 200
            gm = float(np.sum(tot_d[ok_full]) / np.maximum(np.sum(tot_ov[ok_full]), 1.0))
            with np.errstate(divide="ignore", invalid="ignore"):
                Pf = np.where(ok_full, tot_d / tot_ov, np.nan).astype(np.float32)
            rm = np.nanmedian(Pf, axis=1)
            rm = np.where(np.isfinite(rm), rm, gm).astype(np.float32)
            np.fill_diagonal(Pf, rm)
            ms = ~np.isfinite(Pf)
            if ms.any():
                Pf[ms] = (0.5 * (rm[:, None] + rm[None, :]))[ms]
            emb = rand_sym_embedding(Pf, RANK_K, n_iter=3, seed=99)
            del Pf
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(tot_e > 0, tot_d / tot_e, np.nan).astype(np.float32)
            p_exp = np.where(tot_ov > 0, np.clip(tot_e / tot_ov, 0.01, 0.499), 0.25)
            sd_bin = np.sqrt(np.maximum(tot_e * (1.0 - p_exp), 1.0))
            z_raw = ((tot_e - tot_d) / sd_bin).astype(np.float32)
        min_ov = 20000 if label == "all" else 4000
        rng_cal = np.random.default_rng(777)
        ci = rng_cal.integers(0, N, size=400000)
        cj = rng_cal.integers(0, N, size=400000)
        cmask = (ci < cj) & (tot_ov[ci, cj] >= min_ov) & np.isfinite(z_raw[ci, cj])
        vals = z_raw[ci[cmask], cj[cmask]]
        med_z = float(np.median(vals))
        mad_z = float(np.median(np.abs(vals - med_z))) * 1.4826
        z_cal = ((z_raw - med_z) / max(mad_z, 1.0)).astype(np.float32)
        log(f"  OOF rank-{RANK_K} SVD ({label}): med_z={med_z:.4f}, mad_scale={mad_z:.4f}")
        return tot_ov, ratio, z_cal, med_z, mad_z, emb

    log("Fitting out-of-fold rank-25 SVD models + 25D embedding...")
    ov_all, r_all, z_all, med_all, mad_all, X_emb = fit_oof(fold_ov_all, fold_d_all, "all", make_emb=True)
    del fold_ov_all, fold_d_all
    ov_tv, r_tv, z_tv, med_tv, mad_tv, _ = fit_oof(fold_ov_tv, fold_d_tv, "tv", make_emb=False)
    del fold_ov_tv, fold_d_tv

    # Built-in positive-control calibration
    ctrl_tot, ctrl_scorable, ctrl_r96_z5, ctrl_r97_z4 = 0, 0, 0, 0
    ctrl_zs = []
    for a, b in sorted(known_links):
        if a not in pid_to_idx or b not in pid_to_idx:
            continue
        ia, ib = pid_to_idx[a], pid_to_idx[b]
        ctrl_tot += 1
        if ov_all[ia, ib] >= 20000 and ov_tv[ia, ib] >= 4000:
            ctrl_scorable += 1
            rv, zv, ztv = float(r_all[ia, ib]), float(z_all[ia, ib]), float(z_tv[ia, ib])
            ctrl_zs.append(zv)
            if rv <= 0.960 and zv >= 5.0 and ztv >= 2.5:
                ctrl_r96_z5 += 1
            if rv <= 0.970 and zv >= 4.0 and ztv >= 2.0:
                ctrl_r97_z4 += 1
    write(OUT / "control_calibration.tsv", [dict(
        total_people=N, poseidon_people=n_pos, aadr_people=len(aadr_ids),
        poseidon_pairs_tested=n_pos * (n_pos - 1) // 2 + n_pos * len(aadr_ids),
        svd_rank=RANK_K, all_med_z=round(med_all, 4), all_mad_scale=round(mad_all, 4),
        tv_med_z=round(med_tv, 4), tv_mad_scale=round(mad_tv, 4),
        within_panel_links_scorable=ctrl_scorable,
        recovered_r96_z5_ztv25=ctrl_r96_z5, recovered_r97_z4_ztv20=ctrl_r97_z4,
        control_median_z=round(float(np.median(ctrl_zs)), 2) if ctrl_zs else "NA",
    )])
    log(f"Calibration ({ctrl_scorable}/{ctrl_tot} links): primary={ctrl_r96_z5}/{ctrl_scorable}, relaxed={ctrl_r97_z4}/{ctrl_scorable}")

    def pub_status(pa_id: str, pb_id: str) -> tuple[str, str]:
        ma, mb = meta_all[pa_id], meta_all[pb_id]
        pk = tuple(sorted((pa_id, pb_id)))
        mk = tuple(sorted((ma["master_id"], mb["master_id"])))
        notes = []
        if pk in GOLUBINSKI_PUB_CONTROLS:
            notes.append(GOLUBINSKI_PUB_CONTROLS[pk])
        if mk in sch_ck:
            notes.append(sch_ck[mk])
        if mk in sch_ibd:
            mx, s8, s12 = sch_ibd[mk]
            notes.append(f"Schuetz2025_S6a_ancIBD(max={mx:.1f},sum8={s8:.1f},sum12={s12:.1f})")
        if pk in gh_rel:
            notes.append(gh_rel[pk])
        if mk in gh_rel and pk != mk:
            notes.append(gh_rel[mk])
        if notes:
            return "published_control", "; ".join(notes)
        return "unannotated", "none"

    def make_trig(pa_id: str, pb_id: str, tier: str) -> dict:
        ia, ib = pid_to_idx[pa_id], pid_to_idx[pb_id]
        ma, mb = meta_all[pa_id], meta_all[pb_id]
        gap = max(0, max(int(birth_early[ia]), int(birth_early[ib])) - min(int(birth_late[ia]), int(birth_late[ib])))
        dist = km_dist(ma["lat"], ma["lon"], mb["lat"], mb["lon"])
        both_pos = (ia < n_pos) and (ib < n_pos)
        if both_pos:
            scope = "within_cohort" if ma["panel"] == mb["panel"] else "cross_poseidon"
        else:
            scope = "poseidon_x_aadr"
        geo = "within_site" if (dist is not None and dist < 10.0) else "cross_site"
        pstat, pnote = pub_status(pa_id, pb_id)
        involves_minus = int(ma["udg"] == "minus" or mb["udg"] == "minus")
        return dict(
            ia=ia, ib=ib, a=pa_id, b=pb_id, tier=tier,
            scope=scope, geo=geo, published_status=pstat, published_note=pnote,
            involves_minus=involves_minus,
            panel_a=ma["panel"], panel_b=mb["panel"],
            country_a=ma["country"], country_b=mb["country"],
            site_a=ma["site"], site_b=mb["site"],
            km=dist if dist is not None else -1.0,
            date_a=ma["date"], date_b=mb["date"], min_birth_gap_yr=gap,
            pub_a=ma["pub"], pub_b=mb["pub"],
            y_a=ma["y"], y_b=mb["y"], mt_a=ma["mt"], mt_b=mb["mt"],
            overlap_all=int(ov_all[ia, ib]), overlap_tv=int(ov_tv[ia, ib]),
            oof_ratio_all=round(float(r_all[ia, ib]), 5), oof_ratio_tv=round(float(r_tv[ia, ib]), 5),
            oof_z_all=round(float(z_all[ia, ib]), 3), oof_z_tv=round(float(z_tv[ia, ib]), 3),
        )

    # 5. Extract all multi-tier triggers involving ANY of the 238 Poseidon profiles
    log("Scanning all Poseidon pairs (within, cross-Poseidon, and Poseidon x AADR) for triggers...")
    trigger_map: dict[tuple[str, str], dict] = {}
    for a_i in range(n_pos):
        for b_i in range(N):
            if b_i == a_i or (b_i < n_pos and b_i < a_i):
                continue
            ov_v, ovt_v = int(ov_all[a_i, b_i]), int(ov_tv[a_i, b_i])
            if ov_v < 8000 or ovt_v < 1800:
                continue
            pa_id, pb_id = sorted((all_ids[a_i], all_ids[b_i]))
            if (pa_id, pb_id) in held_pairs:
                continue
            rv, rtv = float(r_all[a_i, b_i]), float(r_tv[a_i, b_i])
            zv, ztv = float(z_all[a_i, b_i]), float(z_tv[a_i, b_i])
            if not (math.isfinite(rv) and math.isfinite(zv) and math.isfinite(ztv)):
                continue
            gap = max(0, max(int(birth_early[a_i]), int(birth_early[b_i])) - min(int(birth_late[a_i]), int(birth_late[b_i])))
            ma, mb = meta_all[pa_id], meta_all[pb_id]
            is_minus = (ma["udg"] == "minus" or mb["udg"] == "minus")
            tier = None
            if ov_v >= 20000 and ovt_v >= 4000:
                if rv <= 0.960 and rtv <= 0.965 and zv >= 5.0 and ztv >= 2.5:
                    tier = "tier1_primary"
                elif gap <= 250 and rv <= 0.975 and zv >= 4.0 and ztv >= 2.0:
                    tier = "tier2_relaxed_contemp"
                elif is_minus and rtv <= 0.950 and ztv >= 4.0:
                    tier = "tier2_minus_tv"
            elif (pa_id in LOW_OV_WATCH or pb_id in LOW_OV_WATCH) and rv <= 0.920 and zv >= 4.5 and ztv >= 2.0:
                tier = "tier2_low_ov_watch"
            if tier is not None:
                trigger_map[(pa_id, pb_id)] = make_trig(pa_id, pb_id, tier)

    forced_set = set()
    for pa, pb, tag in FORCED_CONTROLS:
        pk = tuple(sorted((pa, pb)))
        forced_set.add(pk)
        if pk[0] in pid_to_idx and pk[1] in pid_to_idx:
            if pk not in trigger_map:
                trigger_map[pk] = make_trig(pk[0], pk[1], tag)
            else:
                trigger_map[pk]["tier"] += f"+{tag}"

    all_trigs = sorted(
        trigger_map.values(),
        key=lambda x: (
            x["scope"] == "within_cohort" and x["published_status"] == "published_control",
            x["published_status"] == "published_control",
            x["geo"] == "within_site",
            -x["oof_z_tv"],
            -x["oof_z_all"],
        ),
    )
    trig_cols = [
        "tier", "scope", "geo", "published_status", "published_note", "involves_minus",
        "a", "b", "panel_a", "panel_b", "country_a", "country_b", "site_a", "site_b",
        "km", "date_a", "date_b", "min_birth_gap_yr", "pub_a", "pub_b",
        "y_a", "y_b", "mt_a", "mt_b", "overlap_all", "overlap_tv",
        "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv",
    ]
    write(OUT / "poseidon_triggers.tsv", [{k: r[k] for k in trig_cols} for r in all_trigs], trig_cols)
    log(
        f"Triggers: {len(all_trigs)} total | "
        f"poseidon_x_aadr={sum(r['scope']=='poseidon_x_aadr' for r in all_trigs)}, "
        f"cross_poseidon={sum(r['scope']=='cross_poseidon' for r in all_trigs)}, "
        f"within_cohort={sum(r['scope']=='within_cohort' for r in all_trigs)} | "
        f"unannotated={sum(r['published_status']=='unannotated' for r in all_trigs)}"
    )

    # 6. Stage-2 nearest-30-peer deep validation on all triggers (up to --max-stage2)
    stage2_queue = all_trigs[:args.max_stage2]
    eligible_peers = np.array([
        i for i, pid in enumerate(all_ids)
        if meta_all[pid]["markers"] >= 200000 and meta_all[pid]["udg"] != "minus"
    ], dtype=np.int32)
    X_elig = X_emb[eligible_peers]
    log(f"Stage-2 queue={len(stage2_queue)} | eligible high-coverage non-minus peer pool={len(eligible_peers)}")

    def select_nearest_peers(ia: int, ib: int, k_peers: int = 30) -> list[int]:
        mid = 0.5 * (X_emb[ia] + X_emb[ib])
        d2 = np.sum((X_elig - mid[None, :]) ** 2, axis=1)
        order = np.argsort(d2)
        pa, pb = all_ids[ia], all_ids[ib]
        excl = {ia, ib} | {pid_to_idx[x] for x in (link_adj[pa] | link_adj[pb]) if x in pid_to_idx}
        chosen: list[int] = []
        for pos in order:
            cand = int(eligible_peers[pos])
            if cand in excl:
                continue
            if r_all[ia, cand] < 0.94 or r_all[ib, cand] < 0.94:
                continue
            cid = all_ids[cand]
            bad = False
            for prev in chosen:
                if r_all[prev, cand] < 0.94 or cid in link_adj[all_ids[prev]]:
                    bad = True
                    break
            if bad:
                continue
            chosen.append(cand)
            if len(chosen) >= k_peers:
                break
        return chosen

    def segment_null_stats(sc_a, sc_b, ones, zeros, peer_idxs, chrom, s_cm, e_cm):
        sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
        if not sm.any():
            return None
        af = ones[sm] / np.maximum(ones[sm] + zeros[sm], 1)
        e0 = 2.0 * af * (1.0 - af)
        ok_ref = ((ones[sm] + zeros[sm]) >= 10) & (e0 >= 0.05) & (e0 <= 0.50)
        tv_m = smap.tv[sm]
        sa, sb = sc_a[sm], sc_b[sm]

        def pair_rat(u, v, tv_only=False):
            m = ok_ref & (u != 2) & (v != 2)
            if tv_only:
                m = m & tv_m
            n = int(m.sum())
            exp = float(e0[m].sum())
            if n < 10 or exp <= 0:
                return None, n, 0, exp
            obs = int((u[m] != v[m]).sum())
            return obs / exp, n, obs, exp

        ra, na, obsa, expa = pair_rat(sa, sb, False)
        rt, nt, obst, expt = pair_rat(sa, sb, True)
        if ra is None:
            return None
        p15 = peer_idxs[:15]
        Psub = G[p15][:, sm]
        ep_all, ep_tv, pp_all, pp_tv = [], [], [], []
        for idx_p in range(len(p15)):
            up = Psub[idx_p]
            for anchor in (sa, sb):
                r1, _, _, _ = pair_rat(anchor, up, False)
                r2, _, _, _ = pair_rat(anchor, up, True)
                if r1 is not None: ep_all.append(r1)
                if r2 is not None: ep_tv.append(r2)
        for i1 in range(len(p15)):
            for i2 in range(i1 + 1, len(p15)):
                r1, _, _, _ = pair_rat(Psub[i1], Psub[i2], False)
                r2, _, _, _ = pair_rat(Psub[i1], Psub[i2], True)
                if r1 is not None: pp_all.append(r1)
                if r2 is not None: pp_tv.append(r2)
        all_null_a = ep_all + pp_all
        all_null_t = ep_tv + pp_tv
        cs = substitution_audit("A", "B", sc_a, sc_b, ones, zeros, sub_classes, sm, "seg")
        n_both = sum(int(x["both_alleles"]) for x in cs)
        n_tv_both = sum(int(x["both_alleles"]) for x in cs if x["is_tv"] == 1)
        return dict(
            start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
            all_sites=na, all_mis=obsa, all_exp=round(expa, 2), all_ratio=round(ra, 4),
            tv_sites=nt, tv_mis=obst, tv_exp=round(expt, 2), tv_ratio=round(rt, 4) if rt is not None else "NA",
            sub_both_6=n_both, sub_tv_both_4=n_tv_both,
            ep_all_med=round(float(np.median(ep_all)), 4) if ep_all else "NA",
            ep_all_min=round(float(np.min(ep_all)), 4) if ep_all else "NA",
            pp_all_med=round(float(np.median(pp_all)), 4) if pp_all else "NA",
            pp_all_min=round(float(np.min(pp_all)), 4) if pp_all else "NA",
            null_n_all=len(all_null_a), null_le_pair_all=sum(1 for v in all_null_a if v <= ra),
            null_n_tv=len(all_null_t),
            null_le_pair_tv=sum(1 for v in all_null_t if rt is not None and v <= rt) if rt is not None else "NA",
        )

    fams = trio_families()
    dummy = np.full(n_auto, 2, dtype=np.uint8)
    val_rows, tract_rows, loco_rows, sub_rows, trio_rows = [], [], [], [], []
    trio_seen = set()

    # Build temporary adjacency across validated Stage-2 hits + known_links for trio amplification
    stage2_adj = defaultdict(set)
    for a, b in known_links:
        stage2_adj[a].add(b); stage2_adj[b].add(a)

    with TemporaryDirectory(prefix="study51_s2_") as td:
        lib = pm.engine(Path(td))
        g = pm.grid(smap)
        for q_idx, item in enumerate(stage2_queue, 1):
            ia, ib = item["ia"], item["ib"]
            a, b = item["a"], item["b"]
            peers = select_nearest_peers(ia, ib, 30)
            sub_ref = G[peers]
            ones = (sub_ref == 1).sum(axis=0, dtype=np.int16)
            zeros = (sub_ref == 0).sum(axis=0, dtype=np.int16)
            sc_a, sc_b = G[ia], G[ib]

            common = ungated_pair_phmm_4way(smap, sc_a, sc_b, ones, zeros, min_cm=8.0)
            longest = common[0][3] if common else 0.0
            tot8 = round(sum(x[3] for x in common), 2)
            tot12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
            cstr = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=True, gap=0.02)
            path_a, sa10 = pm.infer(lib, g, obs_a.score, 10)
            path_t, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            gs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, np.ones(n_auto, bool), "genome")
            g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
            gmed = round(float(np.median(g_rats)), 4) if g_rats else "NA"
            g_both = sum(int(x["both_alleles"]) for x in gs)
            n_sub_4way = 0
            cs_list = []
            if common:
                cmask = np.zeros(n_auto, bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                cs_list = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, cmask, "common_4way")
                n_sub_4way = sum(int(x["both_alleles"]) for x in cs_list)

            is_forced = (a, b) in forced_set
            is_bio_cand = (
                longest >= 8.0
                or (lra >= 15.0 and lrt >= 8.0)
                or (sa10["total12"] >= 20.0 and st6["total12"] >= 12.0)
                or is_forced
            )

            la_s, lt_s, n_zero_null = "NA", "NA", 0
            if is_bio_cand:
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                    ba_o = max(r_o["all"][1], key=r_o["all"][1].get)
                    bt_o = max(r_o["tv"][1], key=r_o["tv"][1].get)
                    if ba_o == ba: la_cnt += 1
                    if bt_o == bt: lt_cnt += 1
                    loco_rows.append(dict(
                        a=a, b=b, omit_chrom=omit,
                        all_best=ba_o, all_llr=round(r_o["all"][1][ba_o], 3),
                        tv_best=bt_o, tv_llr=round(r_o["tv"][1][bt_o], 3),
                    ))
                la_s, lt_s = la_cnt, lt_cnt
                for x in gs + cs_list:
                    sub_rows.append(x)

                segs_to_test = [("common_4way", c, s_cm, e_cm, l_cm) for c, s_cm, e_cm, l_cm in common]
                for mode, path_v in (("pm_all_c10", path_a), ("pm_tv_c6", path_t)):
                    for seg in pm.segments(g, path_v):
                        c, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                        if e_cm - s_cm >= 12.0:
                            segs_to_test.append((mode, c, round(s_cm, 2), round(e_cm, 2), round(e_cm - s_cm, 2)))
                for src, c, s_cm, e_cm, l_cm in segs_to_test:
                    st = segment_null_stats(sc_a, sc_b, ones, zeros, peers, c, s_cm, e_cm)
                    if st is None:
                        continue
                    if src in ("common_4way", "pm_all_c10") and st["null_le_pair_all"] == 0 and st["tv_ratio"] != "NA" and st["tv_ratio"] <= 0.85:
                        n_zero_null += 1
                    tract_rows.append(dict(
                        tier=item["tier"], scope=item["scope"], geo=item["geo"],
                        published_status=item["published_status"],
                        a=a, b=b, panel_a=item["panel_a"], panel_b=item["panel_b"],
                        km=item["km"], tract_source=src, chrom=c, start_cm=s_cm, end_cm=e_cm,
                        length_cm=l_cm, **st,
                    ))

                if n_zero_null > 0 or longest >= 12.0 or (lra >= 25.0 and lrt >= 12.0):
                    stage2_adj[a].add(b); stage2_adj[b].add(a)

            peer_panels = defaultdict(int)
            for p_i in peers:
                peer_panels[meta_all[all_ids[p_i]]["panel"]] += 1
            peer_comp = ";".join(f"{k}:{v}" for k, v in sorted(peer_panels.items(), key=lambda kv: -kv[1])[:4])

            val_rows.append(dict(
                tier=item["tier"], scope=item["scope"], geo=item["geo"],
                published_status=item["published_status"], published_note=item["published_note"],
                involves_minus=item["involves_minus"],
                a=a, b=b, panel_a=item["panel_a"], panel_b=item["panel_b"],
                country_a=item["country_a"], country_b=item["country_b"],
                site_a=item["site_a"], site_b=item["site_b"], km=item["km"],
                date_a=item["date_a"], date_b=item["date_b"], min_birth_gap_yr=item["min_birth_gap_yr"],
                pub_a=item["pub_a"], pub_b=item["pub_b"],
                y_a=item["y_a"], y_b=item["y_b"], mt_a=item["mt_a"], mt_b=item["mt_b"],
                overlap_all=item["overlap_all"], overlap_tv=item["overlap_tv"],
                oof_ratio_all=item["oof_ratio_all"], oof_ratio_tv=item["oof_ratio_tv"],
                oof_z_all=item["oof_z_all"], oof_z_tv=item["oof_z_tv"],
                nearest_peers=len(peers), peer_composition=peer_comp,
                common_4way_longest_cm=longest, common_4way_total8_cm=tot8,
                common_4way_total12_cm=tot12, common_4way_intervals=cstr,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3),
                gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
                loco_all_same=la_s, loco_tv_same=lt_s,
                nearest30_genome_med_ratio=gmed, sub_genome_both=g_both,
                sub_4way_both=n_sub_4way, zero_null_tracts=n_zero_null,
            ))
            if q_idx % 20 == 0 or q_idx == len(stage2_queue):
                log(f"  Stage-2 audited {q_idx}/{len(stage2_queue)} leads (tracts={len(tract_rows)})")

        # Unordered 152-history trios for every validated cross-archive / unannotated multi-person cluster
        for r in val_rows:
            if not (r["zero_null_tracts"] > 0 or r["common_4way_longest_cm"] >= 12.0 or (r["gk_all_llr"] >= 25.0 and r["gk_tv_llr"] >= 12.0)):
                continue
            if r["scope"] == "within_cohort" and r["published_status"] == "published_control":
                continue
            a, b = r["a"], r["b"]
            ia, ib = pid_to_idx[a], pid_to_idx[b]
            peers = select_nearest_peers(ia, ib, 30)
            sub_ref = G[peers]
            ones = (sub_ref == 1).sum(axis=0, dtype=np.int16)
            zeros = (sub_ref == 0).sum(axis=0, dtype=np.int16)
            rel_cands = sorted(((stage2_adj[a] | stage2_adj[b]) - {a, b}) & set(pid_to_idx))
            for h in rel_cands[:3]:
                tk = tuple(sorted((a, b, h)))
                if tk in trio_seen:
                    continue
                trio_seen.add(tk)
                i1, i2, i3 = pid_to_idx[tk[0]], pid_to_idx[tk[1]], pid_to_idx[tk[2]]
                tdat = dict(
                    chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                    ones=ones, zeros=zeros,
                    calls=np.column_stack([G[i1], G[i2], G[i3]]),
                    tv=smap.tv,
                )
                fitted, _ = fit_unordered_trio(tdat, list(tk))
                for mode in ("all", "tv"):
                    grp = [s for s in fitted if s["markers"] == mode and s["log_ratio"] != "NA"]
                    if not grp:
                        continue
                    peak = max(s["log_ratio"] for s in grp)
                    close = sorted([s for s in grp if peak - s["log_ratio"] <= 2.0], key=lambda s: -s["log_ratio"])
                    best = [s for s in grp if s["best"]]
                    one_pair = [s for s in grp if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                    best_one = max(one_pair, key=lambda s: s["log_ratio"])
                    def _lbl(s):
                        return f"{s['b']}:{s['template']}" if s["centered"] else s["template"]
                    trio_rows.append(dict(
                        focal_pair=f"{a} x {b}", trio=",".join(tk),
                        scope=r["scope"], published_status=r["published_status"],
                        markers=mode, sites_n=grp[0]["sites"],
                        best_model=_lbl(best[0]) if best else _lbl(close[0]),
                        best_ll=round(peak, 3),
                        best_one_pair_model=_lbl(best_one), best_one_pair_ll=round(best_one["log_ratio"], 3),
                        delta_over_one_pair=round(peak - best_one["log_ratio"], 3),
                        models_within_2ll=len(close),
                        top3=";".join(f"{_lbl(s)}({s['log_ratio']:.2f})" for s in close[:3]),
                    ))

    val_rows.sort(key=lambda r: (
        r["published_status"] == "published_control",
        -r["zero_null_tracts"],
        -r["common_4way_longest_cm"],
        -r["gk_tv_llr"],
        -r["gk_all_llr"],
    ))
    write(OUT / "poseidon_validated.tsv", val_rows)
    write(OUT / "poseidon_tracts.tsv", tract_rows, [
        "tier", "scope", "geo", "published_status", "a", "b", "panel_a", "panel_b", "km",
        "tract_source", "chrom", "start_cm", "end_cm", "length_cm", "start_bp", "end_bp",
        "all_sites", "all_mis", "all_exp", "all_ratio", "tv_sites", "tv_mis", "tv_exp", "tv_ratio",
        "sub_both_6", "sub_tv_both_4", "ep_all_med", "ep_all_min", "pp_all_med", "pp_all_min",
        "null_n_all", "null_le_pair_all", "null_n_tv", "null_le_pair_tv",
    ])
    write(OUT / "poseidon_loco.tsv", loco_rows, ["a", "b", "omit_chrom", "all_best", "all_llr", "tv_best", "tv_llr"])
    write(OUT / "poseidon_substitutions.tsv", sub_rows, [
        "a", "b", "scope", "sub_class", "is_tv", "sites", "mismatch", "expected", "ratio", "both_alleles",
    ] if not sub_rows else None)
    write(OUT / "poseidon_trios.tsv", trio_rows, [
        "focal_pair", "trio", "scope", "published_status", "markers", "sites_n",
        "best_model", "best_ll", "best_one_pair_model", "best_one_pair_ll",
        "delta_over_one_pair", "models_within_2ll", "top3",
    ])
    log(f"Study 51 scan complete in {monotonic()-t0:.1f}s: dups={len(dup_rows)} (holds={len(held_pairs)}), trigs={len(all_trigs)}, stage2={len(val_rows)}, tracts={len(tract_rows)}, trios={len(trio_rows)}")

    print("\n=== TOP UNANNOTATED VALIDATED LEADS ===", flush=True)
    for r in [x for x in val_rows if x["published_status"] == "unannotated"][:40]:
        print(
            f"  [{r['scope']:15s} {r['geo']:11s}] {r['a']:13s} ({r['panel_a'][:16]:16s}) x {r['b']:13s} ({r['panel_b'][:16]:16s}) "
            f"km={r['km']:6.1f} gap={r['min_birth_gap_yr']:3d} m={r['involves_minus']} r={r['oof_ratio_all']:.4f} z={r['oof_z_all']:5.2f}/{r['oof_z_tv']:4.2f} | "
            f"4way={r['common_4way_total8_cm']:5.1f}({r['common_4way_longest_cm']:4.1f}) pm={r['pm_all_c10_total12']:5.1f}/{r['pm_tv_c6_total12']:5.1f} "
            f"gk={r['gk_all_best']:8s}({r['gk_all_llr']:5.1f})/{r['gk_tv_best']:8s}({r['gk_tv_llr']:5.1f}) "
            f"loco={r['loco_all_same']}/{r['loco_tv_same']} sub={r['sub_4way_both']}/{r['sub_genome_both']} znull={r['zero_null_tracts']} gmed={r['nearest30_genome_med_ratio']}"
        )

    print("\n=== PUBLISHED CONTROLS BENCHMARK ===", flush=True)
    for r in [x for x in val_rows if x["published_status"] == "published_control"][:30]:
        print(
            f"  [{r['scope']:15s} {r['geo']:11s}] {r['a']:13s} x {r['b']:13s} km={r['km']:6.1f} "
            f"r={r['oof_ratio_all']:.4f} z={r['oof_z_all']:5.2f}/{r['oof_z_tv']:4.2f} | "
            f"4way={r['common_4way_total8_cm']:5.1f} pm={r['pm_all_c10_total12']:5.1f}/{r['pm_tv_c6_total12']:5.1f} "
            f"gk={r['gk_all_best']:8s}({r['gk_all_llr']:5.1f})/{r['gk_tv_best']:8s}({r['gk_tv_llr']:5.1f}) "
            f"znull={r['zero_null_tracts']} | {r['published_note'][:60]}"
        )


if __name__ == "__main__":
    main()
