#!/usr/bin/env python3
"""
Pilot 1 (Viking-Age Cross-Site Kinship Screen) — Stage 1:
Stream strictly public AADR v66.p1 2M TGENO archive locally (<1 GB RAM, ~15s) to
extract the pre-registered Viking-Age North Sea, Baltic & North Atlantic cohort
(600-1250 CE, >=15,000 1240K SNPs, Europe/North Atlantic Lon <= 60), deduplicate
by Master/Individual ID while retaining paired cross-technology duplicates as
Gate 1 self-controls, and write outputs/viking_roster.tsv + work/viking_aadr_2m.npz.
"""
from __future__ import annotations

import collections
import csv
import os
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

AADR_2M_ZST = Path(os.environ["AADR_2M_ZST"])
AADR_2M_IND = Path(os.environ["AADR_2M_IND"])
AADR_ANNO = Path(os.environ["AADR_ANNO"])

CORE_COUNTRIES = {
    "Sweden", "Denmark", "Norway", "Iceland", "Greenland", "Faroe Islands",
    "Estonia", "Ireland", "Finland", "Latvia", "Lithuania",
}
EXTENDED_COUNTRIES = {
    "United Kingdom", "Poland", "Germany", "Netherlands", "Russia", "Ukraine", "Italy",
}
ALLOWED_EXT_PUB_KEYS = (
    "margaryan", "mccoll", "gretzinger", "stolarek", "hui",
    "ebenesersd", "krzewi", "rodríguez-varela", "barrie",
    "peltola", "schiffels", "saag", "martiniano",
)
MIN_SNPS_1240K = 15_000
DATE_CE_MIN = 600.0
DATE_CE_MAX = 1250.0
MAX_SELF_CTRL = 12


def to_float(s: str) -> float | None:
    try:
        return float(s)
    except Exception:
        return None


def main() -> None:
    t0 = time.time()
    print("=== Pilot 1 Stage 1: Extracting Public Viking-Age Horizon from AADR v66.p1 2M ===", flush=True)

    # 1. Load 2M .ind row positions
    gid_to_ridx: dict[str, tuple[int, str, str]] = {}
    n_ind_total = 0
    with AADR_2M_IND.open("r", encoding="utf-8", errors="replace") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                gid_to_ridx[p[0]] = (idx, p[1], p[2])
                n_ind_total += 1
    print(f"Loaded {n_ind_total:,} rows from 2M .ind", flush=True)

    # 2. Parse AADR v66.p1 public .anno
    cands = []
    skipped_assess = collections.Counter()
    with AADR_ANNO.open("r", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        hdr = next(reader)
        col_ass = next(i for i, h in enumerate(hdr) if h.strip() == "ASSESSMENT")
        col_snp1240 = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets (Computed using easystats on 1240k" in h)
        col_date = next(i for i, h in enumerate(hdr) if "Date mean in BP" in h)
        col_fdate = next(i for i, h in enumerate(hdr) if h.startswith("Full Date"))
        col_grp = next(i for i, h in enumerate(hdr) if h.strip() == "Group ID")
        col_loc = next(i for i, h in enumerate(hdr) if h.strip() == "Locality")
        col_cnt = next(i for i, h in enumerate(hdr) if h.strip() == "Political Entity")
        col_lat = next(i for i, h in enumerate(hdr) if h.strip() in ("Lat.", "Latitude"))
        col_lon = next(i for i, h in enumerate(hdr) if h.strip() in ("Long.", "Longitude"))
        col_dt = next(i for i, h in enumerate(hdr) if h.strip() == "Data type")
        col_sex = next(i for i, h in enumerate(hdr) if h.strip() == "Molecular Sex")
        col_fam = next(i for i, h in enumerate(hdr) if h.strip() == "Family relations")
        col_y = next(i for i, h in enumerate(hdr) if "Y haplogroup in terminal" in h)
        col_mt = next(i for i, h in enumerate(hdr) if "mtDNA haplogroup" in h)
        col_udg = next(i for i, h in enumerate(hdr) if h.startswith("Library type"))

        for row in reader:
            if len(row) <= max(col_ass, col_udg):
                continue
            gid = row[0].strip()
            if gid not in gid_to_ridx:
                continue
            d_bp = to_float(row[col_date])
            if d_bp is None or d_bp <= 0:
                continue
            ce = 1950.0 - d_bp
            if not (DATE_CE_MIN <= ce <= DATE_CE_MAX):
                continue
            cnt = row[col_cnt].strip()
            lon = to_float(row[col_lon])
            if lon is not None and not (-60.0 <= lon <= 60.0):
                continue  # Exclude Far Eastern Russia / Chukotka / Siberia while keeping Greenland/Iceland
            pub = row[5].strip()
            pub_l = pub.lower()
            grp = row[col_grp].strip()
            grp_l = grp.lower()
            loc = row[col_loc].strip()

            if cnt in CORE_COUNTRIES:
                pass
            elif cnt in EXTENDED_COUNTRIES:
                if not any(k in pub_l or k in grp_l for k in ALLOWED_EXT_PUB_KEYS):
                    continue
                if cnt == "Italy" and ("margaryan" not in pub_l and "viking" not in grp_l):
                    continue
                if cnt in ("Russia", "Ukraine") and ("margaryan" not in pub_l and "viking" not in grp_l and "rus" not in grp_l):
                    continue
            else:
                continue

            snps = int(to_float(row[col_snp1240]) or 0)
            if snps < MIN_SNPS_1240K:
                continue

            ass = row[col_ass].strip()
            ass_u = ass.upper()
            if not (ass_u.startswith("PASS") or ass_u.startswith("PROVISIONAL_PASS") or ass_u.startswith("MERGE_PASS")):
                skipped_assess[ass] += 1
                continue

            ridx, ind_sex, ind_grp = gid_to_ridx[gid]
            cands.append({
                "ridx": ridx,
                "genetic_id": gid,
                "master_id": row[2].strip(),
                "skeletal_code": row[3].strip(),
                "sex": row[col_sex].strip() or ind_sex,
                "pub": pub,
                "date_ce": round(ce, 1),
                "full_date": row[col_fdate].strip(),
                "group_id": grp,
                "locality": loc,
                "country": cnt,
                "lat": row[col_lat].strip(),
                "lon": row[col_lon].strip(),
                "data_type": row[col_dt].strip(),
                "udg": row[col_udg].strip(),
                "snps_1240k": snps,
                "y_haplo": row[col_y].strip(),
                "mt_haplo": row[col_mt].strip(),
                "aadr_family_rel": row[col_fam].strip(),
                "assessment": ass,
                "ena_link": row[8].strip(),
            })

    print(f"Filtered candidates (PASS, >=15k SNPs, 600-1250 CE, Lon<=60): {len(cands)}", flush=True)
    if skipped_assess:
        print(f"  Excluded non-PASS rows: {dict(skipped_assess)}", flush=True)

    # 3. Deduplicate by master_id; retain highest-SNP as PRIMARY and up to MAX_SELF_CTRL paired duplicates
    by_mid = collections.defaultdict(list)
    for rec in cands:
        by_mid[rec["master_id"]].append(rec)

    selected = []
    self_ctrl_cands = []
    for mid, recs in by_mid.items():
        recs.sort(key=lambda x: -x["snps_1240k"])
        primary = recs[0]
        primary["role"] = "PRIMARY"
        selected.append(primary)
        if len(recs) > 1:
            # Prefer cross-technology (.SG vs .AG/.TW) duplicate for Gate 1
            p_suf = primary["genetic_id"].split(".")[-1]
            for dup in recs[1:]:
                d_suf = dup["genetic_id"].split(".")[-1]
                is_xtech = (p_suf == "SG") != (d_suf == "SG")
                self_ctrl_cands.append((0 if is_xtech else 1, -dup["snps_1240k"], dup))

    self_ctrl_cands.sort(key=lambda x: (x[0], x[1]))
    n_self = 0
    for _, _, dup in self_ctrl_cands[:MAX_SELF_CTRL]:
        dup["role"] = "SELF_CTRL"
        selected.append(dup)
        n_self += 1

    selected.sort(key=lambda x: x["ridx"])
    n_prim = sum(1 for r in selected if r["role"] == "PRIMARY")
    print(f"Selected {len(selected)} rows ({n_prim} PRIMARY unique individuals + {n_self} SELF_CTRL duplicates).", flush=True)

    # Summary stats
    prim = [r for r in selected if r["role"] == "PRIMARY"]
    print("  PRIMARY SNP tiers:", {
        "15k-100k": sum(15_000 <= r["snps_1240k"] < 100_000 for r in prim),
        "100k-300k": sum(100_000 <= r["snps_1240k"] < 300_000 for r in prim),
        "300k-600k": sum(300_000 <= r["snps_1240k"] < 600_000 for r in prim),
        ">=600k": sum(r["snps_1240k"] >= 600_000 for r in prim),
    }, flush=True)
    print("  PRIMARY top publications:", collections.Counter(r["pub"] for r in prim).most_common(12), flush=True)
    print("  PRIMARY top countries:", collections.Counter(r["country"] for r in prim).most_common(12), flush=True)

    # Write roster TSV
    cols = [
        "idx", "role", "aadr_row_idx", "genetic_id", "master_id", "skeletal_code", "sex",
        "pub", "date_ce", "full_date", "group_id", "locality", "country", "lat", "lon",
        "data_type", "udg", "snps_1240k", "y_haplo", "mt_haplo", "aadr_family_rel",
        "assessment", "ena_link",
    ]
    roster_path = OUT / "viking_roster.tsv"
    with roster_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for i, rec in enumerate(selected):
            w.writerow([
                i, rec["role"], rec["ridx"], rec["genetic_id"], rec["master_id"],
                rec["skeletal_code"], rec["sex"], rec["pub"], rec["date_ce"],
                rec["full_date"], rec["group_id"], rec["locality"], rec["country"],
                rec["lat"], rec["lon"], rec["data_type"], rec["udg"],
                rec["snps_1240k"], rec["y_haplo"], rec["mt_haplo"],
                rec["aadr_family_rel"], rec["assessment"], rec["ena_link"],
            ])

    # 4. Stream 2M.geno.zst
    print(f"Streaming {len(selected)} rows from 2M.geno.zst...", flush=True)
    proc = subprocess.Popen(
        ["zstdcat", str(AADR_2M_ZST)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        bufsize=1 << 22,
    )
    hdr_bytes = proc.stdout.read(48)
    hdr_str = hdr_bytes.split(b"\x00")[0].decode("ascii").split()
    assert hdr_str[0] == "TGENO", f"Bad header: {hdr_str}"
    n_ind_hdr, n_snp_hdr = int(hdr_str[1]), int(hdr_str[2])
    assert n_ind_hdr == n_ind_total, f"Header n_ind {n_ind_hdr} != .ind {n_ind_total}"
    rlen = (n_snp_hdr + 3) // 4

    sel_map = {rec["ridx"]: pos for pos, rec in enumerate(selected)}
    packed_mat = np.empty((len(selected), rlen), dtype=np.uint8)
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen)
        if len(buf) != rlen:
            raise RuntimeError(f"Short read at row {i}")
        pos = sel_map.get(i)
        if pos is not None:
            packed_mat[pos] = np.frombuffer(buf, dtype=np.uint8)
            n_kept += 1
            if n_kept == len(selected):
                break
    proc.terminate()
    proc.wait()
    assert n_kept == len(selected)

    out_npz = WORK / "viking_aadr_2m.npz"
    np.savez_compressed(
        out_npz,
        packed_mat=packed_mat,
        n_snp_2m=np.int64(n_snp_hdr),
        genetic_id=np.array([r["genetic_id"] for r in selected], dtype=object),
        role=np.array([r["role"] for r in selected], dtype=object),
    )
    print(
        f"Saved {out_npz} ({out_npz.stat().st_size / 1e6:.1f} MB) + {roster_path} in {time.time() - t0:.1f}s.",
        flush=True,
    )


if __name__ == "__main__":
    main()
