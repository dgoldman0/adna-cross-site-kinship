#!/usr/bin/env python3
"""Study 43 Phase 1 (Tracks 2 & 3):
  - Track 2: Official Adaptive Kinship 0.2.0 screen on AADR 2M across all 184 PASS PRJEB53564
             burials (55 newly screened Study-16-absent + 129 Study-16-present) against all
             30 medieval Jewish roots (22 Erfurt + 6 Tarrega + 2 clean Norwich), with Gate 1
             polarity audits, built-in positive controls, 20-seed stability, and direct HMM.
  - Track 3: Official ADMIXTOOLS qpDstat transversion f4 drift ranking across all 119 target
             PRJEB53564 burials (+ 3 leave-one-out medieval Jewish positive controls) against
             strictly disjoint shotgun-matched baselines (Euro_NW_SG, Levant_Roman_SG,
             Imperial_Rome_SG) vs. both MedJewish_All (n=30) and pure-shotgun MedJewish_SG (n=5),
             plus Erfurt / Tarrega / Norwich sub-cohort checks.
  - Shortlist: Merges Track 1 (if present), Track 2, and Track 3 into phase1_diploid_shortlist.tsv
               with verified exact ENA BAM byte sizes for Phase 2 approval.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pack_rows_to_bytes(arr_2d: np.ndarray) -> np.ndarray:
    n_s, n_m = arr_2d.shape
    rlen = (n_m + 3) // 4
    pad = rlen * 4 - n_m
    if pad:
        arr_2d = np.concatenate([arr_2d, np.full((n_s, pad), 3, dtype=np.uint8)], axis=1)
    return (
        (arr_2d[:, 0::4] << 6)
        | (arr_2d[:, 1::4] << 4)
        | (arr_2d[:, 2::4] << 2)
        | arr_2d[:, 3::4]
    ).astype(np.uint8)


def unpack_single(packed_row: np.ndarray, n_snps: int, lut: np.ndarray) -> np.ndarray:
    return lut[packed_row].reshape(-1)[:n_snps]


def stream_tgeno_rows(geno_zst: Path, n_ind: int, n_snp: int, row_to_id: dict[int, str]) -> dict[str, np.ndarray]:
    t0 = monotonic()
    size = (n_snp + 3) // 4
    max_row = max(row_to_id)
    out: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        require(hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp, f"Unexpected TGENO header: {hdr}")
        for i in range(max_row + 1):
            buf = proc.stdout.read(size)
            require(len(buf) == size, f"Short TGENO row {i}")
            gid = row_to_id.get(i)
            if gid is not None:
                out[gid] = np.frombuffer(buf, dtype=np.uint8).copy()
        proc.terminate()
        proc.wait()
    require(len(out) == len(row_to_id), f"Streamed {len(out)}/{len(row_to_id)} TGENO rows")
    log(f"Streamed {len(out)} AADR 2M profiles in {monotonic()-t0:.1f}s")
    return out


def load_rosters_and_baselines(
    anno_path: Path,
    ena_tsv: Path,
    net_dir: Path,
) -> tuple[list[dict], list[dict], dict[str, list[dict]]]:
    """Return (jewish_roots_30, prjeb_184_pass, disjoint_baselines_dict)."""
    ena = {}
    with ena_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ena[r["sample_alias"]] = r

    merged_mids = set()
    with (net_dir / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                merged_mids.add(rec.get("master_id") or rec["id"].split(".")[0])

    jewish_roots: list[dict] = []
    root_gids: set[str] = set()
    with (net_dir / "jewish.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person" and rec.get("root"):
                gid = rec["id"]
                mid = rec.get("master_id") or gid.split(".")[0]
                jewish_roots.append(dict(
                    genetic_id=gid,
                    master_id=mid,
                    site=rec.get("site", ""),
                    mean_ce=rec.get("mean_ce", ""),
                    assay=rec.get("assay", ""),
                    damage="0",
                ))
                root_gids.add(gid)
    require(len(jewish_roots) == 30, f"Expected 30 medieval Jewish roots, got {len(jewish_roots)}")

    by_mid_ena: dict[str, list[tuple[int, list[str]]]] = defaultdict(list)
    mbuti, imp_rome, lev_sg, eur_nw_sg = [], [], [], []
    aadr_sex_dmg: dict[str, tuple[str, str]] = {}

    with anno_path.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 48:
                continue
            gid, mid, pub, mean_bp, grp, loc, country, snps_s, sex, lib_t, ass = (
                c[0], c[2], c[6], c[10], c[14], c[15], c[16], c[26], c[30], c[44], c[47]
            )
            aadr_sex_dmg[gid] = (sex, "1" if "minus" in lib_t.lower() else "0")
            snps_i = int(snps_s) if snps_s.isdigit() else 0
            try:
                ce = 1950.0 - float(mean_bp)
            except ValueError:
                ce = None

            if mid in ena:
                if ass.upper() == "PASS":
                    by_mid_ena[mid].append((snps_i, c))
                continue

            if gid in root_gids:
                continue

            # Strictly disjoint baselines (zero overlap with PRJEB53564 or medieval Jewish roots)
            if "Mbuti" in grp and gid.endswith(".DG") and snps_i >= 1000000 and ass.upper() in ("PASS", "MERGE_PASS", "PROVISIONAL_PASS"):
                mbuti.append((snps_i, dict(genetic_id=gid, master_id=mid, sex=sex, aadr_group=grp, snps_1240k=snps_i)))
            if ass.upper() != "PASS":
                continue
            if pub == "AntonioPritchardScience2019" and "Imperial" in grp and "-o" not in grp and gid.endswith(".SG") and snps_i >= 500000:
                imp_rome.append((snps_i, dict(genetic_id=gid, master_id=mid, sex=sex, aadr_group=grp, snps_1240k=snps_i)))
            if country in ("Lebanon", "Israel", "Jordan", "Syria") and ce is not None and -1200 <= ce <= 500 and "-o" not in grp and gid.endswith(".SG") and snps_i >= 300000:
                lev_sg.append((snps_i, dict(genetic_id=gid, master_id=mid, sex=sex, aadr_group=grp, snps_1240k=snps_i)))
            if country in ("Denmark", "United Kingdom", "Sweden", "Netherlands", "Germany") and ce is not None and -500 <= ce <= 400 and "-o" not in grp and gid.endswith(".SG") and snps_i >= 600000 and pub != "AntonioPritchardeLife2024":
                eur_nw_sg.append((snps_i, dict(genetic_id=gid, master_id=mid, sex=sex, aadr_group=grp, snps_1240k=snps_i)))

    # Set damage flag on AADR-backed Erfurt roots cleanly
    for r in jewish_roots:
        if r["genetic_id"] in aadr_sex_dmg:
            r["sex"] = aadr_sex_dmg[r["genetic_id"]][0]
            r["damage"] = aadr_sex_dmg[r["genetic_id"]][1]
        else:
            r["sex"] = "U"
            r["damage"] = "0"

    prjeb_pass: list[dict] = []
    for mid, lst in sorted(by_mid_ena.items()):
        lst.sort(reverse=True)
        snps_i, c = lst[0]
        er = ena[mid]
        bam_bytes = 0
        for u, b in zip(er["submitted_ftp"].split(";"), er["submitted_bytes"].split(";")):
            if u.endswith(".bam"):
                bam_bytes = int(b)
        try:
            ce = round(1950.0 - float(c[10]), 1)
        except ValueError:
            ce = None
        grp, country, loc = c[14], c[16], c[15].strip('"')
        reasons = []
        if any(k in grp.lower() for k in ("levant", "africa", "neareast", "aegean")):
            reasons.append("outlier_med_lev")
        if country in ("France", "Austria", "Italy", "Portugal"):
            reasons.append(f"core_{country}")
        if country in ("Lebanon", "Syria", "Algeria"):
            reasons.append(f"east_south_med_{country}")
        if country in ("Croatia", "Slovenia", "Serbia", "Montenegro", "Germany") and ce is not None and 300.0 <= ce <= 1475.0:
            reasons.append(f"late_ant_{country}")
        prjeb_pass.append(dict(
            genetic_id=c[0],
            master_id=mid,
            country=country,
            locality=loc,
            aadr_group=grp,
            date=c[12],
            mean_ce="" if ce is None else str(ce),
            sex=c[30],
            snps_1240k=snps_i,
            y_terminal=c[34],
            family_labels=c[31],
            damage="1" if "minus" in c[44].lower() else "0",
            in_study16=int(mid in merged_mids),
            is_mt_target=int(bool(reasons)),
            target_reason="+".join(reasons) if reasons else "background_only",
            bam_bytes=bam_bytes,
            run_accession=er["run_accession"],
        ))

    def top_k(lst, k):
        lst.sort(key=lambda x: (-x[0], x[1]["genetic_id"]))
        seen = set()
        out = []
        for _, d in lst:
            if d["master_id"] not in seen:
                seen.add(d["master_id"])
                out.append(d)
                if len(out) >= k:
                    break
        return out

    baselines = dict(
        Mbuti_DG=top_k(mbuti, 10),
        Imperial_Rome_SG=top_k(imp_rome, 25),
        Levant_Roman_SG=top_k(lev_sg, 15),
        Euro_NW_SG=top_k(eur_nw_sg, 25),
    )
    for bname, blist in baselines.items():
        require(len(blist) >= 8, f"Baseline {bname} too small: {len(blist)}")
    return jewish_roots, prjeb_pass, baselines


def run_qp_dstat(
    qpdstat_bin: str,
    geno_path: Path,
    snp_path: Path,
    ind_path: Path,
    pop_quads: list[tuple[str, str, str, str]],
    work_dir: Path,
    tag: str,
) -> dict[tuple[str, str, str, str], dict]:
    """Run official ADMIXTOOLS qpDstat (f4mode: YES, inbreed: YES, 5 cM block jackknife)."""
    popf = work_dir / f"pop_{tag}.txt"
    parf = work_dir / f"par_{tag}.txt"
    with popf.open("w", encoding="utf-8") as f:
        for w, x, y, z in pop_quads:
            f.write(f"{w} {x} {y} {z}\n")
    parf.write_text(
        f"genotypename: {geno_path}\n"
        f"snpname: {snp_path}\n"
        f"indivname: {ind_path}\n"
        f"popfilename: {popf}\n"
        f"f4mode: YES\n"
        f"inbreed: YES\n"
        f"printsd: YES\n"
        f"blgsize: 0.05\n",
        encoding="utf-8",
    )
    res = subprocess.run([qpdstat_bin, "-p", str(parf)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"qpDstat ({tag}) failed rc={res.returncode}: {res.stderr[-500:]}\n{res.stdout[-500:]}")
    out: dict[tuple[str, str, str, str], dict] = {}
    for line in res.stdout.splitlines():
        if line.startswith("result:"):
            parts = line.split()
            # result: W X Y Z f4 std_err Z-score BABA ABBA nsnps
            w, x, y, z = parts[1], parts[2], parts[3], parts[4]
            out[(w, x, y, z)] = dict(
                f4=float(parts[5]),
                se=float(parts[6]),
                Z=float(parts[7]),
                nsnps=int(parts[10]) if len(parts) > 10 else int(parts[-1]),
            )
    require(len(out) == len(pop_quads), f"qpDstat ({tag}) parsed {len(out)}/{len(pop_quads)} rows")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="AADR v66.p1 directory")
    ap.add_argument("--ena-tsv", type=Path, required=True, help="PRJEB53564 ENA filereport TSV")
    ap.add_argument("--net-dir", type=Path, required=True, help="genetic-networks/current directory")
    ap.add_argument("--roquetes-npz", type=Path, required=True, help="Public Tarrega roquetes_11_called.npz")
    ap.add_argument("--norwich-npz", type=Path, required=True, help="Public clean damage-masked norwich_2_clean_2m.npz")
    ap.add_argument("--mjh-coord-npz", type=Path, required=True, help="Public 1,145,078-site coordinate NPZ (chrom, bp37)")
    ap.add_argument("--qpdstat", type=Path, required=True, help="Path to ADMIXTOOLS qpDstat binary")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    from adaptive_kinship import __version__ as AK_VERSION
    from adaptive_kinship.adaptive import REASONS, apply_quality, cross_fit, passes
    from adaptive_kinship.location import coincident
    from adaptive_kinship.panels import digest, load_panel, moments, write
    from adaptive_kinship.regional import compiler, regional_fit
    from adaptive_kinship.segment import compile_hmm, run_pair_hmm
    from adaptive_kinship.stability import execute
    from adaptive_kinship.stability_rules import WIDTH, encode

    t0 = monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    anno = args.archive / "v66.p1_1240K.aadr.PUB.anno"
    aadr_snp = args.archive / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = args.archive / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = args.archive / "2M.geno.zst"

    jewish_roots, prjeb_pass, baselines = load_rosters_and_baselines(anno, args.ena_tsv, args.net_dir)
    log(
        f"Loaded rosters: 30 Jewish roots, {len(prjeb_pass)} PASS PRJEB53564 "
        f"(absent_S16={sum(1 for r in prjeb_pass if r['in_study16']==0)}, mt_targets={sum(1 for r in prjeb_pass if r['is_mt_target']==1)}) | "
        + ", ".join(f"{k}={len(v)}" for k, v in baselines.items())
    )

    # 1. Index AADR 2M SNP grid & 1,145,078-site 1240k mapping
    pos_2m: dict[tuple[int, int], int] = {}
    snp_lines_2m: list[str] = []
    snp_is_tv = []
    snp_chrom = []
    with aadr_snp.open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            p = line.split()
            c, bp, a1, a2 = int(p[1]), int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            snp_chrom.append(c)
            snp_is_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
            snp_lines_2m.append(line)
    n_2m = len(snp_lines_2m)
    snp_is_tv_arr = np.array(snp_is_tv, dtype=bool)
    snp_chrom_arr = np.array(snp_chrom, dtype=np.int32)
    snp_sha = digest(aadr_snp)

    aadr_ind_list = [l.split()[0] for l in aadr_ind.open(encoding="utf-8") if l.strip()]
    aadr_map = {x: i for i, x in enumerate(aadr_ind_list)}

    roq = np.load(args.roquetes_npz, allow_pickle=True)
    roq_map = {str(x): i for i, x in enumerate(roq["individuals"])}
    nor = np.load(args.norwich_npz, allow_pickle=True)
    nor_map = {str(x): i for i, x in enumerate(nor["genetic_id"])}
    mjh = np.load(args.mjh_coord_npz, allow_pickle=True)
    mjh_to_2m = np.array([pos_2m[(int(c), int(b))] for c, b in zip(mjh["chrom"], mjh["bp37"])], dtype=np.int64)
    require(len(mjh_to_2m) == 1145078, f"Expected 1,145,078 1240k sites, got {len(mjh_to_2m)}")

    # Collect all AADR rows to stream once
    aadr_rows_to_stream: dict[int, str] = {}
    all_needed_gids = (
        [r["genetic_id"] for r in jewish_roots]
        + [r["genetic_id"] for r in prjeb_pass]
        + [d["genetic_id"] for bl in baselines.values() for d in bl]
    )
    roq_wanted, nor_wanted = [], []
    for gid in sorted(set(all_needed_gids)):
        if gid in nor_map:
            nor_wanted.append(gid)
        elif gid in roq_map:
            roq_wanted.append(gid)
        else:
            require(gid in aadr_map, f"Missing from AADR 2M .ind: {gid}")
            aadr_rows_to_stream[aadr_map[gid]] = gid
    # Also stream raw AADR SB605.SG and SB676.SG for Gate 1 polarity audit
    for gid in ("SB605.SG", "SB676.SG"):
        aadr_rows_to_stream[aadr_map[gid]] = f"RAW_AADR::{gid}"

    packed_all = stream_tgeno_rows(aadr_geno, len(aadr_ind_list), n_2m, aadr_rows_to_stream)
    raw_nor = {gid: packed_all.pop(f"RAW_AADR::{gid}") for gid in ("SB605.SG", "SB676.SG")}

    # Embed Tarrega & clean Norwich onto 1,243,531-site grid
    roq_full = np.full((len(roq_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(roq_wanted):
        roq_full[pos, mjh_to_2m] = roq["merged_geno"][roq_map[gid]]
    roq_pk = pack_rows_to_bytes(roq_full)
    for pos, gid in enumerate(roq_wanted):
        packed_all[gid] = roq_pk[pos].copy()

    nor_full = np.full((len(nor_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(nor_wanted):
        nor_full[pos, mjh_to_2m] = nor["geno"][nor_map[gid]]
    nor_pk = pack_rows_to_bytes(nor_full)
    for pos, gid in enumerate(nor_wanted):
        packed_all[gid] = nor_pk[pos].copy()

    # Gate 1: Explicit polarity audit
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    gate1_rows = []
    for gid in ("SB605.SG", "SB676.SG"):
        gc = unpack_single(packed_all[gid], n_2m, lut)
        gr = unpack_single(raw_nor[gid], n_2m, lut)
        ok = (gc <= 2) & (gr <= 2) & snp_is_tv_arr
        conc_tv = float((gc[ok] == gr[ok]).mean())
        require(conc_tv >= 0.88, f"Gate 1 Norwich polarity failed for {gid}: {conc_tv:.4f}")
        gate1_rows.append(dict(check=f"norwich_clean2m_vs_aadr_{gid}", n_tv=int(ok.sum()), value=round(conc_tv, 6), threshold=">=0.88", passed=1))
    g_erf = unpack_single(packed_all["I14852.AG.TW"], n_2m, lut)
    g_roq = unpack_single(packed_all["ROQ7"], n_2m, lut)
    ok_er = (g_erf <= 2) & (g_roq <= 2) & snp_is_tv_arr
    xa, xb = g_erf[ok_er] * 0.5, g_roq[ok_er] * 0.5
    mm_same = float((xa + xb - 2.0 * xa * xb).mean())
    mm_flip = float((xa + (1.0 - xb) - 2.0 * xa * (1.0 - xb)).mean())
    require(mm_same < 0.25 and mm_flip > 0.60, f"Gate 1 ROQ7 polarity failed: {mm_same:.4f} vs {mm_flip:.4f}")
    gate1_rows.append(dict(check="tarrega_roq7_vs_erfurt_i14852_tv_mismatch", n_tv=int(ok_er.sum()), value=round(mm_same, 6), threshold="<0.25", passed=1))
    log(f"Gate 1 polarity audits PASSED: {gate1_rows}")

    # =========================================================================
    # TRACK 2: Official Adaptive Kinship 0.2.0 screen (30 Jewish roots x 184 PASS PRJEB53564)
    # =========================================================================
    log(f"[Track 2] Running Adaptive Kinship {AK_VERSION} on 214 genomes (30 Jewish roots x 184 PRJEB53564)...")
    roster_214 = sorted(jewish_roots, key=lambda r: r["genetic_id"]) + sorted(prjeb_pass, key=lambda r: r["genetic_id"])
    root_set = {r["genetic_id"] for r in jewish_roots}
    prjeb_by_gid = {r["genetic_id"]: r for r in prjeb_pass}

    # Optional: load Track 1 lineage matches if already written so we also run direct HMM on every lineage-matched pair
    lin_match_pairs: dict[tuple[str, str], list[str]] = defaultdict(list)
    lin_tsv = args.out_dir / "phase1_lineage_matches.tsv"
    if lin_tsv.exists():
        with lin_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                k2 = tuple(sorted((r["root_id"], r["target_id"])))
                lin_match_pairs[k2].append(f"{r['system']}:{r['state']}({r['shared_node']})")

    core_controls = [
        ("within_jewish_1st", "I14850.AG", "I14853.AG"),
        ("within_jewish_2nd_xsite", "I14852.AG.TW", "ROQ7"),
        ("within_jewish_tarrega", "ROQ13", "ROQ2"),
        ("within_jewish_erfurt", "I13863.AG.TW", "I14851.AG"),
        ("within_jewish_norwich_74cM", "SB605.SG", "SB676.SG"),
        ("within_prjeb_miroico", "R10499.SG", "R10501.SG"),
        ("within_prjeb_miroico2", "R10501.SG", "R10508.SG"),
    ]

    with TemporaryDirectory(prefix="s43_ak_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "roster.tsv"
        write(
            roster_tsv,
            [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage=r["damage"]) for r in roster_214],
            ["genetic_id", "master_id", "role", "damage"],
        )
        npz_path = tmp / "panel.npz"
        np.savez(
            npz_path,
            genetic_id=np.array([r["genetic_id"] for r in roster_214], dtype="U"),
            packed_mat=np.stack([packed_all[r["genetic_id"]] for r in roster_214], axis=0),
            snp_sha256=snp_sha,
        )
        p = load_panel(roster_tsv, npz_path, aadr_snp)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        g2i = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        root_idxs = [g2i[r["genetic_id"]] for r in jewish_roots]
        targ_idxs = [g2i[r["genetic_id"]] for r in prjeb_pass]

        cross_pairs = []
        reason_cnt = Counter()
        for ri in root_idxs:
            for ti in targ_idxs:
                a, b = (ri, ti) if ri < ti else (ti, ri)
                rc = int(fit.reason[a, b])
                reason_cnt[REASONS[rc]] += 1
                if rc == 0:
                    cross_pairs.append((a, b))

        ctrl_pairs = []
        ctrl_labels = {}
        for lbl, g1, g2 in core_controls:
            if g1 in g2i and g2 in g2i:
                a, b = sorted((g2i[g1], g2i[g2]))
                if int(fit.reason[a, b]) == 0:
                    ctrl_pairs.append((a, b))
                    ctrl_labels[(a, b)] = lbl

        pair_set = sorted(set(cross_pairs) | set(ctrl_pairs))
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        p2k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}
        gw_pass = passes(fit.score, fit.ratio)

        # Positive controls audit
        ctrl_out = []
        for a, b in ctrl_pairs:
            k = p2k[(a, b)]
            ctrl_out.append(dict(
                control_label=ctrl_labels[(a, b)],
                id1=p.rows[a]["genetic_id"],
                id2=p.rows[b]["genetic_id"],
                overlap=int(fit.overlap[0, a, b]),
                tv=int(fit.overlap[1, a, b]),
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                triggered=int(data["trigger"][k] == 1 or gw_pass[a, b]),
                _k=k,
            ))

        # Cross-panel pairs summary
        cross_rows = []
        for a, b in cross_pairs:
            k = p2k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
            tr = prjeb_by_gid[tid]
            key_s = tuple(sorted((rid, tid)))
            trig = int(data["trigger"][k] == 1 or gw_pass[a, b])
            cross_rows.append(dict(
                root_id=rid,
                target_id=tid,
                target_master_id=tr["master_id"],
                target_country=tr["country"],
                target_locality=tr["locality"],
                target_aadr_group=tr["aadr_group"],
                target_mean_ce=tr["mean_ce"],
                in_study16=tr["in_study16"],
                overlap=int(fit.overlap[0, a, b]),
                tv=int(fit.overlap[1, a, b]),
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_ratio_tv=round(float(data["ratio"][1, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                triggered=trig,
                lineage_match=";".join(lin_match_pairs.get(key_s, [])) or "-",
                _k=k,
            ))

        cross_rows.sort(key=lambda r: (-r["triggered"], -r["reg_z"]))

        # Select stability + direct HMM batch: ALL triggers + ALL controls + top-30 absent_from_S16 + top-15 in_S16 + any lineage-matched
        sel_map: dict[int, str] = {}
        for cr in ctrl_out:
            sel_map[cr["_k"]] = f"control:{cr['control_label']}"
        abs_cnt = in_cnt = 0
        for r in cross_rows:
            k = r["_k"]
            if r["triggered"] == 1:
                sel_map[k] = "cross:trigger"
            elif r["lineage_match"] != "-":
                sel_map.setdefault(k, "cross:lineage_match")
            elif r["in_study16"] == 0 and abs_cnt < 30:
                sel_map.setdefault(k, "cross:absent_S16_top30")
                abs_cnt += 1
            elif r["in_study16"] == 1 and in_cnt < 15:
                sel_map.setdefault(k, "cross:in_S16_top15")
                in_cnt += 1

        sel_ks = sorted(sel_map)
        log(f"[Track 2] Running 20-seed stability + direct segment HMM (>=12 cM & >=8 cM) on {len(sel_ks)} pairs...")
        batch = execute("s43_ak", p, fit, data, sel_ks, workers=args.workers, reverse=False)
        lib_hmm = compile_hmm(tmp)
        hs_f32 = p.hs.astype(np.float32, copy=False)

        stab_rows = []
        best_hmm_by_target: dict[str, dict] = {}
        for k, (row, _runs, _tracks, _base) in zip(sel_ks, batch, strict=True):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
            scales = fit.adjustment[:, ia, ib]
            tv_ov = int(fit.overlap[1, ia, ib])
            def _markers(mode, _c, start, end, indices, _k=k):
                fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)
            h_dir, tr_dir = run_pair_hmm(
                lib_hmm, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
                float(scales[0]), float(scales[1]), tv_ov,
            )
            coinc12 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
            coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
            cm12 = round(sum((y - x) / 100.0 for _, x, y in coinc12), 2)
            cm8 = round(sum((y - x) / 100.0 for _, x, y in coinc8), 2)

            rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
            tr_info = prjeb_by_gid.get(tid, {})
            rec_s = dict(
                pair_role=sel_map[k],
                id1=id1,
                id2=id2,
                in_study16=tr_info.get("in_study16", "NA"),
                target_country=tr_info.get("country", "control"),
                target_aadr_group=tr_info.get("aadr_group", "control"),
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                priority_votes=row.get("priority_votes", "NA"),
                evidence=row.get("evidence", "NA"),
                hmm_llr_all=round(float(h_dir["llr_all"]), 3),
                hmm_llr_tv=round(float(h_dir["llr_tv"]), 3),
                coinc_ge12_cm=cm12,
                coinc_ge12_tracts=encode(coinc12) if coinc12 else "none",
                coinc_ge8_cm=cm8,
                coinc_ge8_tracts=encode(coinc8) if coinc8 else "none",
            )
            stab_rows.append(rec_s)
            if sel_map[k].startswith("cross:"):
                prev = best_hmm_by_target.get(tid)
                if prev is None or (cm8, float(rec_s["reg_z"])) > (prev["coinc_ge8_cm"], float(prev["reg_z"])):
                    best_hmm_by_target[tid] = rec_s

    write_tsv(
        args.out_dir / "phase1_ak_controls.tsv",
        [{k: v for k, v in r.items() if k != "_k"} for r in ctrl_out],
        ["control_label", "id1", "id2", "overlap", "tv", "reg_ratio", "reg_z", "reg_z_tv", "triggered"],
    )
    write_tsv(
        args.out_dir / "phase1_ak_stability_hmm.tsv",
        stab_rows,
        ["pair_role", "id1", "id2", "in_study16", "target_country", "target_aadr_group",
         "reg_ratio", "reg_z", "reg_z_tv", "priority_votes", "evidence",
         "hmm_llr_all", "hmm_llr_tv", "coinc_ge12_cm", "coinc_ge12_tracts", "coinc_ge8_cm", "coinc_ge8_tracts"],
    )
    # Save top-100 cross-panel rows + all absent_from_S16 best-per-target summary
    best_ak_by_target: dict[str, dict] = {}
    for r in cross_rows:
        tid = r["target_id"]
        if tid not in best_ak_by_target:
            best_ak_by_target[tid] = r
    write_tsv(
        args.out_dir / "phase1_ak_best_per_target.tsv",
        [{k: v for k, v in r.items() if k != "_k"} for r in sorted(best_ak_by_target.values(), key=lambda x: (-x["triggered"], -x["reg_z"]))],
        ["root_id", "target_id", "target_master_id", "target_country", "target_locality", "target_aadr_group",
         "target_mean_ce", "in_study16", "overlap", "tv", "reg_ratio", "reg_ratio_tv", "reg_z", "reg_z_tv", "triggered", "lineage_match"],
    )
    n_trig_cross = sum(1 for r in cross_rows if r["triggered"] == 1)
    n_ctrl_trig = sum(1 for r in ctrl_out if r["triggered"] == 1)
    max_z_abs = max((r["reg_z"] for r in cross_rows if r["in_study16"] == 0), default=0.0)
    log(
        f"[Track 2] Done: controls triggered={n_ctrl_trig}/{len(ctrl_out)}, cross-panel triggers={n_trig_cross}/{len(cross_rows)} "
        f"(absent_S16 max reg_z={max_z_abs:.3f})"
    )

    # =========================================================================
    # TRACK 3: ADMIXTOOLS qpDstat transversion f4 drift ranking
    # =========================================================================
    log("[Track 3] Building 1240k autosomal transversion EIGENSTRAT dataset for ADMIXTOOLS qpDstat...")
    # Restrict strictly to autosomal 1240k transversions (mjh_to_2m sites where chr 1..22 and is_tv)
    tv_mask_1240k = np.zeros(n_2m, dtype=bool)
    tv_mask_1240k[mjh_to_2m] = True
    tv_mask_1240k &= snp_is_tv_arr & (snp_chrom_arr >= 1) & (snp_chrom_arr <= 22)
    tv_idx = np.flatnonzero(tv_mask_1240k)
    n_tv = len(tv_idx)
    log(f"[Track 3] Selected {n_tv:,} 1240k autosomal transversions.")

    mt_targets = [r for r in prjeb_pass if r["is_mt_target"] == 1]
    loo_ctrl_gids = ["SB605.SG", "I14738.SG", "ROQ7"]
    # Assemble ordered sample list for EIGENSTRAT:
    # 1) 4 disjoint baselines, 2) 30 Jewish roots, 3) 119 target PRJEB53564 burials
    eig_samples: list[tuple[str, str, str]] = []  # (gid, sex, role_tag)
    for bname, blist in baselines.items():
        for d in blist:
            eig_samples.append((d["genetic_id"], d["sex"] if d["sex"] in ("M", "F") else "U", f"BASE:{bname}"))
    for r in jewish_roots:
        eig_samples.append((r["genetic_id"], r["sex"] if r["sex"] in ("M", "F") else "U", "ROOT"))
    for r in mt_targets:
        eig_samples.append((r["genetic_id"], r["sex"] if r["sex"] in ("M", "F") else "U", "TARGET"))

    n_eig = len(eig_samples)
    # Build (n_tv, n_eig) uint8 genotype matrix ('0','1','2','9' ASCII bytes)
    ascii_map = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    geno_ascii = np.empty((n_tv, n_eig + 1), dtype=np.uint8)
    geno_ascii[:, -1] = ord("\n")
    for col, (gid, _, _) in enumerate(eig_samples):
        g = unpack_single(packed_all[gid], n_2m, lut)[tv_idx]
        geno_ascii[:, col] = ascii_map[g]

    with TemporaryDirectory(prefix="s43_f4_") as td:
        tmp = Path(td)
        geno_p = tmp / "tv1240k.geno"
        snp_p = tmp / "tv1240k.snp"
        with geno_p.open("wb") as f:
            f.write(geno_ascii.tobytes())
        with snp_p.open("w", encoding="utf-8") as f:
            for idx_s in tv_idx:
                f.write(snp_lines_2m[idx_s])

        # Pass A: Fixed-left f4(Mbuti_DG, MedJewish_All; Baseline, X) + Levantine-European cline f4(Mbuti_DG, X; Levant_Roman_SG, Euro_NW_SG)
        ind_a = tmp / "pass_all.ind"
        with ind_a.open("w", encoding="utf-8") as f:
            for gid, sex, role in eig_samples:
                if role.startswith("BASE:"):
                    pop = role.split(":", 1)[1]
                elif role == "ROOT":
                    pop = "MedJewish_All"
                else:
                    pop = gid
                f.write(f"{gid} {sex} {pop}\n")
        quads_a = []
        for r in mt_targets:
            x = r["genetic_id"]
            quads_a.append(("Mbuti_DG", "MedJewish_All", "Euro_NW_SG", x))
            quads_a.append(("Mbuti_DG", "MedJewish_All", "Levant_Roman_SG", x))
            quads_a.append(("Mbuti_DG", "MedJewish_All", "Imperial_Rome_SG", x))
            quads_a.append(("Mbuti_DG", x, "Levant_Roman_SG", "Euro_NW_SG"))
        log(f"[Track 3] Running qpDstat Pass A ({len(quads_a)} fixed-left f4 tests vs MedJewish_All + Lev-Euro cline)...")
        res_a = run_qp_dstat(str(args.qpdstat), geno_p, snp_p, ind_a, quads_a, tmp, "all")

        # Pass B: Pure-shotgun fixed-left f4(Mbuti_DG, MedJewish_SG; Baseline, X) — zero capture/shotgun bias!
        sg_roots = {"I14738.SG", "I14740.SG", "I14847.SG", "SB605.SG", "SB676.SG"}
        ind_b = tmp / "pass_sg.ind"
        with ind_b.open("w", encoding="utf-8") as f:
            for gid, sex, role in eig_samples:
                if role.startswith("BASE:"):
                    pop = role.split(":", 1)[1]
                elif role == "ROOT":
                    pop = "MedJewish_SG" if gid in sg_roots else "Ignore"
                else:
                    pop = gid
                f.write(f"{gid} {sex} {pop}\n")
        quads_b = []
        for r in mt_targets:
            x = r["genetic_id"]
            quads_b.append(("Mbuti_DG", "MedJewish_SG", "Euro_NW_SG", x))
            quads_b.append(("Mbuti_DG", "MedJewish_SG", "Levant_Roman_SG", x))
            quads_b.append(("Mbuti_DG", "MedJewish_SG", "Imperial_Rome_SG", x))
        log(f"[Track 3] Running qpDstat Pass B ({len(quads_b)} pure-shotgun fixed-left f4 tests vs MedJewish_SG)...")
        res_b = run_qp_dstat(str(args.qpdstat), geno_p, snp_p, ind_b, quads_b, tmp, "sg")

        # Pass D: Leave-one-out medieval Jewish positive controls (both All-pool and pure-shotgun SG-pool!)
        ind_d = tmp / "pass_loo.ind"
        with ind_d.open("w", encoding="utf-8") as f:
            for gid, sex, role in eig_samples:
                if role.startswith("BASE:"):
                    pop = role.split(":", 1)[1]
                elif role == "ROOT":
                    pop = f"LOO_{gid}" if gid in loo_ctrl_gids else "MedJewish_27"
                else:
                    pop = "Ignore"
                f.write(f"{gid} {sex} {pop}\n")
        quads_d = []
        for g in loo_ctrl_gids:
            lg = f"LOO_{g}"
            quads_d.append(("Mbuti_DG", "MedJewish_27", "Euro_NW_SG", lg))
            quads_d.append(("Mbuti_DG", "MedJewish_27", "Levant_Roman_SG", lg))
            quads_d.append(("Mbuti_DG", "MedJewish_27", "Imperial_Rome_SG", lg))
            quads_d.append(("Mbuti_DG", lg, "Levant_Roman_SG", "Euro_NW_SG"))
        res_d = run_qp_dstat(str(args.qpdstat), geno_p, snp_p, ind_d, quads_d, tmp, "loo")

        ind_dsg = tmp / "pass_loo_sg.ind"
        with ind_dsg.open("w", encoding="utf-8") as f:
            for gid, sex, role in eig_samples:
                if role.startswith("BASE:"):
                    pop = role.split(":", 1)[1]
                elif role == "ROOT":
                    if gid in ("SB605.SG", "I14738.SG"):
                        pop = f"LOO_{gid}"
                    elif gid in ("I14740.SG", "I14847.SG", "SB676.SG"):
                        pop = "MedJewish_SG3"
                    else:
                        pop = "Ignore"
                else:
                    pop = "Ignore"
                f.write(f"{gid} {sex} {pop}\n")
        quads_dsg = []
        for g in ("SB605.SG", "I14738.SG"):
            lg = f"LOO_{g}"
            quads_dsg.append(("Mbuti_DG", "MedJewish_SG3", "Euro_NW_SG", lg))
            quads_dsg.append(("Mbuti_DG", "MedJewish_SG3", "Levant_Roman_SG", lg))
            quads_dsg.append(("Mbuti_DG", "MedJewish_SG3", "Imperial_Rome_SG", lg))
        res_dsg = run_qp_dstat(str(args.qpdstat), geno_p, snp_p, ind_dsg, quads_dsg, tmp, "loo_sg")

        # Pass E: Sub-cohort fixed-left f4(Mbuti_DG, SubCohort; Imperial_Rome_SG, X)
        ind_e = tmp / "pass_sub_all.ind"
        with ind_e.open("w", encoding="utf-8") as f:
            for gid, sex, role in eig_samples:
                if role.startswith("BASE:"):
                    pop = role.split(":", 1)[1]
                elif role == "ROOT":
                    if gid.startswith("ROQ"):
                        pop = "Tarrega_ROQ"
                    elif gid.startswith("SB"):
                        pop = "Norwich_SG"
                    else:
                        pop = "Erfurt_All"
                else:
                    pop = gid
                f.write(f"{gid} {sex} {pop}\n")
        quads_e = []
        for r in mt_targets:
            x = r["genetic_id"]
            quads_e.append(("Mbuti_DG", "Erfurt_All", "Imperial_Rome_SG", x))
            quads_e.append(("Mbuti_DG", "Tarrega_ROQ", "Imperial_Rome_SG", x))
            quads_e.append(("Mbuti_DG", "Norwich_SG", "Imperial_Rome_SG", x))
        log(f"[Track 3] Running qpDstat Pass E ({len(quads_e)} sub-cohort fixed-left f4 tests vs Imperial_Rome_SG)...")
        res_e = run_qp_dstat(str(args.qpdstat), geno_p, snp_p, ind_e, quads_e, tmp, "sub")

    f4_rows = []
    for g in loo_ctrl_gids:
        lg = f"LOO_{g}"
        r_eu = res_d[("Mbuti_DG", "MedJewish_27", "Euro_NW_SG", lg)]
        r_lv = res_d[("Mbuti_DG", "MedJewish_27", "Levant_Roman_SG", lg)]
        r_rm = res_d[("Mbuti_DG", "MedJewish_27", "Imperial_Rome_SG", lg)]
        r_cl = res_d[("Mbuti_DG", lg, "Levant_Roman_SG", "Euro_NW_SG")]
        has_sg = g in ("SB605.SG", "I14738.SG")
        f4_rows.append(dict(
            row_type="LOO_POSITIVE_CONTROL",
            master_id=g.split(".")[0],
            genetic_id=g,
            country="MedievalJewish_Control",
            locality=g,
            aadr_group="MedJewish_LOO_Control",
            mean_ce="1250",
            in_study16=1,
            snps_1240k=0,
            Z_cline_Lev_vs_Euro=round(r_cl["Z"], 3),
            f4_vs_Euro_All=round(r_eu["f4"], 6), Z_vs_Euro_All=round(r_eu["Z"], 3),
            f4_vs_Euro_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Euro_NW_SG", lg)]["f4"], 6) if has_sg else "NA",
            Z_vs_Euro_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Euro_NW_SG", lg)]["Z"], 3) if has_sg else "NA",
            f4_vs_Levant_All=round(r_lv["f4"], 6), Z_vs_Levant_All=round(r_lv["Z"], 3),
            f4_vs_Levant_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Levant_Roman_SG", lg)]["f4"], 6) if has_sg else "NA",
            Z_vs_Levant_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Levant_Roman_SG", lg)]["Z"], 3) if has_sg else "NA",
            f4_vs_ImpRome_All=round(r_rm["f4"], 6), Z_vs_ImpRome_All=round(r_rm["Z"], 3),
            f4_vs_ImpRome_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Imperial_Rome_SG", lg)]["f4"], 6) if has_sg else "NA",
            Z_vs_ImpRome_SG=round(res_dsg[("Mbuti_DG", "MedJewish_SG3", "Imperial_Rome_SG", lg)]["Z"], 3) if has_sg else "NA",
            Z_ImpRome_Erfurt="NA", Z_ImpRome_Tarrega="NA", Z_ImpRome_Norwich="NA",
            nsnps_tv=r_rm["nsnps"],
        ))

    f4_by_gid: dict[str, dict] = {}
    for r in mt_targets:
        x = r["genetic_id"]
        a_eu = res_a[("Mbuti_DG", "MedJewish_All", "Euro_NW_SG", x)]
        a_lv = res_a[("Mbuti_DG", "MedJewish_All", "Levant_Roman_SG", x)]
        a_rm = res_a[("Mbuti_DG", "MedJewish_All", "Imperial_Rome_SG", x)]
        a_cl = res_a[("Mbuti_DG", x, "Levant_Roman_SG", "Euro_NW_SG")]
        b_eu = res_b[("Mbuti_DG", "MedJewish_SG", "Euro_NW_SG", x)]
        b_lv = res_b[("Mbuti_DG", "MedJewish_SG", "Levant_Roman_SG", x)]
        b_rm = res_b[("Mbuti_DG", "MedJewish_SG", "Imperial_Rome_SG", x)]
        e_er = res_e[("Mbuti_DG", "Erfurt_All", "Imperial_Rome_SG", x)]
        e_ta = res_e[("Mbuti_DG", "Tarrega_ROQ", "Imperial_Rome_SG", x)]
        e_no = res_e[("Mbuti_DG", "Norwich_SG", "Imperial_Rome_SG", x)]
        row_f4 = dict(
            row_type="PRJEB53564_TARGET",
            master_id=r["master_id"],
            genetic_id=x,
            country=r["country"],
            locality=r["locality"],
            aadr_group=r["aadr_group"],
            mean_ce=r["mean_ce"],
            in_study16=r["in_study16"],
            snps_1240k=r["snps_1240k"],
            Z_cline_Lev_vs_Euro=round(a_cl["Z"], 3),
            f4_vs_Euro_All=round(a_eu["f4"], 6), Z_vs_Euro_All=round(a_eu["Z"], 3),
            f4_vs_Euro_SG=round(b_eu["f4"], 6), Z_vs_Euro_SG=round(b_eu["Z"], 3),
            f4_vs_Levant_All=round(a_lv["f4"], 6), Z_vs_Levant_All=round(a_lv["Z"], 3),
            f4_vs_Levant_SG=round(b_lv["f4"], 6), Z_vs_Levant_SG=round(b_lv["Z"], 3),
            f4_vs_ImpRome_All=round(a_rm["f4"], 6), Z_vs_ImpRome_All=round(a_rm["Z"], 3),
            f4_vs_ImpRome_SG=round(b_rm["f4"], 6), Z_vs_ImpRome_SG=round(b_rm["Z"], 3),
            Z_ImpRome_Erfurt=round(e_er["Z"], 3), Z_ImpRome_Tarrega=round(e_ta["Z"], 3), Z_ImpRome_Norwich=round(e_no["Z"], 3),
            nsnps_tv=a_rm["nsnps"],
        )
        f4_rows.append(row_f4)
        f4_by_gid[x] = row_f4

    f4_rows.sort(key=lambda r: (r["row_type"] != "LOO_POSITIVE_CONTROL", -float(r["Z_vs_ImpRome_SG"] if r["Z_vs_ImpRome_SG"] != "NA" else r["Z_vs_ImpRome_All"]), -float(r["Z_vs_Euro_All"])))
    write_tsv(
        args.out_dir / "phase1_f4_drift_ranking.tsv",
        f4_rows,
        ["row_type", "master_id", "genetic_id", "country", "locality", "aadr_group", "mean_ce", "in_study16", "snps_1240k",
         "Z_cline_Lev_vs_Euro",
         "f4_vs_Euro_All", "Z_vs_Euro_All", "f4_vs_Euro_SG", "Z_vs_Euro_SG",
         "f4_vs_Levant_All", "Z_vs_Levant_All", "f4_vs_Levant_SG", "Z_vs_Levant_SG",
         "f4_vs_ImpRome_All", "Z_vs_ImpRome_All", "f4_vs_ImpRome_SG", "Z_vs_ImpRome_SG",
         "Z_ImpRome_Erfurt", "Z_ImpRome_Tarrega", "Z_ImpRome_Norwich", "nsnps_tv"],
    )
    write_tsv(
        args.out_dir / "phase1_gate1_polarity.tsv",
        gate1_rows,
        ["check", "n_tv", "value", "threshold", "passed"],
    )

    # Integrated Phase 2 shortlist table combining Track 1 (MT + lineages), Track 2 (AK), Track 3 (f4), and verified ENA BAM size!
    mt_by_gid = {}
    mt_tsv = args.out_dir / "phase1_mt_calls.tsv"
    if mt_tsv.exists():
        with mt_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                mt_by_gid[r["genetic_id"]] = r
    lin_by_gid: dict[str, list[dict]] = defaultdict(list)
    if lin_tsv.exists():
        with lin_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                lin_by_gid[r["target_id"]].append(r)

    short_rows = []
    for r in mt_targets:
        gid = r["genetic_id"]
        mr = mt_by_gid.get(gid, {})
        fr = f4_by_gid[gid]
        akr = best_ak_by_target.get(gid, {})
        hmmr = best_hmm_by_target.get(gid, {})
        lm = lin_by_gid.get(gid, [])
        mt_exact = [x for x in lm if x["system"] == "mt" and x["state"] in ("same_label", "same_branch")]
        mt_any = [x for x in lm if x["system"] == "mt"]
        y_any = [x for x in lm if x["system"] == "Y"]
        best_mt_note = ";".join(sorted({f"{x['root_id']}:{x['state']}({x['shared_node']},n15={x['global_15panel_nonroot_carriers']})" for x in mt_exact[:3]}))
        if not best_mt_note and mt_any:
            best_mt_note = ";".join(sorted({f"{x['root_id']}:{x['state']}({x['shared_node']},n15={x['global_15panel_nonroot_carriers']})" for x in mt_any[:3]}))
        best_y_note = ";".join(sorted({f"{x['root_id']}:{x['state']}({x['shared_node']},n15={x['global_15panel_nonroot_carriers']})" for x in y_any[:3]}))
        short_rows.append(dict(
            master_id=r["master_id"],
            genetic_id=gid,
            run_accession=r["run_accession"],
            country=r["country"],
            locality=r["locality"],
            aadr_group=r["aadr_group"],
            mean_ce=r["mean_ce"],
            sex=r["sex"],
            snps_1240k=r["snps_1240k"],
            in_study16=r["in_study16"],
            bam_gb=round(r["bam_bytes"] / 1e9, 2),
            bam_bytes=r["bam_bytes"],
            mt_haplogroup=mr.get("mt_haplogroup_numt_aware", "NA"),
            mt_quality=mr.get("mt_quality_numt_aware", "NA"),
            mt_cov_mean=mr.get("mt_cov_mean", "NA"),
            mt_qc_tier=mr.get("mt_qc_tier", "NA"),
            y_terminal=r["y_terminal"],
            n_mt_exact=len(mt_exact),
            n_mt_compat=len(mt_any),
            n_y_compat=len(y_any),
            mt_jewish_matches=best_mt_note or "-",
            y_jewish_matches=best_y_note or "-",
            ak_best_root=akr.get("root_id", "NA"),
            ak_best_reg_z=akr.get("reg_z", "NA"),
            ak_best_reg_z_tv=akr.get("reg_z_tv", "NA"),
            ak_hmm_ge8_cm=hmmr.get("coinc_ge8_cm", 0.0) if hmmr else 0.0,
            Z_vs_Euro_SG=fr["Z_vs_Euro_SG"],
            Z_vs_Levant_SG=fr["Z_vs_Levant_SG"],
            Z_vs_ImpRome_SG=fr["Z_vs_ImpRome_SG"],
            Z_vs_Euro_All=fr["Z_vs_Euro_All"],
            Z_vs_ImpRome_All=fr["Z_vs_ImpRome_All"],
            Z_cline_Lev_vs_Euro=fr["Z_cline_Lev_vs_Euro"],
            Z_ImpRome_Erfurt=fr["Z_ImpRome_Erfurt"],
            Z_ImpRome_Tarrega=fr["Z_ImpRome_Tarrega"],
            Z_ImpRome_Norwich=fr["Z_ImpRome_Norwich"],
        ))
    short_rows.sort(key=lambda x: (-x["n_mt_exact"], -x["n_y_compat"], -float(x["Z_vs_Euro_SG"]), -float(x["Z_vs_ImpRome_SG"])))
    write_tsv(
        args.out_dir / "phase1_diploid_shortlist.tsv",
        short_rows,
        ["master_id", "genetic_id", "run_accession", "country", "locality", "aadr_group", "mean_ce", "sex",
         "snps_1240k", "in_study16", "bam_gb", "bam_bytes",
         "mt_haplogroup", "mt_quality", "mt_cov_mean", "mt_qc_tier", "y_terminal",
         "n_mt_exact", "n_mt_compat", "n_y_compat", "mt_jewish_matches", "y_jewish_matches",
         "ak_best_root", "ak_best_reg_z", "ak_best_reg_z_tv", "ak_hmm_ge8_cm",
         "Z_vs_Euro_SG", "Z_vs_Levant_SG", "Z_vs_ImpRome_SG", "Z_vs_Euro_All", "Z_vs_ImpRome_All",
         "Z_cline_Lev_vs_Euro", "Z_ImpRome_Erfurt", "Z_ImpRome_Tarrega", "Z_ImpRome_Norwich"],
    )
    log(f"[Track 3] qpDstat + integrated shortlist complete in {monotonic()-t0:.1f}s!")


if __name__ == "__main__":
    main()
