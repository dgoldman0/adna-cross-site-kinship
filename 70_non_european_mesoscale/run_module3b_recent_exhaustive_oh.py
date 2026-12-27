#!/usr/bin/env python3
"""Study 70 Module 3B: Exhaustive Phasing-Free Diploid-vs-Pseudohaploid Opposing-Homozygote
(Zero-IBS0) Mesoscale Tract Scan (>= 10 cM) across ALL Recent Non-European Historical Burials
(mean_ce >= 1500 CE, >= 100k SNPs) x Geographically Matched Modern .DG Genomes, calibrated
against Study 52 positive control I11095.AG (1400-1700 CE Tell el-Hesi) x Mod_BedouinB
and Mod_Ref_CEU negative controls.

Strictly public AADR v66.p1 + genetic-networks release fefae2d7 (0 GB downloaded).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_2m_snp_info(snp_path: Path) -> dict:
    chrs, cms, bps, tvs = [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chrs.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            a1, a2 = p[4], p[5]
            tvs.append(frozenset((a1, a2)) not in (frozenset(("C", "T")), frozenset(("A", "G"))))
    return {
        "n_2m": len(chrs),
        "chr": np.array(chrs, dtype=np.int16),
        "cm": np.array(cms, dtype=np.float64),
        "bp": np.array(bps, dtype=np.int64),
        "tv": np.array(tvs, dtype=bool),
        "lut": ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8),
    }


def stream_aadr_uint8(geno_zst: Path, n_ind: int, n_snps: int, idx_to_gid: dict[int, str]) -> dict[str, np.ndarray]:
    rlen = (n_snps + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    out: dict[str, np.ndarray] = {}
    proc = subprocess.Popen(["zstd", "-dc", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=4 << 20)
    assert proc.stdout is not None
    try:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert len(hdr) >= 3 and hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snps
        for i in range(n_ind):
            buf = proc.stdout.read(rlen)
            assert len(buf) == rlen
            gid = idx_to_gid.get(i)
            if gid is not None:
                raw = np.frombuffer(buf, dtype=np.uint8)
                out[gid] = lut[raw].reshape(-1)[:n_snps].copy()
        assert not proc.stdout.read(1)
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"zstd -dc failed (rc={rc}): {err}")
    return out


def scan_block_zero_oh(
    block_name: str,
    anc_ids: list[str],
    mod_ids: list[str],
    G_anc: np.ndarray,
    G_mod: np.ndarray,
    chrs: np.ndarray,
    cms: np.ndarray,
    bps: np.ndarray,
    tvs: np.ndarray,
    anc_meta: dict[str, dict],
    mod_meta: dict[str, dict],
    roh_map: dict[str, tuple[str, str]],
) -> tuple[dict, list[dict]]:
    """Fast vectorized sliding-window diploid-vs-pseudohaploid zero-OH scanner across 22 autosomes.
    Bins each chromosome into 1.0 cM bins; finds contiguous runs >= 10 cM where homozygous-called
    opposing-homozygote (0 vs 2) rate is <= 1.2% (all) and <= 1.2% (TV) with sufficient SNP density
    and modern non-ROH heterozygosity (mod_het >= 4%), then audits each hit precisely against
    chromosome-outside OH baseline.
    """
    t0 = monotonic()
    n_a, n_m = len(anc_ids), len(mod_ids)
    # Build 1.0 cM bins across chromosomes 1..22
    bin_slices = []  # (chrom, b_cm_start, b_cm_end, idx_start, idx_end)
    chr_slices = {}
    for c in range(1, 23):
        idx_c = np.flatnonzero(chrs == c)
        chr_slices[c] = (int(idx_c[0]), int(idx_c[-1]) + 1)
        c_cm = cms[idx_c]
        c0, c1 = float(c_cm[0]), float(c_cm[-1])
        edges = np.arange(c0, c1, 1.0)
        pos = np.searchsorted(c_cm, edges, side="left")
        for b_i in range(len(edges)):
            s0 = int(idx_c[0]) + int(pos[b_i])
            s1 = int(idx_c[0]) + (int(pos[b_i + 1]) if b_i + 1 < len(edges) else len(idx_c))
            if s1 - s0 >= 20:
                bin_slices.append((c, float(edges[b_i]), float(edges[b_i] + 1.0), s0, s1))

    # Process chromosome-by-chromosome using BLAS matrix products per 1 cM bin!
    # Per bin b:
    #   A0 = (G_anc[:, s0:s1] == 0), A2 = (G_anc[:, s0:s1] == 2)  -> shape (n_a, w)
    #   M0 = (G_mod[:, s0:s1] == 0), M2 = (G_mod[:, s0:s1] == 2)  -> shape (n_m, w)
    #   hom_both = (A0+A2) @ (M0+M2)^T   shape (n_a, n_m)
    #   oh_both  = A0 @ M2^T + A2 @ M0^T shape (n_a, n_m)
    hits = []
    # Precompute per-chromosome outside OH baselines only for hit pairs (fast!)
    by_chr = defaultdict(list)
    for rec in bin_slices:
        by_chr[rec[0]].append(rec)

    for c in range(1, 23):
        bins_c = by_chr[c]
        B = len(bins_c)
        if B < 10:
            continue
        hom_mat = np.zeros((B, n_a, n_m), dtype=np.int16)
        oh_mat = np.zeros((B, n_a, n_m), dtype=np.int16)
        for bi, (_, _, _, s0, s1) in enumerate(bins_c):
            ga = G_anc[:, s0:s1]
            gm = G_mod[:, s0:s1]
            a0 = (ga == 0).astype(np.float32)
            a2 = (ga == 2).astype(np.float32)
            m0 = (gm == 0).astype(np.float32)
            m2 = (gm == 2).astype(np.float32)
            hom_mat[bi] = ((a0 + a2) @ (m0 + m2).T).astype(np.int16)
            oh_mat[bi] = ((a0 @ m2.T) + (a2 @ m0.T)).astype(np.int16)

        # Sliding 10-bin (10 cM) window scan via cumulative sum along axis 0!
        cs_hom = np.concatenate([np.zeros((1, n_a, n_m), dtype=np.int32), np.cumsum(hom_mat, axis=0, dtype=np.int32)], axis=0)
        cs_oh = np.concatenate([np.zeros((1, n_a, n_m), dtype=np.int32), np.cumsum(oh_mat, axis=0, dtype=np.int32)], axis=0)
        W = 10  # 10 cM minimum window
        w_hom = cs_hom[W:] - cs_hom[:-W]  # (B-W+1, n_a, n_m)
        w_oh = cs_oh[W:] - cs_oh[:-W]
        # Candidate 10 cM window: >= 250 mutually homozygous calls and OH rate <= 1.2%
        cand_mask = (w_hom >= 250) & ((w_oh / np.maximum(w_hom, 1)) <= 0.012)
        any_pair = cand_mask.any(axis=0)
        ai_list, mi_list = np.where(any_pair)
        if len(ai_list) == 0:
            continue

        cs0, cs1 = chr_slices[c]
        c_cm_arr = cms[cs0:cs1]
        c_bp_arr = bps[cs0:cs1]
        c_tv_arr = tvs[cs0:cs1]
        for ai, mi in zip(ai_list.tolist(), mi_list.tolist()):
            # Merge overlapping passing 10 cM windows on this chromosome
            win_starts = np.flatnonzero(cand_mask[:, ai, mi])
            segs = []
            s_cur = int(win_starts[0])
            e_cur = s_cur + W
            for ws in win_starts[1:]:
                ws_i = int(ws)
                if ws_i <= e_cur:
                    e_cur = max(e_cur, ws_i + W)
                else:
                    segs.append((s_cur, e_cur))
                    s_cur, e_cur = ws_i, ws_i + W
            segs.append((s_cur, e_cur))

            ga_c = G_anc[ai, cs0:cs1]
            gm_c = G_mod[mi, cs0:cs1]
            hom_c = ((ga_c == 0) | (ga_c == 2)) & ((gm_c == 0) | (gm_c == 2))
            oh_c = hom_c & (ga_c != gm_c)
            for b0, b1 in segs:
                lo_cm = bins_c[b0][1]
                hi_cm = bins_c[b1 - 1][2]
                in_m = (c_cm_arr >= lo_cm) & (c_cm_arr <= hi_cm)
                # Exclude MHC/HLA (chr6:25-34 Mb) flag
                bp_in = c_bp_arr[in_m]
                lo_bp, hi_bp = int(bp_in[0]), int(bp_in[-1])
                in_mhc = int(c == 6 and lo_bp <= 34_000_000 and hi_bp >= 25_000_000)

                in_hom = int((in_m & hom_c).sum())
                in_oh = int((in_m & oh_c).sum())
                out_hom = int(((~in_m) & hom_c).sum())
                out_oh = int(((~in_m) & oh_c).sum())
                in_tv_hom = int((in_m & hom_c & c_tv_arr).sum())
                in_tv_oh = int((in_m & oh_c & c_tv_arr).sum())
                out_tv_hom = int(((~in_m) & hom_c & c_tv_arr).sum())
                out_tv_oh = int(((~in_m) & oh_c & c_tv_arr).sum())

                in_mod_c = in_m & (gm_c != 3)
                mod_het_pct = 100.0 * int((in_mod_c & (gm_c == 1)).sum()) / max(1, int(in_mod_c.sum()))
                in_pct = 100.0 * in_oh / max(1, in_hom)
                out_pct = 100.0 * out_oh / max(1, out_hom)
                in_tv_pct = 100.0 * in_tv_oh / max(1, in_tv_hom)
                out_tv_pct = 100.0 * out_tv_oh / max(1, out_tv_hom)

                # Strict calibrated gate: >= 80 TV hom calls, TV OH <= 1.2%, all OH <= 1.2%,
                # <= 0.25x outside baseline on both all and TV, modern het >= 4.0% (not modern ROH!)
                passed = (
                    in_tv_hom >= 80
                    and in_pct <= 1.2
                    and in_tv_pct <= 1.2
                    and out_tv_pct >= 3.0
                    and in_pct <= 0.25 * out_pct
                    and in_tv_pct <= 0.25 * out_tv_pct
                    and mod_het_pct >= 4.0
                    and in_mhc == 0
                )
                if not passed and not (in_tv_hom >= 80 and in_tv_pct <= 1.5 and mod_het_pct < 4.0):
                    continue
                aid, mid = anc_ids[ai], mod_ids[mi]
                am, mm = anc_meta[aid], mod_meta[mid]
                rmed, rtier = roh_map.get(mm["stratum"], ("", "UNKNOWN"))
                hits.append(dict(
                    block=block_name,
                    verdict="PASS_ZERO_OH_TRACT" if passed else "FLAG_MODERN_ROH_OVERLAP",
                    ancient_id=aid,
                    ancient_panel=am.get("primary_panel", ""),
                    ancient_country=am.get("country", ""),
                    ancient_site=am.get("site", ""),
                    ancient_mean_ce=am.get("mean_ce", ""),
                    modern_id=mid,
                    modern_stratum=mm["stratum"],
                    modern_roh_med_cm=rmed,
                    modern_roh_tier=rtier,
                    chrom=c,
                    lo_cm=f"{lo_cm:.2f}",
                    hi_cm=f"{hi_cm:.2f}",
                    len_cm=f"{hi_cm - lo_cm:.2f}",
                    lo_bp=lo_bp,
                    hi_bp=hi_bp,
                    in_hom=in_hom,
                    in_oh=in_oh,
                    in_oh_pct=f"{in_pct:.3f}",
                    out_oh_pct=f"{out_pct:.3f}",
                    in_tv_hom=in_tv_hom,
                    in_tv_oh=in_tv_oh,
                    in_tv_oh_pct=f"{in_tv_pct:.3f}",
                    out_tv_oh_pct=f"{out_tv_pct:.3f}",
                    mod_het_pct=f"{mod_het_pct:.2f}",
                    mhc_flag=in_mhc,
                ))

    n_pass = sum(1 for h in hits if h["verdict"] == "PASS_ZERO_OH_TRACT")
    n_pass_pairs = len({(h["ancient_id"], h["modern_id"]) for h in hits if h["verdict"] == "PASS_ZERO_OH_TRACT"})
    n_pass_non_hf = sum(1 for h in hits if h["verdict"] == "PASS_ZERO_OH_TRACT" and h["modern_roh_tier"] != "HIGH_FOUNDER_OR_ENDOGAMY")
    n_roh_flag = sum(1 for h in hits if h["verdict"] == "FLAG_MODERN_ROH_OVERLAP")
    summary = dict(
        block=block_name,
        n_ancients=n_a,
        n_moderns=n_m,
        pairs_tested=n_a * n_m,
        pass_zero_oh_tracts=n_pass,
        pass_zero_oh_pairs=n_pass_pairs,
        pass_non_high_founder_tracts=n_pass_non_hf,
        flagged_modern_roh_tracts=n_roh_flag,
        elapsed_s=f"{monotonic() - t0:.1f}",
    )
    log(f"[{block_name}] DONE in {summary['elapsed_s']}s: {n_a}x{n_m}={n_a*n_m} pairs -> {n_pass} PASS zero-OH tracts ({n_pass_pairs} pairs; {n_pass_non_hf} non-HF), {n_roh_flag} ROH-flagged.")
    return summary, hits


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--panel-npz", type=Path, required=True)
    ap.add_argument("--gn-release", type=Path, required=True)
    ap.add_argument("--mod0-qc", type=Path, required=True)
    ap.add_argument("--mod2-roh", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    aux = load_2m_snp_info(args.aadr_snp)
    n_snps = aux["n_2m"]

    ind_ids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.split()]
    gid_to_2m_idx = {g: i for i, g in enumerate(ind_ids)}
    n_ind = len(ind_ids)

    aadr_snps = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        i_snps = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets" in h and "1240k" in h)
        for row in rd:
            if len(row) > i_snps:
                try:
                    aadr_snps[row[0]] = int(float(row[i_snps]))
                except Exception:
                    aadr_snps[row[0]] = 0

    mod_meta = {}
    mod_by_stratum = defaultdict(list)
    mod_by_corr = defaultdict(list)
    with args.mod0_qc.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["is_dup_drop"]) == 1:
                continue
            mod_meta[r["genetic_id"]] = r
            mod_by_stratum[r["stratum"]].append(r["genetic_id"])
            mod_by_corr[r["corridor"]].append(r["genetic_id"])

    roh_map = {}
    with args.mod2_roh.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            roh_map[r["stratum"]] = (r["median_roh_ge4_cm"], r["bottleneck_tier"])

    anc_profs = {}
    with (args.gn_release / "context/merged/historical_profiles.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            anc_profs[r["genetic_id"]] = r

    z = np.load(args.panel_npz, allow_pickle=True)
    panel_gids = [str(x) for x in z["genetic_id"]]
    panel_gid_to_row = {g: i for i, g in enumerate(panel_gids)}
    panel_packed = z["packed_mat"]
    lut = aux["lut"]

    def recent_ancients(panels: set[str], min_ce: float) -> list[str]:
        out = []
        for aid, pr in sorted(anc_profs.items()):
            if pr.get("primary_panel") not in panels or aid not in panel_gid_to_row:
                continue
            try:
                ce = float(pr.get("mean_ce") or "")
            except Exception:
                continue
            if ce < min_ce:
                continue
            ns = aadr_snps.get(aid, 0)
            if ns == 0:
                u = lut[panel_packed[panel_gid_to_row[aid]]].reshape(-1)[:n_snps]
                ns = int((u != 3).sum())
            if ns >= 100000:
                out.append(aid)
        return out

    ceu_20 = mod_by_stratum["Mod_Ref_CEU"][:20]
    blocks = [
        # Embedded positive control from Study 52: Tell el-Hesi 1400-1700 CE I11095.AG x Mod_BedouinB + Mod_Palestinian + Mod_CEU
        ("CALIB_POS_TellElHesi_x_BedouinB", ["I11095.AG"], mod_by_stratum["Mod_Calib_BedouinB"]),
        ("CALIB_NEG_TellElHesi_x_CEU", ["I11095.AG"], ceu_20),
        # Corridor A: post-1500 CE Africa & Swahili Coast (Makwasinyi 1746-1877, Mtwapa, Manda, Songo Mnara, Kindoki 1743-1810, St. Helena 1890, SA)
        ("A_Africa_Post1500CE", recent_ancients({"swahili_coast", "sub_saharan_africa"}, 1500.0),
         sorted(set(mod_by_corr["A_Africa_IndianOcean"]) | set(mod_by_stratum["Mod_Pakistan_Makrani"]) | set(mod_by_stratum["Mod_USA_ASW"]) | set(mod_by_stratum["Mod_Barbados_ACB"]))),
        # Corridor B: post-1500 CE South/Central Asia (Roopkund_B 1800, KazakhKhanate 1750, Turasu to 1811, Singoor 1568)
        ("B_SouthCentralAsia_Post1500CE", recent_ancients({"south_asia_himalayas", "central_asia_bmac_steppe"}, 1500.0),
         sorted(set(mod_by_corr["B_South_Central_Asia"]) | set(mod_by_stratum["Mod_Greece_Crete"]) | set(mod_by_stratum["Mod_Greece_Mainland"]) | set(mod_by_stratum["Mod_Italy_TSI"]) | set(mod_by_stratum["Mod_China_Uyghur"]) | set(mod_by_stratum["Mod_China_Mongola"]))),
        # Corridor C: post-1450 CE SW China/East/SE Asia (Huatuyan 1550, Dasongshan 1500, Dadunzi to 1805, Nagabaka Okinawa to 1808)
        ("C_EastSEAsia_Post1450CE", recent_ancients({"east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "mainland_se_asia"}, 1450.0),
         sorted(set(mod_by_corr["C_East_SE_Asia"]))),
        # Corridor D1: post-1500 CE Americas (Catoctin Furnace 1820, Colonial/Late Americas)
        ("D1_Americas_Post1500CE", recent_ancients({"americas"}, 1500.0),
         sorted(set(mod_by_stratum["Mod_Peru_PEL"] + mod_by_stratum["Mod_Peru_Quechua"] + mod_by_stratum["Mod_Colombia_CLM"]
                    + mod_by_stratum["Mod_Colombia_Piapoco"] + mod_by_stratum["Mod_Mexico_MXL"] + mod_by_stratum["Mod_Mexico_Mayan"]
                    + mod_by_stratum["Mod_Mexico_Pima"] + mod_by_stratum["Mod_PuertoRico_PUR"] + mod_by_stratum["Mod_Brazil_Karitiana"]
                    + mod_by_stratum["Mod_Brazil_Surui"] + mod_by_stratum["Mod_Barbados_ACB"] + mod_by_stratum["Mod_USA_ASW"]
                    + mod_by_stratum["Mod_Nigeria_YRI"] + mod_by_stratum["Mod_Nigeria_ESN"] + mod_by_stratum["Mod_Gambia_GWD"]
                    + mod_by_stratum["Mod_SierraLeone_MSL"] + mod_by_stratum["Mod_Congo_Kongo"]))),
        # Corridor D2: post-1400 CE Oceania (Nebira/Eriama PNG 1430-1900, Vanuatu 150BP, Guam/Saipan 1400-1632, Fiji)
        ("D2_Oceania_Post1400CE", recent_ancients({"oceania_isea", "oceania_australia_ext", "pacific"}, 1400.0),
         sorted(set(mod_by_stratum["Mod_PNG_Papuan"] + mod_by_stratum["Mod_PNG_Nasioi"] + mod_by_stratum["Mod_Taiwan_Ami"]
                    + mod_by_stratum["Mod_Taiwan_Atayal"] + mod_by_stratum["Mod_Philippines_Igorot"] + mod_by_stratum["Mod_Brunei_Dusun"]
                    + mod_by_stratum["Mod_Australia_Indigenous"] + mod_by_stratum["Mod_NewZealand_Maori"]))),
    ]
    # Add cross-continental CEU negative control across ALL recent non-European burials
    all_recent_non_eur = sorted({aid for bname, aids, _ in blocks if not bname.startswith("CALIB_") for aid in aids})
    blocks.append(("CALIB_NEG_AllRecentNonEur_x_CEU", all_recent_non_eur, ceu_20))

    needed_mods = sorted({m for _, _, ms in blocks for m in ms if m in gid_to_2m_idx})
    needed_ancs = sorted({a for _, ans, _ in blocks for a in ans})
    log(f"Streaming {len(needed_mods)} moderns from 2M.geno.zst and unpacking {len(needed_ancs)} recent ancient burials...")
    mod_g = stream_aadr_uint8(args.aadr_geno, n_ind, n_snps, {gid_to_2m_idx[m]: m for m in needed_mods})
    # Also stream I11095.AG from 2M.geno.zst if not in panel.npz, else panel.npz
    anc_g = {}
    for a in needed_ancs:
        if a in panel_gid_to_row:
            anc_g[a] = lut[panel_packed[panel_gid_to_row[a]]].reshape(-1)[:n_snps].copy()
    missing_a = [a for a in needed_ancs if a not in anc_g and a in gid_to_2m_idx]
    if missing_a:
        anc_g.update(stream_aadr_uint8(args.aadr_geno, n_ind, n_snps, {gid_to_2m_idx[a]: a for a in missing_a}))

    summaries, all_hits = [], []
    for bname, aids, mids in blocks:
        aids_ok = [a for a in aids if a in anc_g]
        mids_ok = [m for m in mids if m in mod_g]
        if not aids_ok or not mids_ok:
            continue
        Ga = np.stack([anc_g[a] for a in aids_ok], axis=0)
        Gm = np.stack([mod_g[m] for m in mids_ok], axis=0)
        s, h = scan_block_zero_oh(bname, aids_ok, mids_ok, Ga, Gm, aux["chr"], aux["cm"], aux["bp"], aux["tv"], anc_profs, mod_meta, roh_map)
        summaries.append(s)
        all_hits.extend(h)

    write_tsv(args.out_dir / "module3b_exhaustive_oh_summary.tsv", summaries, list(summaries[0].keys()))
    if all_hits:
        write_tsv(args.out_dir / "module3b_exhaustive_oh_tracts.tsv", all_hits, list(all_hits[0].keys()))
    else:
        write_tsv(args.out_dir / "module3b_exhaustive_oh_tracts.tsv", [], ["block", "verdict", "ancient_id", "modern_id"])
    log("MODULE 3B COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
