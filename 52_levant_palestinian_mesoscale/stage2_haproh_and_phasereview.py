#!/usr/bin/env python3
"""Study 52 Stage 2C: Official imputation-free hapROH (Ringbauer et al. 2021) on the
9 Option-B ancient burials (using raw MQ>=30, BQ>=30 1240K pileup random-read calls
plus AADR 2M cross-check) and genetic_kinship.review_breakpoints / review_carriers
(phase_review) on any multi-carrier >= 6 cM ancIBD shared hubs.

Run `--mode haproh` under the hapsburg/hapROH environment and `--mode phasereview`
under the genetic_kinship environment. All paths passed via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import time

import numpy as np

TARGETS = [
    ("I11095", "I11095.AG", "Ottoman_Palestine_1550CE"),
    ("I11094", "I11094.AG", "Ottoman_Palestine_1550CE"),
    ("R3361", "R3361.SG", "Medieval_Syria_1222CE"),
    ("R3359", "R3359.SG", "Byzantine_Syria_741CE"),
    ("R12229", "R12229.SG", "Medieval_Lebanon"),
    ("R3473", "R3473.SG", "EarlyMed_Lebanon_671CE"),
    ("I20705", "I20705.AG", "Medieval_Yemen_Soqotra"),
    ("I20703", "I20703.AG", "Medieval_Yemen_Soqotra"),
    ("I6326", "I6326.AG", "Christian_Nubia_Kulubnarti"),
    ("syr013", "syr013.SG", "Umayyad_Syria_715CE"),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def decode_alleles(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    return np.char.upper(a.astype(str))


def write_packed_eigenstrat(base: Path, names: list[str], geno_mat: np.ndarray,
                            chrs: np.ndarray, cms: np.ndarray, bps: np.ndarray,
                            refs: np.ndarray, alts: np.ndarray) -> None:
    nind, nsnp = geno_mat.shape
    with base.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for nm in names:
            f.write(f"{nm}\tU\tStudy52\n")
    with base.with_suffix(".snp").open("w", encoding="utf-8") as f:
        for i in range(nsnp):
            f.write(f"rs_{int(chrs[i])}_{int(bps[i])}\t{int(chrs[i])}\t{float(cms[i]):.6f}\t{int(bps[i])}\t{refs[i]}\t{alts[i]}\n")
    rlen = max(48, int(np.ceil(nind * 2 / 8)))
    header = f"GENO    {nind} {nsnp} 0 0".encode("ascii")
    header = header + b"\x00" * (rlen - len(header))
    mt = geno_mat.T
    bits = np.zeros((nsnp, rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * nind:2] = (mt >> 1) & 1
    bits[:, 1:2 * nind:2] = mt & 1
    packed = np.packbits(bits, axis=1)
    with base.with_suffix(".geno").open("wb") as f:
        f.write(header)
        f.write(packed.tobytes())


def run_haproh(args: argparse.Namespace) -> None:
    import h5py
    import pandas as pd
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

    t0 = time.time()
    rng = np.random.default_rng(5202026)
    chrs_l, cms_l, bps_l, refs_l, alts_l = [], [], [], [], []
    pils = {sid: np.load(str(args.work / "pileups" / f"{sid}.npz")) for sid, _, _ in TARGETS}
    geno_blocks = {sid: [] for sid, _, _ in TARGETS}

    for ch in range(1, 23):
        with h5py.File(str(args.haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = decode_alleles(hf["variants/REF"][:])
            alt = decode_alleles(hf["variants/ALT"][:])
        n = len(pos)
        chrs_l.append(np.full(n, ch, dtype=np.int16))
        cms_l.append(vmap.astype(np.float64))
        bps_l.append(pos.astype(np.int32))
        refs_l.append(ref)
        alts_l.append(alt)
        for sid, _, _ in TARGETS:
            rc = pils[sid][f"rc_{ch}"].astype(np.int32)
            ac = pils[sid][f"ac_{ch}"].astype(np.int32)
            dp = rc + ac
            g = np.full(n, 3, dtype=np.uint8)
            ok = dp > 0
            # Deterministic seeded pseudo-haploid random-read draw (EIGENSTRAT 2=hom REF/A1, 0=hom ALT/A2)
            u = rng.random(int(ok.sum()))
            draw_ref = u < (rc[ok] / dp[ok])
            g[ok] = np.where(draw_ref, 2, 0).astype(np.uint8)
            geno_blocks[sid].append(g)

    chrs = np.concatenate(chrs_l)
    cms = np.concatenate(cms_l)
    bps = np.concatenate(bps_l)
    refs = np.concatenate(refs_l)
    alts = np.concatenate(alts_l)
    names = [gid for _, gid, _ in TARGETS]
    geno_mat = np.vstack([np.concatenate(geno_blocks[sid]) for sid, _, _ in TARGETS])

    es_base = args.work / "haproh_es10"
    write_packed_eigenstrat(es_base, names, geno_mat, chrs, cms, bps, refs, alts)
    log(f"[hapROH] Wrote raw-BAM 1240K EIGENSTRAT ({len(names)} x {geno_mat.shape[1]:,}) in {time.time()-t0:.1f}s.")

    roh_work = args.work / "haproh_official_out"
    roh_work.mkdir(parents=True, exist_ok=True)
    h5_prefix = str(args.haproh_ref / "chr")
    meta_path = str(args.haproh_ref / "meta_df_all.csv")

    summ_rows, seg_rows = [], []
    for k, (sid, gid, era) in enumerate(TARGETS):
        t1 = time.time()
        n_called = int((geno_mat[k] != 3).sum())
        csv_path = roh_work / f"{gid}_roh_full.csv"
        if not csv_path.exists():
            hapsb_ind(
                iid=gid, chs=range(1, 23), path_targets=str(es_base),
                h5_path1000g=h5_prefix, meta_path_ref=meta_path,
                folder_out=str(roh_work), prefix_out="",
                e_model="haploid", p_model="Eigenstrat",
                readcounts=False, delete=False, output=False, save=True,
                logfile=False, combine=True, processes=min(args.workers, 11),
            )
        df = pd.read_csv(csv_path) if csv_path.exists() else pd.DataFrame(columns=["Start", "End", "StartM", "EndM", "length", "lengthM", "iid", "ch", "StartPos", "EndPos"])
        lens = df["lengthM"].values.astype(float) * 100.0 if len(df) else np.array([], dtype=float)
        m4 = lens >= 4.0; m8 = lens >= 8.0; m12 = lens >= 12.0; m20 = lens >= 20.0
        row = dict(
            genetic_id=gid, era=era, n_1240k_raw_called=n_called,
            n_roh_ge4=int(m4.sum()), sum_roh_ge4_cm=round(float(lens[m4].sum()), 2) if m4.any() else 0.0,
            n_roh_ge8=int(m8.sum()), sum_roh_ge8_cm=round(float(lens[m8].sum()), 2) if m8.any() else 0.0,
            n_roh_ge12=int(m12.sum()), sum_roh_ge12_cm=round(float(lens[m12].sum()), 2) if m12.any() else 0.0,
            n_roh_ge20=int(m20.sum()), sum_roh_ge20_cm=round(float(lens[m20].sum()), 2) if m20.any() else 0.0,
            max_roh_cm=round(float(lens[m4].max()), 2) if m4.any() else 0.0,
            elapsed_s=round(time.time() - t1, 1),
        )
        summ_rows.append(row)
        log(f"  [hapROH {gid:10s}] called={n_called:,} sum>=4cM={row['sum_roh_ge4_cm']:6.1f} sum>=12cM={row['sum_roh_ge12_cm']:5.1f} sum>=20cM={row['sum_roh_ge20_cm']:5.1f} max={row['max_roh_cm']:5.1f} ({row['elapsed_s']}s)")
        s_col = "StartPosGRCh37" if "StartPosGRCh37" in df.columns else ("StartPos" if "StartPos" in df.columns else "Start")
        e_col = "EndPosGRCh37" if "EndPosGRCh37" in df.columns else ("EndPos" if "EndPos" in df.columns else "End")
        for _, r in df.iterrows():
            lcm = float(r["lengthM"]) * 100.0
            if lcm >= 4.0:
                seg_rows.append(dict(
                    genetic_id=gid, era=era, chrom=int(r["ch"]),
                    start_bp=int(r[s_col]), end_bp=int(r[e_col]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2),
                    end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(lcm, 2), n_snps=int(r["length"]),
                ))

    write_tsv(args.out / "stage2_official_haproh_summary.tsv", summ_rows, list(summ_rows[0].keys()))
    if seg_rows:
        write_tsv(args.out / "stage2_official_haproh_segments.tsv", seg_rows, list(seg_rows[0].keys()))
    log(f"[hapROH] Official hapROH complete in {(time.time()-t0)/60:.1f} min.")


def run_phasereview(args: argparse.Namespace) -> None:
    from genetic_kinship import review_breakpoints, review_carriers

    tracts_path = args.out / "stage2_ancibd_tracts_ge4cm.tsv"
    if not tracts_path.exists():
        log("[PhaseReview] No ancIBD tracts file found; exiting.")
        return
    anc_set = {gid for _, gid, _ in TARGETS}
    anc_sid = {gid: sid for sid, gid, _ in TARGETS}
    # Find any high-coverage ancient genome (excl. low-cov I11094.AG) that shares >= 6 cM
    # (passing 220 SNPs/cM) overlapping intervals with >=2 distinct modern partners.
    by_anc_ch = defaultdict(list)
    with tracts_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["passes_snp_cm_220"]) != 1 or float(r["len_cm"]) < 6.0:
                continue
            a, b = r["iid1"], r["iid2"]
            if a in anc_set and a != "I11094.AG" and b not in anc_set:
                by_anc_ch[(a, int(r["ch"]))].append((b, float(r["StartM"]) * 100.0, float(r["EndM"]) * 100.0, int(r["StartBP"]), int(r["EndBP"]), float(r["len_cm"])))
            elif b in anc_set and b != "I11094.AG" and a not in anc_set:
                by_anc_ch[(b, int(r["ch"]))].append((a, float(r["StartM"]) * 100.0, float(r["EndM"]) * 100.0, int(r["StartBP"]), int(r["EndBP"]), float(r["len_cm"])))

    hubs = []
    for (anc_id, ch), segs in sorted(by_anc_ch.items()):
        segs.sort(key=lambda x: -x[5])
        for i in range(len(segs)):
            p1, s1, e1, sb1, eb1, l1 = segs[i]
            ov_partners = [(p1, s1, e1, sb1, eb1, l1)]
            for j in range(i + 1, len(segs)):
                p2, s2, e2, sb2, eb2, l2 = segs[j]
                if p2 == p1:
                    continue
                if min(e1, e2) - max(s1, s2) >= 3.0:
                    ov_partners.append((p2, s2, e2, sb2, eb2, l2))
            if len(ov_partners) >= 2:
                hubs.append((anc_id, ch, ov_partners[:3]))
                break

    out_rows = []
    if not hubs:
        log("[PhaseReview] Zero multi-partner (>=2 partners overlapping >=3 cM) >=6 cM ancient hubs to review.")
        write_tsv(args.out / "stage2_phase_review.tsv", [],
                  ["focal_id", "chrom", "partners", "window_cm", "core_cm", "bp_review_rows", "carrier_review_rows", "full_review_summary"])
        return

    # Load 1240K site map from haproh_es9.snp (exact 1:1 grid with modern_chr{ch}.npz & checkpoints/{sid}.npz)
    snp_path = args.work / "haproh_es10.snp"
    site_by_ch = defaultdict(lambda: ([], [], []))  # cm, bp, tv
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            ch_i = int(p[1])
            cm_v = float(p[2]) * 100.0
            bp_v = int(p[3])
            tv_v = (p[4] + p[5]) not in ("AG", "GA", "CT", "TC")
            site_by_ch[ch_i][0].append(cm_v)
            site_by_ch[ch_i][1].append(bp_v)
            site_by_ch[ch_i][2].append(tv_v)

    rng = np.random.default_rng(42)
    mod_cache = {}
    anc_cache = {}
    for anc_id, ch, plist in hubs:
        partners = [x[0] for x in plist]
        lo_cm = min(x[1] for x in plist)
        hi_cm = max(x[2] for x in plist)
        core_lo = max(x[1] for x in plist[:2])
        core_hi = min(x[2] for x in plist[:2])
        if ch not in mod_cache:
            mod_cache[ch] = np.load(str(args.work / "modern_ckpts" / f"modern_chr{ch}.npz"), allow_pickle=True)
        mc = mod_cache[ch]
        gids = [str(x) for x in mc["gids"]]
        smap = {g: idx for idx, g in enumerate(gids)}
        m_gt = mc["gt"]  # (n_sites, 161, 2)
        n_sites = m_gt.shape[0]
        ones = m_gt.sum(axis=(1, 2), dtype=np.int32)
        zeros = np.int32(m_gt.shape[1] * 2) - ones

        sid = anc_sid[anc_id]
        if sid not in anc_cache:
            anc_cache[sid] = np.load(str(args.work / "pileups" / f"{sid}.npz"))
        # Imputation-free random-allele call for the ancient focal genome + unbiased random haplotype draw for each modern .DG partner
        p_npz = anc_cache[sid]
        anc_ref = p_npz[f"rc_{ch}"]
        anc_alt = p_npz[f"ac_{ch}"]
        tot = anc_ref.astype(np.int32) + anc_alt.astype(np.int32)
        anc_call = np.full(n_sites, 2, dtype=np.int8)
        cov_m = tot > 0
        if cov_m.any():
            u = rng.random(int(cov_m.sum()))
            alt_p = anc_alt[cov_m] / tot[cov_m]
            anc_call[cov_m] = (u < alt_p).astype(np.int8)

        calls = np.full((n_sites, 1 + len(partners)), 2, dtype=np.int8)
        calls[:, 0] = anc_call
        for ci, pid in enumerate(partners, start=1):
            pidx = smap[pid]
            pick = rng.integers(0, 2, size=n_sites)
            calls[:, ci] = m_gt[np.arange(n_sites), pidx, pick].astype(np.int8)

        cm_arr = np.asarray(site_by_ch[ch][0], dtype=np.float64)
        bp_arr = np.asarray(site_by_ch[ch][1], dtype=np.int64)
        tv_arr = np.asarray(site_by_ch[ch][2], dtype=bool)
        assert len(cm_arr) == n_sites, f"chr{ch} site mismatch: {len(cm_arr)} vs {n_sites}"
        keep = np.ones(n_sites, dtype=bool)
        keep[1:] = (bp_arr[1:] > bp_arr[:-1]) & (cm_arr[1:] >= cm_arr[:-1])
        data = dict(
            chrom=np.full(int(keep.sum()), ch, dtype=np.int16),
            cm=cm_arr[keep], bp=bp_arr[keep], ones=ones[keep], zeros=zeros[keep],
            calls=calls[keep], tv=tv_arr[keep],
        )
        try:
            rb = review_breakpoints(data, (ch, max(0.0, lo_cm - 2.0), hi_cm + 2.0))
            rc = review_carriers(data, (ch, core_lo, core_hi)) if core_hi > core_lo + 1.0 else {"carriers": ([], [])}
            rev_rows = rb["review"][0]
            car_rows = rc["carriers"][0]
            full_rows = [r for r in rev_rows if r.get("selection") == "full" and not r.get("error")]
            summary_bits = []
            for r in full_rows:
                cols_s = r.get("columns", "?")
                st = r.get("status", "?")
                po = r.get("parental_origin", "?")
                ld = r.get("lead", "")
                tvm = r.get("tv_margin", "")
                summary_bits.append(f"{cols_s}:{st}/{po}(lead={ld},tv_m={tvm})")
            car_full = [r for r in car_rows if r.get("selection") == "full" and not r.get("error")]
            car_st = defaultdict(int)
            for r in car_full:
                car_st[str(r.get("status", ""))] += 1
            car_summary = ",".join(f"{k}={v}" for k, v in sorted(car_st.items())) if car_st else "none"
            summary_str = "; ".join(summary_bits) if summary_bits else "no_full_rows"
            out_rows.append(dict(
                focal_id=anc_id, chrom=ch, partners=",".join(partners),
                window_cm=f"{lo_cm:.1f}-{hi_cm:.1f}",
                core_cm=f"{core_lo:.1f}-{core_hi:.1f}",
                bp_review_rows=len(rev_rows), carrier_review_rows=len(car_rows),
                carrier_full_status=car_summary,
                full_review_summary=summary_str,
            ))
            log(f"  [PhaseReview] {anc_id} chr{ch}:{lo_cm:.1f}-{hi_cm:.1f}cM ({','.join(partners)}): {summary_str} | car={car_summary}")
        except Exception as exc:
            out_rows.append(dict(
                focal_id=anc_id, chrom=ch, partners=",".join(partners),
                window_cm=f"{lo_cm:.1f}-{hi_cm:.1f}",
                core_cm=f"{core_lo:.1f}-{core_hi:.1f}",
                bp_review_rows=0, carrier_review_rows=0,
                carrier_full_status="err", full_review_summary=f"err:{exc}",
            ))
            log(f"  [PhaseReview] {anc_id} chr{ch} ERR: {exc}")
    write_tsv(args.out / "stage2_phase_review.tsv", out_rows,
              ["focal_id", "chrom", "partners", "window_cm", "core_cm", "bp_review_rows", "carrier_review_rows", "carrier_full_status", "full_review_summary"])
    log(f"[PhaseReview] Reviewed {len(out_rows)} multi-partner hubs.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["haproh", "phasereview"], required=True)
    ap.add_argument("--haproh-ref", type=Path, default=None)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=11)
    args = ap.parse_args()
    if args.mode == "haproh":
        run_haproh(args)
    else:
        run_phasereview(args)


if __name__ == "__main__":
    main()
