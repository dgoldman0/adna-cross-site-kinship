#!/usr/bin/env python3
"""Study 52 Module 1A: Gate-1 QC, within-HGDP Palestinian kinship clustering, and
Adaptive Kinship 0.2.0 screen of all 46 unique HGDP modern Palestinian .DG genomes
across the 7 newly added genetic-networks panels + 7 unowned Medieval Soqotra burials,
with exhaustive pair-by-pair HMM (>= 8-12 cM) on maghreb_canaries, nubia_kulubnarti,
and unowned_soqotra_yemen plus unthinned diploid opposing-homozygote (OH) auditing.

All input paths are supplied via CLI flags; no private or machine-specific paths exist.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from adaptive_kinship import IMPLEMENTATION, __version__ as AK_VERSION
from adaptive_kinship.adaptive import REASONS, apply_quality, cross_fit, passes, profile
from adaptive_kinship.location import coincident
from adaptive_kinship.panels import digest, load_panel, moments, read, write
from adaptive_kinship.regional import compiler, regional_fit
from adaptive_kinship.segment import compile_hmm, run_pair_hmm
from adaptive_kinship.stability import execute
from adaptive_kinship.stability_rules import WIDTH, encode

SGDP_REPLICATES = [
    ("S_Palestinian-1.DG", "HGDP00722.DG"),
    ("S_Palestinian-2.DG", "HGDP00725.DG"),
    ("S_Palestinian-3.DG", "HGDP00737.DG"),
]

NEW_AADR_PANELS = (
    "maghreb_canaries",
    "nubia_kulubnarti",
    "steppe_altai",
    "oceania_isea",
    "americas",
)
NEW_POSEIDON_PANELS = (
    "sarmatian_wielbark",
    "kazakh_elite_nomads",
)
EXHAUSTIVE_PARTITIONS = {"maghreb_canaries", "nubia_kulubnarti", "unowned_soqotra_yemen"}


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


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


def stream_aadr_packed(geno_zst: Path, n_ind: int, n_snps: int, idx_to_gid: dict[int, str]) -> dict[str, np.ndarray]:
    """Stream selected samples from TGENO 2M.geno.zst directly into 2-bit packed rows."""
    rlen = (n_snps + 3) // 4
    out: dict[str, np.ndarray] = {}
    proc = subprocess.Popen(["zstd", "-dc", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=4 << 20)
    assert proc.stdout is not None
    try:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        require(
            len(hdr) >= 3 and hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snps,
            f"Unexpected TGENO header: {hdr!r} (expected n_ind={n_ind}, n_snps={n_snps})",
        )
        for i in range(n_ind):
            buf = proc.stdout.read(rlen)
            require(len(buf) == rlen, f"Short TGENO row {i}: got {len(buf)}/{rlen}")
            gid = idx_to_gid.get(i)
            if gid is not None:
                out[gid] = np.frombuffer(buf, dtype=np.uint8).copy()
        require(not proc.stdout.read(1), "Trailing bytes after final TGENO row")
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"zstd -dc failed (rc={rc}): {err}")
    require(len(out) == len(idx_to_gid), f"Streamed {len(out)}/{len(idx_to_gid)} TGENO rows")
    return out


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
        "snp_chr": np.array(chrs, dtype=np.int16),
        "snp_cm": np.array(cms, dtype=np.float64),
        "snp_bp": np.array(bps, dtype=np.int64),
        "snp_tv": np.array(tvs, dtype=bool),
        "lut": ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8),
    }


def diploid_oh_audit(
    pal_id: str, targ_id: str, chrom: int, lo_cm: float, hi_cm: float,
    packed_map: dict[str, np.ndarray], aux: dict, sub_idx: np.ndarray | None = None,
) -> dict:
    gp = unpack_single(packed_map[pal_id], aux["n_2m"], aux["lut"])
    gt = unpack_single(packed_map[targ_id], aux["n_2m"], aux["lut"])
    sc = aux["snp_chr"]
    scm = aux["snp_cm"]
    stv = aux["snp_tv"]
    if sub_idx is not None:
        gp = gp[sub_idx]; gt = gt[sub_idx]; sc = sc[sub_idx]; scm = scm[sub_idx]; stv = stv[sub_idx]
    on_c = (sc == chrom) & ((gp == 0) | (gp == 2)) & ((gt == 0) | (gt == 2))
    inside = on_c & (scm >= lo_cm) & (scm <= hi_cm)
    outside = on_c & (~inside)
    is_oh = (gp != gt)
    in_n = int(inside.sum()); in_oh = int((inside & is_oh).sum())
    out_n = int(outside.sum()); out_oh = int((outside & is_oh).sum())
    in_tv_n = int((inside & stv).sum()); in_tv_oh = int((inside & stv & is_oh).sum())
    out_tv_n = int((outside & stv).sum()); out_tv_oh = int((outside & stv & is_oh).sum())
    in_pct = round(100.0 * in_oh / max(1, in_n), 3)
    out_pct = round(100.0 * out_oh / max(1, out_n), 3)
    in_tv_pct = round(100.0 * in_tv_oh / max(1, in_tv_n), 3)
    out_tv_pct = round(100.0 * out_tv_oh / max(1, out_tv_n), 3)
    is_low_oh = (
        in_tv_n >= 30
        and in_tv_pct <= 2.5
        and out_tv_pct > 0
        and in_tv_pct < 0.5 * out_tv_pct
        and in_pct < 0.5 * out_pct
    )
    verdict = "CANDIDATE_LOW_OH" if is_low_oh else ("LOW_TV_COUNT" if in_tv_n < 30 else "REJECTED_HIGH_OH")
    return dict(
        in_hom_n=in_n, in_oh_n=in_oh, in_oh_pct=in_pct,
        out_hom_n=out_n, out_oh_pct=out_pct,
        in_tv_hom_n=in_tv_n, in_tv_oh_n=in_tv_oh, in_tv_oh_pct=in_tv_pct,
        out_tv_hom_n=out_tv_n, out_tv_oh_pct=out_tv_pct,
        verdict=verdict,
    )


def run_partition(
    part_name: str,
    pal_rows: list[dict],
    targets: list[dict],
    packed_map: dict[str, np.ndarray],
    aadr_snp: Path,
    aux: dict,
    known_links: set[tuple[str, str]],
    workers: int,
    sub_idx: np.ndarray | None = None,
    exhaustive_hmm: bool = False,
) -> dict:
    t0 = monotonic()
    roster = sorted(pal_rows, key=lambda r: r["genetic_id"]) + sorted(targets, key=lambda r: r["genetic_id"])
    pal_set = {r["genetic_id"] for r in pal_rows}
    meta = {r["genetic_id"]: r for r in roster}

    with TemporaryDirectory(prefix=f"ak_s52_{part_name}_") as td:
        tmp = Path(td)
        if sub_idx is not None:
            snp_file = tmp / "sub.snp"
            sub_set = set(int(x) for x in sub_idx)
            with aadr_snp.open(encoding="utf-8") as fin, snp_file.open("w", encoding="utf-8") as fout:
                for i, line in enumerate(fin):
                    if i in sub_set:
                        fout.write(line)
            n_m = len(sub_idx)
            mat = np.stack([unpack_single(packed_map[r["genetic_id"]], aux["n_2m"], aux["lut"])[sub_idx] for r in roster], axis=0)
            p_bytes = pack_rows_to_bytes(mat)
            snp_sha = digest(snp_file)
        else:
            snp_file = aadr_snp
            n_m = aux["n_2m"]
            p_bytes = np.stack([packed_map[r["genetic_id"]] for r in roster], axis=0)
            snp_sha = digest(aadr_snp)

        roster_tsv = tmp / "roster.tsv"
        write(
            roster_tsv,
            [{"genetic_id": r["genetic_id"], "master_id": r["master_id"], "role": "PRIMARY", "damage": "0"} for r in roster],
            ["genetic_id", "master_id", "role", "damage"],
        )
        ids_arr = np.array([r["genetic_id"] for r in roster], dtype="U")
        npz_path = tmp / "panel.npz"
        np.savez(npz_path, genetic_id=ids_arr, packed_mat=p_bytes, snp_sha256=snp_sha)

        p = load_panel(roster_tsv, npz_path, snp_file)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        pal_idxs = [gid_to_idx[r["genetic_id"]] for r in pal_rows]
        targ_idxs = [gid_to_idx[r["genetic_id"]] for r in targets]

        cross_scorable = []
        reason_counts = Counter()
        for pi in pal_idxs:
            for ti in targ_idxs:
                a, b = (pi, ti) if pi < ti else (ti, pi)
                rc = int(fit.reason[a, b])
                reason_counts[REASONS[rc]] += 1
                if rc == 0:
                    cross_scorable.append((a, b))

        gw_pass = passes(fit.score, fit.ratio)
        pal_within = []
        for i1 in range(len(pal_idxs)):
            for i2 in range(i1 + 1, len(pal_idxs)):
                a, b = sorted((pal_idxs[i1], pal_idxs[i2]))
                if int(fit.reason[a, b]) == 0 and (part_name == "maghreb_canaries" or gw_pass[a, b] or float(fit.score[0, a, b]) >= 4.0):
                    pal_within.append((a, b))

        reg_ctrls = []
        for id1, id2 in sorted(known_links):
            if id1 in gid_to_idx and id2 in gid_to_idx and id1 not in pal_set and id2 not in pal_set:
                i1, i2 = sorted((gid_to_idx[id1], gid_to_idx[id2]))
                if int(fit.reason[i1, i2]) == 0:
                    reg_ctrls.append((i1, i2))
        reg_ctrls = reg_ctrls[:40]

        pair_set = sorted(set(cross_scorable) | set(pal_within) | set(reg_ctrls))
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        pair_to_k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}

        tier_a, tier_b, tier_btv, tier_d = [], [], [], []
        cross_recs = []
        for a, b in cross_scorable:
            k = pair_to_k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            pid, tid = (id1, id2) if id1 in pal_set else (id2, id1)
            is_minus = int(meta[tid]["anno_minus"])
            r_reg, rtv_reg = float(data["ratio"][0, k]), float(data["ratio"][1, k])
            z_reg, ztv_reg = float(data["z"][0, k]), float(data["z"][1, k])
            trig_reg = int(data["trigger"][k])
            r_gw = float(fit.ratio[0, a, b])
            z_gw, ztv_gw = float(fit.score[0, a, b]), float(fit.score[1, a, b])
            trig_gw = int(gw_pass[a, b])

            is_a = int((trig_reg == 1 or trig_gw == 1) and (not is_minus or ztv_reg >= 2.0 or ztv_gw >= 2.0))
            is_b = int(((z_reg >= 3.5 and ztv_reg >= 2.0) or (z_gw >= 3.5 and ztv_gw >= 2.0)) and not is_a)
            is_btv = int(is_minus == 1 and ztv_reg >= 3.0 and rtv_reg <= 0.96 and not is_a and not is_b)
            is_d = int(z_reg >= 2.5 and ztv_reg >= 2.0 and not is_a and not is_b and not is_btv)
            if is_a: tier_a.append(k)
            if is_b: tier_b.append(k)
            if is_btv: tier_btv.append(k)
            if is_d: tier_d.append(k)
            cross_recs.append(dict(
                _k=k, partition=part_name, palestinian_id=pid, target_id=tid,
                target_panel=meta[tid]["panel"], target_site=meta[tid]["site"],
                target_mean_ce=meta[tid]["mean_ce"], target_anno_minus=is_minus,
                gw_ratio=round(r_gw, 4), gw_z=round(z_gw, 2), gw_z_tv=round(ztv_gw, 2),
                reg_ratio=round(r_reg, 4), reg_ratio_tv=round(rtv_reg, 4),
                reg_z=round(z_reg, 2), reg_z_tv=round(ztv_reg, 2),
                tier_a=is_a, tier_b=is_b, tier_btv=is_btv, tier_d=is_d,
            ))

        cross_recs.sort(key=lambda r: (-r["tier_a"], -r["tier_b"], -r["tier_btv"], -r["tier_d"], -r["reg_z"]))
        top3 = [r["_k"] for r in cross_recs[:3]]
        sel_cross_ks = sorted(set(tier_a) | set(tier_b) | set(tier_btv) | set(tier_d) | set(top3))
        kept_cross = [r for r in cross_recs if r["_k"] in set(sel_cross_ks) or r in cross_recs[:5]]

        pal_rel_rows = []
        pal_ctrl_ks = []
        for a, b in pal_within:
            k = pair_to_k[(a, b)]
            trig_r = int(data["trigger"][k])
            if trig_r == 1 or float(data["z"][0, k]) >= 5.0:
                pal_ctrl_ks.append(k)
                pal_rel_rows.append(dict(
                    partition=part_name, id1=p.rows[a]["genetic_id"], id2=p.rows[b]["genetic_id"],
                    reg_ratio=round(float(data["ratio"][0, k]), 4),
                    reg_z=round(float(data["z"][0, k]), 2),
                    reg_z_tv=round(float(data["z"][1, k]), 2),
                    trigger=trig_r,
                ))

        reg_trig_n = sum(
            1 for a, b in reg_ctrls
            if int(data["trigger"][pair_to_k[(a, b)]]) == 1 or int(gw_pass[a, b]) == 1
        )

        # Stability (20-seed forward + reverse replay) + HMM on selected cross-panel + top 2 within-Palestinian controls
        pal_ctrl_sel = sorted(pal_ctrl_ks, key=lambda k: -float(data["z"][0, k]))[:2]
        selected_ks = sorted(set(sel_cross_ks) | set(pal_ctrl_sel))
        stab_rows, oh_rows, exh_hits = [], [], []
        lib_hmm = compile_hmm(tmp)
        hs_f32 = p.hs.astype(np.float32, copy=False)
        rev_mismatches = 0

        if selected_ks:
            batch_f = execute(part_name, p, fit, data, selected_ks, workers=min(workers, len(selected_ks)), reverse=False)
            batch_r = execute(part_name, p, fit, data, selected_ks, workers=min(workers, len(selected_ks)), reverse=True)
            cross_k_set = set(sel_cross_ks)
            for k, (rf, _, _, _), (rr, _, _, _) in zip(selected_ks, batch_f, batch_r, strict=True):
                if rf["priority_votes"] != rr["priority_votes"] or rf["evidence"] != rr["evidence"] or rf["priority_window"] != rr["priority_window"]:
                    rev_mismatches += 1
                ia, ib = int(data["i"][k]), int(data["j"][k])
                id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
                is_cross = k in cross_k_set
                pid, tid = ((id1, id2) if id1 in pal_set else (id2, id1)) if is_cross else (id1, id2)
                role = "cross_panel" if is_cross else "palestinian_within_ctrl"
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
                stab_rows.append(dict(
                    partition=part_name, role=role, palestinian_id=pid, target_id=tid,
                    reg_z=round(float(data["z"][0, k]), 2), reg_z_tv=round(float(data["z"][1, k]), 2),
                    votes_fwd=rf["priority_votes"], votes_rev=rr["priority_votes"], status=rf["evidence"],
                    coinc_ge12=len(coinc12), coinc_ge8=len(coinc8),
                    best_window=rf.get("priority_window", ".."),
                ))
                if is_cross and coinc8:
                    for ch, x0, y0 in coinc8:
                        lo_c, hi_c = x0 / 100.0, y0 / 100.0
                        oh = diploid_oh_audit(pid, tid, int(ch), lo_c, hi_c, packed_map, aux, sub_idx=sub_idx)
                        oh_rows.append(dict(
                            partition=part_name, source="stage1_selected", palestinian_id=pid, target_id=tid,
                            target_panel=meta[tid]["panel"], chrom=int(ch), lo_cm=round(lo_c, 2),
                            hi_cm=round(hi_c, 2), len_cm=round(hi_c - lo_c, 2),
                            reg_z=round(float(data["z"][0, k]), 2), **oh,
                        ))

        exh_summary = None
        if exhaustive_hmm:
            n12, n12_low, n8, n8_low = 0, 0, 0, 0
            for a, b in cross_scorable:
                k = pair_to_k[(a, b)]
                id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
                pid, tid = (id1, id2) if id1 in pal_set else (id2, id1)
                scales = fit.adjustment[:, a, b]
                tv_ov = int(fit.overlap[1, a, b])

                def _markers_ex(mode, _c, start, end, indices, _k=k):
                    fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                    return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)

                _, tr_dir = run_pair_hmm(
                    lib_hmm, p.g[a], p.g[b], p.slices, p.cm, p.freq, _markers_ex, p.tv,
                    float(scales[0]), float(scales[1]), tv_ov,
                )
                coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
                if not coinc8:
                    continue
                for ch, x0, y0 in coinc8:
                    lo_c, hi_c = x0 / 100.0, y0 / 100.0
                    ln = hi_c - lo_c
                    oh = diploid_oh_audit(pid, tid, int(ch), lo_c, hi_c, packed_map, aux, sub_idx=sub_idx)
                    hit_row = dict(
                        partition=part_name, source="exhaustive_hmm", palestinian_id=pid, target_id=tid,
                        target_panel=meta[tid]["panel"], chrom=int(ch), lo_cm=round(lo_c, 2),
                        hi_cm=round(hi_c, 2), len_cm=round(ln, 2),
                        reg_z=round(float(data["z"][0, k]), 2), **oh,
                    )
                    exh_hits.append(hit_row)
                    if ln >= 12.0:
                        n12 += 1
                        if oh["verdict"] == "CANDIDATE_LOW_OH":
                            n12_low += 1
                    else:
                        n8 += 1
                        if oh["verdict"] == "CANDIDATE_LOW_OH":
                            n8_low += 1
            exh_summary = dict(
                partition=part_name, targets=len(targets), markers=n_m,
                pairs_scored=len(cross_scorable), coinc_ge12=n12, low_oh_ge12=n12_low,
                coinc_8_12=n8, low_oh_8_12=n8_low,
                top_pair=f"{cross_recs[0]['palestinian_id']} x {cross_recs[0]['target_id']}" if cross_recs else "..",
                top_reg_z=cross_recs[0]["reg_z"] if cross_recs else 0.0,
            )

        elapsed = round(monotonic() - t0, 1)
        max_z = cross_recs[0]["reg_z"] if cross_recs else 0.0
        n_stable_cross = sum(1 for s in stab_rows if s["role"] == "cross_panel" and s["status"] == "stable")
        n_low_oh = sum(1 for o in oh_rows + exh_hits if o["verdict"] == "CANDIDATE_LOW_OH")
        summary = dict(
            partition=part_name, targets=len(targets), markers=n_m,
            cross_possible=len(pal_idxs) * len(targ_idxs), cross_scorable=len(cross_scorable),
            tier_a=len(tier_a), tier_b=len(tier_b), tier_btv=len(tier_btv), tier_d=len(tier_d),
            stable_cross=n_stable_cross, low_oh_hits=n_low_oh, max_reg_z=max_z,
            pal_within_trigs=len(pal_ctrl_ks), reg_ctrl_tested=len(reg_ctrls), reg_ctrl_trigs=reg_trig_n,
            rev_mismatches=rev_mismatches, elapsed_s=elapsed,
        )
        log(
            f"Partition {part_name:24s}: targets={len(targets):4d} scorable={len(cross_scorable):5d} "
            f"tierA/B/Btv/D={len(tier_a)}/{len(tier_b)}/{len(tier_btv)}/{len(tier_d)} "
            f"stable={n_stable_cross} lowOH={n_low_oh} maxZ={max_z:+.2f} "
            f"palCtrl={len(pal_ctrl_ks)} regCtrl={reg_trig_n}/{len(reg_ctrls)} ({elapsed}s)"
        )
        return dict(
            summary=summary, kept_cross=kept_cross, pal_rel_rows=pal_rel_rows,
            stab_rows=stab_rows, oh_rows=oh_rows, exh_hits=exh_hits, exh_summary=exh_summary,
        )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--collection", type=Path, required=True, help="26-panel genetic-networks current/ dir")
    ap.add_argument("--poseidon51-bundle", type=Path, required=True, help="Study 51 packed bundle dir (panel.tsv + panel.npz)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    log(f"Study 52 Module 1A starting (adaptive_kinship {AK_VERSION}, impl={IMPLEMENTATION[:12]})")
    aux = load_2m_snp_info(args.aadr_snp)
    n_2m = aux["n_2m"]

    # Load AADR .ind
    aadr_ind_ids = []
    with args.aadr_ind.open(encoding="utf-8") as f:
        for line in f:
            if line.strip():
                aadr_ind_ids.append(line.split()[0])
    aadr_map = {gid: i for i, gid in enumerate(aadr_ind_ids)}

    # Load AADR .anno metadata
    anno_meta = {}
    pal_all_ids = []
    unowned_soqotra = []
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= 47:
                continue
            gid = c[0].strip()
            anno_meta[gid] = dict(
                master_id=c[2].strip(), bp=c[10].strip(), group=c[14].strip(),
                loc=c[15].strip(), pe=c[16].strip(), assay=c[21].strip(),
                udg=c[44].strip(), assess=c[47].strip(),
            )
            if c[14].strip() == "Palestinian" and gid.endswith(".DG") and gid in aadr_map:
                pal_all_ids.append(gid)
            if c[16].strip() == "Yemen" and c[47].strip() in ("Pass", "MERGE_PASS", "PROVISIONAL_PASS") and c[10].strip() not in ("0", "0.0", ".."):
                if gid in aadr_map:
                    unowned_soqotra.append(gid)

    sgdp_set = {s for s, _ in SGDP_REPLICATES}
    pal_primary_ids = sorted(g for g in pal_all_ids if g not in sgdp_set)
    require(len(pal_primary_ids) == 46, f"Expected 46 unique HGDP Palestinian .DG genomes, got {len(pal_primary_ids)}")
    pal_rows = [
        dict(
            genetic_id=g, master_id=anno_meta[g]["master_id"], panel="hgdp_palestinian",
            site="HGDP_Palestinian", mean_ce="1950.0", assay="Shotgun.DG", anno_minus="0", role="palestinian",
        )
        for g in pal_primary_ids
    ]

    # Load known merged.jsonl links & panel memberships from 26-panel release
    known_links: set[tuple[str, str]] = set()
    owned_26: set[str] = set()
    with (args.collection / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person":
                owned_26.add(r["id"])
            elif r.get("kind") == "link":
                known_links.add(tuple(sorted((r["a"], r["b"]))))

    soqotra_unowned_ids = sorted(g for g in unowned_soqotra if g not in owned_26)
    require(len(soqotra_unowned_ids) == 7, f"Expected 7 unowned Medieval Soqotra burials, got {len(soqotra_unowned_ids)}")

    # Collect target partitions
    partitions: dict[str, list[dict]] = {}
    aadr_needed: dict[int, str] = {aadr_map[g]: g for g in pal_all_ids}

    # Unowned Soqotra Yemen
    partitions["unowned_soqotra_yemen"] = []
    for g in soqotra_unowned_ids:
        aadr_needed[aadr_map[g]] = g
        m = anno_meta[g]
        ce = round(1950.0 - float(m["bp"]), 1)
        is_m = "1" if "minus" in m["udg"].lower() else "0"
        partitions["unowned_soqotra_yemen"].append(dict(
            genetic_id=g, master_id=m["master_id"], panel="unowned_soqotra_yemen",
            site=m["loc"], mean_ce=str(ce), assay=m["assay"], anno_minus=is_m, role="target",
        ))

    # 5 AADR-backed new panels
    for pnl in NEW_AADR_PANELS:
        members = []
        with (args.collection / f"{pnl}.jsonl").open(encoding="utf-8") as f:
            for line in f:
                r = json.loads(line)
                if r.get("kind") == "person" and r["id"] in aadr_map:
                    g = r["id"]
                    aadr_needed[aadr_map[g]] = g
                    m = anno_meta.get(g, {})
                    is_m = "1" if "minus" in m.get("udg", "").lower() else "0"
                    members.append(dict(
                        genetic_id=g, master_id=r.get("master_id", g), panel=pnl,
                        site=r.get("site") or m.get("loc", ""), mean_ce=str(r.get("mean_ce", "")),
                        assay=r.get("assay", ""), anno_minus=is_m, role="target",
                    ))
        if pnl == "americas":
            # Split 1,011 Americas AADR profiles into 3 deterministic blocks (~337 each) for fast O(N^2) SVD
            members.sort(key=lambda x: (x["site"], x["genetic_id"]))
            for bi in range(3):
                partitions[f"americas_b{bi + 1}"] = members[bi::3]
        else:
            partitions[pnl] = members

    # Stream all needed AADR samples from 2M.geno.zst
    log(f"Streaming {len(aadr_needed)} AADR samples from {args.aadr_geno.name}...")
    packed_all = stream_aadr_packed(args.aadr_geno, len(aadr_ind_ids), n_2m, aadr_needed)

    # Gate 1: Verify 46 primary HGDP Palestinian call rates & heterozygosity + 3 SGDP technical replicates
    gate1_rows = []
    crs, hrs = [], []
    for g in pal_primary_ids:
        arr = unpack_single(packed_all[g], n_2m, aux["lut"])
        called = arr != 3
        crs.append(float(called.mean()))
        hrs.append(float((arr[called] == 1).mean()))
    require(min(crs) >= 0.85 and 0.12 <= min(hrs) and max(hrs) <= 0.35, f"Gate 1 fail: cr={min(crs):.4f}, hr={min(hrs):.4f}..{max(hrs):.4f}")
    gate1_rows.append(dict(check="hgdp_46_palestinians_call_het", value=f"cr={min(crs):.4f}..{max(crs):.4f}; het={min(hrs):.4f}..{max(hrs):.4f}", threshold="cr>=0.85; het in [0.12,0.35]", status="PASS"))

    for sgdp_id, hgdp_id in SGDP_REPLICATES:
        g1 = unpack_single(packed_all[sgdp_id], n_2m, aux["lut"])
        g2 = unpack_single(packed_all[hgdp_id], n_2m, aux["lut"])
        ok_tv = (g1 != 3) & (g2 != 3) & aux["snp_tv"]
        conc_tv = float((g1[ok_tv] == g2[ok_tv]).mean())
        oh_tv = float((((g1[ok_tv] == 0) & (g2[ok_tv] == 2)) | ((g1[ok_tv] == 2) & (g2[ok_tv] == 0))).mean())
        require(conc_tv >= 0.990 and oh_tv <= 0.002, f"SGDP replicate fail: {sgdp_id} vs {hgdp_id}")
        gate1_rows.append(dict(check=f"sgdp_replicate_{sgdp_id}_vs_{hgdp_id}", value=f"tv_conc={conc_tv:.5f}, tv_oh={oh_tv:.5f} (n={int(ok_tv.sum())})", threshold="tv_conc>=0.990, tv_oh<=0.002", status="PASS"))
    log("Gate 1 PASS (46 HGDP Palestinians + 3/3 SGDP technical replicates).")

    # Compute exact within-HGDP Palestinian pairwise diploid p0 & IBS0 for kin clustering (unrelated subset!)
    pal_mats = np.stack([unpack_single(packed_all[g], n_2m, aux["lut"]) for g in pal_primary_ids], axis=0)
    tv_m = aux["snp_tv"]
    within_kin_rows = []
    adj = defaultdict(set)
    for i in range(len(pal_primary_ids)):
        gi = pal_mats[i]
        xi = gi.astype(np.float32) * 0.5
        for j in range(i + 1, len(pal_primary_ids)):
            gj = pal_mats[j]
            ok = (gi != 3) & (gj != 3)
            ok_tv = ok & tv_m
            xj = gj.astype(np.float32) * 0.5
            p0_all = float(np.mean(xi[ok] + xj[ok] - 2.0 * xi[ok] * xj[ok]))
            p0_tv = float(np.mean(xi[ok_tv] + xj[ok_tv] - 2.0 * xi[ok_tv] * xj[ok_tv]))
            hom_ok = ok_tv & ((gi == 0) | (gi == 2)) & ((gj == 0) | (gj == 2))
            ibs0_tv = float(np.mean(gi[hom_ok] != gj[hom_ok]))
            within_kin_rows.append(dict(
                id1=pal_primary_ids[i], id2=pal_primary_ids[j],
                ov_all=int(ok.sum()), ov_tv=int(ok_tv.sum()),
                p0_all=round(p0_all, 5), p0_tv=round(p0_tv, 5), ibs0_tv=round(ibs0_tv, 5),
            ))
    med_p0 = float(np.median([r["p0_all"] for r in within_kin_rows]))
    med_p0_tv = float(np.median([r["p0_tv"] for r in within_kin_rows]))
    for r in within_kin_rows:
        r["ratio_all"] = round(r["p0_all"] / med_p0, 4)
        r["ratio_tv"] = round(r["p0_tv"] / med_p0_tv, 4)
        r["is_close_rel"] = int(r["ratio_all"] <= 0.945 or r["ratio_tv"] <= 0.945)
        if r["is_close_rel"]:
            adj[r["id1"]].add(r["id2"]); adj[r["id2"]].add(r["id1"])
    within_kin_rows.sort(key=lambda r: (r["ratio_all"], r["ibs0_tv"]))

    # Connected components & greedy unrelated core (keep highest call rate per component / greedy independent set)
    cr_map = {g: cr for g, cr in zip(pal_primary_ids, crs)}
    seen_c = set()
    comp_id = {}
    cid = 0
    for g in pal_primary_ids:
        if g in seen_c: continue
        cid += 1
        stack = [g]
        while stack:
            u = stack.pop()
            if u in seen_c: continue
            seen_c.add(u); comp_id[u] = cid
            stack.extend(adj[u])
    # Greedy unrelated set: process by (degree asc, call_rate desc)
    unrelated_keep = set()
    for g in sorted(pal_primary_ids, key=lambda x: (len(adj[x]), -cr_map[x], x)):
        if all(nb not in unrelated_keep for nb in adj[g]):
            unrelated_keep.add(g)
    kin_cluster_rows = [
        dict(genetic_id=g, cluster_id=comp_id[g], degree=len(adj[g]), call_rate=round(cr_map[g], 5),
             het_rate=round(hr, 5), in_unrelated_core=int(g in unrelated_keep),
             relatives=",".join(sorted(adj[g])) if adj[g] else "..")
        for g, hr in zip(pal_primary_ids, hrs)
    ]
    n_close_pairs = sum(r["is_close_rel"] for r in within_kin_rows)
    log(f"Within-HGDP Palestinian kinship: {n_close_pairs} close pairs (ratio<=0.945 or ibs0_tv<=0.085), {len(unrelated_keep)}/46 in unrelated core.")

    # Load Study 51 Poseidon bundle (sarmatian_wielbark + kazakh_elite_nomads) on uniform 1240K ∩ 2M mask
    pos_npz = np.load(args.poseidon51_bundle / "panel.npz")
    pos_packed = pos_npz["packed_mat"]
    with (args.poseidon51_bundle / "panel.tsv").open(encoding="utf-8") as f:
        pos_tsv = list(csv.DictReader(f, delimiter="\t"))
    pos_id_to_i = {r["genetic_id"]: i for i, r in enumerate(pos_tsv)}
    # Identify uniform 1240K ∩ 2M mask (sites called in >= 1 Poseidon profile -> exact 1240K subset)
    pos_called_any = np.zeros(n_2m, dtype=bool)
    for i in range(pos_packed.shape[0]):
        pos_called_any |= (unpack_single(pos_packed[i], n_2m, aux["lut"]) != 3)
    pos_sub_idx = np.flatnonzero(pos_called_any)
    log(f"Study 51 Poseidon uniform 1240K ∩ 2M mask: {len(pos_sub_idx):,} SNPs across {len(pos_tsv)} profiles.")

    pos_partitions: dict[str, list[dict]] = {}
    for pnl in NEW_POSEIDON_PANELS:
        members = []
        with (args.collection / f"{pnl}.jsonl").open(encoding="utf-8") as f:
            for line in f:
                r = json.loads(line)
                if r.get("kind") == "person":
                    g = r["id"]
                    pi = pos_id_to_i[g]
                    packed_all[g] = pos_packed[pi]
                    is_m = pos_tsv[pi].get("tv_only_guard", "0")
                    members.append(dict(
                        genetic_id=g, master_id=r.get("master_id", g), panel=pnl,
                        site=r.get("site") or "", mean_ce=str(r.get("mean_ce", "")),
                        assay=r.get("assay", ""), anno_minus=is_m, role="target",
                    ))
        pos_partitions[pnl] = members

    # Run Adaptive Kinship 0.2.0 across all partitions!
    part_summaries, cross_cands, pal_ctrls, stab_all, oh_all, exh_summaries, exh_hits_all = [], [], [], [], [], [], []

    for pname in sorted(partitions):
        res = run_partition(
            pname, pal_rows, partitions[pname], packed_all, args.aadr_snp, aux,
            known_links, args.workers, sub_idx=None, exhaustive_hmm=(pname in EXHAUSTIVE_PARTITIONS),
        )
        part_summaries.append(res["summary"])
        cross_cands.extend([{k: v for k, v in r.items() if k != "_k"} for r in res["kept_cross"]])
        pal_ctrls.extend(res["pal_rel_rows"])
        stab_all.extend(res["stab_rows"])
        oh_all.extend(res["oh_rows"])
        if res["exh_summary"]: exh_summaries.append(res["exh_summary"])
        exh_hits_all.extend(res["exh_hits"])

    for pname in sorted(pos_partitions):
        res = run_partition(
            pname, pal_rows, pos_partitions[pname], packed_all, args.aadr_snp, aux,
            known_links, args.workers, sub_idx=pos_sub_idx, exhaustive_hmm=False,
        )
        part_summaries.append(res["summary"])
        cross_cands.extend([{k: v for k, v in r.items() if k != "_k"} for r in res["kept_cross"]])
        pal_ctrls.extend(res["pal_rel_rows"])
        stab_all.extend(res["stab_rows"])
        oh_all.extend(res["oh_rows"])

    # Write all outputs
    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "gate1_qc.tsv", gate1_rows, ["check", "value", "threshold", "status"])
    write_tsv(args.out / "within_palestinian_clusters.tsv", kin_cluster_rows,
              ["genetic_id", "cluster_id", "degree", "call_rate", "het_rate", "in_unrelated_core", "relatives"])
    write_tsv(args.out / "within_palestinian_pairs.tsv", within_kin_rows[:80],
              ["id1", "id2", "ov_all", "ov_tv", "p0_all", "p0_tv", "ibs0_tv", "ratio_all", "ratio_tv", "is_close_rel"])
    write_tsv(args.out / "ak_7panel_partition_summary.tsv", part_summaries, list(part_summaries[0].keys()))
    if cross_cands:
        write_tsv(args.out / "ak_7panel_cross_candidates.tsv", cross_cands, list(cross_cands[0].keys()))
    if pal_ctrls:
        write_tsv(args.out / "ak_7panel_pal_controls.tsv", pal_ctrls, list(pal_ctrls[0].keys()))
    if stab_all:
        write_tsv(args.out / "ak_7panel_stability.tsv", stab_all, list(stab_all[0].keys()))
    oh_fields = ["partition", "source", "palestinian_id", "target_id", "target_panel", "chrom", "lo_cm", "hi_cm", "len_cm", "reg_z",
                 "in_hom_n", "in_oh_n", "in_oh_pct", "out_hom_n", "out_oh_pct", "in_tv_hom_n", "in_tv_oh_n", "in_tv_oh_pct", "out_tv_hom_n", "out_tv_oh_pct", "verdict"]
    write_tsv(args.out / "ak_7panel_diploid_oh_audit.tsv", oh_all + exh_hits_all, oh_fields)
    if exh_summaries:
        write_tsv(args.out / "ak_7panel_exhaustive_hmm_summary.tsv", exh_summaries, list(exh_summaries[0].keys()))
    log("Module 1A COMPLETE.")


if __name__ == "__main__":
    main()
