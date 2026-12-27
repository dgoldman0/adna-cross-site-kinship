#!/usr/bin/env python3
"""Study 70 Module 3: Direct Ancient-to-Modern Adaptive Kinship, 20-Seed Forward/Reverse
Stability, >= 8-12 cM HMM, and Unthinned Diploid Opposing-Homozygote (OH) Screening
Across Five Non-European Partitions (Africa/Indian Ocean, South/Central Asia,
East/SE Asia, Americas >= 1000 CE, and Oceania >= 500 CE).

Strictly public AADR v66.p1 + genetic-networks release fefae2d7 (0 GB downloaded).
All paths passed via CLI flags.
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

from adaptive_kinship import __version__ as AK_VERSION
from adaptive_kinship.adaptive import REASONS, apply_quality, cross_fit, passes
from adaptive_kinship.location import coincident
from adaptive_kinship.panels import digest, load_panel, moments, write as ak_write
from adaptive_kinship.regional import compiler, regional_fit
from adaptive_kinship.segment import compile_hmm, run_pair_hmm
from adaptive_kinship.stability import execute
from adaptive_kinship.stability_rules import WIDTH


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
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
        "snp_chr": np.array(chrs, dtype=np.int16),
        "snp_cm": np.array(cms, dtype=np.float64),
        "snp_bp": np.array(bps, dtype=np.int64),
        "snp_tv": np.array(tvs, dtype=bool),
        "lut": ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8),
    }


def stream_aadr_packed(geno_zst: Path, n_ind: int, n_snps: int, idx_to_gid: dict[int, str]) -> dict[str, np.ndarray]:
    rlen = (n_snps + 3) // 4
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
                out[gid] = np.frombuffer(buf, dtype=np.uint8).copy()
        assert not proc.stdout.read(1)
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"zstd -dc failed (rc={rc}): {err}")
    return out


def unpack_single(packed_row: np.ndarray, n_snps: int, lut: np.ndarray) -> np.ndarray:
    return lut[packed_row].reshape(-1)[:n_snps]


def diploid_oh_audit(mod_id: str, anc_id: str, chrom: int, lo_cm: float, hi_cm: float,
                     packed_map: dict[str, np.ndarray], aux: dict) -> dict:
    """Unthinned diploid-vs-pseudohaploid opposing-homozygote (0 vs 2) check inside vs outside [lo_cm, hi_cm]."""
    gm = unpack_single(packed_map[mod_id], aux["n_2m"], aux["lut"])
    ga = unpack_single(packed_map[anc_id], aux["n_2m"], aux["lut"])
    sc, scm, stv = aux["snp_chr"], aux["snp_cm"], aux["snp_tv"]
    on_c = (sc == chrom) & ((gm == 0) | (gm == 2)) & ((ga == 0) | (ga == 2))
    inside = on_c & (scm >= lo_cm) & (scm <= hi_cm)
    outside = on_c & (~inside)
    is_oh = gm != ga
    in_n = int(inside.sum())
    in_oh = int((inside & is_oh).sum())
    out_n = int(outside.sum())
    out_oh = int((outside & is_oh).sum())
    in_tv_n = int((inside & stv).sum())
    in_tv_oh = int((inside & stv & is_oh).sum())
    out_tv_n = int((outside & stv).sum())
    out_tv_oh = int((outside & stv & is_oh).sum())
    in_pct = round(100.0 * in_oh / max(1, in_n), 3)
    out_pct = round(100.0 * out_oh / max(1, out_n), 3)
    in_tv_pct = round(100.0 * in_tv_oh / max(1, in_tv_n), 3)
    out_tv_pct = round(100.0 * out_tv_oh / max(1, out_tv_n), 3)
    # Also compute modern het fraction inside interval (checks if modern ROH covers this window!)
    in_mod_called = (sc == chrom) & (scm >= lo_cm) & (scm <= hi_cm) & (gm != 3)
    mod_het_in = round(100.0 * int((in_mod_called & (gm == 1)).sum()) / max(1, int(in_mod_called.sum())), 2)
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
        mod_het_in_pct=mod_het_in,
        oh_verdict=verdict,
    )


def run_partition(
    part_name: str,
    mod_rows: list[dict],
    anc_rows: list[dict],
    packed_map: dict[str, np.ndarray],
    aadr_snp: Path,
    aux: dict,
    known_links: set[tuple[str, str]],
    roh_tier_map: dict[str, tuple[str, str]],
    workers: int,
) -> tuple[dict, list[dict], list[dict], list[dict]]:
    t0 = monotonic()
    roster = sorted(mod_rows, key=lambda r: r["genetic_id"]) + sorted(anc_rows, key=lambda r: r["genetic_id"])
    mod_set = {r["genetic_id"] for r in mod_rows}
    meta = {r["genetic_id"]: r for r in roster}
    log(f"[{part_name}] Building Adaptive Kinship {AK_VERSION} panel ({len(mod_rows)} moderns + {len(anc_rows)} ancients = {len(roster)} total)...")

    with TemporaryDirectory(prefix=f"ak_s70_{part_name}_") as td:
        tmp = Path(td)
        p_bytes = np.stack([packed_map[r["genetic_id"]] for r in roster], axis=0)
        snp_sha = digest(aadr_snp)
        roster_tsv = tmp / "roster.tsv"
        ak_write(
            roster_tsv,
            [{"genetic_id": r["genetic_id"], "master_id": r["master_id"], "role": "PRIMARY", "damage": str(r["damage"])} for r in roster],
            ["genetic_id", "master_id", "role", "damage"],
        )
        npz_path = tmp / "panel.npz"
        np.savez(npz_path, genetic_id=np.array([r["genetic_id"] for r in roster], dtype="U"), packed_mat=p_bytes, snp_sha256=snp_sha)

        p = load_panel(roster_tsv, npz_path, aadr_snp)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        gw_pass = passes(fit.score, fit.ratio)

        gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        mod_idxs = [gid_to_idx[r["genetic_id"]] for r in mod_rows]
        anc_idxs = [gid_to_idx[r["genetic_id"]] for r in anc_rows]

        # Collect scorable ancient x modern pairs (focusing on non-zero-signal + top ranked for fast regional_fit)
        reason_counts = Counter()
        n_scorable = 0
        gw_ranked = []
        gw_flagged = set()
        for mi in mod_idxs:
            for ai in anc_idxs:
                a, b = (mi, ai) if mi < ai else (ai, mi)
                rc = int(fit.reason[a, b])
                reason_counts[REASONS[rc]] += 1
                if rc != 0:
                    continue
                n_scorable += 1
                zgw = float(fit.score[0, a, b])
                ztv = float(fit.score[1, a, b])
                rgw = float(fit.ratio[0, a, b])
                rtv = float(fit.ratio[1, a, b])
                pgw = int(gw_pass[a, b])
                if pgw == 1 or zgw >= 3.2 or ztv >= 2.8 or (rgw <= 0.955 and zgw >= 2.5):
                    gw_flagged.add((a, b))
                gw_ranked.append((zgw, ztv, a, b))

        gw_ranked.sort(key=lambda x: -x[0])
        top_all = {(a, b) for _, _, a, b in gw_ranked[:300]}
        gw_ranked.sort(key=lambda x: -x[1])
        top_tv = {(a, b) for _, _, a, b in gw_ranked[:300]}
        # Also include top 30 CEU negative-control pairs to audit false-positive ceiling
        ceu_pairs = [
            (zgw, a, b) for zgw, _, a, b in gw_ranked
            if meta[p.rows[a]["genetic_id"]].get("stratum") == "Mod_Ref_CEU"
            or meta[p.rows[b]["genetic_id"]].get("stratum") == "Mod_Ref_CEU"
        ]
        ceu_pairs.sort(key=lambda x: -x[0])
        ceu_sel = {(a, b) for _, a, b in ceu_pairs[:40]}

        # Embedded ancient positive controls from genetic-networks
        anc_ctrls = []
        for id1, id2 in sorted(known_links):
            if id1 in gid_to_idx and id2 in gid_to_idx and id1 not in mod_set and id2 not in mod_set:
                i1, i2 = sorted((gid_to_idx[id1], gid_to_idx[id2]))
                if int(fit.reason[i1, i2]) == 0:
                    anc_ctrls.append((i1, i2))
        anc_ctrls = anc_ctrls[:40]

        cross_eval = sorted(gw_flagged | top_all | top_tv | ceu_sel)
        # Cap at 4000 cross pairs if an isolate pocket generated a huge tail, prioritizing highest z_tv + gw_z
        if len(cross_eval) > 4000:
            cross_eval.sort(key=lambda ab: -(float(fit.score[1, ab[0], ab[1]]) + float(fit.score[0, ab[0], ab[1]])))
            cross_eval = sorted(set(cross_eval[:3800]) | ceu_sel)

        pair_set = sorted(set(cross_eval) | set(anc_ctrls))
        log(f"[{part_name}] cross_fit done ({monotonic()-t0:.1f}s); running regional_fit on {len(pair_set)} pairs ({len(cross_eval)} cross + {len(anc_ctrls)} anc_ctrls; total scorable={n_scorable})...")
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        pair_to_k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}

        ctrl_trig = sum(1 for a, b in anc_ctrls if int(data["trigger"][pair_to_k[(a, b)]]) == 1 or int(gw_pass[a, b]) == 1)

        # Evaluate cross ancient x modern candidates
        cand_rows = []
        sel_for_stab = []
        n_trig = 0
        n_ceu_trig = 0
        for a, b in cross_eval:
            k = pair_to_k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            mid, aid = (id1, id2) if id1 in mod_set else (id2, id1)
            mm, am = meta[mid], meta[aid]
            r_reg, rtv_reg = float(data["ratio"][0, k]), float(data["ratio"][1, k])
            z_reg, ztv_reg = float(data["z"][0, k]), float(data["z"][1, k])
            trig_reg = int(data["trigger"][k])
            trig_gw = int(gw_pass[a, b])
            z_gw, ztv_gw = float(fit.score[0, a, b]), float(fit.score[1, a, b])
            r_gw = float(fit.ratio[0, a, b])
            ov_all, ov_tv = int(fit.overlap[0, a, b]), int(fit.overlap[1, a, b])
            if trig_reg == 1 or trig_gw == 1:
                n_trig += 1
                if mm["stratum"] == "Mod_Ref_CEU":
                    n_ceu_trig += 1
            roh_med, roh_tier = roh_tier_map.get(mm["stratum"], ("", "UNKNOWN"))
            rec = dict(
                _k=k, partition=part_name,
                modern_id=mid, modern_stratum=mm["stratum"], modern_roh_med_cm=roh_med, modern_roh_tier=roh_tier,
                ancient_id=aid, ancient_panel=am["panel"], ancient_country=am["country"],
                ancient_site=am["site"], ancient_mean_ce=am["mean_ce"], ancient_minus=am["damage"],
                ov_all=ov_all, ov_tv=ov_tv,
                gw_ratio=round(r_gw, 4), gw_z=round(z_gw, 2), gw_z_tv=round(ztv_gw, 2), trig_gw=trig_gw,
                reg_ratio=round(r_reg, 4), reg_ratio_tv=round(rtv_reg, 4),
                reg_z=round(z_reg, 2), reg_z_tv=round(ztv_reg, 2), trig_reg=trig_reg,
            )
            cand_rows.append(rec)

        cand_rows.sort(key=lambda r: (-max(r["trig_reg"], r["trig_gw"]), -(r["reg_z"] + r["reg_z_tv"])))
        # Select top candidates for full 20-seed fwd/rev stability + >= 8 cM HMM + unthinned diploid OH audit:
        # All triggered pairs (up to 60, stratified to keep non-HIGH_FOUNDER pairs visible!) + top 25 non-HIGH_FOUNDER + top 15 overall
        stab_ks = []
        seen_k = set()
        # 1. All non-HIGH_FOUNDER triggered or strong (reg_z >= 3.5 & reg_z_tv >= 2.5)
        for r in cand_rows:
            if r["modern_roh_tier"] != "HIGH_FOUNDER_OR_ENDOGAMY" and (
                r["trig_reg"] == 1 or r["trig_gw"] == 1 or (r["reg_z"] >= 3.5 and r["reg_z_tv"] >= 2.5)
            ):
                if r["_k"] not in seen_k:
                    stab_ks.append(r["_k"]); seen_k.add(r["_k"])
        # 2. Top 20 non-HIGH_FOUNDER pairs regardless of threshold (gives clean null distribution!)
        nf_added = 0
        for r in cand_rows:
            if r["modern_roh_tier"] != "HIGH_FOUNDER_OR_ENDOGAMY" and r["modern_stratum"] != "Mod_Ref_CEU":
                if r["_k"] not in seen_k:
                    stab_ks.append(r["_k"]); seen_k.add(r["_k"])
                nf_added += 1
                if nf_added >= 20:
                    break
        # 3. Top 25 HIGH_FOUNDER triggered/strong pairs (to explicitly audit founder-bottleneck behavior!)
        hf_added = 0
        for r in cand_rows:
            if r["modern_roh_tier"] == "HIGH_FOUNDER_OR_ENDOGAMY" and (
                r["trig_reg"] == 1 or r["trig_gw"] == 1 or r["reg_z"] >= 4.0
            ):
                if r["_k"] not in seen_k:
                    stab_ks.append(r["_k"]); seen_k.add(r["_k"])
                hf_added += 1
                if hf_added >= 25:
                    break
        # 4. Top 5 CEU negative-control pairs
        ceu_added = 0
        for r in cand_rows:
            if r["modern_stratum"] == "Mod_Ref_CEU":
                if r["_k"] not in seen_k:
                    stab_ks.append(r["_k"]); seen_k.add(r["_k"])
                ceu_added += 1
                if ceu_added >= 5:
                    break
        # 5. Up to 5 ancient positive controls
        ctrl_ks = []
        for a, b in anc_ctrls:
            k = pair_to_k[(a, b)]
            if int(data["trigger"][k]) == 1 and k not in seen_k:
                ctrl_ks.append(k); seen_k.add(k)
                if len(ctrl_ks) >= 5:
                    break

        selected_ks = sorted(set(stab_ks) | set(ctrl_ks))
        ctrl_k_set = set(ctrl_ks)
        stab_rows, oh_rows = [], []
        rev_mismatches = 0
        if selected_ks:
            log(f"[{part_name}] Running 20-seed fwd/rev stability + HMM + diploid OH audit on {len(selected_ks)} pairs ({len(stab_ks)} cross + {len(ctrl_ks)} anc_ctrls)...")
            lib_hmm = compile_hmm(tmp)
            hs_f32 = p.hs.astype(np.float32, copy=False)
            batch_f = execute(part_name, p, fit, data, selected_ks, workers=min(workers, len(selected_ks)), reverse=False)
            batch_r = execute(part_name, p, fit, data, selected_ks, workers=min(workers, len(selected_ks)), reverse=True)
            for k, (rf, _, _, _), (rr, _, _, _) in zip(selected_ks, batch_f, batch_r, strict=True):
                if rf["priority_votes"] != rr["priority_votes"] or rf["evidence"] != rr["evidence"] or rf["priority_window"] != rr["priority_window"]:
                    rev_mismatches += 1
                ia, ib = int(data["i"][k]), int(data["j"][k])
                id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
                is_ctrl = k in ctrl_k_set
                mid, aid = (id1, id2) if (not is_ctrl and id1 in mod_set) else ((id2, id1) if not is_ctrl else (id1, id2))
                scales = fit.adjustment[:, ia, ib]
                tv_ov = int(fit.overlap[1, ia, ib])

                def _markers(mode, _c, start, end, indices, _k=k):
                    fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                    return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)

                _, tr_dir = run_pair_hmm(
                    lib_hmm, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
                    float(scales[0]), float(scales[1]), tv_ov,
                )
                coinc12 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
                coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
                mstr = meta[mid].get("stratum", "ANC_CTRL") if not is_ctrl else "ANC_POS_CTRL"
                roh_med, roh_tier = roh_tier_map.get(mstr, ("", "ANC_CTRL" if is_ctrl else "UNKNOWN"))

                n_low_oh_12 = 0
                n_low_oh_8 = 0
                if not is_ctrl and coinc8:
                    for ch, x0, y0 in coinc8:
                        lo_c, hi_c = x0 / 100.0, y0 / 100.0
                        L = round(hi_c - lo_c, 2)
                        oh = diploid_oh_audit(mid, aid, int(ch), lo_c, hi_c, packed_map, aux)
                        if oh["oh_verdict"] == "CANDIDATE_LOW_OH":
                            n_low_oh_8 += 1
                            if L >= 12.0:
                                n_low_oh_12 += 1
                        oh_rows.append(dict(
                            partition=part_name,
                            modern_id=mid, modern_stratum=mstr, modern_roh_med_cm=roh_med, modern_roh_tier=roh_tier,
                            ancient_id=aid, ancient_panel=meta[aid]["panel"], ancient_country=meta[aid]["country"],
                            ancient_site=meta[aid]["site"], ancient_mean_ce=meta[aid]["mean_ce"],
                            chrom=int(ch), lo_cm=round(lo_c, 2), hi_cm=round(hi_c, 2), len_cm=L,
                            reg_ratio=round(float(data["ratio"][0, k]), 4),
                            reg_z=round(float(data["z"][0, k]), 2),
                            reg_z_tv=round(float(data["z"][1, k]), 2),
                            votes_fwd=rf["priority_votes"], votes_rev=rr["priority_votes"],
                            status=rf["evidence"],
                            **oh,
                        ))

                stab_rows.append(dict(
                    partition=part_name,
                    role="ancient_pos_ctrl" if is_ctrl else ("ceu_neg_ctrl" if mstr == "Mod_Ref_CEU" else "ancient_x_modern"),
                    modern_id=mid, modern_stratum=mstr, modern_roh_med_cm=roh_med, modern_roh_tier=roh_tier,
                    ancient_id=aid, ancient_panel=meta[aid].get("panel", ""),
                    ancient_country=meta[aid].get("country", ""), ancient_site=meta[aid].get("site", ""),
                    ancient_mean_ce=meta[aid].get("mean_ce", ""),
                    reg_ratio=round(float(data["ratio"][0, k]), 4),
                    reg_ratio_tv=round(float(data["ratio"][1, k]), 4),
                    reg_z=round(float(data["z"][0, k]), 2),
                    reg_z_tv=round(float(data["z"][1, k]), 2),
                    votes_fwd=rf["priority_votes"], votes_rev=rr["priority_votes"],
                    status=rf["evidence"],
                    coinc_ge12=len(coinc12), coinc_ge8=len(coinc8),
                    low_oh_ge12=n_low_oh_12, low_oh_ge8=n_low_oh_8,
                    best_window=rf.get("priority_window", ".."),
                ))

        # Keep top 120 candidate rows per partition in summary table (plus all triggered)
        kept_cands = []
        for idx, r in enumerate(cand_rows):
            if idx < 120 or r["trig_reg"] == 1 or r["trig_gw"] == 1 or r["_k"] in seen_k:
                rc = {kk: vv for kk, vv in r.items() if kk != "_k"}
                kept_cands.append(rc)

        n_stable_non_hf = sum(1 for r in stab_rows if r["role"] == "ancient_x_modern" and r["modern_roh_tier"] != "HIGH_FOUNDER_OR_ENDOGAMY" and r["status"] == "stable")
        n_stable_hf = sum(1 for r in stab_rows if r["role"] == "ancient_x_modern" and r["modern_roh_tier"] == "HIGH_FOUNDER_OR_ENDOGAMY" and r["status"] == "stable")
        n_low_oh_non_hf = sum(1 for r in oh_rows if r["modern_roh_tier"] != "HIGH_FOUNDER_OR_ENDOGAMY" and r["oh_verdict"] == "CANDIDATE_LOW_OH" and r["modern_stratum"] != "Mod_Ref_CEU")
        n_low_oh_hf = sum(1 for r in oh_rows if r["modern_roh_tier"] == "HIGH_FOUNDER_OR_ENDOGAMY" and r["oh_verdict"] == "CANDIDATE_LOW_OH")
        n_ceu_low_oh = sum(1 for r in oh_rows if r["modern_stratum"] == "Mod_Ref_CEU" and r["oh_verdict"] == "CANDIDATE_LOW_OH")

        summary = dict(
            partition=part_name,
            n_moderns=len(mod_rows),
            n_ancients=len(anc_rows),
            scorable_cross_pairs=n_scorable,
            gw_or_reg_triggered_cross=n_trig,
            ceu_neg_triggered=n_ceu_trig,
            ceu_neg_low_oh_ge8=n_ceu_low_oh,
            anc_pos_ctrls_triggered=f"{ctrl_trig}/{len(anc_ctrls)}",
            stab_tested_cross=len(stab_ks),
            stable_cross_non_founder=n_stable_non_hf,
            stable_cross_high_founder=n_stable_hf,
            low_oh_tracts_non_founder=n_low_oh_non_hf,
            low_oh_tracts_high_founder=n_low_oh_hf,
            rev_schedule_mismatches=rev_mismatches,
            elapsed_s=round(monotonic() - t0, 1),
        )
        log(f"[{part_name}] DONE in {summary['elapsed_s']}s: anc_ctrls={summary['anc_pos_ctrls_triggered']}, "
            f"trig={n_trig}, CEU_neg_lowOH={n_ceu_low_oh}, stable(nonHF/HF)={n_stable_non_hf}/{n_stable_hf}, "
            f"lowOH_tracts(nonHF/HF)={n_low_oh_non_hf}/{n_low_oh_hf}")
        return summary, kept_cands, stab_rows, oh_rows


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
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    aux = load_2m_snp_info(args.aadr_snp)
    n_snps = aux["n_2m"]

    # Load Module 0 deduplicated moderns & Module 2 ROH tiers
    mod_meta = []
    with args.mod0_qc.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["is_dup_drop"]) == 1:
                continue
            mod_meta.append(r)
    roh_tier_map = {}
    with args.mod2_roh.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            roh_tier_map[r["stratum"]] = (r["median_roh_ge4_cm"], r["bottleneck_tier"])

    # Load 2M ind map & AADR UDG/damage metadata
    ind_ids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.split()]
    gid_to_2m_idx = {g: i for i, g in enumerate(ind_ids)}
    n_ind = len(ind_ids)
    aadr_damage = {}
    aadr_snps = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        i_lib = next(i for i, h in enumerate(hdr) if "Library type" in h)
        i_snps = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets" in h and "1240k" in h)
        for row in rd:
            if len(row) <= max(i_lib, i_snps):
                continue
            gid = row[0]
            aadr_damage[gid] = 1 if "minus" in row[i_lib].lower() else 0
            try:
                aadr_snps[gid] = int(float(row[i_snps]))
            except Exception:
                aadr_snps[gid] = 0

    # Load genetic-networks historical profiles & known 12 cM links
    anc_profs = {}
    with (args.gn_release / "context/merged/historical_profiles.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            anc_profs[r["genetic_id"]] = r
    known_links = set()
    for ln in (args.gn_release / "merged.jsonl").read_text(encoding="utf-8").splitlines()[1:]:
        if not ln.strip():
            continue
        o = json.loads(ln)
        if o.get("kind") == "link":
            known_links.add(tuple(sorted((o["a"], o["b"]))))

    # Check which ancient IDs sit in panel.npz and their exact called SNP counts
    z = np.load(args.panel_npz, allow_pickle=True)
    panel_gids = [str(x) for x in z["genetic_id"]]
    panel_gid_to_row = {g: i for i, g in enumerate(panel_gids)}
    panel_packed = z["packed_mat"]

    # Define 5 clean regional partitions for Module 3
    ceu_10 = [m for m in mod_meta if m["stratum"] == "Mod_Ref_CEU" and int(m["in_unrel_core"]) == 1][:10]

    part_defs = [
        dict(
            name="A_Africa_IndianOcean",
            panels={"swahili_coast", "nubia_kulubnarti", "sub_saharan_africa"},
            min_ce=500.0,
            mod_corridors={"A_Africa_IndianOcean"},
            extra_mod_strata={"Mod_Pakistan_Makrani", "Mod_Iran_Iranian", "Mod_Calib_BedouinB", "Mod_India_GIH", "Mod_USA_ASW", "Mod_Barbados_ACB"},
        ),
        dict(
            name="B_South_Central_Asia",
            panels={"south_asia_himalayas", "central_asia_bmac_steppe"},
            min_ce=500.0,
            mod_corridors={"B_South_Central_Asia"},
            extra_mod_strata={"Mod_Greece_Crete", "Mod_Greece_Mainland", "Mod_Italy_TSI", "Mod_China_Uyghur", "Mod_China_Mongola"},
        ),
        dict(
            name="C_East_SE_Asia",
            panels={"east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "mainland_se_asia", "dulan"},
            min_ce=500.0,
            mod_corridors={"C_East_SE_Asia"},
            extra_mod_strata={"Mod_Philippines_Igorot", "Mod_Brunei_Dusun"},
        ),
        dict(
            name="D1_Americas_Post1000CE",
            panels={"americas"},
            min_ce=1000.0,
            mod_corridors=set(),
            extra_mod_strata={
                "Mod_Peru_PEL", "Mod_Peru_Quechua", "Mod_Colombia_CLM", "Mod_Colombia_Piapoco",
                "Mod_Mexico_MXL", "Mod_Mexico_Mayan", "Mod_Mexico_Pima", "Mod_Mexico_Mixe",
                "Mod_Mexico_Nahua", "Mod_Mexico_Zapotec", "Mod_PuertoRico_PUR",
                "Mod_Brazil_Karitiana", "Mod_Brazil_Surui", "Mod_Barbados_ACB", "Mod_USA_ASW",
                "Mod_Nigeria_YRI", "Mod_Gambia_GWD", "Mod_Congo_Kongo",
            },
        ),
        dict(
            name="D2_Oceania_Post500CE",
            panels={"oceania_isea", "oceania_australia_ext", "pacific"},
            min_ce=500.0,
            mod_corridors=set(),
            extra_mod_strata={
                "Mod_PNG_Papuan", "Mod_PNG_Nasioi", "Mod_Taiwan_Ami", "Mod_Taiwan_Atayal",
                "Mod_Philippines_Igorot", "Mod_Brunei_Dusun", "Mod_Australia_Indigenous", "Mod_NewZealand_Maori",
                "Mod_China_CDX", "Mod_Vietnam_KHV",
            },
        ),
    ]

    # Collect all needed moderns & ancients across all 5 partitions
    needed_mod_ids = set()
    needed_anc_ids = set()
    part_rosters = []
    for pd in part_defs:
        # Moderns (cap huge 1000G African/IBS/CDX background strata in D1/D2 cleanly only if needed; keep full strata in primary corridor!)
        m_list = []
        seen_m = set()
        for m in mod_meta:
            keep = (m["corridor"] in pd["mod_corridors"]) or (m["stratum"] in pd["extra_mod_strata"])
            if pd["name"] == "D1_Americas_Post1000CE" and m["stratum"] in {"Mod_Nigeria_YRI", "Mod_Gambia_GWD"}:
                # Keep 20 YRI + 15 GWD for Catoctin Furnace African origin comparison without bloating Americas runtime
                if sum(1 for x in m_list if x["stratum"] == m["stratum"]) >= (20 if m["stratum"] == "Mod_Nigeria_YRI" else 15):
                    keep = False
            if pd["name"] == "D2_Oceania_Post500CE" and m["stratum"] in {"Mod_China_CDX", "Mod_Vietnam_KHV"}:
                if sum(1 for x in m_list if x["stratum"] == m["stratum"]) >= 25:
                    keep = False
            if keep and m["genetic_id"] not in seen_m:
                seen_m.add(m["genetic_id"])
                m_list.append(dict(
                    genetic_id=m["genetic_id"], master_id=m["genetic_id"],
                    stratum=m["stratum"], panel="modern_dg", country=m["country"],
                    site=m["stratum"], mean_ce="1950", damage=0,
                ))
        for m in ceu_10:
            if m["genetic_id"] not in seen_m:
                seen_m.add(m["genetic_id"])
                m_list.append(dict(
                    genetic_id=m["genetic_id"], master_id=m["genetic_id"],
                    stratum="Mod_Ref_CEU", panel="modern_dg", country=m["country"],
                    site="Mod_Ref_CEU", mean_ce="1950", damage=0,
                ))

        # Ancients: all post-min_ce >= 100k SNPs in panel.npz + up to 25 known_links endpoint controls in those panels
        a_list = []
        seen_a = set()
        for aid, prof in sorted(anc_profs.items()):
            if prof.get("primary_panel") not in pd["panels"] or aid not in panel_gid_to_row:
                continue
            try:
                ce = float(prof.get("mean_ce") or "")
            except Exception:
                continue
            if ce < pd["min_ce"]:
                continue
            # Check SNP coverage via AADR or unpacked row (for Poseidon Sirak/Feldman)
            ns = aadr_snps.get(aid, 0)
            if ns == 0:
                u = unpack_single(panel_packed[panel_gid_to_row[aid]], n_snps, aux["lut"])
                ns = int((u != 3).sum())
            if ns < 100000:
                continue
            seen_a.add(aid)
            a_list.append(dict(
                genetic_id=aid, master_id=prof.get("master_id") or aid,
                stratum="ancient", panel=prof["primary_panel"], country=prof.get("country", ""),
                site=prof.get("site", ""), mean_ce=f"{ce:.0f}", damage=aadr_damage.get(aid, 0),
            ))
        # Ensure >= 10 embedded ancient positive control pairs are inside a_list
        n_ctrl_pairs_in = sum(1 for x, y in known_links if x in seen_a and y in seen_a)
        if n_ctrl_pairs_in < 15:
            for x, y in sorted(known_links):
                px, py = anc_profs.get(x), anc_profs.get(y)
                if not px or not py:
                    continue
                if px.get("primary_panel") in pd["panels"] and py.get("primary_panel") in pd["panels"]:
                    if x in panel_gid_to_row and y in panel_gid_to_row:
                        for gid, pr in ((x, px), (y, py)):
                            if gid not in seen_a:
                                seen_a.add(gid)
                                a_list.append(dict(
                                    genetic_id=gid, master_id=pr.get("master_id") or gid,
                                    stratum="ancient_ctrl", panel=pr["primary_panel"], country=pr.get("country", ""),
                                    site=pr.get("site", ""), mean_ce=pr.get("mean_ce", ""), damage=aadr_damage.get(gid, 0),
                                ))
                        n_ctrl_pairs_in += 1
                        if n_ctrl_pairs_in >= 20:
                            break
        needed_mod_ids.update(r["genetic_id"] for r in m_list)
        needed_anc_ids.update(r["genetic_id"] for r in a_list)
        part_rosters.append((pd["name"], m_list, a_list))
        log(f"Planned partition {pd['name']}: {len(m_list)} moderns x {len(a_list)} ancients.")

    # Stream all needed moderns ONCE from 2M.geno.zst
    idx_to_gid = {gid_to_2m_idx[g]: g for g in sorted(needed_mod_ids) if g in gid_to_2m_idx}
    log(f"Streaming {len(idx_to_gid)} packed modern .DG rows from 2M.geno.zst...")
    packed_map = stream_aadr_packed(args.aadr_geno, n_ind, n_snps, idx_to_gid)
    # Add needed ancient packed rows from panel.npz
    for aid in sorted(needed_anc_ids):
        packed_map[aid] = panel_packed[panel_gid_to_row[aid]].copy()
    log(f"Loaded {len(packed_map)} total packed genotype rows in RAM.")

    all_summaries, all_cands, all_stabs, all_ohs = [], [], [], []
    for pname, m_list, a_list in part_rosters:
        s, cands, stabs, ohs = run_partition(
            pname, m_list, a_list, packed_map, args.aadr_snp, aux, known_links, roh_tier_map, args.workers
        )
        all_summaries.append(s)
        all_cands.extend(cands)
        all_stabs.extend(stabs)
        all_ohs.extend(ohs)

    out_dir = args.out_dir
    write_tsv(out_dir / "module3_partition_summary.tsv", all_summaries, list(all_summaries[0].keys()))
    if all_cands:
        write_tsv(out_dir / "module3_top_cross_candidates.tsv", all_cands, list(all_cands[0].keys()))
    if all_stabs:
        write_tsv(out_dir / "module3_stability_and_hmm.tsv", all_stabs, list(all_stabs[0].keys()))
    if all_ohs:
        write_tsv(out_dir / "module3_diploid_oh_audit.tsv", all_ohs, list(all_ohs[0].keys()))
    else:
        write_tsv(out_dir / "module3_diploid_oh_audit.tsv", [], ["partition", "modern_id", "ancient_id", "oh_verdict"])
    log("MODULE 3 COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
