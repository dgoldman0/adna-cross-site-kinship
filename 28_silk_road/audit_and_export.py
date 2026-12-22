#!/usr/bin/env python3
"""
Targeted audit & portable panel builder for Study 28:
  1. Writes per-chromosome single-allele LLR & ref/alt balance tables
     (dulan/outputs/chrom_audit.tsv, hetian/outputs/chrom_audit.tsv).
  2. Benchmarks Hetian C388 x C392 against ALL other Hetian focal pairs and
     276 unrelated Xinjiang reference pairs on pedigree_model (cost=10 all & cost=4 tv)
     plus genetic_kinship pairwise 4th-degree log-likelihood (hetian/outputs/background_comparison.tsv)
     to separate genuine distant kinship from shared-ancestry background.
  3. Exports portable dulan/outputs/panel.jsonl and dulan/outputs/evidence.jsonl
     strictly for verified pairs passing DESIGN.md criteria (BB2005.SG x BB2011.SG),
     validated directly via genetic_network.model.Panel.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(HERE),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import DISCOVERY_PIN, GENO, IND, SNP, require
from prepare import stream_aadr
from panels import digest, read, write
from score import decode_calls, load_autosomal_map
import pedigree_model as pm


def max_subarray_cm(scores, cnts, first_half_cm):
    best, cur, bs, be, cs = 0.0, 0.0, 0, 0, 0
    for idx_k, (v, n_k) in enumerate(zip(scores, cnts)):
        val = float(v) if n_k > 0 else 0.0
        if cur + val <= 0:
            cur = 0.0
            cs = idx_k + 1
        else:
            cur += val
            if cur > best:
                best = cur
                bs = cs
                be = idx_k + 1
    return best, (first_half_cm + bs) / 2.0, (first_half_cm + be) / 2.0


def build_chrom_audit(site_name, pair, smap, sc, ones, zeros, lib, g, site_out):
    a, b = pair
    obs_all = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
    obs_tv = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
    rows = []
    for c in range(1, 23):
        lo, hi = g.edges[c - 1], g.edges[c]
        sa, ca = obs_all.score[lo:hi], obs_all.counts[lo:hi]
        st, ct = obs_tv.score[lo:hi], obs_tv.counts[lo:hi]
        ba, alo, ahi = max_subarray_cm(sa, ca, g.first[c - 1])
        bt, tlo, thi = max_subarray_cm(st, ct, g.first[c - 1])
        m_win = (
            (smap.chrom == c) & (smap.cm >= alo) & (smap.cm <= ahi)
            & (sc[a] < 2) & (sc[b] < 2) & ((ones + zeros) >= 14)
        )
        m_tv = m_win & smap.tv
        if m_win.any():
            f_ref = ones[m_win] / (ones[m_win] + zeros[m_win])
            xa, xb = sc[a][m_win].astype(float), sc[b][m_win].astype(float)
            d00 = float(((1 - xa) * (1 - xb) - (1 - f_ref) ** 2).sum())
            d11 = float((xa * xb - f_ref ** 2).sum())
        else:
            d00, d11 = 0.0, 0.0
        if m_tv.any():
            f_reft = ones[m_tv] / (ones[m_tv] + zeros[m_tv])
            xat, xbt = sc[a][m_tv].astype(float), sc[b][m_tv].astype(float)
            d00t = float(((1 - xat) * (1 - xbt) - (1 - f_reft) ** 2).sum())
            d11t = float((xat * xbt - f_reft ** 2).sum())
        else:
            d00t, d11t = 0.0, 0.0
        rows.append(dict(
            a=a, b=b, chrom=c,
            all_max_llr=round(ba, 4), all_start_cm=alo, all_end_cm=ahi,
            all_span_sites=int(m_win.sum()), all_d00=round(d00, 2), all_d11=round(d11, 2),
            tv_max_llr=round(bt, 4), tv_start_cm=tlo, tv_end_cm=thi,
            tv_span_sites=int(m_tv.sum()), tv_d00=round(d00t, 2), tv_d11=round(d11t, 2),
            both_alleles_all=int(d00 > 0 and d11 > 0),
            both_alleles_tv=int(d00t > 0 and d11t > 0),
        ))
    write(site_out / "chrom_audit.tsv", rows)


def build_hetian_background(pdict, smap, sc, ones, zeros, refs, lib, g, site_out):
    focal_ids = sorted(m for m, p in pdict.items() if p["group"] == "focal")
    bg_ids = refs[:24]  # 276 unrelated Xinjiang reference pairs
    rows = []

    def eval_pair(a, b, group_label, oa, za):
        obs_all = pm.observation(lib, smap, g, (oa, za), sc[a], sc[b], tv=False, gap=0.02)
        obs_tv = pm.observation(lib, smap, g, (oa, za), sc[a], sc[b], tv=True, gap=0.02)
        _, sa10 = pm.infer(lib, g, obs_all.score, 10)
        _, sa6 = pm.infer(lib, g, obs_all.score, 6)
        _, st4 = pm.infer(lib, g, obs_tv.score, 4)
        _, st6 = pm.infer(lib, g, obs_tv.score, 6)
        rows.append(dict(
            a=a, b=b, group=group_label,
            markers_all=len(obs_all.idx), markers_tv=len(obs_tv.idx),
            all_c10_total12=sa10["total12"], all_c10_longest=sa10["longest"], all_c10_n12=sa10["n12"],
            all_c6_total12=sa6["total12"], all_c6_longest=sa6["longest"],
            tv_c6_total12=st6["total12"], tv_c6_longest=st6["longest"],
            tv_c4_total12=st4["total12"], tv_c4_longest=st4["longest"], tv_c4_n12=st4["n12"],
        ))

    for a, b in combinations(focal_ids, 2):
        lbl = "hetian_target" if (a, b) == ("C388", "C392") else ("hetian_control" if (a, b) == ("C390", "C402") else "hetian_other")
        eval_pair(a, b, lbl, ones, zeros)
    for a, b in combinations(bg_ids, 2):
        oa = ones - (sc[a] == 1) - (sc[b] == 1)
        za = zeros - (sc[a] == 0) - (sc[b] == 0)
        eval_pair(a, b, "xinjiang_background", oa, za)

    rows.sort(key=lambda r: (-r["all_c10_total12"], -r["tv_c4_total12"], r["a"], r["b"]))
    write(site_out / "background_comparison.tsv", rows)

    bg_only = [r for r in rows if r["group"] == "xinjiang_background"]
    h_other = [r for r in rows if r["group"] == "hetian_other"]
    target, = [r for r in rows if r["group"] == "hetian_target"]
    ge_bg_c10 = sum(1 for r in bg_only if r["all_c10_total12"] >= target["all_c10_total12"])
    ge_bg_tv4 = sum(1 for r in bg_only if r["tv_c4_total12"] >= target["tv_c4_total12"])
    ge_h_c10 = sum(1 for r in h_other if r["all_c10_total12"] >= target["all_c10_total12"])
    ge_h_tv4 = sum(1 for r in h_other if r["tv_c4_total12"] >= target["tv_c4_total12"])
    print(
        f"Hetian C388xC392 background check: "
        f"all_c10={target['all_c10_total12']} cM (longest {target['all_c10_longest']}), "
        f"tv_c4={target['tv_c4_total12']} cM (longest {target['tv_c4_longest']}) | "
        f"exceedance vs 276 Xinjiang bg: all_c10={ge_bg_c10}/276, tv_c4={ge_bg_tv4}/276 | "
        f"vs 26 other Hetian pairs: all_c10={ge_h_c10}/26, tv_c4={ge_h_tv4}/26"
    )
    print("  Top 8 pairs overall in background_comparison.tsv:")
    for r in rows[:8]:
        print(f"    {r['a']:8s} x {r['b']:8s} ({r['group']:19s}) | all_c10={r['all_c10_total12']:5.1f} (max {r['all_c10_longest']:4.1f}) | tv_c6={r['tv_c6_total12']:4.1f} | tv_c4={r['tv_c4_total12']:5.1f} (n12={r['tv_c4_n12']})")


def export_dulan_panel(builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    sout = HERE / "dulan/outputs"
    focal = [r for r in read(sout / "people.tsv") if r["group"] == "focal"]
    main_pairs = {(r["a"], r["b"]): r for r in read(sout / "main_pairs.tsv") if r["pair_role"] == "focal"}
    nepal_pairs = {(r["a"], r["b"]): r for r in read(sout / "nepal_pairs.tsv") if r["pair_role"] == "focal"}
    main_wins = {(r["a"], r["b"]): r for r in read(sout / "main_windows.tsv") if r["pair_role"] == "focal"}

    rows = [dict(
        kind="panel",
        schema=1,
        name="Dulan Wayan Reservoir, Qinghai (Tubo period)",
        min_cm="4",
        build="GRCh37",
        toolkit=DISCOVERY_PIN,
        inputs=digest(OUT / "inputs.tsv"),
        measurements=digest(sout / "main_pairs.tsv"),
        protocol="study28-dulan-22-autosomes-12cm-v1",
    )]
    for p in focal:
        review = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            review.append("archive warning")
        rows.append(dict(
            kind="person",
            id=p["genetic_id"],
            master_id=p["master_id"],
            date=p["date"],
            mean_ce=p["mean_ce"],
            site=p["locality"],
            assay=p["assay"],
            archive_assessment=p["assessment"],
            review=", ".join(review) or "none",
            root=True,
            reserved=False,
        ))

    by_m = {p["master_id"]: p for p in focal}
    links = []
    for (a, b), mr in sorted(main_pairs.items()):
        nr = nepal_pairs.get((a, b), {})
        if (
            mr["status"] == "scored"
            and mr["trigger"] == "1"
            and mr["joint"] == "1"
            and mr["priority_votes"] != "NA"
            and int(mr["priority_votes"]) >= 11
            and nr.get("trigger") == "1"
            and nr.get("joint") == "1"
            and nr.get("priority_votes", "NA") != "NA"
            and int(nr["priority_votes"]) >= 11
        ):
            w = main_wins[(a, b)]
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=by_m[a]["genetic_id"],
                b=by_m[b]["genetic_id"],
                ref=f"main_windows.tsv/{a}/{b}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = sout / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(r, sort_keys=True) for r in rows) + "\n", encoding="utf-8")
    # Re-read with Discovery Panel validator to guarantee schema conformance
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == 10 and len(links) == 1, "Dulan panel export check")

    # Companion evidence.jsonl (birth ranges + reviewed unannotated 2nd-degree arm)
    sex_map = {"U": "?", "F": "F", "M": "M"}
    ev_rows = [
        dict(
            kind="birth",
            release=panel.digest,
            person=p["genetic_id"],
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=sex_map.get(p["sex"], p["sex"]),
            source="AADR v66.p1 calibrated radiocarbon burial range with age 0 to 100",
        )
        for p in focal
    ]
    for lk in links:
        a_m = [p["master_id"] for p in focal if p["genetic_id"] == lk["a"]][0]
        b_m = [p["master_id"] for p in focal if p["genetic_id"] == lk["b"]][0]
        mr = main_pairs[(a_m, b_m)]
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=lk["a"],
            b=lk["b"],
            evidence="screen_segment",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(mr["overlap"]),
            source="Study 28 adaptive + 20-seed stability + fit_trio (unannotated in AADR v66.p1 and Zhu et al. 2022)",
        ))
    (sout / "evidence.jsonl").write_text("\n".join(json.dumps(r, sort_keys=True) for r in ev_rows) + "\n", encoding="utf-8")
    print(f"Exported validated Dulan panel.jsonl (digest={panel.digest}, people={len(reloaded.people)}, links={len(links)})")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    args = ap.parse_args()

    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)

    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(dir=work_dir) as tmpdir:
        lib = pm.engine(tmpdir)
        g = pm.grid(smap)
        for site_name, pair, main_ref in (
            ("dulan", ("BB2005", "BB2011"), "tibet_qinghai"),
            ("hetian", ("C388", "C392"), "xinjiang"),
        ):
            sout = HERE / site_name / "outputs"
            pdict = {r["master_id"]: r for r in read(sout / "people.tsv")}
            order = [
                dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"])
                for p in pdict.values()
                if p["group"] == "focal" or (p["group"] == main_ref and p["representative"] == "1")
            ]
            raw = stream_aadr(args.archive / GENO, n_ind, n_markers, order)
            sub_p = {m: pdict[m] for m in pdict if pdict[m]["genetic_id"] in raw}
            dos, single = decode_calls(raw, sub_p, smap)
            refs = sorted(
                [m for m in sub_p if sub_p[m]["group"] == main_ref and single[m]],
                key=lambda m: (-int(sub_p[m]["markers"]), m),
            )[:100]
            sc = {m: np.where(dos[m] == 3, 2, dos[m] // 2).astype(np.uint8) for m in sub_p if single[m]}
            ones = sum((sc[m] == 1).astype(np.int16) for m in refs)
            zeros = sum((sc[m] == 0).astype(np.int16) for m in refs)
            build_chrom_audit(site_name, pair, smap, sc, ones, zeros, lib, g, sout)
            if site_name == "hetian":
                build_hetian_background(sub_p, smap, sc, ones, zeros, refs, lib, g, sout)

    export_dulan_panel(args.builder)


if __name__ == "__main__":
    main()
