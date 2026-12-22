#!/usr/bin/env python3
"""
Targeted deep audit of unrecorded / boundary leads from Study 15 (15_eurasian_steppe):
  - Xiongnu Mongolia:
      ATS001 x DA39   (348 km cross-site, ratio=0.9588, z=6.36, 20/20)
      AST001 x SKT009 (13.6 km cross-site, unrecorded 6th edge of I1a clan)
      CHN016 x I6232  (Ulaangom Grave #48 cross-study pair, Y=Q-Y145452)
      I6356  x I7022  (Ulaangom distant lead, 21.86 cM 4-way, 22/22 LOCO)
      ULN006 x ULN007 & ULN007 x ULN010 (Ulaanzuukh multi-period undated controls)
  - Iron Age Kazakhstan:
      BSB002 x MJ-56  (160.5 km Kazakhstan-Russia cross-study Sarmatian pair, mt=U5b2c)
      KBU002 x KBU003 (Kaynbulak-2 low-overlap genome trigger, mt=I4a)
      SGZ001 x SGZ002 (Segizsay distant lead, 28.96 cM 4-way, 4 segments, 22/22 LOCO)

For every target pair, evaluates:
  1. 22-autosome identity min/max normalized mismatch ratio (duplicate-skeleton guard).
  2. 4-way fwd/rev x all/TV un-gated Stage-2 pHMM intersection (using main or external fit).
  3. pedigree_model (all c10, tv c6, tv c4), genetic_kinship pairwise degree ladder +
     22-chr LOCO, and 6-class substitution audit (genome-wide + inside 4-way intervals)
     under BOTH:
       (a) regional_outside: top outside focal/regional single-allele peers
       (b) nearest_ancestry: 30 closest-ancestry outside peers by mean genome-wide
           transversion mismatch to the pair (directly testing ancestry stratification).
"""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import GENO, IND, SNP, require
from prepare import stream_aadr
from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit, ungated_stage2_phmm


def intersect_intervals(track_lists):
    by_chr = []
    for trs in track_lists:
        d = defaultdict(list)
        for tr in trs:
            d[tr["chrom"]].append((float(tr["start_cm"]), float(tr["end_cm"])))
        by_chr.append(d)
    common = []
    for c in range(1, 23):
        cur = by_chr[0].get(c, [])
        if not cur:
            continue
        for nxt_map in by_chr[1:]:
            nxt = nxt_map.get(c, [])
            merged = []
            for s1, e1 in cur:
                for s2, e2 in nxt:
                    lo, hi = max(s1, s2), min(e1, e2)
                    if hi - lo >= 12.0:
                        merged.append((lo, hi))
            cur = merged
            if not cur:
                break
        for lo, hi in cur:
            common.append((c, round(lo, 2), round(hi, 2), round(hi - lo, 2)))
    common.sort(key=lambda x: (-x[3], x[0], x[1]))
    return common

TARGETS = {
    "xiongnu_mongolia": [
        ("ATS001", "DA39", "main", "xsite_348km_boundary"),
        ("AST001", "SKT009", "main", "xsite_clan_unrecorded"),
        ("CHN016", "I6232", "main", "ulaangom_grave48_xstudy"),
        ("I6356", "I7022", "main", "ulaangom_distant_4way"),
        ("ULN006", "ULN007", "main", "ulaanzuukh_undated_audit"),
        ("ULN007", "ULN010", "main", "ulaanzuukh_undated_audit"),
    ],
    "iron_age_kazakhstan": [
        ("BSB002", "MJ-56", "external", "xborder_160km_xstudy"),
        ("KBU002", "KBU003", "main", "kaynbulak_low_overlap"),
        ("SGZ001", "SGZ002", "main", "segizsay_distant_4way"),
    ],
}


def pair_chr_identity(dosage, smap, a, b, centers_by_chr):
    ratios = []
    xa, xb = dosage[a], dosage[b]
    for c in range(1, 23):
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        aa, bb = xa[lo:hi], xb[lo:hi]
        m = (aa != 3) & (bb != 3)
        if not m.any():
            continue
        ga = aa[m].astype(np.float64) * 0.5
        gb = bb[m].astype(np.float64) * 0.5
        rate = float(np.mean(ga + gb - 2.0 * ga * gb))
        ratios.append(rate / centers_by_chr[c])
    if not ratios:
        return 0, "NA", "NA"
    return len(ratios), round(min(ratios), 6), round(max(ratios), 6)


def nearest_outside_refs(a, b, sc, smap, candidates, k=30):
    """Select k outside candidates with lowest mean transversion mismatch to {a, b}."""
    tv = smap.tv
    xa = sc[a][tv]
    xb = sc[b][tv]
    scored = []
    for m in candidates:
        xm = sc[m][tv]
        ma = (xa != 2) & (xm != 2)
        mb = (xb != 2) & (xm != 2)
        if ma.sum() < 5000 or mb.sum() < 5000:
            continue
        ra = float((xa[ma] != xm[ma]).mean())
        rb = float((xb[mb] != xm[mb]).mean())
        scored.append((0.5 * (ra + rb), m, ra, rb))
    scored.sort()
    chosen = [m for _, m, _, _ in scored[:k]]
    mean_dist = round(float(np.mean([d for d, _, _, _ in scored[:k]])), 5) if scored[:k] else "NA"
    return chosen, mean_dist


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    fams = trio_families()
    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)
    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)

    # Stream all assays needed across both substudies
    sub_people, unique_order = {}, {}
    for sname in TARGETS:
        pdict = {r["master_id"]: r for r in read(HERE / sname / "outputs/people.tsv")}
        sub_people[sname] = pdict
        for p in pdict.values():
            unique_order[p["genetic_id"]] = dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"])

    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, list(unique_order.values()))
    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)
    audit_rows, sub_rows = [], []

    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)
        lib = pm.engine(tmp)
        g = pm.grid(smap)
        dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)

        for sname, pair_list in TARGETS.items():
            out_dir = HERE / sname / "outputs"
            pdict = sub_people[sname]
            centers = {int(r["chrom"]): float(r["median"]) for r in read(out_dir / "identity_centers.tsv")}
            dosage, is_single = decode_calls(raw_dict, pdict, smap)
            sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}

            # Exclude all ordinary cluster members and target individuals from reference banks
            clusters = read(out_dir / "clusters.tsv")
            in_clusters = {u for c in clusters for u in c["members"].split(",")}
            for a, b, _, _ in pair_list:
                in_clusters.update((a, b))
            # Also exclude known external relatives
            ext_leads = read(out_dir / "external_leads.tsv")
            for r in ext_leads:
                if r["trigger"] == "1":
                    in_clusters.update((r["a"], r["b"]))

            outside_all = [m for m in pdict if m not in in_clusters and m in sc]
            focal_outside = sorted([m for m in outside_all if pdict[m]["group"] == "focal"],
                                   key=lambda m: (-int(pdict[m]["markers"]), m))[:100]

            # Build needed adaptive fits for 4-way pHMM (main and/or external)
            fits_needed = {fn for _, _, fn, _ in pair_list}
            fit_cache = {}
            for fn in sorted(fits_needed):
                if fn == "main":
                    slist = [p for p in pdict.values() if p["group"] == "focal"]
                else:
                    grp_ext = "external_altai" if sname == "xiongnu_mongolia" else "external_steppe"
                    slist = [p for p in pdict.values() if p["group"] in ("focal", grp_ext)]
                rtsv = tmp / f"{sname}_{fn}.tsv"
                write(rtsv, slist)
                npz = pack_npz(tmp / f"{sname}_{fn}.npz", slist, raw_dict, snp_sha)
                po = load_panel(rtsv, npz, snp_path)
                sums = moments(po)
                fo = cross_fit(sums)
                apply_quality(fo, po.rows)
                fit_cache[fn] = (po, fo, {r["master_id"]: i for i, r in enumerate(po.rows)})

            for a, b, fn, tag in pair_list:
                require(a in sc and b in sc, f"Non-single-allele pair {a}x{b}")
                n_chr, id_min, id_max = pair_chr_identity(dosage, smap, a, b, centers)
                po, fo, offs = fit_cache[fn]
                ia, ib = sorted((offs[a], offs[b]))
                fwd_tr = ungated_stage2_phmm(po, fo, ia, ib, reverse=False)
                rev_tr = ungated_stage2_phmm(po, fo, ia, ib, reverse=True)
                tracks = [
                    [t for t in fwd_tr if t["mode"] == "all"],
                    [t for t in fwd_tr if t["mode"] == "tv"],
                    [t for t in rev_tr if t["mode"] == "all"],
                    [t for t in rev_tr if t["mode"] == "tv"],
                ]
                common = intersect_intervals(tracks)
                longest_c = common[0][3] if common else 0.0
                total_c = round(sum(x[3] for x in common), 2)
                c_str = ",".join(f"{c}:{s}-{e}" for c, s, e, _ in common) if common else "-"

                near_refs, near_dist = nearest_outside_refs(a, b, sc, smap, outside_all, k=30)
                banks = [("regional_outside", focal_outside, "NA"), ("nearest_ancestry_30", near_refs, near_dist)]

                for bname, reps, mdist in banks:
                    ones = sum((sc[m] == 1).astype(np.int16) for m in reps)
                    zeros = sum((sc[m] == 0).astype(np.int16) for m in reps)
                    obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
                    obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
                    _, sa10 = pm.infer(lib, g, obs_a.score, 10)
                    _, st6 = pm.infer(lib, g, obs_t.score, 6)
                    _, st4 = pm.infer(lib, g, obs_t.score, 4)

                    res = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
                    ba, lra = max(res["all"][1].items(), key=lambda kv: kv[1])
                    bt, lrt = max(res["tv"][1].items(), key=lambda kv: kv[1])

                    la_cnt, lt_cnt = 0, 0
                    for omit in range(1, 23):
                        r_o = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros, exclude=(omit,))
                        la_cnt += int(max(r_o["all"][1], key=r_o["all"][1].get) == ba)
                        lt_cnt += int(max(r_o["tv"][1], key=r_o["tv"][1].get) == bt)

                    # 6-class substitution audit genome-wide and inside common_4way
                    g_subs = substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, np.ones(len(smap.chrom), bool), "genome")
                    for sr in g_subs:
                        sub_rows.append(dict(substudy=sname, tag=tag, ref_bank=bname, **sr))
                    g_tv_ratios = [sr["ratio"] for sr in g_subs if sr["is_tv"] == 1 and sr["ratio"] != "NA"]
                    g_tv_mean = round(float(np.mean(g_tv_ratios)), 4) if g_tv_ratios else "NA"

                    c_tv_mean = "NA"
                    c_both = 0
                    if common:
                        cmask = np.zeros(len(smap.chrom), bool)
                        for c, s_cm, e_cm, _ in common:
                            cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                        c_subs = substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, cmask, "common_4way")
                        for sr in c_subs:
                            sub_rows.append(dict(substudy=sname, tag=tag, ref_bank=bname, **sr))
                        c_tv_r = [sr["ratio"] for sr in c_subs if sr["is_tv"] == 1 and sr["ratio"] != "NA"]
                        c_tv_mean = round(float(np.mean(c_tv_r)), 4) if c_tv_r else "NA"
                        c_both = sum(int(sr["both_alleles"]) for sr in c_subs)

                    audit_rows.append(dict(
                        substudy=sname, tag=tag, a=a, b=b, phmm_fit=fn,
                        id_autosomes=n_chr, id_min=id_min, id_max=id_max,
                        common_4way_n=len(common), common_4way_longest_cm=longest_c, common_4way_total_cm=total_c,
                        common_4way_intervals=c_str,
                        ref_bank=bname, ref_n=len(reps), mean_ref_tv_dist=mdist,
                        genome_tv_ratio_mean=g_tv_mean, common_4way_tv_ratio_mean=c_tv_mean,
                        common_4way_both_alleles_classes=c_both,
                        pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"], pm_tv_c4_total12=st4["total12"],
                        gk_all_best=ba, gk_all_llr=round(lra, 4), gk_tv_best=bt, gk_tv_llr=round(lrt, 4),
                        loco_all_same=la_cnt, loco_tv_same=lt_cnt,
                    ))
                print(f"Audited {sname} {a}x{b} ({tag}): id=[{id_min},{id_max}], 4way={longest_c}cM ({len(common)} segs)", flush=True)

    (HERE / "outputs").mkdir(parents=True, exist_ok=True)
    write(HERE / "outputs/targeted_audits.tsv", audit_rows)
    write(HERE / "outputs/targeted_audit_substitutions.tsv", sub_rows)
    print("TARGETED AUDITS COMPLETE!")


if __name__ == "__main__":
    main()
