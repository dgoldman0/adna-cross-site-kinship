#!/usr/bin/env python3
"""Targeted complete Stage-2 audit for Study 46 (46_network_sweep):
Runs full local-ancestry-matched 4-way pHMM, pedigree_model, Genetic Kinship pairwise ladder,
22-chromosome LOCO, and 6-class substitution audit (genome-wide and inside 4-way tracts) on:
  - ALL cross-site (km >= 10) cross-panel autosomal triggers (contemporary and diachronic),
  - ALL 16 lineage-nominated exact <=180 yr cross-panel pairs (dual_exact + lineage_exact),
  - ALL non-(carpathian_migration x jewish) within-site cross-panel seam triggers (Tarquinia,
    Oylum Höyük, Winterbourne Kingston),
writing complete uncapped results to outputs/cross_site_and_seam_audit.tsv,
outputs/cross_site_loco.tsv, and outputs/cross_site_substitutions.tsv.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
    str(HERE),
]
from cohort import ANNO, GENO, IND, SNP
from prepare import stream_aadr
from panels import read, write
import pedigree_model as pm
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit
from scan_autosomal import RELEASE, km_dist, ungated_pair_phmm_4way


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    args = ap.parse_args()

    t0 = monotonic()
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")

    ind_row = {}
    with (args.archive / IND).open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    # Collect target pairs: ALL cross-site triggers + ALL non-(carp x jewish) triggers + ALL lineage-nominated pairs
    pairs = {}
    for r in read(OUT / "cross_panel_triggers.tsv"):
        is_cj_same = ({r["panels_a"], r["panels_b"]} == {"carpathian_migration", "jewish"}
                      and r["km"] != "NA" and float(r["km"]) < 10.0)
        if is_cj_same:
            continue
        k = tuple(sorted((r["a"], r["b"])))
        cat = "cross_site_trigger" if (r["km"] != "NA" and float(r["km"]) >= 10.0) else "within_site_seam"
        pairs[k] = dict(r, audit_category=cat)

    for r in read(OUT / "lineage_exact_180yr.tsv"):
        if r["oof_z_all"] in ("not_in_aadr2m", "low_overlap"):
            continue
        rv, zv, ztv = float(r["oof_ratio_all"]), float(r["oof_z_all"]), float(r["oof_z_tv"])
        is_dual = (r["dual_exact_y_mt"] == "1")
        is_lin = (rv <= 0.975 and zv >= 3.5 and ztv >= 2.0)
        if not (is_dual or is_lin):
            continue
        k = tuple(sorted((r["a"], r["b"])))
        if k not in pairs:
            pairs[k] = dict(
                a=k[0], b=k[1],
                master_a=r["master_a"], master_b=r["master_b"],
                panels_a=r["panels_a"], panels_b=r["panels_b"],
                site_a=r["site_a"], site_b=r["site_b"],
                date_a=r["date_a"], date_b=r["date_b"],
                min_birth_gap_yr=r["min_birth_gap_yr"],
                overlap_all=r["aadr_overlap_all"], overlap_tv=r["aadr_overlap_tv"],
                oof_ratio_all=r["oof_ratio_all"], oof_ratio_tv=r["oof_ratio_tv"],
                oof_z_all=r["oof_z_all"], oof_z_tv=r["oof_z_tv"],
                nomination="dual_exact" if is_dual else f"lineage_exact_{r['system']}:{r['branch']}",
                audit_category="dual_exact_lineage" if is_dual else "lineage_exact_elevated_z",
            )

    print(f"Selected {len(pairs)} priority cross-panel pairs for uncapped Stage-2 audit", flush=True)

    # Identify primary panel per person in registry & pick 30 high-coverage unrelated refs per needed panel
    needed_panels = set()
    needed_ids = set()
    def primary_net(pid):
        return next((pn for pn in panel.people[pid]["networks"] if pn != "jewish"), "jewish")

    for (a, b) in pairs:
        needed_ids.add(a); needed_ids.add(b)
        needed_panels.add(primary_net(a)); needed_panels.add(primary_net(b))

    anno_meta = {}
    panel_pool = defaultdict(list)
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) < 48 or r[0] not in panel.people or r[0] not in ind_row:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            m_cnt = int(r[26]) if r[26].isdigit() else 0
            anno_meta[r[0]] = dict(
                country=r[16], lat=lat, lon=lon, pub=r[6], lib=r[44], fam=r[31],
                markers=m_cnt, y=r[34], mt=r[38], sex=r[30],
            )
            pn = primary_net(r[0])
            if pn in needed_panels and r[31] in ("", "..", "n/a", "None", "n/a (no relatives detected)") and "minus" not in r[44].lower():
                panel_pool[pn].append((m_cnt, r[0]))

    panel_refs = {}
    for pn, lst in panel_pool.items():
        lst.sort(key=lambda x: (-x[0], x[1]))
        panel_refs[pn] = [pid for _, pid in lst[:30]]
        needed_ids.update(panel_refs[pn])

    needed_sorted = sorted(needed_ids)
    print(f"Streaming {len(needed_sorted)} genomes (endpoints + local panel refs)...", flush=True)

    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    n_snp = sum(1 for _ in snp_path.open())
    n_auto = len(smap.idx)

    targets = [dict(source_row=ind_row[pid], genetic_id=pid) for pid in needed_sorted]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    rng_het = np.random.default_rng(2026)
    sc = {}
    for pid in needed_sorted:
        packed = raw_dict[pid]
        arr = ((packed[:, None] >> shifts) & 3).ravel()[smap.idx]
        row = np.full(n_auto, 2, dtype=np.uint8)
        row[arr == 0] = 0
        row[arr == 2] = 1
        het = (arr == 1)
        if het.any():
            row[het] = rng_het.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
        sc[pid] = row
    del raw_dict

    ref_cache = {}
    def get_refs(pa_n, pb_n):
        k = tuple(sorted((pa_n, pb_n)))
        if k not in ref_cache:
            r_ids = sorted(set(panel_refs.get(k[0], [])) | set(panel_refs.get(k[1], [])))
            sub = np.stack([sc[u] for u in r_ids])
            ref_cache[k] = ((sub == 1).sum(axis=0, dtype=np.int16), (sub == 0).sum(axis=0, dtype=np.int16), len(r_ids))
        return ref_cache[k]

    fams = trio_families()
    dummy = np.full(n_auto, 2, dtype=np.uint8)

    with TemporaryDirectory(prefix="study46_xs_") as td:
        lib = pm.engine(Path(td))
        g = pm.grid(smap)
        out_rows, loco_rows, sub_rows = [], [], []
        for (a, b), r in sorted(pairs.items(), key=lambda kv: (kv[1]["audit_category"], -float(kv[1]["oof_z_tv"]))):
            ones, zeros, n_refs = get_refs(primary_net(a), primary_net(b))
            sc_a, sc_b = sc[a], sc[b]
            common = ungated_pair_phmm_4way(smap, sc_a, sc_b, ones, zeros, min_cm=8.0)
            longest = common[0][3] if common else 0.0
            tot8 = round(sum(x[3] for x in common), 2)
            tot12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
            cstr = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=True, gap=0.02)
            _, sa10 = pm.infer(lib, g, obs_a.score, 10)
            _, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            # Always run full 6-class genome-wide substitution audit + 22-chr LOCO if any positive GK or 4-way signal!
            gs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, np.ones(n_auto, bool), "genome")
            sub_rows.extend(gs)
            g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
            gmed = round(float(np.median(g_rats)), 4) if g_rats else "NA"
            g_both = sum(int(x["both_alleles"]) for x in gs)
            n_sub_4way = 0
            if common:
                cmask = np.zeros(n_auto, bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                cs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, cmask, "common_4way")
                sub_rows.extend(cs)
                n_sub_4way = sum(int(x["both_alleles"]) for x in cs)

            la_s, lt_s = "NA", "NA"
            if longest >= 8.0 or (lra >= 10.0 and lrt >= 4.0):
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                    boa = max(r_o["all"][1], key=r_o["all"][1].get)
                    bot = max(r_o["tv"][1], key=r_o["tv"][1].get)
                    la_cnt += int(boa == ba); lt_cnt += int(bot == bt)
                    for mk, bm, scs in (("all", boa, r_o["all"][1]), ("tv", bot, r_o["tv"][1])):
                        loco_rows.append(dict(a=a, b=b, omitted_chr=omit, markers=mk, best_model=bm, lr_best=round(scs[bm], 4)))
                la_s, lt_s = la_cnt, lt_cnt

            ma, mb = anno_meta.get(a, {}), anno_meta.get(b, {})
            km = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
            out_rows.append(dict(
                audit_category=r["audit_category"], nomination=r["nomination"],
                a=a, b=b, panels_a=r["panels_a"], panels_b=r["panels_b"],
                country_a=ma.get("country", ""), country_b=mb.get("country", ""),
                site_a=r["site_a"], site_b=r["site_b"], km=km if km is not None else "NA",
                date_a=r["date_a"], date_b=r["date_b"], min_birth_gap_yr=r["min_birth_gap_yr"],
                y_a=ma.get("y", ""), y_b=mb.get("y", ""), mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
                overlap_all=r["overlap_all"], overlap_tv=r["overlap_tv"],
                oof_ratio_all=r["oof_ratio_all"], oof_ratio_tv=r["oof_ratio_tv"],
                oof_z_all=r["oof_z_all"], oof_z_tv=r["oof_z_tv"],
                local_refs=n_refs, common_4way_longest_cm=longest,
                common_4way_total8_cm=tot8, common_4way_total12_cm=tot12,
                common_4way_intervals=cstr,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3), gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
                loco_all_same=la_s, loco_tv_same=lt_s,
                sub_genome_med_ratio=gmed, sub_genome_both=g_both, sub_4way_both=n_sub_4way,
            ))

    write(OUT / "cross_site_and_seam_audit.tsv", out_rows)
    write(OUT / "cross_site_loco.tsv", loco_rows, ["a", "b", "omitted_chr", "markers", "best_model", "lr_best"])
    write(OUT / "cross_site_substitutions.tsv", sub_rows, ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"])
    print(f"Done in {monotonic()-t0:.1f}s ({len(out_rows)} audited pairs)", flush=True)
    for row in out_rows:
        print(
            f"  [{row['audit_category']:24s}] {row['a']:13s} ({row['panels_a'][:14]:14s}) x {row['b']:13s} ({row['panels_b'][:14]:14s}) "
            f"km={str(row['km']):7s} gap={str(row['min_birth_gap_yr']):4s} z={row['oof_z_all']}/{row['oof_z_tv']} | "
            f"4way={row['common_4way_total8_cm']}({row['common_4way_longest_cm']}) pm={row['pm_all_c10_total12']}/{row['pm_tv_c6_total12']} "
            f"gk={row['gk_all_best']}({row['gk_all_llr']})/{row['gk_tv_best']}({row['gk_tv_llr']}) "
            f"loco={row['loco_all_same']}/{row['loco_tv_same']} gmed={row['sub_genome_med_ratio']} gb={row['sub_genome_both']}/6 4b={row['sub_4way_both']}/6"
        )


if __name__ == "__main__":
    main()
