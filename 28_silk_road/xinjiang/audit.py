#!/usr/bin/env python3
"""
Targeted era-stratified audit for Substudy 28C (28_silk_road/xinjiang/):
  1. Cross-site leads (C1701xC3349, C2032xC2043, C1235xC1633) and the
     Bronze Age Chaganguole genome-only trigger (C2043xC2045) evaluated under
     both all-Xinjiang (n=100) and era-matched (Bronze Age n=23 / IA+Hist n=88)
     single-allele reference banks.
  2. Missing third edges of the two 3-person Zaghunluq (Zhagunluke) families:
     C3671xC830 (XJ_C10) and C814xC822 (XJ_C15), plus genome-wide ref/alt
     balance for C812xC822 (whose narrow 140-site chr5 consensus window had
     r11_excess = -2.61).
"""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(STUDY),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import GENO, IND, SNP, require
from prepare import stream_aadr
from panels import read, write
import pedigree_model as pm
from score import decode_calls, load_autosomal_map
from followup import pairwise_degree_scores


TARGETS = [
    ("C1701", "C3349", "cross_site_ba_80km", ("all100", "ba_only")),
    ("C2032", "C2043", "cross_site_1700yr_gap", ("all100", "ba_only", "ia_hist")),
    ("C1235", "C1633", "cross_site_378yr_gap", ("all100", "ia_hist")),
    ("C2043", "C2045", "within_site_ba_genome_only", ("all100", "ba_only")),
    ("C3671", "C830", "xj_c10_third_edge", ("all100", "ia_hist")),
    ("C814", "C822", "xj_c15_third_edge", ("all100", "ia_hist")),
    ("C812", "C822", "xj_c15_window_r11_check", ("all100", "ia_hist")),
]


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
    smap = load_autosomal_map(snp_path)
    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)

    pdict = {r["master_id"]: r for r in read(OUT / "people.tsv")}
    clusters = read(OUT / "clusters.tsv")
    in_cluster = {u for c in clusters for u in c["members"].split(",")}

    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in pdict.values()]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, order)
    dosage, is_single = decode_calls(raw_dict, pdict, smap)
    sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}
    dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)

    outside = [m for m in pdict if m not in in_cluster and is_single[m]]
    ref_banks = {
        "all100": sorted(outside, key=lambda m: (-int(pdict[m]["markers"]), m))[:100],
        "ba_only": sorted(
            [m for m in outside if pdict[m]["era"] == "bronze_age" and m not in ("C1701", "C3349")],
            key=lambda m: (-int(pdict[m]["markers"]), m),
        ),
        "ia_hist": sorted(
            [m for m in outside if pdict[m]["era"] in ("iron_age", "historical")],
            key=lambda m: (-int(pdict[m]["markers"]), m),
        )[:100],
    }

    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)
        lib = pm.engine(tmp)
        g = pm.grid(smap)
        for a, b, role, bank_names in TARGETS:
            for bname in bank_names:
                reps = [m for m in ref_banks[bname] if m not in (a, b)]
                ones = sum((sc[m] == 1).astype(np.int16) for m in reps)
                zeros = sum((sc[m] == 0).astype(np.int16) for m in reps)
                res = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
                obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
                obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
                _, sa10 = pm.infer(lib, g, obs_a.score, 10)
                _, st6 = pm.infer(lib, g, obs_t.score, 6)
                _, st4 = pm.infer(lib, g, obs_t.score, 4)

                # Genome-wide ref/alt balance (all and TV, ref depth >= 14)
                tot = ones + zeros
                m_all = (sc[a] < 2) & (sc[b] < 2) & (tot >= 14)
                m_tv = m_all & smap.tv
                f_all = ones[m_all] / tot[m_all]
                xa, xb = sc[a][m_all].astype(float), sc[b][m_all].astype(float)
                d00_all = float(((1.0 - xa) * (1.0 - xb) - (1.0 - f_all) ** 2).sum())
                d11_all = float((xa * xb - f_all ** 2).sum())
                f_tv = ones[m_tv] / tot[m_tv]
                xat, xbt = sc[a][m_tv].astype(float), sc[b][m_tv].astype(float)
                d00_tv = float(((1.0 - xat) * (1.0 - xbt) - (1.0 - f_tv) ** 2).sum())
                d11_tv = float((xat * xbt - f_tv ** 2).sum())

                for mode, (nsites, scs) in res.items():
                    best = max(scs, key=scs.get)
                    rows.append(dict(
                        a=a, b=b, role=role, ref_panel=bname, ref_n=len(reps),
                        markers=mode, sites=nsites, best_model=best,
                        lr_best=round(scs[best], 4),
                        lr_onlyAB_1=round(scs["onlyAB_1"], 4),
                        lr_onlyAB_2=round(scs["onlyAB_2"], 4),
                        lr_onlyAB_3=round(scs["onlyAB_3"], 4),
                        lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                        pm_all_c10_total12=sa10["total12"],
                        pm_all_c10_longest=sa10["longest"],
                        pm_tv_c6_total12=st6["total12"],
                        pm_tv_c4_total12=st4["total12"],
                        gw_d00=round(d00_all if mode == "all" else d00_tv, 2),
                        gw_d11=round(d11_all if mode == "all" else d11_tv, 2),
                        gw_both_alleles=int((d00_all > 0 and d11_all > 0) if mode == "all" else (d00_tv > 0 and d11_tv > 0)),
                    ))
    write(OUT / "targeted_audit.tsv", rows)
    print(f"Wrote {len(rows)} rows to {OUT / 'targeted_audit.tsv'}")


if __name__ == "__main__":
    main()
