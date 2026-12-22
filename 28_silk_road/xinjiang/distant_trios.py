#!/usr/bin/env python3
"""
Unordered 152-history trio checks (Genetic Kinship 0.2.1) and third-edge / Simutasi
audits for the distant-kinship leads surfaced in 03_adaptive_kinship/followup/:
  1. Wutulan: {C1646, C1647, C1649} (two ~3rd/4th-degree links meeting at C1647)
  2. Jierzankale: {C1220, C1227, C1230} (1st-degree C1220xC1227 + distant C1227xC1230)
  3. Tangbalesayi: {C627, C785, C787} (1st-degree C785xC787 + distant C627xC785, PROVISIONAL_PASS)
  4. Pairwise third-edge checks (C1646xC1649, C1220xC1230, C627xC787) and Simutasi (C1678xC1679)
     evaluated under both all-outside and era-matched Iron Age/Historical reference banks.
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

CANDIDATE_TRIOS = [
    ("XJ_D01", "Wutulan", ("C1646", "C1647", "C1649")),
    ("XJ_D02", "Jierzankale", ("C1220", "C1227", "C1230")),
    ("XJ_D03", "Tangbalesayi", ("C627", "C785", "C787")),
]

PAIRWISE_CHECKS = [
    ("C1646", "C1649", "wutulan_third_edge"),
    ("C1646", "C1647", "wutulan_link_a"),
    ("C1647", "C1649", "wutulan_link_b"),
    ("C1220", "C1230", "jierzankale_third_edge"),
    ("C1227", "C1230", "jierzankale_distant_link"),
    ("C627", "C787", "tangbalesayi_third_edge"),
    ("C627", "C785", "tangbalesayi_distant_link"),
    ("C1678", "C1679", "simutasi_distant_pair"),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_kinship import fit_trio, fit_unordered_trio
    from genetic_kinship.unordered import ORDERS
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
    excluded_from_refs = {u for c in clusters for u in c["members"].split(",")}
    for _, _, trio in CANDIDATE_TRIOS:
        excluded_from_refs.update(trio)
    for a, b, _ in PAIRWISE_CHECKS:
        excluded_from_refs.update((a, b))
    excluded_from_refs.update(("C388", "C392"))

    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in pdict.values()]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, order)
    dosage, is_single = decode_calls(raw_dict, pdict, smap)
    sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}
    dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)

    outside = [m for m in pdict if m not in excluded_from_refs and is_single[m]]
    ref_banks = {
        "all_outside": sorted(outside, key=lambda m: (-int(pdict[m]["markers"]), m))[:100],
        "ia_hist_outside": sorted(
            [m for m in outside if pdict[m]["era"] in ("iron_age", "historical")],
            key=lambda m: (-int(pdict[m]["markers"]), m),
        )[:100],
    }
    require(len(ref_banks["all_outside"]) >= 60 and len(ref_banks["ia_hist_outside"]) >= 60, "Too few outside refs")

    # 1. Unordered 152-history trios across BOTH reference banks
    trio_summary = []
    centre_rows = []
    for cid, site, ids in CANDIDATE_TRIOS:
        require(all(u in sc for u in ids), f"Non-single-allele member in {cid}")
        for bname, reps in ref_banks.items():
            ones = sum((sc[m] == 1).astype(np.int16) for m in reps)
            zeros = sum((sc[m] == 0).astype(np.int16) for m in reps)
            data = dict(
                chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                ones=ones, zeros=zeros,
                calls=np.column_stack([sc[u] for u in ids]),
                tv=smap.tv,
            )
            fitted, audit = fit_unordered_trio(data, ids)
            for mode in ("all", "tv"):
                group = [s for s in fitted if s["markers"] == mode and s["log_ratio"] != "NA"]
                peak = max(s["log_ratio"] for s in group)
                close = sorted([s for s in group if peak - s["log_ratio"] <= 2.0], key=lambda s: -s["log_ratio"])
                best = [s for s in group if s["best"]]
                centres_w2 = sorted({s["b"] if s["centered"] else "none" for s in close})
                # Also extract best unrelated/only-one-pair score for contrast
                one_pair = [s for s in group if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                best_one = max(one_pair, key=lambda s: s["log_ratio"])
                trio_summary.append(dict(
                    cluster_id=cid, site=site, members=",".join(sorted(ids)),
                    ref_panel=bname, ref_n=len(reps), markers=mode, sites=group[0]["sites"],
                    peak_ll=round(peak, 4),
                    top_models=",".join(s["model"] for s in best),
                    top_templates=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in best),
                    n_within_2ll=len(close),
                    centres_within_2ll=",".join(centres_w2),
                    within_2ll_models=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in close[:8]),
                    best_single_pair_model=f"{best_one['a']}-{best_one['b']}-{best_one['c']}:{best_one['template']}",
                    best_single_pair_ll=round(best_one["log_ratio"], 4),
                    gain_over_single_pair=round(peak - best_one["log_ratio"], 4),
                ))
                for ord_k in ORDERS:
                    cands = [(name.split("/")[1], s["log_ratio"]) for s in group
                             for name in s["aliases"].split(",") if name.startswith(ord_k + "/")]
                    ctop = max(v for _, v in cands)
                    a_id, b_id, c_id = [sorted(ids)[ord(ch) - 65] for ch in ord_k]
                    cnear = sorted(name for name, v in cands if ctop - v <= 2.0)
                    centre_rows.append(dict(
                        cluster_id=cid, site=site, ref_panel=bname, markers=mode,
                        order=ord_k, a=a_id, b=b_id, c=c_id,
                        peak_ll=round(ctop, 4), loss_from_global=round(peak - ctop, 4),
                        n_within_2ll=len(cnear),
                        histories=",".join(cnear[:8]),
                    ))
        print(f"Finished unordered 152-history trio {cid} ({site}: {ids})", flush=True)

    write(OUT / "distant_trios.tsv", trio_summary)
    write(OUT / "distant_trio_centres.tsv", centre_rows)

    # 2. Pairwise third-edge + Simutasi audit
    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)
    pair_rows = []
    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)
        lib = pm.engine(tmp)
        g = pm.grid(smap)
        for a, b, role in PAIRWISE_CHECKS:
            for bname, reps in ref_banks.items():
                ones = sum((sc[m] == 1).astype(np.int16) for m in reps)
                zeros = sum((sc[m] == 0).astype(np.int16) for m in reps)
                res = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
                obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
                obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
                _, sa10 = pm.infer(lib, g, obs_a.score, 10)
                _, st6 = pm.infer(lib, g, obs_t.score, 6)
                _, st4 = pm.infer(lib, g, obs_t.score, 4)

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
                    pair_rows.append(dict(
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
    write(OUT / "distant_third_edges.tsv", pair_rows)
    print(f"Wrote distant_trios ({len(trio_summary)}), centres ({len(centre_rows)}), third_edges ({len(pair_rows)})")


if __name__ == "__main__":
    main()
