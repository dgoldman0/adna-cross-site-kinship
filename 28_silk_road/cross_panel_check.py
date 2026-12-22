#!/usr/bin/env python3
"""
Score the tightest cross-panel uniparental lineage matches involving Study 28
(Dulan and Xinjiang) from the 1,000-person seven-panel pinned genetic-networks
release directly on public AADR v66.p1 (pedigree_model + genetic_kinship pairwise
degree ladder).
"""
import argparse
import csv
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

from cohort import GENO, IND, SNP
from prepare import stream_aadr
from panels import digest, write
from score import decode_calls, load_autosomal_map, verify_inputs
from followup import pairwise_degree_scores
import pedigree_model as pm


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--targets", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    verify_inputs(args.archive)
    ind = {line.split()[0]: i for i, line in enumerate((args.archive / IND).open())}
    n_ind = len(ind)
    snp_path = args.archive / SNP
    n_m = sum(1 for _ in snp_path.open())
    smap = load_autosomal_map(snp_path)

    targets = list(csv.DictReader(args.targets.open(), delimiter="\t"))
    keys = {(tuple(sorted([r["id_a"], r["id_b"]])), r["system"]) for r in targets}
    if len(keys) != len(targets) or not targets:
        raise ValueError("Duplicate or empty comparison list")
    xj_ppl = list(csv.DictReader((HERE / "xinjiang/outputs/people.tsv").open(), delimiter="\t"))
    need = {r["id_a"] for r in targets} | {r["id_b"] for r in targets}
    refs = [r["genetic_id"] for r in sorted(xj_ppl, key=lambda x: -int(x["markers"])) if r["genetic_id"] not in need][:60]
    all_gids = sorted(need | set(refs))
    if set(all_gids) - ind.keys() or len(refs) != 60:
        raise ValueError("Incomplete reference or target roster")
    order = [dict(source_row=ind[g], genetic_id=g) for g in all_gids]
    raw = stream_aadr(args.archive / GENO, n_ind, n_m, order)
    pdict = {g: dict(genetic_id=g) for g in all_gids}
    dos, is_single = decode_calls(raw, pdict, smap)
    sc = {g: np.where(dos[g] == 3, 2, dos[g] // 2).astype(np.uint8) for g in all_gids if is_single[g]}
    ref_sc = [g for g in refs if g in sc]
    if need - sc.keys() or len(ref_sc) != 60:
        raise ValueError(f"Check non-single-allele samples: {set(all_gids) - sc.keys()}")
    ones = sum((sc[g] == 1).astype(np.int16) for g in ref_sc)
    zeros = sum((sc[g] == 0).astype(np.int16) for g in ref_sc)
    dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)
    fams = trio_families()

    out_rows = []
    with TemporaryDirectory() as td:
        lib = pm.engine(Path(td))
        g = pm.grid(smap)
        for r in targets:
            a, b = r["id_a"], r["id_b"]
            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
            _, sa10 = pm.infer(lib, g, obs_a.score, 10)
            _, st4 = pm.infer(lib, g, obs_t.score, 4)
            res = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
            ba, lra = max(res["all"][1].items(), key=lambda kv: kv[1])
            bt, lrt = max(res["tv"][1].items(), key=lambda kv: kv[1])
            out_rows.append(dict(
                id_a=a, id_b=b, net_a=r["net_a"], net_b=r["net_b"],
                system=r["system"], match_type=r["match_type"], shared=r["shared"],
                birth_gap_yr=r["birth_gap"],
                thinned_all=len(obs_a.idx), thinned_tv=len(obs_t.idx),
                pm_all_c10_total12=sa10["total12"], pm_all_c10_longest=sa10["longest"],
                pm_tv_c4_total12=st4["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3),
                gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
            ))
    out_rows.sort(key=lambda x: (-x["pm_all_c10_total12"], -x["pm_tv_c4_total12"], -x["gk_tv_llr"], -x["gk_all_llr"]))
    write(OUT / "cross_panel_lineage_scores.tsv", out_rows)
    write(OUT / "cross_panel_references.tsv",
          [dict(genetic_id=g, target_sha256=digest(args.targets)) for g in ref_sc])
    print(f"Scored {len(out_rows)} / {len(targets)} single-allele pairs (refs={len(ref_sc)}):")
    for r in out_rows[:18]:
        print(f"  {r['id_a']:12s} ({r['net_a']:11s}) x {r['id_b']:12s} ({r['net_b']:11s}) [{r['system']}={r['shared']:12s} gap={r['birth_gap_yr']:3s}] | mk={r['thinned_all']:5d} pm_a10={r['pm_all_c10_total12']:5.1f} pm_tv4={r['pm_tv_c4_total12']:5.1f} | all={r['gk_all_best']}({r['gk_all_llr']:5.1f}) tv={r['gk_tv_best']}({r['gk_tv_llr']:5.1f})")
    n_pos = sum(1 for r in out_rows if r["pm_all_c10_total12"] > 0 or r["pm_tv_c4_total12"] > 0 or r["gk_tv_llr"] >= 5.0)
    print(f"Pairs with pm_a10>0 OR pm_tv4>0 OR gk_tv_llr>=5: {n_pos} / {len(out_rows)}")
    for r in out_rows:
        if {r["id_a"].split(".")[0], r["id_b"].split(".")[0]} == {"C1650", "I10944"}:
            print("C1650 x I10944 (Himera N-Y147969):", r)


if __name__ == "__main__":
    main()
