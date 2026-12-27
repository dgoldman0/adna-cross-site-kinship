"""Audit selection and test the maternal predictions for one Austrian burial."""
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"13_parental_transmission"))
from interval_review import (AADR, K3, ROOT, OLD, Review, archive, audit, cli, controls,
                             local, read, setup, write)
from cohort import DIPLOID, FAMILY, COLUMNS, eligible
from extract import IND, SNP, public_rows
from inheritance import paternal_calls

TARGET = "I25329.AG"
LOCUS = "K3_MAT_BOTH_c01_13"


def selection(args, linked, held, relations, pins):
    pairs = {frozenset([r["a"], r["b"]]): (r["relationship"], r["parent"]) for r in relations}
    for p in FAMILY[:2]:
        for child in FAMILY[2:]:
            assert pairs[frozenset([p, child])] == ("parent_child", p)
    assert pairs[frozenset(FAMILY[2:])][0] == "full_sibling"
    files = [ROOT/x/"outputs/people.tsv" for x in ("59_central_europe_neolithic_ca",
             "64_global_coverage_expansion/08_siberia_far_east")]
    for path in files:
        local(path, pins)
    people = {r["genetic_id"]: r for r in read(files[0])}
    t = people[TARGET]
    assert t["primary_rep"] == TARGET and t["sex"] == "F" and t["site"] == "Asparn Schletz"
    assert t["assessment"] == "Pass" and t["tv_only_guard"] == "0" and TARGET not in linked
    others = {g: r for g, r in sorted(people.items()) if g != TARGET and eligible(r, t, "LBK", linked)}
    roster = [dict(role="target" if r is t else "peer", **{k: r[k] for k in COLUMNS})
              for r in [t, *others.values()]]
    roster += [dict(role="replicate", **{k: r[k] for k in COLUMNS})
               for r in read(files[1]) if r["genetic_id"] in FAMILY]
    assert len(roster) == len({r["master_id"] for r in roster}) == 65
    assert not {r["genetic_id"] for r in roster} & held
    for r in roster:
        if r["genetic_id"] != TARGET:
            assert not (r["site"] == t["site"] and r["skeletal_code"] == t["skeletal_code"])
    write(args.out/"roster.tsv", roster)
    primary = [g for g, r in others.items() if r["assay"] == t["assay"]]
    pools = dict(primary=primary, same_site=[g for g in primary if others[g]["site"] == t["site"]],
                 same_group=[g for g in primary if others[g]["aadr_group"] == t["aadr_group"]],
                 all_assays=list(others), other_sites=[g for g in primary if others[g]["site"] != t["site"]])
    assert len(primary) == 45
    return roster, pools


def genotypes(args, pins, roster, sc, pg):
    ground = K3/"outputs/inputs.tsv"
    local(ground, pins)
    prior = {r["input_id"]: r["sha256"] for r in read(ground)}
    saved = {r["input_id"]: r["sha256"] for r in read(OLD/"outputs/inputs.tsv")}
    for name in (IND, "2M.geno.zst"):
        archive(args.aadr/name, name, AADR, pins, prior[name])
    smap = sc.load_allelic_map(args.snp, exclude_regions=False)
    ids = [r["genetic_id"] for r in roster]
    raw = public_rows(args.aadr/IND, args.aadr/"2M.geno.zst", set(ids+DIPLOID), smap.total_markers)
    for name in ("diploid_karasuk3", "target_32panel_dated"):
        path = args.cache/name
        for key in ("panel.tsv", "panel.npz", "markers.snp"):
            file = name+"/"+key
            archive(path/key, file, "Study 63 public bundle", pins, saved[file])
        with np.load(path/"panel.npz", allow_pickle=False) as z:
            assert str(z["snp_sha256"]) == saved[SNP]
            names = list(z["genetic_id"])
            assert names == [r["genetic_id"] for r in read(path/"panel.tsv")]
            assert len(names) == len(set(names))
            arr = z["packed_mat"]
            for g in DIPLOID if name == "diploid_karasuk3" else [g for g in ids if g not in FAMILY]:
                assert np.array_equal(sc.unpack_subset(raw[g][None,:], np.array([0]), smap.idx),
                                      sc.unpack_subset(arr, np.array([names.index(g)]), smap.idx)), g
            del arr
    calls = {g: sc.unpack_subset(v[None, :], np.array([0]), smap.idx)[0] for g, v in raw.items()}
    rep = []
    for g, h in zip(DIPLOID, FAMILY):
        x, y = calls[g], calls[h]
        ok = np.isin(x, [0, 2]) & np.isin(y, [0, 2])
        n, k = int(ok.sum()), int((ok & (x == y)).sum())
        assert n and k >= .995*n
        rep.append(dict(diploid=g, replicate=h, same=k, jointly_called=n))
    write(args.out/"replicates.tsv", rep)
    audit(pg, smap, ids, np.stack([calls[g] for g in ids]), args.out)
    return smap, np.stack([calls[g] for g in DIPLOID]), calls


def inventory(args, pins, smap, family):
    path = args.cache/"loci_all22_8cm.tsv"
    original = {r["input_id"]: r["sha256"] for r in read(K3/"outputs/inputs.tsv")}
    archive(path, path.name, "Study 63 schedule", pins, original[path.name])
    loci = {r["locus_id"]: r for r in read(path)}
    def rows(name):
        p = K3/"outputs"/(name+".tsv")
        local(p, pins)
        return read(p)
    def key(r):
        return int(r["chrom"]), int(float(r["start_cm"])), r["side"]
    hot = {key(r) for r in rows("arm_b_hotspot_audit")}
    groups = defaultdict(set)
    for r in rows("arm_b_continuous_hits"):
        if r["is_clean_euchromatic"] == "1":
            groups[key(r)].add(r["locus_id"])
        if r["locus_id"] == LOCUS and r["target_id"] == TARGET:
            assert r["collection_rank_z"] == r["collection_rank_ztv"] == "1"
            assert r["collection_tested"] == "10763"
    for r in rows("arm_a_afanasievo_tracts"):
        for locus in r["locus_ids"].split(","):
            k = key(dict(loci[locus], side=locus.split("_")[1]))
            if k not in hot:
                groups[k].add(locus)
    assert len(groups) == 453
    selection, passed = [], []
    for (ch, start, side), names in sorted(groups.items()):
        lo, hi = np.searchsorted(smap.chrom, [ch, ch+1])
        cm = smap.cm[lo:hi].round(8)
        check = controls(family[:, lo:hi], smap.tv[lo:hi], (cm >= start-4) & (cm <= start+12))
        ok = all(c["passed"] for c in check)
        if ok:
            passed.append(names)
        selection.append(dict(chrom=ch, start_cm=start, side=side, templates=",".join(sorted(names)),
                              **{c["child"]+"_"+k: c[k] for c in check for k in
                                 ("checks", "correct", "tv_checks", "tv_correct")}, passed=int(ok)))
    write(args.out/"selection.tsv", selection)
    assert passed == [{LOCUS}]
    assert (loci[LOCUS]["members"], loci[LOCUS]["start_bp"], loci[LOCUS]["end_bp"]) == (
            "I3388.DG,I3949.DG,I6714.DG", "30277668", "36565837")


def run(args):
    pins, linked, held, relations, sc, pg = setup(HERE, args)
    roster, pools = selection(args, linked, held, relations, pins)
    smap, family, calls = genotypes(args, pins, roster, sc, pg)
    inventory(args, pins, smap, family)
    cm = smap.cm.round(8)
    ix = (smap.chrom == 1) & (cm >= 48) & (cm <= 64)
    cm, bp, tv = cm[ix], smap.bp[ix], smap.tv[ix]
    assert (np.diff(bp) > 0).all()
    core = (cm >= 52) & (cm <= 60)
    assert (bp[core][0], bp[core][-1]) == (30277668, 36565837)
    f, m, a, b = family[:, ix]
    review = Review(args.out, controls([f, m, a, b], tv, np.ones(len(tv), bool)))
    template = sc.build_consensus_template(np.stack([m, a, b]))[0]
    pred = (m == 1) & (a == 1) & (b == 1) & np.isin(f, [0, 2])
    first, second = (paternal_calls(m, f, child) for child in (a, b))
    assert (template[pred] == 1).all() and (first[pred] == 2-f[pred]).all()
    assert (first[pred] == second[pred]).all()
    regions = {"core": core, "left": core & (cm < 56), "right": core & (cm >= 56),
               "before": cm < 52, "after": cm > 60}
    family_rows = []
    raw = {g: calls[g][ix] for g in [TARGET, *pools["all_assays"]]}
    for label, region in regions.items():
        for kind, mask in (("all", region), ("tv", region & tv)):
            resolved = mask & (first >= 0) & (second >= 0)
            family_rows.append(dict(region=label, markers=kind, sites=int(mask.sum()),
                missing=int((mask & ((first == -1) | (second == -1))).sum()),
                incompatible=int((mask & (first != -1) & (second != -1) &
                                  ((first == -2) | (second == -2))).sum()),
                resolved=int(resolved.sum()), different=int((resolved & (first != second)).sum()),
                predictions=int((mask & pred).sum())))
        for suffix, allowed, expected in (("", pred, 2-f), ("_template", np.isin(template, [0, 2]), template)):
            use = allowed & region
            obs = {g: np.where(x[use] == 3, -1, x[use] == expected[use]).astype("i1")
                   for g, x in raw.items()}
            for pool in pools if label == "core" and not suffix else ["primary"]:
                main = label == "core" and pool == "primary" and not suffix
                result = review.test(label+suffix, pool, obs, tv[use], pools[pool], 6301 if main else None)
                if main:
                    primary = result
                    assert (primary["sites"], primary["calls"], primary["tv_calls"]) == (128, 111, 22)
    write(args.out/"family.tsv", family_rows)
    review.finish(pins, [primary])


if __name__ == "__main__":
    run(cli("release", "toolkit", "snp", "aadr", "cache"))
