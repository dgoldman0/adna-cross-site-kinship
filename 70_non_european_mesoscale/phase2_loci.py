"""Check the three fixed intervals against actual reads, before using ancient imputation."""
import argparse
from fractions import Fraction

import numpy as np

from phase2_common import HITS, OUT, RUNS, WORK, roster, write
from phase2_reads import crosswalk, majority


def bounds(hit):
    return tuple(round(float(hit[k]) * 1e6) for k in ("lo_mb", "hi_mb"))


def phase_data(ch, panel, single=False):
    # Orient all genotypes to AADR A1. Only trust the modern phase of typed heterozygotes.
    ids = [r["genetic_id"] for r in panel]
    with np.load(WORK / f"slices/modern{ch}.npz") as a:
        assert ids == a["gids"].tolist()
        pos, tv, g = a["bp"], a["tv"], a["G"]
    i, j, flip = crosswalk(ch)
    ref = np.full_like(g, -1, dtype=np.int8)
    with np.load(WORK / f"modern_ckpts/modern_chr{ch}.npz") as z:
        assert ids == z["gids"].tolist()
        gt = z["gt"][j]
        valid = (gt >= 0).all(axis=2)
        gt[flip] = 1 - gt[flip]
        ok = valid & (gt.sum(axis=2) == g[:, i].T)
        ref[:, i] = np.where(ok, gt[:, :, 0], -1).T
    if single:
        return pos, tv, g, ref, None
    with np.load(WORK / f"typed/chr{ch}.npz") as z:
        assert ids == z["gids"].tolist() and np.array_equal(pos, z["bp"])
        gt = z["gt"]
        ok = (gt >= 0).all(axis=2) & (gt.sum(axis=2) == g.T)
        core = np.where(ok, gt[:, :, 0], -1).T
    return pos, tv, g, ref, core


def compare(m, read, mask, tv, gen, ref, core):
    sel = np.flatnonzero(mask & (read >= 0) & (gen[m] < 3))
    call, g, is_tv = read[sel], gen[m, sel], tv[sel]
    hom = (g == 0) | (g == 2)
    opp = hom & (g != 2 * call)
    # Homozygous denominators use the full typed grid. Both phase estimates
    # use exactly the same subset of directly typed heterozygotes.
    het = (g == 1) & (ref[m, sel] >= 0)
    if core is not None:
        het &= core[m, sel] >= 0
    r = dict(hom=int(hom.sum()), opp=int(opp.sum()), tv_hom=int((hom & is_tv).sum()),
             tv_opp=int((opp & is_tv).sum()), het=int(het.sum()), tv_het=int((het & is_tv).sum()))
    methods = [("ref", ref)] if core is None else [("ref", ref), ("core", core)]
    for name, ph in methods:
        diff = het & (ph[m, sel] != call)
        d = int((diff & is_tv).sum())
        copy = int(2*d > r["tv_het"])
        mis = int(diff.sum())
        # Both counts are shown. Copy choice is fixed on the full interval's transversions.
        r.update({name+"_0": mis, name+"_1": r["het"]-mis,
                  name+"_tv0": d, name+"_tv1": r["tv_het"]-d,
                  name+"_copy": copy, name+"_tv_best": min(d, r["tv_het"]-d),
                  name+"_direction": int((2*mis-r["het"])*(2*d-r["tv_het"]) > 0)})
    if core is not None:
        a = ref[m, sel] ^ r["ref_copy"]
        b = core[m, sel] ^ r["core_copy"]
        r["phase_disagree"] = int(((a != b) & het).sum())
        r["phase_disagree_tv"] = int(((a != b) & het & is_tv).sum())
        r["coverage"] = int(r["tv_hom"] >= 80 and r["tv_het"] >= 20)
        r["low_opp"] = int(r["tv_hom"] > 0 and 200*r["tv_opp"] <= 3*r["tv_hom"])
        r["fixed_copy"] = int(r["tv_het"] > 0 and
                              all(20*r[k+"_tv_best"] <= r["tv_het"] and r[k+"_direction"]
                                  for k in ("ref", "core")))
        r["strong"] = int(r["coverage"] and r["low_opp"] and r["fixed_copy"])
    return r


def bin_rows(data, m, raw, a, b, meta, full):
    pos, tv, g, ref, core = data
    for zone, start, stop in [("left", a-3000000, a), ("inside", a, b+1), ("right", b+1, b+3000001)]:
        for lo in range(start, stop, 1000000):
            hi = min(lo+1000000, stop) - 1
            mask = (pos >= lo) & (pos <= hi)
            s = compare(m, raw, mask, tv, g, ref, core)
            row = dict(**meta, region=zone, start=lo, end=hi)
            row.update({key: s[key] for key in ("hom", "opp", "tv_hom", "tv_opp", "het", "tv_het")})
            for name in ("ref", "core"):
                orient = str(full[name+"_copy"])
                row[name+"_mismatch"] = s[name+"_"+orient]
                row[name+"_tv_mismatch"] = s[name+"_tv"+orient]
            yield row


def ranks(rows):
    for p in rows:
        peers = [r for r in rows if r["panel"] == p["panel"]]
        for col, denom in (("tv_opp", "tv_hom"), ("ref_tv_best", "tv_het"), ("core_tv_best", "tv_het")):
            def rate(r):
                return Fraction(r[col], r[denom]) if r[denom] else 2
            p[col+"_rank"] = 1 + sum(rate(peer) < rate(p) for peer in peers)
        p["panel_n"] = len(peers)


def discovery(h, panel, k, data):
    ch = int(h["chrom"])
    with np.load(WORK / f"slices/ancient{ch}.npz") as sl:
        gt = sl["G"][sl["gids"].tolist().index(h["ancient_id"])]
        cm = sl["cm"]
    keep = (cm >= float(h["lo_cm"])) & (cm <= float(h["hi_cm"]))
    raw = np.where((gt == 0) | (gt == 2), gt.astype(int)//2, -1)
    return dict(ancient=h["ancient_id"], target=panel[k]["genetic_id"], chrom=ch,
                lo_cm=h["lo_cm"], hi_cm=h["hi_cm"], original_hom=h["in_hom"],
                original_opp=h["in_oh"], original_tv_hom=h["in_tv_hom"],
                original_tv_opp=h["in_tv_oh"], **compare(k, raw, keep, *data[1:]))


def intervals(sample=None, single=False):
    _, panel = roster()
    hits, peers, bins, neighbors, archived = [], [], [], [], []
    for ch in (20, 8):
        rec = RUNS[0 if ch == 20 else 1]
        sid = rec["sample"]
        if sample and sample != sid:
            continue
        data = phase_data(ch, panel, single)
        pos, tv, g, ref, phase = data
        with np.load(WORK / f"counts/{sid}.npz") as f:
            raw = majority(f[str(ch)])
        for h in sorted((h for h in HITS if int(h["chrom"]) == ch), key=lambda h: float(h["lo_mb"])):
            assert rec["genetic_id"] == h["ancient_id"]
            a, b = bounds(h)
            region = (pos >= a) & (pos <= b)
            k = next(i for i, r in enumerate(panel) if r["genetic_id"] == h["modern_id"])
            meta = dict(ancient=sid, target=h["modern_id"], chrom=ch, lo_bp=a, hi_bp=b)
            full = compare(k, raw, region, tv, g, ref, phase)
            print(meta, full, flush=True)
            if single:
                continue
            archived.append(discovery(h, panel, k, data))
            block = [dict(**meta, modern=p["genetic_id"], group=p["group"], panel=p["panel"],
                          **compare(i, raw, region, tv, g, ref, phase)) for i, p in enumerate(panel)]
            ranks(block)
            peers.extend(block)
            hits.append(block[k])
            bins.extend(bin_rows(data, k, raw, a, b, meta, full))
            if ch == 20:
                for member in RUNS[2:]:
                    with np.load(WORK / ("counts/" + member["sample"] + ".npz")) as f:
                        other = majority(f[str(ch)])
                    neighbors.append(dict(**meta, neighbor=member["sample"],
                                          **compare(k, other, region, tv, g, ref, phase)))
    if sample is None and not single:
        write(OUT / "p2_loci.tsv", hits)
        write(OUT / "p2_peers.tsv", peers)
        write(OUT / "p2_bins.tsv", bins)
        write(OUT / "p2_neighbors.tsv", neighbors)
        write(OUT / "p2_discovery.tsv", archived)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", choices=[r["sample"] for r in RUNS[:2]])
    args = ap.parse_args()
    intervals(args.preview, single=bool(args.preview))
