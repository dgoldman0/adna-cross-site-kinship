"""Fixed-window retrospective comparison of direct and family-informed ranking."""
from collections import defaultdict
import math

import numpy as np

from family import DISTINCT, infer, rows, PEOPLE
from reads import require

TARGET = "VK20.SG"
CHILD = "wes056.SG"


def roster(prior, tables):
    people = rows(prior/"viking_roster.tsv")
    require([int(r["idx"]) for r in people] == list(range(len(people))), "roster index")
    primary = {r["genetic_id"]: r for r in people if r["role"] == "PRIMARY"}
    require(len(set(r["master_id"] for r in primary.values())) == len(primary) == 1090, "identity")
    exclude = set()
    checked = 0
    for row in rows(prior/"cross_site_candidates.tsv"):
        pair = {row["id1"], row["id2"]}
        if pair == {TARGET, CHILD}:
            require(row["dup_skeleton_flag"] == "False" and row["gate2_pass"] == "True"
                    and row["in_aadr_fam"] == "False", "focal review")
            for n, person in enumerate((row["id1"], row["id2"]), 1):
                r = primary[person]
                for k, key in (("master", "master_id"), ("sex", "sex"), ("mt", "mt_haplo"),
                               ("y", "y_haplo"), ("loc", "locality")):
                    require(row[k+str(n)] == r[key], (person, k))
            checked += 1
        elif pair & {TARGET, CHILD}:
            exclude |= pair - {TARGET, CHILD}
    require(checked == 1 and primary[TARGET]["skeletal_code"] != primary[CHILD]["skeletal_code"],
            "focal identities")
    selected = sorted(i for i, r in primary.items() if i not in exclude
                      and r["data_type"] == "Shotgun" and r["assessment"] == "Pass"
                      and r["pub"] == "MargaryanWillerslevNature2020"
                      and r["aadr_family_rel"] == ".." and 300000 <= int(r["snps_1240k"]) <= 700000)
    require(TARGET in selected and CHILD not in selected, "reference selection")
    for i in selected:
        r = primary[i]
        tables["candidates"].append({k: r[k] for k in ("genetic_id", "master_id", "country",
                                                        "snps_1240k", "date_ce")})
    return people, selected


def marker_map(filename, n):
    # Keep the original packed column at each unique physical position.
    lookup = defaultdict(dict)
    with filename.open("rb") as f:
        for j, line in enumerate(f):
            _, chrom, _, pos, a1, a2 = line.split()
            if chrom.isdigit() and 1 <= int(chrom) <= 22:
                row, pos = lookup[int(chrom)], int(pos)
                row[pos] = None if pos in row else (j, a1, a2)
    require(j+1 == n, "marker count")
    return lookup


class Panel:
    def __init__(self, geno, snp, prior, tables):
        people, self.ids = roster(prior, tables)
        self.target = self.ids.index(TARGET)
        index = {r["genetic_id"]: int(r["idx"]) for r in people}
        # The caller authenticates this exact Study 1 archive before loading
        # its object arrays. The raw marker file never requires pickling.
        with np.load(geno, allow_pickle=True) as z:
            for key in ("genetic_id", "role"):
                require(z[key].tolist() == [r[key] for r in people], key)
            n = int(z["n_snp_2m"])
            self.packed = z["packed_mat"][[index[i] for i in self.ids+[CHILD]]]
        require(self.packed.shape == (len(self.ids)+1, (n+3)//4), "packed width")
        self.lookup = marker_map(snp, n)

    def direct(self, ch, g, tables):
        records = self.lookup.pop(ch)
        sites, col, flip = [], [], []
        for j in np.flatnonzero(g.ok):
            item = records.get(int(g.pos[j]))
            if item is None:
                continue
            k, a1, a2 = item
            if (a1, a2) in ((g.ref[j], g.alt[j]), (g.alt[j], g.ref[j])):
                sites.append(j)
                col.append(k)
                flip.append(a1 == g.ref[j])
        ix, col = np.array(sites), np.array(col)
        bits = (self.packed[:, col//4] >> (6-2*(col % 4)).astype("u1")) & 3
        # Dosage two counts A1 twice. For pseudo-haploid calls, use one
        # observed allele. Exclude diploid heterozygotes and no-calls.
        alt = (bits == 2) ^ np.array(flip)
        data = np.where((bits == 0) | (bits == 2), alt.astype("i1"), -1).T
        record = dict(chrom=ch, grid=len(g.pos), eligible=int(g.ok.sum()), aligned=len(sites))
        for i, direct in enumerate((data[:, self.target], data[:, -1])):
            calls = g.calls(i, .99)[ix]
            use = (direct >= 0) & ((calls == 0) | (calls == 2))
            record[PEOPLE[i]+"_checked"] = int(use.sum())
            record[PEOPLE[i]+"_agree"] = int((use & (calls == direct*2)).sum())
        tables["orientation"].append(record)
        return ix, data[:, :-1]


def previous(ch, g, tracts, tables, background):
    d = g.d
    use = (g.common & (g.maxq >= .99).all(axis=1) & (d[:, 0] != 1)
           & (d[:, 1] == 1) & (d[:, 2] != 1))
    paternal = d[:, 0] != d[:, 2]
    outside = np.ones(len(use), bool)
    for a, b, cm in tracts:
        if cm < 8 and (ch, a) != (3, 142980807):
            continue
        here = (g.pos >= a) & (g.pos <= b)
        if cm >= 8:
            outside &= ~here
        for name, eligible in (("all", use), ("tv", use & g.tv)):
            pat = int((eligible & here & paternal).sum())
            mat = int((eligible & here & ~paternal).sum())
            origin = ("unresolved" if pat+mat == 0 else "paternal" if pat/(pat+mat) >= .8
                      else "maternal" if pat/(pat+mat) <= .25 else "ambiguous")
            tables["recovery"].append(dict(region=f"chr{ch}:{a}-{b}", cm=cm, markers=name,
                                           paternal=pat, maternal=mat, origin=origin))
    for name, eligible in (("all", use), ("tv", use & g.tv)):
        background[name][0] += int((eligible & outside & paternal).sum())
        background[name][1] += int((eligible & outside & ~paternal).sum())


def windows(g, tracts):
    for a, b, cm in tracts:
        if cm >= 8:
            yield "selected", a, b, cm
    # Nonoverlapping full tiles anchored at multiples of 12 cM on each
    # chromosome. Exclude physical overlap with even the short prior calls.
    for t in range(math.ceil(g.cm.min()/12), math.floor(g.cm.max()/12)):
        loc = np.flatnonzero((g.cm >= t*12) & (g.cm < (t+1)*12))
        if not len(loc):
            continue
        a, b = int(g.pos[loc[0]]), int(g.pos[loc[-1]])
        if not any(y >= a and x <= b for x, y, _ in tracts):
            yield "background", a, b, 12.0


def residuals(data, allele, selected):
    # With a binary marker the leave-one-out sum over peers is exact.
    valid = (data >= 0) & selected[:, None]
    hits = (data == allele[:, None]) & valid
    others = valid.sum(axis=1, keepdims=True)-1
    usable = valid & (others >= 5)
    expectation = (hits.sum(axis=1, keepdims=True)-hits)/np.maximum(others, 1)
    return usable, np.where(usable, hits-expectation, 0.)


def score(ch, g, panel, tracts, tables):
    ix, data = panel.direct(ch, g, tables)
    pos = g.pos[ix]
    calls = g.calls(1, .99)[ix]
    state, pred = infer(calls, g.calls(2, .99)[ix])
    hm, direct = residuals(data, calls//2, (calls == 0) | (calls == 2))
    dm, paternal = residuals(data, pred, state == DISTINCT)
    for mode, a, b, cm in windows(g, tracts):
        sel = (pos >= a) & (pos <= b)
        quarter = 4*(pos[sel]-a).astype("i8")//(b+1-a)
        tv = g.tv[ix[sel]]
        # Keep the four quarter sums for independent stability checks.
        delta = paternal[sel]
        q = np.stack([delta[quarter == k].sum(0) for k in range(4)])
        h, d = hm[sel].sum(0), dm[sel].sum(0)
        x, t = direct[sel].sum(0), dm[sel][tv].sum(0)
        y, z = q.sum(0), delta[tv].sum(0)
        eligible = (h >= 30) & (d >= 30)
        signs = np.vstack([z, q[:2].sum(0), q[2:].sum(0), y-q])
        stable = eligible & (t >= 6) & (np.sign(y)*signs > 1e-10).all(0)
        baseline = x/np.sqrt(np.maximum(1, h))
        family = (x+abs(y))/np.sqrt(np.maximum(1, h+d))
        key = dict(mode=mode, region=f"chr{ch}:{a}-{b}", cm=cm)
        target = panel.target
        def rank(scores):
            if not eligible[target]:
                return "NA"
            return int((eligible & (scores >= scores[target]-1e-10)).sum())
        def direction(j):
            if not eligible[j] or abs(y[j]) <= 1e-10:
                return "unresolved"
            return "paternal" if y[j] > 0 else "maternal"

        for j, person in enumerate(panel.ids):
            if mode == "background" and j != target:
                continue
            tables["scores"].append(dict(
                **key, person=person, baseline_sites=h[j], distinct=d[j], tv_sites=t[j],
                direct_sum=round(x[j], 12), tv_sum=round(z[j], 12),
                **{f"q{k+1}": round(q[k, j], 12) for k in range(4)},
                baseline=round(baseline[j], 12) if eligible[j] else "NA",
                family=round(family[j], 12) if eligible[j] else "NA",
                favored=direction(j), stable=int(stable[j])))
        tables["ranks"].append(dict(
            **key, candidates=int(eligible.sum()), stable=int(stable.sum()),
            stable_paternal=int((stable & (y > 0)).sum()),
            stable_maternal=int((stable & (y < 0)).sum()),
            baseline_rank=rank(baseline), family_rank=rank(family),
            target_direction=direction(target),
            target_stable=int(stable[target])))


def check(tables, prior, background):
    for k, (p, m) in background.items():
        tables["recovery"].append(dict(region="GENOME_OUTSIDE_GE8CM_SEGMENTS", cm=0,
                                       markers=k, paternal=p, maternal=m, origin="background"))
    original = rows(prior/"k1_trio_phasing_by_segment.tsv")
    result = [r for r in tables["recovery"] if r["markers"] == "all"]
    require(len(original) == len(result) == 15, "trio rows")
    for i, j in zip(original, result):
        require((i["region"], float(i["len_cm"]), int(i["n_paternal_sites"]),
                 int(i["n_maternal_sites"]), i["inferred_origin"]) ==
                (j["region"], j["cm"], j["paternal"], j["maternal"], j["origin"]), (i, j))
    for person in PEOPLE[:2]:
        n, matches = (sum(r[person+"_"+k] for r in tables["orientation"])
                      for k in ("checked", "agree"))
        print(person, "direct allele control", matches, n)
        require(matches > .98*n, "allele orientation")
    selected = [r for r in tables["ranks"] if r["mode"] == "selected"]
    require(len(selected) == 13, "selected intervals")
    for k in (1, 5, 10):
        def hit(r, score):
            return r[score] != "NA" and r[score] <= k
        tables["budget"].append(dict(
            reviews=k, windows=len(selected),
            evaluable=sum(r["baseline_rank"] != "NA" for r in selected),
            baseline=sum(hit(r, "baseline_rank") for r in selected),
            family=sum(hit(r, "family_rank") for r in selected),
            gained=sum(hit(r, "family_rank") and not hit(r, "baseline_rank") for r in selected),
            lost=sum(hit(r, "baseline_rank") and not hit(r, "family_rank") for r in selected)))
