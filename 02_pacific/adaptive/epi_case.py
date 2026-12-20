"""Locate the causes of the Epi time-gap segment result on frozen Pacific data."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
import tempfile

import numpy as np

from toolkit import OUT
from adaptive import (PILOT_FILE, REASONS, chromosome_multiplier, profile, segment_disposition,
                      segment_support, screen_mask)
from benchmark import P, key, pair
from panels import digest, read, write
from regional import (SCRATCH, WIDTH, compiler, correction, frozen_fit, intervals,
                      load_study, peer_matrix, previous, similarity, window_stats)
from regional_segments import MODES, engine, overlap, physical

TARGET = ("I4096.AG", "I4106.AG")
COMBINED = "plain_regional"
RESULTS = OUT / "epi"
AUTOSOMES = frozenset(range(1, 23))


class FromRight:
    """Only reverse the greedy thinning step, then send ascending indices to the model."""
    def __init__(self, library):
        self.lib = library
        self.phmm_chr_hs = library.phmm_chr_hs

    def greedy_thin_cm(self, n, cm, gap, out):
        x = np.ctypeslib.as_array(cm, shape=(n,))
        y = np.ascontiguousarray(-x[::-1])
        size = self.lib.greedy_thin_cm(n, y.ctypes.data_as(type(cm)), gap, out)
        keep = np.ctypeslib.as_array(out, shape=(size,))
        keep[:] = n - 1 - keep[::-1].copy()
        return size


def spans(tracts):
    """Intersect the two disjoint lists on each chromosome. Use saved map precision."""
    return sorted((a["chrom"], max(a["start_cm"], b["start_cm"]), min(a["end_cm"], b["end_cm"]))
                  for a in tracts if a["mode"] == "all" for b in tracts
                  if b["mode"] == "tv" and a["chrom"] == b["chrom"]
                  and max(a["start_cm"], b["start_cm"]) < min(a["end_cm"], b["end_cm"]))


def common(sets):
    parts = sets[0]
    for other in sets[1:]:
        parts = [(c, max(x, a), min(y, b)) for c, x, y in parts for k, a, b in other
                 if k == c and max(x, a) < min(y, b)]
    return parts


def length(parts):
    return round(sum(b-a for _, a, b in parts), 2)


def routes(h):
    """Expose each alternative in the fixed pilot segment rule."""
    a, t = h["ibd_cm_all"], h["ibd_cm_tv"]
    la, lt = h["llr_all"], h["llr_tv"]
    rules = {"A": a >= 80 and t >= 25 and la >= 10 and lt >= 3.5,
             "B": a >= 50 and h["max_tract_all"] >= 20 and h["max_tract_tv"] >= 15 and la >= 8 and lt >= 3.5,
             "C": a >= 25 and t >= 50 and la >= 5.5 and lt >= 8}
    symmetric = min(h["tract_k1_alt_all"], h["tract_k1_ref_all"]) >= .15
    assert (symmetric and any(rules.values())) == segment_support(h)
    return "".join(label for label, yes in rules.items() if yes) or "none"


def mismatch(a, b):
    x, y = a.astype(float)/2, b.astype(float)/2
    return x+y-2*x*y


class Model:
    def __init__(self, snp, pilot, tmp):
        p, sums = load_study("pooled", snp)
        self.panel = p
        self.sums = sums
        self.fit = frozen_fit("pooled", p, sums)
        self.ids = [r["genetic_id"] for r in p.rows]
        self.lookup = {a: i for i, a in enumerate(self.ids)}
        self.hs = p.hs.astype(np.float32)
        self.lib, self.hmm = engine(pilot, tmp)
        with np.load(SCRATCH/"pooled.npz", allow_pickle=False) as saved:
            if (str(saved["fingerprint"]) != p.fingerprint() or
                    str(saved["membership"]) != digest(previous("pooled")/"memberships.tsv")):
                raise ValueError("Wrong fitted factors")
            self.data = {k: saved[k] for k in ("i", "j", "index", "factor", "ratio", "original", "trigger", "z")}
        i, j = self.data["i"], self.data["j"]
        assert np.array_equal([i, j], np.where(np.triu(self.fit.reason == 0, 1)))
        assert np.array_equal(self.data["original"], screen_mask(self.fit)[i, j])
        self.positions = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(i, j))}
        self.families = {(r["held"], r["idx"]): r["component"] for r in self.fit.members}
        self.saved = {key(r): r for r in read(OUT/"regional/pooled/checks.tsv")}
        self.known = {key(r) for r in read(P/"pooled/controls.tsv") if r["control"] != "self"}

    def indices(self, ids):
        return tuple(sorted(self.lookup[g] for g in ids))

    def run(self, ids, variant=COMBINED, chromosomes=AUTOSOMES, disjoint=None, reverse=False):
        p, fit, data = self.panel, self.fit, self.data
        i, j = self.indices(ids)
        k = self.positions[i, j]
        values = [x for x in profile(p, fit, i, j) if x is not None]
        upper = 1. if variant.startswith("plain") else chromosome_multiplier(values)
        scale = fit.adjustment[:, i, j] * upper
        regional = variant.endswith("regional")
        selected = {}
        def markers(mode, c, start, end, idx):
            loc = idx+start
            selected[mode, c] = loc
            h = self.hs[loc]
            if regional:
                h = h*data["factor"][int(mode == "tv"), k, data["index"][loc]]
            return np.ascontiguousarray(h, dtype=np.float32)
        tv = int(fit.overlap[1, i, j])
        ga, gb = p.g[i], p.g[j]
        if disjoint is not None:
            ga = np.where(p.tv, 3, ga).astype(np.uint8)
            gb = np.where(p.tv, 3, gb).astype(np.uint8)
        use = [s for s in p.slices if s[0] in chromosomes]
        lib = FromRight(self.lib) if reverse else self.lib
        h, tracts = self.hmm(lib, ga, gb, use, p.cm, p.freq, markers, p.tv, float(scale[0]), float(scale[1]), tv)
        if disjoint is not None:
            # This run estimates transitions only. Keep the exact saved transversion arm.
            prior, prior_tracts, prior_used = disjoint
            h.update({x: v for x, v in prior.items() if x.endswith("_tv")})
            tracts.extend(t for t in prior_tracts if t["mode"] == "tv")
            selected.update({u: v for u, v in prior_used.items() if u[0] == "tv"})
            assert all(np.all(p.tv[x] == (m == "tv")) for (m, c), x in selected.items())
        ratio = data["ratio"][1, k] if regional else fit.ratio[1, i, j]
        h["disposition"] = segment_disposition(h, values, ratio)
        h["routes"] = routes(h)
        h["overlap_cm"] = overlap(tracts)
        assert length(spans(tracts)) == h["overlap_cm"]
        return h, tracts, selected

    def check(self, ids, variant, h):
        row = self.saved[pair(*ids)]
        assert row[variant] == h["disposition"]
        for suffix, metric in [("_cm", "ibd_cm_all"), ("_tv_cm", "ibd_cm_tv"), ("_overlap_cm", "overlap_cm")]:
            assert float(row[variant+suffix]) == h[metric], (ids, variant, metric)

    def expected(self, ids, pos, mode=0):
        i, j = self.indices(ids)
        k = self.positions[i, j]
        h = self.hs[pos]*self.data["factor"][mode, k, self.data["index"][pos]]
        return np.clip(h.astype(float)*self.fit.adjustment[mode, i, j], .005, .495)


def inspect_target(model):
    p = model.panel
    i, j = model.indices(TARGET)
    k = model.positions[i, j]
    saved = model.saved[TARGET]
    assert "prior_across" in saved["groups"].split(",")
    assert not model.data["trigger"][k] and not model.data["original"][k]
    assert all(abs(float(saved[x])-y) <= tol for x, y, tol in (
        ("new_z", model.data["z"][0, k], 1e-6), ("new_z_tv", model.data["z"][1, k], 1e-6),
        ("new_ratio", model.data["ratio"][0, k], 1e-7)))
    assert len({p.rows[x]["skeletal_code"] for x in (i, j)}) == 2
    fields = "genetic_id master_id skeletal_code sex y_haplo mt_haplo locality date_ce full_date aadr_family_rel doi".split()
    write(RESULTS/"people.tsv", [{f: p.rows[x][f] for f in fields} for x in (i, j)])
    runs = {v: model.run(TARGET, v) for v in MODES}
    for v in MODES:
        model.check(TARGET, v, runs[v][0])
    runs["disjoint"] = model.run(TARGET, disjoint=runs[COMBINED])
    runs["reverse"] = model.run(TARGET, reverse=True)
    overlaps = {v: spans(t) for v, (_, t, _) in runs.items()}
    focus = overlaps[COMBINED]
    if not focus:
        raise ValueError("No reference spans")
    metrics, tracts = [], []
    for v, (h, records, kept) in runs.items():
        metrics.append(dict(test=v, **h))
        for t, coords in zip(records, physical(p, kept, records, v)):
            tracts.append(dict(test=v, **t, start_bp=coords["start_bp"], end_bp=coords["end_bp"]))
    write(RESULTS/"tracts.tsv", tracts)
    hit_chr = {c for c, _, _ in focus}
    for name, keep in [(f"omit_{c}", AUTOSOMES-{c}) for c in sorted(AUTOSOMES)] + [
            ("omit_shared", AUTOSOMES-hit_chr), ("only_shared", hit_chr)]:
        h, _, _ = model.run(TARGET, chromosomes=keep)
        metrics.append(dict(test=name, **h))
    write(RESULTS/"tests.tsv", metrics)
    values = profile(p, model.fit, i, j)
    write(RESULTS/"chromosomes.tsv", [dict(chrom=c, ratio=values[c-1],
          joint_cm=length([r for r in focus if r[0] == c]),
          shared_component=int(model.families[(c-1)%3, i] == model.families[(c-1)%3, j]))
          for c in sorted(AUTOSOMES)])
    print("Target", TARGET, "combined intersections", focus, "disjoint", overlaps["disjoint"],
          "reverse", overlaps["reverse"], flush=True)
    return runs, overlaps


def unused_mismatch(model, runs, overlaps):
    """On each joint span, distinguish the selected markers from the rest."""
    p = model.panel
    i, j = model.indices(TARGET)
    observed = (p.g[i] != 3) & (p.g[j] != 3)
    selected = runs[COMBINED][2]
    def used(label):
        by_mode = {}
        for name in ("all", "tv"):
            by_mode[name] = np.zeros(len(p.cm), bool)
            by_mode[name][np.concatenate([a for (m, c), a in runs[label][2].items() if name == m])] = True
        return by_mode
    thinned, reverse = used(COMBINED), used("reverse")
    assert np.all(observed[thinned["all"] | thinned["tv"]])
    unused = observed & ~(thinned["all"] | thinned["tv"])
    parts = overlaps[COMBINED]
    masks, targets, counts = {}, [], []
    for c, a, b in parts:
        # Recover the exact intersection using the thinned indices for each arm.
        tracts = runs[COMBINED][1]
        def limits(t):
            indices = selected[t["mode"], c]
            return tuple(int(indices[np.argmin(np.abs(p.cm[indices]-t[field]))])
                         for field in ("start_cm", "end_cm"))
        both = [limits(t) for t in tracts if t["chrom"] == c and t["start_cm"] <= a and t["end_cm"] >= b]
        assert len(both) == 2
        left, right = max(x[0] for x in both), min(x[1] for x in both)
        assert abs(p.cm[left]-a) <= .005001 and abs(p.cm[right]-b) <= .005001 and right > left
        label = f"chr{c}_{a:.2f}"
        mask = np.zeros(len(p.cm), bool)
        mask[left:right+1] = True
        masks[label] = mask
        part = [(c, a, b)]
        recovery = {v+"_cm": length(common([part, runs_v])) for v, runs_v in overlaps.items()}
        targets.append(dict(region=label, chrom=c, start_cm=a, end_cm=b,
                            start_bp=int(p.bp[left]), end_bp=int(p.bp[right]), length_cm=length(part),
                            shared_markers=int((mask & thinned["all"] & thinned["tv"]).sum()),
                            stable_cm=length(common([part]+[overlaps[v] for v in MODES])), **recovery))
    write(RESULTS/"intersections.tsv", targets)
    joint = np.logical_or.reduce(list(masks.values()))
    for label, mask in {**masks, "joint": joint, "remainder": ~joint, "genome": observed}.items():
        for group, use in (("called", observed), ("thinned_all", thinned["all"]),
                           ("thinned_tv", thinned["tv"]), ("reverse_all", reverse["all"]),
                           ("reverse_tv", reverse["tv"]), ("unused", unused),
                           ("unused_tv", unused & p.tv), ("unused_transitions", unused & ~p.tv)):
            pos = np.flatnonzero(mask & use)
            obs = mismatch(p.g[i, pos], p.g[j, pos]).sum()
            mode = int(group.endswith("_tv"))
            exp = model.expected(TARGET, pos, mode).sum()
            factors = model.data["factor"][mode, model.positions[i, j], model.data["index"][pos]]
            counts.append(dict(region=label, markers=group, n=len(pos), observed=float(obs),
                               expected=round(float(exp), 5),
                               corrected_markers=int(np.count_nonzero(factors != 1)),
                               deficit_pct=round(float(100*(1-obs/exp)), 5) if exp else "NA"))
    write(RESULTS/"markers.tsv", counts)
    print("Unused marker support", [r for r in counts if r["markers"] == "unused"])
    return [(t["region"], part, np.flatnonzero(masks[t["region"]] & unused)) for t, part in zip(targets, parts)]


def local_peers(model, regions):
    p = model.panel
    pool = [r["genetic_id"] for r in p.rows if r["country"] == "Vanuatu"]
    eligibility, records = [], []
    known = {v for k in model.known if set(k).intersection(TARGET) for v in k}.difference(TARGET)
    ti, tj = model.indices(TARGET)
    for ids in combinations(pool, 2):
        i, j = model.indices(ids)
        code = REASONS[model.fit.reason[i, j]]
        who = set(TARGET).intersection(ids)
        group = "focal" if len(who) == 2 else next(iter(who)) if who else "neither"
        row = dict(id1=ids[0], id2=ids[1], group=group, status=code)
        eligibility.append(row)
        if code != "scored" or group == "focal":
            continue
        _, tracts, _ = model.run(ids, chromosomes={part[0] for _, part, _ in regions})
        for label, part, pos in regions:
            c, a, b = part
            components = [model.families[(c-1)%3, u] for u in (i, j, ti, tj)]
            related = (bool(set(components[:2]).intersection(components[2:])) or
                       bool(set(ids).intersection(known)) or pair(*ids) in model.known)
            eligible = group != "neither" or not related
            loc = pos[(p.g[i, pos] != 3) & (p.g[j, pos] != 3)]
            target = mismatch(p.g[ti, loc], p.g[tj, loc]).sum()
            other = mismatch(p.g[i, loc], p.g[j, loc]).sum()
            shared = length(common([[part], spans(tracts)]))
            records.append(dict(**row, region=label, included=int(eligible), common_cm=shared,
                                half_span=int(2*shared >= round(b-a, 2)), common_markers=len(loc),
                                focal_mismatch=float(target), other_mismatch=float(other),
                                as_similar=int(other <= target) if len(loc) >= 30 and eligible else "NA"))
    write(RESULTS/"peers.tsv", records)
    write(RESULTS/"eligibility.tsv", eligibility)
    write(RESULTS/"peer_summary.tsv", list(summarize(records)))
    print("Vanuatu", Counter(r["status"] for r in eligibility), "known relatives of focal people", sorted(known))
    for row in summarize(records):
        print(row)


def adjustment_support(model, focus, tmp):
    """Replay the actual correction for just the bins covered by the joint spans."""
    func = compiler(tmp)
    i, j = model.indices(TARGET)
    k = model.positions[i, j]
    windows, index = intervals(model.panel)
    assert np.array_equal(index, model.data["index"])
    result = []
    for held in range(3):
        family, match = similarity(model.fit, model.sums, held)
        x, y, matrix = peer_matrix(func, np.array([i]), np.array([j]), family, match)
        for wi, window in enumerate(windows):
            c, bin_id, _, _ = window
            block = [(c, bin_id*WIDTH, (bin_id+1)*WIDTH)]
            span = length(common([block, focus]))
            if (c-1) % 3 != held or not span:
                continue
            for mode, tag in enumerate(("all", "tv")):
                n, observed, expected = (z[x, y, None] for z in window_stats(model.panel, window, mode))
                expected *= model.fit.predictions[held, mode, x, y, None]
                change, ok = correction(matrix, n, observed, expected)
                factor = float(model.data["factor"][mode, k, wi])
                assert abs(factor-(1.+float(change[0, 0]))) < 1e-6
                result.append(dict(chrom=c, start_cm=bin_id*int(WIDTH), joint_cm=span, markers=tag,
                                   peers=len(x), eligible=int((n >= 30).sum()), supported=int(ok[0, 0]),
                                   multiplier=round(factor, 8)))
    write(RESULTS/"window_support.tsv", sorted(result, key=lambda r: (r["chrom"], r["start_cm"], r["markers"])))


def summarize(records):
    for label, group in sorted({(r["region"], r["group"]) for r in records}):
        sample = [r for r in records if r["group"] == group and r["region"] == label and r["included"]]
        usable = [r for r in sample if r["as_similar"] != "NA"]
        yield dict(region=label, group=group, pairs=len(sample), half_span=sum(r["half_span"] for r in sample),
                   comparable=len(usable), as_similar=sum(r["as_similar"] for r in usable))


def positives(model):
    rows = []
    for ids in sorted(model.known):
        i, j = model.indices(ids)
        reason = REASONS[model.fit.reason[i, j]]
        row = dict(id1=ids[0], id2=ids[1], status=reason)
        if reason == "scored":
            base = model.run(ids)
            model.check(ids, COMBINED, base[0])
            row["screen"] = model.saved[ids]["new_pass"]
            for name, test in (("combined", base), ("disjoint", model.run(ids, disjoint=base)),
                               ("reverse", model.run(ids, reverse=True))):
                row[name] = test[0]["disposition"]
                row[name+"_cm"] = test[0]["overlap_cm"]
                row[name+"_retained_cm"] = length(common([spans(base[1]), spans(test[1])]))
        rows.append(row)
    fields = next(r.keys() for r in rows if r["status"] == "scored")
    # Mark unavailable results explicitly in the unscorable row.
    write(RESULTS/"controls.tsv", [{k: r.get(k, "NA") for k in fields} for r in rows])
    print("Controls", Counter(r.get("combined", r["status"]) for r in rows))


def main(snp, pilot):
    with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
        model = Model(snp, pilot, tmp)
        runs, overlaps = inspect_target(model)
        adjustment_support(model, overlaps[COMBINED], tmp)
        regions = unused_mismatch(model, runs, overlaps)
        local_peers(model, regions)
        positives(model)
        files = [previous("pooled")/"memberships.tsv", OUT/"regional/pooled/checks.tsv", P/"pooled/controls.tsv",
                 P/"pooled/flag_comparison.tsv", pilot]
        write(RESULTS/"inputs.tsv", model.panel.sources + [
            dict(input_id=f.name if f != pilot else PILOT_FILE.name, size_bytes=f.stat().st_size,
                 sha256=digest(f)) for f in files])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", required=True, type=Path)
    cli.add_argument("--pilot", default=PILOT_FILE, type=Path)
    args = cli.parse_args()
    main(args.snp, args.pilot)
