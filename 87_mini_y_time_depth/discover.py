"""Study 87 discovery uses pooled observations, with no geographic inputs."""
from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from pattern_atlas.adapters.discovery import reference_statistics, unpack_dosage
from pattern_atlas.builders.recurrence import Event, Matcher, mask, search_rare
from pattern_atlas.models.baselines import build_pc_strata
from pattern_atlas.models.recognition import (
    fit_rare_cluster, polarize_minor_draws, two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws

# Reuse the exact coordinate guards. No regional filter or list of successful markers.
from run_study86 import GRCH37_CENTROMERE_GAPS, is_structural_interval, local_recomb_desert_mask
from measure import seed, strict


def splits(families, pcs, assay, coverage):
    halves = np.array([seed("study87|" + f) % 2 for f in families])
    bins = np.empty(len(families), dtype=int)
    offset = 0
    for h in (0, 1):
        ix = halves == h
        strata, _ = build_pc_strata(pcs[ix], assay[ix], coverage[ix])
        bins[ix] = strata + offset
        offset += strata.max() + 1
    return halves, bins


def components(edges):
    adjacent = defaultdict(set)
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    seen = set()
    for start in sorted(adjacent):
        if start in seen:
            continue
        group = set()
        pending = [start]
        while pending:
            x = pending.pop()
            if x not in group:
                group.add(x)
                pending.extend(adjacent[x] - group)
        seen.update(group)
        yield np.array(sorted(group))


@dataclass
class Screen:
    cols: np.ndarray
    cm: np.ndarray
    bp: np.ndarray
    maf: np.ndarray
    cat: np.ndarray
    test: np.ndarray
    common: np.ndarray
    common_cm: np.ndarray


def screen(cat, chrom):
    cm, cols = cat.tv[chrom]
    rows = cat.cohort.panel_rows
    # Restrict all three roles to the same public transversion map.
    eligible, freq = [], []
    for start in range(0, len(cols), 512):
        sub = cols[start:start+512]
        st = reference_statistics(unpack_dosage(cat.packed, rows[cat.cohort.reference], sub))
        eligible.extend(st.eligible)
        freq.extend(st.smoothed)
    freq = np.asarray(freq)
    maf = np.minimum(freq, 1 - freq)
    rare = np.asarray(eligible) & (maf < .03)
    common = np.asarray(eligible) & (maf >= .05)

    def read(role, keep):
        return single_draws(unpack_dosage(cat.packed, rows[role], cols[keep]))

    minor = (freq[rare] < .5).astype(np.int8)
    bp = np.array([cat.positions[c] for c in cols[rare]])
    if np.any(np.diff(cm) < 0) or np.any(np.diff(bp) < 0):
        raise ValueError("Unexpected marker order")
    return Screen(cols[rare], cm[rare], bp, maf[rare],
                  polarize_minor_draws(read(cat.cohort.catalog, rare), minor),
                  polarize_minor_draws(read(cat.cohort.fit_only, rare), minor),
                  read(cat.cohort.fit_only, common), cm[common])


def discover(chrom, sc, strata, atlas):
    matcher = Matcher(*strata)
    lo, hi = GRCH37_CENTROMERE_GAPS[chrom]
    events = []
    for j, x in enumerate(sc.cat.T):
        # Event.region denotes the physical side of a centromere, never human geography.
        arm = 0 if sc.bp[j] < lo else 1 if sc.bp[j] > hi else -1
        events.append(Event(str(j), sc.cm[j], sc.cm[j], arm, mask(x >= 0), mask(x == 1), sc.bp[j]))
    pairs = [tuple(map(int, p["parts"])) for p in search_rare(events, [], matcher)]
    cnt = dict(chrom=chrom, rare=len(events), common=len(sc.common_cm),
               pairs_tested=matcher.counts["rare_pair"]["tested"], pairs=len(pairs),
               components=0, size3=0, compact=0, fitted=0, retained=0, atlas_exact=0)
    patterns = []
    for idx in components(pairs):
        cnt["components"] += 1
        if len(idx) < 3:
            continue
        cnt["size3"] += 1
        a, b = idx[[0, -1]]
        span = sc.cm[b] - sc.cm[a]
        if span > 1 or is_structural_interval(chrom, sc.bp[a], sc.bp[b], span):
            continue
        cnt["compact"] += 1
        obs, test = sc.cat[:, idx], sc.test[:, idx]
        model = fit_rare_cluster(obs, sc.maf[idx], max_k=2)
        train_probs = two_copy_carrier_posterior(obs, model)
        hold_probs = two_copy_carrier_posterior(test, model)
        for k in range(1, model.n_states):
            cnt["fitted"] += 1
            train = strict(obs, train_probs[:, k-1])
            carriers = train == 1
            if model.pi[k] * 2 * len(obs) < 4 or carriers.sum() < 4:
                continue
            minor = obs == 1
            f1 = 2 * (minor & carriers[:, None]).sum(axis=0) / (minor.sum(axis=0) + carriers.sum())
            tag = idx[f1.argmax()]
            old = atlas.get(tuple(sc.cols[idx]), ".")
            cnt["atlas_exact"] += old != "."
            patterns.append(dict(
                key=f"{chrom:02d}_{sc.cols[a]}_{sc.cols[b]}_{k}", chrom=chrom,
                atlas_component=old, n_markers=len(idx), cols=",".join(map(str, sc.cols[idx])),
                start_bp=sc.bp[a], end_bp=sc.bp[b], start_cm=sc.cm[a], end_cm=sc.cm[b],
                frequency=model.pi[k], cat_rate=carriers.mean(), cat_callable=(train >= 0).mean(),
                theta=",".join(f"{p:.5f}" for p in model.theta[k]),
                tag_col=sc.cols[tag], tag_f1=f1.max(), tag_rate=minor[:, f1.argmax()].mean(),
                states=strict(test, hold_probs[:, k-1]), tag=tag,
            ))
    cnt["retained"] = len(patterns)
    # Separate rare variants have no membership in any selected pair.
    eligible = ~local_recomb_desert_mask(sc.bp, sc.cm, chrom)
    for a, b in pairs:
        eligible[[a, b]] = False
    rates = (sc.cat == 1).mean(axis=0)
    call = (sc.cat >= 0).mean(axis=0)
    avail = np.flatnonzero(eligible & (rates > 0))
    for p in sorted(patterns, key=lambda x: (x["cat_rate"], x["key"])):
        dist = np.abs(np.log(rates[avail] / p["cat_rate"])) + np.abs(call[avail] - p["cat_callable"])
        j = avail[dist.argmin()]
        avail = avail[avail != j]
        p.update(single=j, single_col=sc.cols[j], single_bp=sc.bp[j], single_cm=sc.cm[j],
                 single_rate=rates[j], single_callable=call[j])
    return patterns, cnt
