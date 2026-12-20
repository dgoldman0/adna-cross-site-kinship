"""Exploratory sensitivity tests registered after the first Guam fit."""
import numpy as np


def diagnostic(fn, obs):
    from genetic_network.pedigrees.families import families
    from joint.model import emissions, fit, transitions
    models = [m for m in families() if m.name in {"parent_siblings","descent_1_1"}]
    odds = emissions(obs.matrix(), obs.calls)
    def test(mask):
        result = fit(fn, odds[mask],transitions(obs.chrom[mask],obs.cm[mask]),models)
        return result["descent_1_1"]-result["parent_siblings"]
    chrom = {c:np.flatnonzero(obs.chrom==c) for c in range(1,23)}
    counts = {c:int(obs.tv[sites].sum()) for c,sites in chrom.items()}
    for mode,mask in [("all",np.ones(len(obs.cm),bool)),("tv",obs.tv)]:
        total = test(mask)
        for c,sites in chrom.items():
            keep = sites[mask[sites]]
            delta = test(keep)
            yield dict(mode=mode,replicate=c,sites=len(keep),delta=round(delta,6),
                       without=round(total-delta,6))
    rng = np.random.default_rng(82062)
    for i in range(64):
        mask = np.sort(np.concatenate([rng.choice(sites,counts[c],replace=False)
                                       for c,sites in chrom.items()]))
        yield dict(mode="matched",replicate=i+1,sites=len(mask),delta=round(test(mask),6),without="NA")
