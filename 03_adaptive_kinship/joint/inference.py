"""Fit a small pedigree to single-allele calls. All model scores are relative to no recent link."""
from dataclasses import dataclass

import numpy as np

from .model import emissions, fit, mask_ends, probabilities, transitions

TOL = .00001


@dataclass(frozen=True)
class Observations:
    chrom: np.ndarray
    cm: np.ndarray
    ones: np.ndarray
    zeros: np.ndarray
    calls: np.ndarray
    tv: np.ndarray

    def validate(self):
        n = len(self.chrom)
        if (self.calls.shape != (n,3) or self.tv.dtype != bool
                or any(a.shape != (n,) for a in (self.chrom,self.cm,self.ones,self.zeros,self.tv))
                or not np.isin(self.chrom, np.arange(1,23)).all()
                or not np.isin(self.calls, [0,1,2]).all() or np.any((self.calls==2).sum(axis=1)>1)
                or (self.ones < 2).any() or (self.zeros < 2).any() or (self.ones+self.zeros < 14).any()):
            raise ValueError("Invalid single-allele observations")
        transitions(self.chrom,self.cm)

    def subset(self, mask):
        return Observations(*(a[mask] for a in (self.chrom,self.cm,self.ones,self.zeros,self.calls,self.tv)))

    def matrix(self):
        self.validate()
        return probabilities(self.ones,self.zeros)


def compare(engine, obs, matrix, models):
    """Refit the endpoint-only, disjoint-arm and joint contrasts on one supplied map."""
    calls = obs.calls
    direct = (calls[:,0]<2) & (calls[:,2]<2)
    ends = calls[direct].copy()
    ends[:,1] = 2
    split, arms = mask_ends(calls)
    modes = (("direct",direct,ends), ("arms",split,arms), ("joint",slice(None),calls))
    for mode,mask,data in modes:
        ab,bc,ac = (int(((data[:,x]<2) & (data[:,y]<2)).sum())
                    for x,y in ((0,1),(1,2),(0,2)))
        sizes = dict(sites=len(data), ab=ab, bc=bc, ac=ac)
        if not len(data):
            yield mode, sizes, {}
            continue
        q = transitions(obs.chrom[mask],obs.cm[mask])
        odds = emissions(matrix[mask], data)
        yield mode, sizes, fit(engine, odds, q, models)


def winners(scores):
    if not scores:
        return []
    return sorted(k for k,v in scores.items() if max(scores.values())-v <= TOL)


def scores(engine, obs, models):
    """Report model support with and without direct evidence, for two marker sets."""
    models = tuple(models)
    matrix = obs.matrix()
    for mode,mask in (("all",slice(None)),("tv",obs.tv)):
        for view,sizes,values in compare(engine,obs.subset(mask),matrix[mask],models):
            top = winners(values)
            for family in models:
                score = values.get(family.name)
                yield dict(markers=mode,view=view,**sizes,model=family.name,
                           log_ratio=score if score is not None else "NA",
                           loss=round(max(values.values())-score,7) if values else "NA",
                           best=int(family.name in top))
