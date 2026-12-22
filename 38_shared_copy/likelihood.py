"""Site likelihoods for mixed observations, and scoring on a preassigned interval."""
from functools import lru_cache
from itertools import product, combinations

import numpy as np

ERROR = .01
METHODS = ("mixed", "single", "pairwise", "limited")


def signature(rows):
    """A founder is identified by a multiset entry listing its carriers."""
    return tuple(sorted(sum(1 << i for i, row in enumerate(rows) if label in row)
                        for label in set().union(*rows)))


def assignments(n):
    # Add an edge to the graph of founder labels. Each person is an
    # unordered edge, including possible repeats but excluding self-loops.
    options = {(): ()}
    for _ in range(n):
        more = {}
        for rows in options.values():
            k = len(set().union(*rows))
            for a,b in combinations(range(k+2), 2):
                if b==k+1 and a!=k:
                    continue
                r = rows+((a,b),)
                more.setdefault(signature(r), r)
        options = more
    return list(options.values())


def channels(diploid, err):
    # Rows are the true dosage. The columns are the observed allele or dosage.
    a = 1-err
    if diploid:
        return np.array([[a*a,2*err*a,err*err],[a*err,a*a+err*err,a*err],
                         [err*err,2*err*a,a*a]])
    return np.array([[a,err],[.5,.5],[err,a]])


def grid(freq):
    return np.clip(np.rint(freq*100).astype(np.int32),1,99)-1


@lru_cache(None)
class Scores:
    def __init__(self, n, d, err=ERROR):
        self.n, self.d = n, d
        self.states = assignments(n)
        self.labels = ['/'.join(''.join(chr(65+x) for x in row) for row in r)
                       for r in self.states]
        self.common = np.array([bool(set.intersection(*map(set, r))) for r in self.states])
        self.paired = []
        self.limited = []
        for rows in self.states:
            freqs = signature(rows)
            # Is a diploid participant using different copies to connect
            # two distinct partners, under an assignment with no common copy?
            bridges = False
            for i, (a,b) in enumerate(rows[:d]):
                left = {j for j,row in enumerate(rows) if j!=i and a in row}
                right = {j for j,row in enumerate(rows) if j!=i and b in row}
                bridges |= bool(left and right and len(left|right)>1)
            self.limited.append(not bridges)
            self.paired.append(len(freqs)==2*n-1)
        self.paired = np.array(self.paired)
        self.limited = np.array(self.limited)
        sizes = [3]*d+[2]*(n-d)
        self.size = int(np.prod(sizes))
        self.strides = np.array([np.prod(sizes[i+1:], dtype=int) for i in range(n)])
        f = np.arange(1,100)[:,None]/100
        lut = np.empty((99,self.size,len(self.states)))
        for i, rows in enumerate(self.states):
            founders = len(signature(rows))
            patterns = np.array(list(product([0,1],repeat=founders)))
            ones = patterns.sum(axis=1)
            prior = f**ones * (1-f)**(founders-ones)
            emission = np.ones((len(patterns),1))
            for person, pair in enumerate(rows):
                dosage = patterns[:,pair].sum(axis=1)
                channel = channels(person<d,err)[dosage]
                emission = (emission[:,:,None]*channel[:,None,:]).reshape(len(patterns),-1)
            lut[:,:,i] = prior @ emission
        assert np.allclose(lut.sum(axis=1), 1., rtol=1e-10)
        self.log = np.log(lut/lut[:,:,-1:]).reshape(-1,len(self.states))
        assert len(signature(self.states[-1])) == n*2

    def sums(self, obs, freq, quarter):
        # Observations are draw x site x person. All comparisons see the same sites.
        index = grid(freq)*self.size + obs@self.strides
        return np.stack([self.log[index[:,quarter==q]].sum(axis=1)
                         for q in range(4)], axis=1)

    def compare(self, scores, limited=False):
        """Each row contains four quarter sums, with assignments along the last axis."""
        total = scores.sum(axis=1)
        none = ~self.common
        if limited:
            none = none & self.limited
        pos = total[:,self.common].max(axis=1)
        neg = total[:,none].max(axis=1)
        split = np.cumsum(scores[:,:-1], axis=1)
        right = total[:,None,:]-split
        lc, rc = (x[:,:,self.common].max(axis=2) for x in (split,right))
        ln, rn = (x[:,:,none].max(axis=2) for x in (split,right))
        alternatives = np.stack((lc+rn, ln+rc, ln+rn),axis=1).reshape(len(total),-1)-4
        best_break = alternatives.argmax(axis=1)
        best_change = alternatives.max(axis=1)
        competitor = np.maximum(neg,best_change)
        delta = pos-competitor
        if limited or len(scores)>1:
            return delta
        omit = total[:,None,:]-scores
        worst = (omit[:,:,self.common].max(axis=2)-omit[:,:,none].max(axis=2)).min()
        # Break code is meaningful only if the two-part fit wins.
        j = best_break[0]
        winner = "common" if delta[0]>1e-9 else "unresolved"
        if delta[0] < -1e-9:
            if best_change[0] > neg[0]+1e-9:
                winner = ("left","right","neither")[j//3]+str(j%3+1)
            else:
                z = np.flatnonzero(none)
                winner = self.labels[z[total[0,z].argmax()]]
        return float(delta[0]), float(worst), winner


def thin(y, d, rng, draws=20):
    result = np.broadcast_to(y,(draws,*y.shape)).copy()
    coin = rng.integers(0,2,size=(draws,len(y),d),dtype=np.int8)
    result[:,:,:d] = np.where(y[:,:d]==1, coin, y[:,:d]//2)
    return result


def score(obs, d, freq, tv, quarter, rng):
    n = obs.shape[1]
    full, single = Scores(n,d), Scores(n,0)
    keep = (obs>=0).all(axis=1)
    counts = np.bincount(quarter[keep]+4*tv[keep],minlength=8).reshape(2,4)
    row = dict(ts=int(counts[0].sum()),tv=int(counts[1].sum()))
    if counts.sum(axis=1).min()<20 or counts.min()<2:
        return dict(**row,**{k:"NA" for k in METHODS},omit="NA",ts_fit="low",tv_fit="low")
    views = []
    for is_tv in (False,True):
        cols = keep & (tv==is_tv)
        y, f, q = obs[cols],freq[cols],quarter[cols]
        sums = full.sums(y[None],f,q)
        margin, omit, winner = full.compare(sums)
        repeated = single.sums(thin(y,d,rng),f,q)
        # Under each pair-only state all other people cancel against independence.
        pair = sums[0][:,full.paired].sum(axis=0).min()
        views.append((margin,single.compare(repeated).mean(),pair,
                      full.compare(sums,True)[0],omit,winner))
    return dict(**row, **{key:round(float(min(a,b)),7) for key,a,b in
                          zip((*METHODS,"omit"),*views)},ts_fit=views[0][-1],tv_fit=views[1][-1])


def posterior(obs, d, freq, error=ERROR):
    """Conditional on the common copy, with independent remaining copies."""
    prob = np.column_stack((1-freq,freq))
    for k,y in enumerate(obs.T):
        likelihood = channels(k<d,error)[:,y].T
        # Average over the person's other allele under each possible shared allele.
        prob *= likelihood[:,:2]*(1-freq[:,None])+likelihood[:,1:]*freq[:,None]
    return prob[:,1]/prob.sum(axis=1)


def loss(obs,d,freq,tv,truth):
    keep = (obs>=0).all(axis=1) & (truth>=0)
    y,f,t,v = obs[keep],freq[keep],truth[keep],tv[keep]
    mixed = posterior(y,d,f)
    first = posterior(y[:,:1],1,f)
    result = []
    for view,mask in (("all",np.ones(len(t),bool)),("tv",v),("het",y[:,0]==1),
                      ("het_tv",(y[:,0]==1)&v)):
        confident = mask & (np.maximum(mixed,1-mixed)>=.90)
        result.append(dict(view=view,sites=int(mask.sum()),confident=int(confident.sum()),
                           correct=int(((mixed>=.5)==t)[confident].sum()),
                           **{key:round(float(np.sum((p[mask]-t[mask])**2)),9)
                              for key,p in zip(("joint","diploid","frequency"),(mixed,first,f))}))
    return result
