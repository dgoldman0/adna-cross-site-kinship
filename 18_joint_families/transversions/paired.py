"""Select markers on public maps and extend the same gene drops to new sites."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
EXT = HERE.parent/"extension"
sys.path.insert(0,str(EXT))
import report as previous
import pathmodel as model
import sources

require = model.require
REPEATS = 8


def spaced(chrom,cm,eligible):
    order = []
    previous = None
    for i in np.flatnonzero(eligible):
        if previous is None or chrom[i]!=chrom[previous] or cm[i]-cm[previous]>=.05:
            order.append(i)
            previous = i
    return np.array(order,dtype=int)


def combine(archive,ids,original,positions,refs):
    # Recover the same inputs to Study 8's spacing step. Preserve the
    # original row numbers, appending new sites only for the early filter.
    calls = np.column_stack([archive.data[x] for x in ids])
    n = len(archive.chrom)
    ones,zeros = np.zeros((2,n),np.int16)
    for k in refs:
        ones += archive.data[k]==1
        zeros += archive.data[k]==0
    eligible = (ones>=2)&(zeros>=2)&(ones+zeros>=14)&((calls<2).sum(axis=1)>=2)
    chrom,cm = archive.chrom,archive.cm
    require(np.array_equal(spaced(chrom,cm,eligible),positions),"Original spacing")
    testing = ~np.isin(chrom,model.SCREEN)
    early = spaced(chrom,cm,eligible&archive.tv&testing)
    extras = np.setdiff1d(early,positions,assume_unique=True)
    union = np.concatenate((positions,extras))
    index = np.full(n,-1,dtype=int)
    index[union] = np.arange(len(union))
    data = dict(chrom=chrom[union],bp=archive.bp[union],cm=cm[union],tv=archive.tv[union],
                calls=calls[union],ones=ones[union],zeros=zeros[union])
    require(all(np.array_equal(data[k][:len(positions)],v) for k,v in original.items()),"Map mismatch")
    full = np.flatnonzero(testing[positions])
    current = full[data["tv"][full]]
    first = index[early]
    require((first>=0).all() and data["tv"][first].all(),"Transversion map")
    selectors = dict(all=full,current=current,first=first)
    for mask in selectors.values():
        group = data["chrom"][mask]
        require(set(group)==set(range(1,23))-set(model.SCREEN) and np.all(np.diff(group)>=0)
                and np.all(np.diff(data["cm"][mask])[np.diff(group)==0]>=.05),"Held-out spacing")
    detail = dict(eligible=int((eligible&testing).sum()),eligible_tv=int((eligible&testing&archive.tv).sum()),
                  original=len(positions),added=len(extras),payload=sources.fingerprint(data))
    return data,selectors,detail


def gap_stats(data,idx):
    gaps = np.diff(data["cm"][idx])[np.diff(data["chrom"][idx])==0]
    return dict(sites=len(idx),transversions=int(data["tv"][idx].sum()),
                median_cm=round(float(np.median(gaps)),7),p95_cm=round(float(np.quantile(gaps,.95)),7),
                largest_cm=round(float(gaps.max()),7),over_one_cm=int((gaps>1.).sum()),
                positions=sha256(np.asarray(idx,dtype="<i8").tobytes()).hexdigest())


class Matched:
    """Sample the observed number of sites in each chromosome and call mask."""
    def __init__(self,data,selectors):
        self.pool = selectors["all"]
        current = selectors["current"]
        self.group = 64*data["chrom"]+(data["calls"]<2)@(1<<np.arange(6))
        self.strata = self.group[self.pool]
        self.counts = np.bincount(self.group[current],minlength=23*64)
        sorted_groups = np.sort(self.strata)
        i = np.arange(len(self.pool))
        rank = i-np.maximum.accumulate(np.where(np.r_[True,np.diff(sorted_groups)!=0],i,0))
        self.take = rank<self.counts[sorted_groups]
        require(self.take.sum()==len(current),"Unavailable stratum")

    def sample(self,draw,replicate):
        rng = np.random.default_rng([1803,draw,replicate])
        order = np.lexsort((rng.random(len(self.pool)),self.strata))
        selected = np.sort(self.pool[order[self.take]])
        require(np.all(np.diff(selected)>0) and
                np.array_equal(self.counts,np.bincount(self.group[selected],minlength=23*64)),
                "Chromosome or six-person availability mismatch")
        return selected


def process(rng,span):
    return np.sort(rng.uniform(0,span,rng.poisson(span)))


def transmitted(loc,extra,rng,supplement):
    """Reuse the same chromosome switches. Distances are in Morgans from the old start."""
    events = process(rng,loc[-1])
    bit = rng.integers(2)
    copies = bit+np.searchsorted(events,extra)
    before = extra<0
    after = extra>loc[-1]
    if before.any():
        distance = -extra[before]
        copies[before] += np.searchsorted(process(supplement,distance.max()),distance)
    if after.any():
        distance = extra[after]-loc[-1]
        copies[after] += np.searchsorted(process(supplement,distance.max()),distance)
    return (bit+np.searchsorted(events,loc))%2,copies%2


def blocks(data,n):
    chrom,cm = data["chrom"],data["cm"]
    begin = np.r_[0,np.flatnonzero(np.diff(chrom[:n]))+1]
    for a,b in zip(begin,np.r_[begin[1:],n],strict=True):
        idx = n+np.flatnonzero(chrom[n:]==chrom[a])
        yield slice(a,b),idx,(cm[a:b]-cm[a])*.01,(cm[idx]-cm[a])*.01


def simulate(history,data,n,draw,groups):
    """Preserve the extension's random stream exactly, including the five screening chromosomes."""
    rng = np.random.default_rng(model.SEED+draw)
    supplement = np.random.default_rng([1803,draw,0])
    size = len(data["cm"])
    ids = np.arange(size)
    def joined(fn):
        return np.concatenate((fn(rng,slice(0,n),n),fn(supplement,slice(n,None),size-n)))
    freq = joined(lambda r,k,m:r.beta(data["ones"][k]+.5,data["zeros"][k]+.5))

    def inherit(copies):
        pick = np.empty(size,np.int8)
        for old,new,loc,extra in groups:
            pick[old],pick[new] = transmitted(loc,extra,rng,supplement)
        return copies[ids,pick]

    inherited = {}
    for x,parents in history.pedigree:
        two = [inherit(inherited[y]) for y in parents]
        two.extend(joined(lambda r,k,m:r.random(m))<freq for _ in range(2-len(two)))
        inherited[x] = np.column_stack(two)
    calls = np.column_stack([inherited[x][ids,joined(lambda r,k,m:r.integers(2,size=m))]
                             for x in range(6)])
    calls ^= joined(lambda r,k,m:r.random((m,6)))<model.ERROR
    return np.where(data["calls"]==2,2,calls).astype(np.uint8)


def tests():
    # Three crossover intervals with fixed independent switches on the flanks.
    class Fixed:
        def __init__(self,events):
            self.events = iter(events)
        def poisson(self,span):
            self.batch = next(self.events)
            return len(self.batch)
        def uniform(self,start,end,count):
            require(all(start<x<end for x in self.batch),"Synthetic crossover coordinates")
            return np.array(self.batch)
        def integers(self,high):
            return 1

    old,new = transmitted(np.array([0.,.5,1.]),np.array([-.6,-.1,0.,.3,.5,.9,1.,1.1,1.6]),
                          Fixed([[.2,.8]]),Fixed([[.4],[.3]]))
    require(old.tolist()==[1,0,1] and new.tolist()==[0,1,1,0,0,1,1,1,0],"Crossover continuity")
    chrom = np.repeat([2,3],4)
    cm = np.tile([0.,.02,.06,.08],2)
    tv = np.tile([False,True,True,True],2)
    require(spaced(chrom,cm,tv).tolist()==[1,3,5,7] and
            spaced(chrom,cm,np.ones(8,bool)).tolist()==[0,2,4,6],"Filter order")
    data = dict(chrom=chrom,cm=cm,ones=np.full(8,20),zeros=np.full(8,20),
                calls=np.zeros((8,6),int))
    data["calls"][::2,0] = 2
    sampler = Matched(data,dict(all=np.arange(8),current=np.array([0,1,4,5])))
    for i in range(1,REPEATS+1):
        selected = sampler.sample(3,i)
        require(sorted((chrom[x],x%2) for x in selected)==[(2,0),(2,1),(3,0),(3,1)],"Matching")
    # Append copies at identical map coordinates as a check of RNG isolation.
    extended = {k:np.concatenate((v,v)) for k,v in data.items()}
    for i,h in enumerate(model.paths(6)):
        same = simulate(h,extended,8,i,list(blocks(extended,8)))
        original = model.simulate(h,data,np.random.default_rng(model.SEED+i))
        require(np.array_equal(same[:8],original),"Synthetic family replay")
    return ["switches_and_flanks","spacing_order","matched_masks","all_histories_replayed"]
