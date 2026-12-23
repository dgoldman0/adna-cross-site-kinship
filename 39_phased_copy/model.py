"""Ordered, unordered and single-allele contributions on one fixed interval."""
from functools import lru_cache
from itertools import product
import numpy as np

from panel import require
from likelihood import assignments, channels, grid, signature, posterior

METHODS=("phase","fixed","unordered")
PENALTY=4.


def carriers(rows,x):
    return sum(1<<i for i,row in enumerate(rows) if x in row)


def states(n):
    # Distinguish order only when swapping the first person's two copies
    # changes which other people they connect to.
    result,reverse=[],[]
    for rows in assignments(n):
        a,b=rows[0]
        j=len(result)
        if carriers(rows,a)==carriers(rows,b):
            reverse.append(j)
        else:
            reverse.extend([j+1,j])
            result.append(((b,a),*rows[1:]))
        result.append(rows)
    return result,np.array(reverse)


class Models:
    def __init__(self,layout):
        self.layout=layout
        n=len(layout)
        rows,self.rev=states(n)
        self.states=rows
        self.names=['/'.join(''.join(chr(65+x) for x in person) for person in r) for r in rows]
        self.absent=[[] for _ in layout]
        self.side=[]
        for j,r in enumerate(rows):
            common=set.intersection(*map(set,r))
            self.side.append(r[0].index(next(iter(common))) if len(common)==1 else
                             -1 if len(common)==2 else -2)
            for i,pair in enumerate(r):
                others=r[:i]+r[i+1:]
                if set(pair).isdisjoint(set().union(*others)) and set.intersection(*map(set,others)):
                    self.absent[i].append(j)
        self.side=np.array(self.side)
        self.yes=np.flatnonzero(self.side!=-2)
        self.no=np.flatnonzero(self.side==-2)
        self.null=next(i for i,r in enumerate(rows) if len(signature(r))==2*n)
        sizes=[{"P":4,"D":3,"S":2}[k] for k in layout]
        self.strides=np.array([np.prod(sizes[i+1:],dtype=int) for i in range(n)])
        self.size=int(np.prod(sizes))
        f=np.arange(1,100)[:,None]/100
        lut=np.empty((99,self.size,len(rows)))
        # The ordered observation code is twice the first allele plus the second.
        ordered=np.kron(np.array([[.99,.01],[.01,.99]]),np.array([[.99,.01],[.01,.99]]))
        for j,r in enumerate(rows):
            count=len(signature(r))
            h=np.array(list(product([0,1],repeat=count)))
            ones=h.sum(axis=1)
            prior=f**ones*(1-f)**(count-ones)
            first,second=r[0]
            mass=ordered[2*h[:,first]+h[:,second]]
            for kind,pair in zip(layout[1:],r[1:]):
                obs=channels(kind=="D",.01)[h[:,pair].sum(axis=1)]
                mass=(mass[:,:,None]*obs[:,None,:]).reshape(len(h),-1)
            lut[:,:,j]=prior@mass
        require(np.allclose(lut.sum(axis=1),1.),"unnormalized probabilities")
        ratio=lut/lut[:,:,self.null,None]
        self.log=np.log(ratio).reshape(-1,len(rows))
        self.blind=np.log((ratio+ratio[:,:,self.rev])/2).reshape(-1,len(rows))

    def evidence(self,y,f,tv,x):
        """Accumulate log evidence by class and eighth, retaining coverage failures."""
        keep=(y>=0).all(axis=1)
        ids=grid(f[keep])*self.size+y[keep]@self.strides
        bins=8*tv[keep].astype(int)+np.clip(np.floor(x[keep]*8).astype(int),0,7)
        counts=np.bincount(bins,minlength=16).reshape(2,8)
        order=np.argsort(bins,kind="stable")
        ix=ids[order]
        nonempty=np.flatnonzero(counts.ravel())
        start=np.cumsum(counts.ravel()[nonempty])-counts.ravel()[nonempty]
        def combine(lookup):
            a=np.zeros((16,len(self.states)))
            if len(ix):
                a[nonempty]=np.add.reduceat(lookup[ix],start,axis=0)
            return a.reshape(2,8,-1)
        return counts,combine(self.log),combine(self.blind)

    def fit(self,bins,detail=False):
        total=bins.sum(axis=0)
        left=bins.cumsum(axis=0)[:-1]
        right=total-left
        c=self.yes
        z=self.no
        fixed=int(c[total[c].argmax()])
        other=int(z[total[z].argmax()])
        alt=total[other]
        lc,rc=(part[:,c].max(axis=1) for part in (left,right))
        ln,rn=(part[:,z].max(axis=1) for part in (left,right))
        splits=np.stack([lc+rn,ln+rc,ln+rn])-PENALTY
        altcut=0
        kind="static"
        if splits.max()>alt+1.e-9:
            i,j=divmod(int(splits.argmax()),7)
            kind=("left","right","neither")[i]
            altcut=j+1
            alt=splits[i,j]
        choice,cut,pos=fixed,0,total[fixed]
        switch=left[:,c]+right[:,self.rev[c]]-PENALTY
        if switch.max()>pos+1.e-9:
            j,k=divmod(int(switch.argmax()),len(c))
            choice,cut,pos=int(c[k]),j+1,switch[j,k]
        result=dict(phase=round(float(pos-alt),7),fixed=round(float(total[fixed]-alt),7),
                    cut=cut,side=int(self.side[choice]),fixed_side=int(self.side[fixed]),
                    alt=kind,altcut=altcut)
        if detail:
            result.update(common=self.names[choice],noncommon=self.names[other],
                          static_margin=round(float(pos-total[other]),7),
                          null_margin=round(float(pos-total[self.null]),7))
            for i,ix in enumerate(self.absent):
                result["exclude"+str(i)]=round(float(pos-total[ix].max()),7)
        return result

    def compare(self,y,f,tv,x,details=False):
        counts,phased,blind=self.evidence(y,f,tv,x)
        ts,trans=counts.sum(axis=1)
        eligible=min(ts,trans)>=16 and counts.reshape(4,4).sum(axis=1).min()>=2
        combined=self.fit(phased.sum(axis=0),details)
        left,right=[self.fit(b,details) for b in phased]
        un=[self.fit(b)["fixed"] for b in blind]
        raw=dict(phase=min(left["phase"],right["phase"]),fixed=min(left["fixed"],right["fixed"]),
                 unordered=min(un))
        record=dict(ts=int(ts),tv=int(trans),eligible=int(eligible),
                    **{m:raw[m] if eligible else "NA" for m in METHODS},
                    **{k:combined[k] for k in ("side","cut","fixed_side","alt","altcut")},
                    pooled=combined["phase"],ts_margin=left["phase"],tv_margin=right["phase"])
        return record, (combined,left,right)


@lru_cache(None)
def model(layout):
    return Models(layout)


def orient(row,x):
    if row["side"]<0:
        return np.full(len(x),-1,int)
    return row["side"] ^ ((row["cut"]>0)&(x>=row["cut"]/8)).astype(int)


def allele_loss(y,layout,f,tv,x,truth,het,fit,family=False):
    # At family sites the second child's transmission supplies the outcome.
    # That child and the other parent must not supply predictors.
    partners=y[:,1:2] if family else y[:,1:]
    types=layout[1:2] if family else layout[1:]
    keep=het & (truth>=0) & (y[:,0]>=0) & (partners>=0).all(axis=1)
    obs=partners[keep]
    t=truth[keep]
    freq=f[keep]
    d=types.count("D")
    joint=posterior(obs,d,freq)
    first=posterior(obs[:,:1],int(types[0]=="D"),freq)
    last=posterior(obs[:,-1:],int(types[-1]=="D"),freq)
    h=y[keep,0]
    order=orient(fit,x[keep])
    right=np.where(order==0,h//2,h%2)==t
    fixed=np.where(fit["fixed_side"]==0,h//2,h%2)==t
    confident=np.maximum(joint,1-joint)>=.9
    for view,mask in (("all",np.ones(len(t),bool)),("tv",tv[keep])):
        def count(a):
            return int((mask&a).sum())
        yield dict(view=view,sites=int(mask.sum()),oriented=count(order>=0),
                   correct=count(right&(order>=0)),fixed_n=count(fit["fixed_side"]>=0),
                   fixed_ok=count(fixed&(fit["fixed_side"]>=0)),
                   confident=count(confident),blind_ok=count(confident&((joint>=.5)==t)),
                   **{name:round(float(((p[mask]-t[mask])**2).sum()),9)
                      for name,p in zip(("joint","first","last","freq"),(joint,first,last,freq))})
