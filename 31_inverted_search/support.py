"""Join map bins, registry intervals and blind window requests. No link propagation."""
from argparse import ArgumentParser
import ctypes as ct
from time import monotonic
import subprocess
from common import *


def banks(counts,groups,held):
    n=len(groups)
    a,b=pairs(n)
    all_n=counts[:,:,0]+counts[:,:,2]
    all_d=counts[:,:,1]+counts[:,:,3]
    total_n,total_d=all_n.sum(axis=1),all_d.sum(axis=1)
    table=np.full((22,n,40),-1,np.int32)
    for c in range(22):
        valid=total_n-all_n[:,c]
        d=np.full((n,n),np.inf)
        ratio=np.divide(total_d-all_d[:,c],valid,out=np.full(len(a),np.inf),
                        where=(valid>=30000)&~held)
        d[a,b]=d[b,a]=ratio
        order=np.argsort(d,kind="stable")
        for x in range(n):
            seen={groups[x]}
            for y in order[x]:
                if not np.isfinite(d[x,y]):
                    break
                if groups[y] not in seen:
                    table[c,x,len(seen)-1]=y
                    seen.add(groups[y])
                    if len(seen)==41:
                        break
    return table


def outside(peer,groups,c,members):
    exclude=set(groups[list(members)])
    return sorted({j for i in members for j in peer[c,i] if j>=0 and groups[j] not in exclude})


def regional(people_rows,tot,held):
    ids=[r["master_id"] for r in people_rows]
    a,b=pairs(len(ids))
    n=tot[:,0]+tot[:,2]
    m=(tot[:,1]+tot[:,3])/np.maximum(1,n)
    eligible=(n>=50000)&~held
    memberships=[r["panels"].split(",") for r in people_rows]
    ref={}
    out=[]
    for name in sorted(set(x for r in memberships for x in r)):
        mask=np.array([name in r for r in memberships])
        sub=m[eligible&mask[a]&mask[b]]
        require(len(sub)>0,"Empty panel "+name)
        ref[name]=np.median(sub)
        out.append(dict(panel=name,usable_pairs=len(sub),median=round(ref[name],8)))
    background=np.array([np.mean([ref[p] for p in group]) for group in memberships])
    link=eligible&(m<=.85*np.sqrt(background[a]*background[b]))
    prior=[(r["a"],r["b"]) for r in read(OUT/"relationships.tsv")
           if r["prior_flag"]=="1" or r["evidence"] in ("recorded","parent_child")]
    return components(ids,prior+[(ids[i],ids[j]) for i,j in zip(a[link],b[link])]),out


def grid(s,chrom,start):
    bounds=np.zeros((len(start),4),np.int32)
    for c in range(22):
        t=chrom==c
        lo,hi=np.searchsorted(s.chrom,[c+1,c+2])
        bounds[t,0]=c
        bounds[t,1:]=lo+np.searchsorted(s.cm[lo:hi],start[t,None]+np.arange(3)*4)
    return bounds


def requests(ids,hits,projected,held):
    n=len(ids)
    lookup={k:i for i,k in enumerate(ids)}
    key=lambda a,b,t:(t*n+a)*n+b
    extra={key(*sorted((lookup[r["a"]],lookup[r["b"]])),int(t))
           for r in projected if r["available"]=="1" and r["tiles"]!="-"
           for t in r["tiles"].split(",")}
    blind=key(*hits[:,:3].T.astype(np.int64))
    source=np.array(sorted(extra),np.int64)
    allkeys=np.union1d(blind,source)
    a,b,t=(allkeys//n)%n,allkeys%n,allkeys//(n*n)
    keep=~held[a*(2*n-a-1)//2+b-a-1]
    jobs=np.column_stack((a[keep],b[keep],t[keep])).astype(np.int32)
    return jobs,np.isin(allkeys[keep],blind,assume_unique=True),np.isin(allkeys[keep],source)


def recheck(g,s,jobs,bounds,peer,groups,values):
    for i in np.linspace(0,len(jobs)-1,48,dtype=int):
        a,b,t=jobs[i]
        c,lo,mid,hi=bounds[t]
        refs=outside(peer,groups,c,(a,b))
        require(len(refs)==int(values[i,0]),"Peer drift")
        u,v=g[a,lo:hi],g[b,lo:hi]
        if len(refs)<20:
            continue
        valid=(u<2)&(v<2)
        tag=s.tv[lo:hi]
        if (valid&tag).sum()<35 or (valid&~tag).sum()<120:
            continue
        freq=g[refs,lo:hi]
        z,o=(freq==0).sum(axis=0),(freq==1).sum(axis=0)
        valid&=(z>=2)&(o>=2)&(o+z>=14)
        p=(np.where(u==1,o,z)+.5)/(o+z+1)
        score=np.log(.75+.25*(u==v)/p)*valid
        expected=[len(refs),(valid&~tag).sum(),(valid&tag).sum(),score[~tag].sum(),
                  score[tag].sum(),score[:mid-lo].sum(),score[mid-lo:].sum(),
                  (valid&(u==v)&(p<=.1)).sum()]
        np.testing.assert_allclose(values[i],expected,atol=1e-8)


def main(work,out,workers):
    begin=monotonic()
    out.mkdir(parents=True,exist_ok=False)
    people_rows=people()
    ids=[r["master_id"] for r in people_rows]
    g,s=load(work)
    order=np.lexsort((s.bp,s.cm,s.chrom))
    if not np.array_equal(order,np.arange(len(order))):
        # Use the same sorted map in all subsequent flank and trio calculations.
        g=np.ascontiguousarray(g[:,order])
        s=SimpleNamespace(**{k:v[order] for k,v in vars(s).items()})
        np.save(work/"reorder.npy",order)
    require(g.flags.c_contiguous and g.dtype==np.uint8,"Invalid calls")
    with np.load(work/"sweep.npz") as data:
        counts,hits,chrom,start=(data[k] for k in ("count","hits","chrom","start"))
    with np.load(work/"identity.npz") as info:
        held,pooled=info["bad"],info["groups"]
    local,medians=regional(people_rows,counts.sum(axis=1),held)
    write(out/"medians.tsv",medians)
    write(out/"regional_blocks.tsv",[dict(person=x,block=y) for x,y in zip(ids,local)])
    bounds=grid(s,chrom,start)
    np.save(work/"bounds.npy",bounds)
    projected=read(OUT/"projected.tsv")
    jobs,blind,prior=requests(ids,hits,projected,held)
    so=work/"support.so"
    subprocess.run(["g++","-std=c++17","-fopenmp","-O3","-march=native","-shared","-fPIC",
                    str(HERE/"support.cpp"),"-o",str(so)],check=True)
    fun=ct.CDLL(str(so.resolve())).local
    fun.argtypes=[ct.c_int]*4+[ct.c_void_p]*7
    fun.restype=None
    print("Nonheld requests",len(jobs),"including",prior.sum(),"stored",flush=True)
    summaries=[]
    for policy,group in (("regional",local),("pooled",pooled)):
        groups=np.unique(group,return_inverse=True)[1].astype(np.int32)
        peers=banks(counts,groups,held)
        scores=np.zeros((len(jobs),8))
        print(policy,len(set(groups)),"family blocks. Scoring",flush=True)
        fun(len(jobs),*g.shape,workers,*[x.ctypes.data for x in
            (jobs,bounds,peers,groups,g,s.tv,scores)])
        recheck(g,s,jobs,bounds,peers,groups,scores)
        enough=(scores[:,1]>=120)&(scores[:,2]>=35)
        pass_ts=enough&(scores[:,3]>=4)
        good=pass_ts&(scores[:,4]>0)&(scores[:,5]>0)&(scores[:,6]>0)
        apart=groups[jobs[:,0]]!=groups[jobs[:,1]]
        for name,which in (("all",np.ones(len(prior),bool)),("direct",blind),("stored",prior),
                           ("both",blind&prior)):
            summaries.append(dict(policy=policy,source=name,requested=which.sum(),
              coverage=(which&enough).sum(),transitions=(which&pass_ts).sum(),
              supported=(which&good).sum(),outside_family=(which&good&apart).sum(),
              pairs=len({(a,b) for a,b,t in jobs[which&good&apart]})))
        np.savez(work/(policy+".npz"),jobs=jobs[good],scores=scores[good],blind=blind[good],
                 prior=prior[good],groups=groups,peers=peers)
        stored=[dict(policy=policy,a=ids[jobs[i,0]],b=ids[jobs[i,1]],tile=jobs[i,2],direct=int(blind[i]),
                     coverage=int(enough[i]),supported=int(good[i]),different=int(apart[i]))
                for i in np.flatnonzero(prior)]
        write(out/(policy+"_stored.tsv"),stored)
        print(summaries[-4],round(monotonic()-begin,2),"s",flush=True)
    write(out/"support.tsv",summaries)


if __name__=="__main__":
    p=ArgumentParser()
    for k in ("work","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--workers",type=int,default=6,choices=range(1,9))
    a=p.parse_args()
    main(a.work,a.out,a.workers)
