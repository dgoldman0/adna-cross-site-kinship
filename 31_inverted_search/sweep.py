"""Blind two-marker-class counts and an independently indexed historical registry."""
from argparse import ArgumentParser
from collections import Counter
import ctypes as ct
import subprocess
from time import monotonic

from common import *


def packed(g,s):
    tchr,starts,whole,bins=[],[],[],[]
    for c in range(1,23):
        j=np.flatnonzero(s.chrom==c)
        high,low=s.cm[j].max(),s.cm[j].min()
        require(np.diff(s.bp[j]).min()>0,"Physical order")
        for lo in range(0,int(high)+1,4):
            tchr.append(c-1)
            starts.append(lo)
            whole.append(int(lo>=low and lo+8<=high))
            bins.append(j[(s.cm[j]>=lo)&(s.cm[j]<lo+4)])
    indices=[j[s.tv[j]==v] for v in (0,1) for j in bins]
    bounds=np.cumsum([0]+[(len(j)+63)//64 for j in indices],dtype=np.int32)
    bits=np.zeros((len(g),2,int(bounds[-1])),dtype=np.uint64)
    for i,idx in enumerate(indices):
        if len(idx):
            y=np.full((len(g),int(bounds[i+1]-bounds[i])*64),2,dtype=np.uint8)
            y[:,:len(idx)]=g[:,idx]
            for z,m in enumerate((y<2,y==1)):
                bits[:,z,bounds[i]:bounds[i+1]]=np.packbits(m,axis=1).view(np.uint64)
    return bits,bounds,np.array(tchr,dtype=np.int32),np.array(starts),np.array(whole,dtype=np.int32)


def genome(work,g,s,workers):
    bits,bounds,chrom,start,full=packed(g,s)
    cap=4_000_000
    pairs_n=len(g)*(len(g)-1)//2
    counts=np.zeros((pairs_n,22,4),np.uint32)
    tests=np.zeros((pairs_n,22),np.uint32)
    hits=np.empty((cap,5),np.uint32)
    lib=work/"sweep.so"
    subprocess.run(["g++","-fPIC","-shared","-O3","-march=native","-fopenmp",
                    str(HERE/"sweep.cpp"),"-o",str(lib)],check=True)
    fun=ct.CDLL(str(lib.resolve())).sweep
    fun.argtypes=[ct.c_int]*5+[ct.c_void_p]*7
    k=fun(len(g),len(chrom),bits.shape[-1],cap,workers,*[v.ctypes.data for v in
             (bits,bounds,chrom,full,counts,tests,hits)])
    require(0<=k<=cap,"Increase buffer before using results")
    print("Packed counts",pairs_n,"pairs",int(tests.sum()),"windows",k,"nominations",flush=True)
    # Check all raw chromosome counts against a scalar implementation on 48 full pairs.
    rng=np.random.default_rng(3101)
    for i in rng.integers(0,len(g),size=48):
        j=(i+int(rng.integers(1,len(g))))%len(g)
        sel=(g[i]<2)&(g[j]<2)
        key=2*(s.chrom[sel]-1)+s.tv[sel]
        obs=np.bincount(key,minlength=44)
        diff=np.bincount(key[g[i,sel]!=g[j,sel]],minlength=44)
        require(np.array_equal(np.column_stack((obs,diff)).reshape(22,4),
                               counts[row(i,j,len(g))]),"Raw count mismatch")
    hit=hits[:k].astype(np.int32)
    hit=hit[np.lexsort((hit[:,1],hit[:,0],hit[:,2]))]
    np.savez(work/"sweep.npz",count=counts,hits=hit,chrom=chrom,start=start,full=full,
             tests=tests.sum(axis=0))
    return counts,tests.sum(axis=0),hit,chrom,start,full


def identity(out,counts,ids):
    a,b=pairs(len(ids))
    obs=counts[:,:,0]+counts[:,:,2]
    dif=counts[:,:,1]+counts[:,:,3]
    rate=np.divide(dif,obs,out=np.full(obs.shape,np.nan),where=obs>0)
    center=np.nanmedian(rate,axis=0)
    valid=np.isfinite(rate).sum(axis=1)
    hi=np.max(np.nan_to_num(rate/center),axis=1)
    bad=(valid<22)|(hi<=.65)
    overall=dif.sum(axis=1)/np.maximum(1,obs.sum(axis=1))
    mid=np.median(overall[~bad])
    close=(overall<=.85*mid)&(obs.sum(axis=1)>=50000)&~bad
    removed=[dict(a=ids[a[i]],b=ids[b[i]],observed=valid[i],maximum=round(hi[i],6))
             for i in np.where(bad)[0]]
    write(out/"holds.tsv",removed or [dict(a="-",b="-",observed=0,maximum="NA")])
    prior=[(r["a"],r["b"]) for r in read(OUT/"relationships.tsv")
           if r["prior_flag"]=="1" or r["evidence"] in ("recorded","parent_child")]
    related=[(ids[x],ids[y]) for x,y in zip(a[close],b[close])]
    groups=components(ids,prior+related)
    write(out/"blocks.tsv",[dict(person=x,block=y) for x,y in zip(ids,groups)])
    write(out/"close.tsv",[dict(a=ids[a[i]],b=ids[b[i]],overlap=int(obs[i].sum()),
          mismatch=round(overall[i],8),median=round(mid,8)) for i in np.where(close)[0]])
    print("Holds",len(removed),"blocks",len(set(groups)),flush=True)
    return center,bad,groups


def invert(s,chrom,starts,full,names):
    lookup={v:i for i,v in enumerate(names)}
    result=[]
    for c in range(1,23):
        j=np.flatnonzero(s.chrom==c)
        bp=s.bp[j]
        cm=s.cm[j]
        ts=np.where((chrom+1==c)&(full==1))[0]
        for r in read(OUT/"links.tsv"):
            if int(r["chrom"])!=c:
                continue
            x,y=np.interp([int(r["bp_lo"]),int(r["bp_hi"])],bp,cm)
            ok=r["a"] in lookup and r["b"] in lookup
            cells=[int(t) for t in ts if min(starts[t]+8,y)-max(starts[t],x)>=6-1e-10]
            result.append(dict(ref=r["ref"],panel=r["panel"],a=r["a"],b=r["b"],chrom=c,
                lo=round(x,6),hi=round(y,6),available=int(ok),tiles=sample(map(str,cells)) or "-"))
    return result


def run(archive,work,out,threads):
    t=monotonic()
    work.mkdir(parents=True,exist_ok=False)
    out.mkdir(parents=True,exist_ok=False)
    people_rows=people()
    ids=[r["master_id"] for r in people_rows]
    require(len(ids)==len(set(ids))==1145,"Unexpected eligible assays")
    raw,m=get_data(archive,people_rows)
    calls=single_calls(people_rows,raw,m)
    require(len(calls)==len(ids),"Unexpected diploid assay")
    use=mask(m)&(m.cm>=0)
    s=SimpleNamespace(**{k:getattr(m,k)[use] for k in ("chrom","bp","cm","tv")})
    g=np.stack([calls[k][use] for k in ids])
    del calls,raw,m
    np.save(work/"calls.npy",g)
    np.savez(work/"map.npz",**vars(s))
    print("Loaded",g.shape,round(monotonic()-t,1),"s",flush=True)
    counts,tests,hits,chrom,start,full=genome(work,g,s,threads)
    center,bad,groups=identity(out,counts,ids)
    index=invert(s,chrom,start,full,ids)
    write(out/"projected.tsv",index)
    write(out/"grid.tsv",[dict(tile=i,chrom=int(chrom[i])+1,lo=int(start[i]),hi=int(start[i])+8)
                      for i in np.where(full)[0]])
    write(out/"counts.tsv",[dict(chrom=c+1,median=round(center[c],8),windows=sum((chrom==c)&(full==1)),
          tests=int(tests[c]),nominated=int(sum(chrom[hits[:,2]]==c))) for c in range(22)])
    np.savez(work/"identity.npz",bad=bad,groups=groups)
    print("Elapsed",round(monotonic()-t,2),"s")


if __name__=="__main__":
    p=ArgumentParser()
    for k in ("archive","work","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--workers",type=int,default=6,choices=range(1,9))
    a=p.parse_args()
    run(a.archive,a.work,a.out,a.workers)
