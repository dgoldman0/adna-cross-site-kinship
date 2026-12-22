"""Rank using expected information on flanks. No age outcome or flank allele in the priority."""
import argparse
import csv
from hashlib import sha256
import gzip
from io import TextIOWrapper
from time import monotonic
from support import ct,subprocess
from loci import *


def pack(path,rows):
    with path.open("wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as z:
        with TextIOWrapper(z,encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,rows[0].keys(),delimiter="\t",lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def forecast(lib,g,s,members,years,coords,data,workers):
    out=np.zeros((len(members),5))
    arrays=(members,years,coords,s.cm,g,data["groups"],data["peers"],out)
    n,m=g.shape
    shapes=((len(members),5),(n,),(len(coords),6),(m,),(n,m),(n,),(22,n,40),out.shape)
    types=(np.int32,np.float64,np.int32,np.float64,np.uint8,np.int32,np.int32,np.float64)
    for v,dtype,shape in zip(arrays,types,shapes,strict=True):
        require(v.dtype==dtype and v.shape==shape and v.flags.c_contiguous,
                f"Invalid array {v.shape} {v.dtype} {v.strides}, expected {shape} {dtype}")
    lib.forecast.argtypes=[ct.c_int]*4+[ct.c_void_p]*8
    lib.forecast.restype=None
    lib.forecast(*g.shape,len(members),workers,*[ct.c_void_p(v.ctypes.data) for v in arrays])
    return out


def lists(rows):
    # Prohibit repeated family evidence at the same coordinate within one budget.
    rules=dict(information=lambda r:-r["info"],length=lambda r:-r["run_cm"],
               strength=lambda r:-r["strength"],carriers=lambda r:(-r["k"],-r["strength"]),
               random=lambda r:sha256(r["key"].encode()).digest(),
               registry=lambda r:-r["info"],persistence=lambda r:(-r["gap_years"],-r["info"]))
    output=[]
    for rule,order in rules.items():
        pool=[r for r in rows if r["dated"] and (rule!="registry" or r["stored"])
              and (rule!="persistence" or (r["sites"]>=2 and r["gap_years"]>0))]
        pool.sort(key=lambda r:(order(r),r["key"]))
        for single in (0,1):
            used=[]
            for r in pool:
                conflict=any(u["chrom"]==r["chrom"] and (single or
                    (u["start"]<r["start"]+8 and r["start"]<u["start"]+8 and
                     set(u["people"].split(",")).intersection(r["people"].split(",")))) for u in used)
                if conflict:
                    continue
                used.append(r)
                output.append(dict(rule=rule,single=single,rank=len(used),**r))
                if len(used)==12:
                    break
    return output


def main(work,out,workers):
    started=monotonic()
    out.mkdir(parents=True,exist_ok=False)
    so=work/"info.so"
    subprocess.run(["g++","-std=c++17","-O3","-fopenmp","-march=native","-fPIC",
                    "-shared",str(HERE/"information.cpp"),"-o",str(so)],check=True)
    lib=ct.CDLL(str(so.resolve()))
    g,s=ordered(work)
    bounds=np.load(work/"bounds.npy")
    grid={int(r["tile"]):(int(r["chrom"]),int(r["lo"])) for r in read(OUT/"grid.tsv")}
    coords=edges_for(grid,s)
    tips=people()
    mids=np.array([(int(r["first"])+int(r["last"]))/2 if r["first"]!="NA" else np.nan for r in tips])
    for tag in ("regional","pooled"):
        with np.load(work/(tag+".npz")) as f:
            data=dict(f)
        base,checks=cliques(data,grid,g,s,bounds)
        print(tag,Counter(len(b[0]) for b in base), "groups", round(monotonic()-started,2),flush=True)
        write(out/(tag+"_cliques.tsv"),checks)
        a=np.full((len(base),5),-1,np.int32)
        for j,b in enumerate(base):
            a[j,:len(b[0])]=b[0]
            a[j,-1]=b[1]
        forecasted=forecast(lib,g,s,a,mids,coords,data,workers)
        rows=[]
        for j,(who,t,count,first,strength,rare,prior,blind,strict,delta,tv) in enumerate(base):
            c,start=grid[t]
            p=[tips[i] for i in who]
            dated=all(r["first"]!="NA" for r in p)
            gap=(max(0,max(int(r["first"]) for r in p)-min(int(r["last"]) for r in p)) if dated else -1)
            ids=sample(r["master_id"] for r in p)
            v=forecasted[j]
            rows.append(dict(key=f"{c}.{start}.{ids}",chrom=c,start=start,people=ids,k=len(who),tile=t,
                run_start=grid[first][1],run_cm=4*count+4,dated=int(dated),gap_years=gap,
                sites=len({r["site"] for r in p}),panels=sample(sorted({n for r in p for n in r["panels"].split(",")})),
                stored=prior,direct=blind,strength=round(strength,5),rare=rare,
                triple_tv=strict,ts_margin="NA" if delta is None else round(delta,5),
                tv_margin="NA" if tv is None else round(tv,5),left_n=int(v[1]),right_n=int(v[2]),
                left_gap=round(v[3],4),right_gap=round(v[4],4),info=round(v[0],7) if dated else 0))
        rows.sort(key=lambda r:(-r["info"],r["key"]))
        pack(out/(tag+"_ranks.tsv.gz"),rows)
        shortlist=lists(rows)
        write(out/(tag+"_shortlist.tsv"),shortlist)
        print(tag,"time",round(monotonic()-started,1),"s",flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    for k in ("work","out"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--workers",type=int,default=6,choices=range(1,9))
    a=ap.parse_args()
    main(a.work,a.out,a.workers)
