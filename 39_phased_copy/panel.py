"""Public chromosome and pedigree inputs. No interval fitting."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.parent/"38_shared_copy"
sys.path.insert(0,str(PREVIOUS))
from prepare import FROZEN, digest, pedigree, read, require, save
from simulate import hashed, windows, frequency
from families import group_ids, label, one, transmitted

SEED = 39021
TRAIN = ("JPT","TSI")
TEST = ("KHV","GBR","ITU","MSL")
LENGTHS = (5,10)
LAYOUTS = ("PDS","PSS","PDDS")


def record(path,source,name=None):
    return dict(file=name or path.name,source=source,bytes=path.stat().st_size,sha256=digest(path))


def prepare(inputs,out):
    from cyvcf2 import VCF
    out.mkdir(exist_ok=True,parents=True)
    files = [record(inputs/k,src) for k,src in [
        ("pedigree.txt","PRJEB55077"),("population.tsv","1000 Genomes Phase 3"),
        ("chr21.vcf.gz","PRJEB55077 GRCh38")]]
    for r in files[:2]:
        require(r["sha256"]==FROZEN[r["file"]],r)
    files.extend(record(PREVIOUS/(s+".py"),"Study 38") for s in
                 ("prepare","simulate","likelihood","families"))
    require(files[2]["sha256"]=="a925c112a1085faf01332bef0707b7f0304079fbd974a82de402d248037ea48b",
            "chromosome 21 file differs from the validated archive")
    people,pool,pops,families=pedigree(inputs)
    counts=Counter(pops[p][0] for p in pool)
    inventory=[]
    for pop in (*TRAIN,*TEST,"PJL","YRI"):
        split="train" if pop in TRAIN else "test" if pop in TEST else "too_few"
        require((split=="too_few")== (counts[pop]<48),pop)
        inventory.append(dict(pop=pop,split=split,eligible=counts[pop],
                              frequency=40 if split!="too_few" else 0,
                              donors=counts[pop]-40 if split!="too_few" else 0))
    panel = VCF(str(inputs/"chr21.vcf.gz"),lazy=True)
    names=panel.samples
    require(sorted(names)==people,"pedigree alignment")
    pos,cm,tv,h=[],[],[],[]
    for s in panel:
        if not s.is_snp or len(s.ALT)!=1:
            continue
        q=s.INFO.get("AF")
        x=s.INFO.get("CM")
        if q is None or not .05<=q<=.95 or x is None or not np.isfinite(x):
            continue
        a,b=s.REF,s.ALT[0]
        if a not in "ACGT" or b not in "ACGT" or a==b:
            continue
        g=s.genotype.array()
        if g.shape!=(len(names),3) or g[:,:2].min()<0 or g[:,:2].max()>1:
            continue
        require(s.CHROM in ("21","chr21") and np.all((g[:,2]==1)|(g[:,0]==g[:,1])),"phase")
        pos.append(s.POS)
        cm.append(x)
        tv.append((a in "AG")!=(b in "AG"))
        h.append(g[:,:2].astype(np.int8))
    panel.close()
    unique=np.diff(pos)>0
    ok=np.r_[True,unique]&np.r_[unique,True]
    meta={k:np.array(v)[ok] for k,v in dict(pos=pos,cm=cm,tv=tv).items()}
    require(ok.sum()>30000 and (np.diff(meta["cm"])>=0).all(),"chromosome map")
    chrom=np.stack(h)[ok]
    del h
    ids={sha256(chrom[:,i].sum(axis=1,dtype=np.int8).tobytes()).digest() for i in range(len(names))}
    require(len(ids)==len(names),"duplicate chromosome")
    np.savez(out/"chr21.npz",**meta,h=chrom,names=names)
    win=windows(meta)
    info=dict(records=len(pos),unique=int(ok.sum()),people=len(names),unrelated=len(pool),
              families=len(set(group_ids(families).values())),pairs=len(families),
              trios=sum(map(len,families.values())),siblings=sum(len(k)==2 for k in families.values()),
              windows5=len(win[5]),windows10=len(win[10]))
    print(info,flush=True)
    save(out/"inventory.tsv",inventory)
    save(out/"modern.tsv",[info])
    save(out/"sources.tsv",files)


class Panel:
    def __init__(self,inputs,folder):
        _,pool,pops,self.families=pedigree(inputs)
        with np.load(folder/"chr21.npz") as z:
            self.h=z["h"]
            self.names=z["names"].tolist()
            self.idx={p:i for i,p in enumerate(self.names)}
            self.meta={k:z[k] for k in ("pos","cm","tv")}
        self.win=windows(self.meta)
        self.pops=pops
        self.eligible=pool
        self.refs,self.donors={},{}
        for pop in TRAIN+TEST:
            ix=[self.idx[p] for p in pool if pops[p][0]==pop]
            require(len(ix)>=48,pop)
            self.refs[pop]=frequency(self.h,ix[:40])
            self.donors[pop]=np.array(ix[40:])
        self.pooled=frequency(self.h,[self.idx[p] for p in pool if pops[p][0] in TRAIN])


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("inputs",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    prepare(args.inputs,args.out)
