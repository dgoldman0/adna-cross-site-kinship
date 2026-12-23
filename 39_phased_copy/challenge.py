"""Public, unresolved intervals. Use one model implementation throughout Study 39."""
from pathlib import Path
import argparse
from hashlib import sha256
import numpy as np

from panel import ROOT,hashed,record,read,save,require
from model import model

LIBRARIES=dict(merged="merged_geno",shotgun="wgs_geno",capture="cap_geno")
ARCHIVE="PRJEB107193"
REFERENCES="1000 Genomes Phase 3 hapROH 1240k"
ARRAY="Behar et al. 2013 PMID 25079123"
HASHES={
    "bed":"25cd5e2f24d297565b22a26a84dabdfa4863688564885f925133e4cfd74ab6e0",
    "bim":"14db779480560d75806d38fea3be0bdae9d2f8be4bc4ba8fec3b7a6b9e23fe27",
    "fam":"6843a2933eab2bda057c8df642df31c3668eb6c7be2d7cbcfbbb4953654c9c26",
    "raw":"c63f90d298149a1e4fa36d91df2008f19996ff12cc1a8e824a5fed49ac091128",
    "meta":"19430902015b9ffc741cab13e58f5c1dff7661b0390c515f7953aaa16f22bb5b",
    "map":"8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
}


def load_sources(a):
    files=read(a.out/"sources.tsv")
    def check(k,path,source):
        row=record(path,source)
        require(row["sha256"]==HASHES[k],k)
        files.append(row)
    check("raw",a.raw,ARCHIVE)
    check("meta",a.meta,ARRAY)
    check("map",a.snp,"AADR v66.p1 doi:10.7910/DVN/FFIDCW")
    for ext in ("bed","bim","fam"):
        check(ext,Path(str(a.prefix)+"."+ext),ARRAY)
    for c in (1,2,3,7):
        files.append(record(a.reference/f"chr{c}.hdf5",REFERENCES))
    files.append(record(a.reference/"meta_df_all.csv",REFERENCES))
    for file in ("targets.tsv","runs.tsv"):
        files.append(record(ROOT/file,"Study 39 frozen definitions"))
    # Only four public coordinate/frequency fields from the marker index.
    with np.load(a.index,allow_pickle=False) as z:
        fields={k:z[k] for k in ("chrom","bp37","af_eur","is_tv")}
    for k,x in fields.items():
        files.append(dict(file="marker_index."+k,source=f"public {ARCHIVE} grid {x.dtype} C order",
                          bytes=x.nbytes,sha256=sha256(x.tobytes()).hexdigest()))
    runs=read(ROOT/"runs.tsv")
    ids=[r["person"] for r in runs]
    require(len(set(ids))==len(runs)==4 and len({r[k] for r in runs for k in ("shotgun","capture")})==8,
            "duplicate library or burial")
    with np.load(a.raw,allow_pickle=False) as z:
        names=z["individuals"].tolist()
        require(len(names)==len(set(names))==11 and set(ids)<=set(names),"run identities")
        raw={k:z[v] for k,v in LIBRARIES.items()}
    for k,y in raw.items():
        require(y.shape==(11,len(fields["bp37"])) and np.isin(y,[0,2,3]).all(),k)
        require(len({sha256(y[names.index(p)].tobytes()).digest() for p in ids})==4,"duplicate assay")
    save(a.out/"inputs.tsv",files)
    return fields,raw,names


def manifest(path):
    out={k:{} for k in (1,2,3,7)}
    with path.open() as f:
        for row in f:
            _,c,_,p,a,b=row.split()
            if c in ("1","2","3","7"):
                d=out[int(c)]
                d[int(p)]=(a,b) if int(p) not in d else None
    return out


def load_array(a,needed):
    ids=[s.split()[1] for s in Path(str(a.prefix)+".fam").read_text().splitlines()]
    require(len(ids)==len(set(ids))==1774,"panel identity")
    meta=read(a.meta)
    ix={}
    for name in needed:
        options={name}|{r["vcf_id"] for r in meta if r["orig_id"]==name}
        idx,=[j for j,x in enumerate(ids) if x in options]
        ix[name]=idx
    require(len(set(ix.values()))==len(needed),"panel duplicates")
    loci={k:{} for k in (1,2,3,7)}
    with Path(str(a.prefix)+".bim").open() as f:
        for i,line in enumerate(f):
            c,_,_,p,a1,a2=line.split()
            if c in ("1","2","3","7"):
                d=loci[int(c)]
                d[int(p)]=(i,a1,a2) if int(p) not in d else None
    path=Path(str(a.prefix)+".bed")
    with path.open("rb") as f:
        require(f.read(3)==b"\x6c\x1b\x01","marker-major PLINK")
    bed=np.memmap(path,dtype=np.uint8,mode="r",offset=3,shape=(i+1,(len(ids)+3)//4))
    for name,i in ix.items():
        calls=(bed[:,i//4]>>(2*(i%4)))&3
        ix[name]=np.array([2,-1,1,0],np.int8)[calls]
    require(len({sha256(v.tobytes()).digest() for v in ix.values()})==len(ix),"duplicate diploids")
    return loci,ix


def flip(a,b,r,t):
    if {a,b} in ({"A","T"},{"C","G"}):
        return None
    if (a,b)==(t,r):
        return False
    if (a,b)==(r,t):
        return True
    comp=dict(A="T",T="A",C="G",G="C")
    x=(comp.get(a),comp.get(b))
    return False if x==(t,r) else True if x==(r,t) else None


def regions(a,chrom,targets,fields,raw,names,snp,loci,diploids,direct):
    import h5py
    pops={r["sample"]:r["pop"] for r in read(a.reference/"meta_df_all.csv")}
    with h5py.File(a.reference/f"chr{chrom}.hdf5") as f:
        samples=f["samples"].asstr()[:].tolist()
        require(len(set(samples))==len(samples)==2504 and set(samples)==set(pops),"reference identity")
        pos=f["variants/POS"][:]
        cm=f["variants/MAP"][:].astype(float)*100
        ref=f["variants/REF"].asstr()[:]
        alts=f["variants/ALT"].asstr()[:]
        alt=alts[:,0]
        eur=np.array([pops[s] in ("CEU","GBR","IBS","TSI","FIN") for s in samples])
        sel=(pos>=min(int(r["lo"]) for r in targets))&(pos<=max(int(r["hi"]) for r in targets))
        sel &= (alts[:,1:]=="").all(axis=1)&np.isin(ref,list("ACGT"))&np.isin(alt,list("ACGT"))&(ref!=alt)
        sel &= np.r_[True,np.diff(pos)>0]&np.r_[np.diff(pos)>0,True]
        ix=np.flatnonzero(sel)
        geno=f["calldata/GT"][ix,:,:]
        pos,cm,ref,alt=map(lambda v:v[sel],(pos,cm,ref,alt))
    require(np.isin(geno,[0,1]).all() and np.all(np.diff(cm)>=0),"phase panel grid")
    tv=np.isin(ref,["A","G"])!=np.isin(alt,["A","G"])
    index={}
    for j in np.flatnonzero(fields["chrom"]==chrom):
        p=int(fields["bp37"][j])
        index[p]=j if p not in index else None
    # The raw matrix codes 2 as REF, 0 as ALT on its public AADR grid.
    rid=np.full(len(pos),-1,int)
    mapped=np.full((len(pos),len(diploids)),-1,np.int8)
    for i,(p,r,t) in enumerate(zip(pos,ref,alt)):
        j=index.get(p)
        pair=snp.get(p)
        if j is not None and pair and set(pair)=={r,t} and fields["is_tv"][j]==tv[i]:
            rid[i]=j
        row=loci.get(p)
        if not row:
            continue
        b,a1,a2=row
        reverse=flip(a1,a2,r,t)
        if reverse is None:
            continue
        for col,d in enumerate(diploids.values()):
            if d[b]>=0:
                mapped[i,col]=2-d[b] if reverse else d[b]
    usable=rid>=0
    ref_af=geno[:,eur,:].mean(axis=(1,2))
    corr=np.corrcoef(fields["af_eur"][rid[usable]],1-ref_af[usable])[0,1]
    require(corr>.97,("raw grid orientation",chrom,corr))
    for row in targets:
        who=row["people"].split(",")
        layout=row["layout"]
        require(len(who)==len(set(who))==len(layout),"person order")
        target=samples.index(who[0])
        keep=(pos>=int(row["lo"]))&(pos<=int(row["hi"]))
        anchor=geno[:,target,:]
        span=cm[keep][-1]-cm[keep][0]
        require(span>0,"genetic length")
        x=(cm-cm[keep][0])/span
        for library,source in raw.items():
            columns=[2*anchor[:,0]+anchor[:,1]]
            for k,name in zip(layout[1:],who[1:]):
                if k=="D":
                    columns.append(mapped[:,list(diploids).index(name)])
                else:
                    v=np.full(len(pos),-1,np.int8)
                    r=source[names.index(name),rid[usable]]
                    v[usable]=np.where(r==3,-1,r==0)
                    columns.append(v)
            y=np.column_stack(columns)
            for person,kind,obs in zip(who,layout,columns):
                if kind=="S":
                    valid=keep&(obs>=0)
                    direct.append(dict(case=row["case"],span=row["span"],library=library,
                                       target=who[0],burial=person,n=int(valid.sum()),
                                       h0=int((obs[valid]!=anchor[valid,0]).sum()),
                                       h1=int((obs[valid]!=anchor[valid,1]).sum())))
            observed=keep&(columns[-1]>=0)
            pair=dict(case=row["case"],span=row["span"],library=library,layout=layout,
                      length=round(float(span),5),polarity=round(float(corr),5),pair_n=int(observed.sum()),
                      pair_h0=int((columns[-1][observed]!=anchor[observed,0]).sum()),
                      pair_h1=int((columns[-1][observed]!=anchor[observed,1]).sum()))
            if len(layout)==2:
                yield pair,None
                continue
            valid=keep&(y>=0).all(axis=1)
            order=np.flatnonzero(valid)
            order=order[np.argsort(hashed(pos[order]),kind="stable")]
            bins=np.floor(cm[order]*100).astype(int)*2+tv[order]
            use=np.sort(order[np.unique(bins,return_index=True)[1]])
            refs={"EUR":eur.copy(),"pooled":np.ones(len(samples),bool),
                  "local":np.array([pops[p]==pops[who[0]] for p in samples])}
            scores=[]
            for name,ind in refs.items():
                ind[target]=False
                af=(geno[use][:,ind,:].sum(axis=(1,2))+.5)/(2*ind.sum()+1)
                r,detail=model(layout).compare(y[use],af,tv[use],x[use],True)
                for view,fit in zip(("pooled","ts","tv"),detail):
                    scores.append(dict(case=row["case"],span=row["span"],library=library,layout=layout,
                            reference=name,reference_n=int(ind.sum()),view=view,ts=r["ts"],tv=r["tv"],
                            eligible=r["eligible"],**fit,
                            **{"exclude3":"NA"} if len(layout)==3 else {}))
            yield pair,scores


def run(a):
    fields,raw,names=load_sources(a)
    targets=read(ROOT/"targets.tsv")
    required=sorted({p for r in targets for p,k in zip(r["people"].split(","),r["layout"]) if k=="D"})
    loci,dip=load_array(a,required)
    snp=manifest(a.snp)
    pairs,all_scores,direct=[],[],[]
    for c in (2,1,3,7):
        rows=[r for r in targets if int(r["chrom"])==c]
        for pair,scores in regions(a,c,rows,fields,raw,names,snp[c],loci[c],dip,direct):
            pairs.append(pair)
            if scores:
                all_scores.extend(scores)
    save(a.out/"direct.tsv",direct)
    save(a.out/"challenges.tsv",all_scores)
    save(a.out/"libraries.tsv",pairs)
    print(len(pairs),len(all_scores))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    for name in ("out","raw","index","snp","reference","prefix","meta"):
        ap.add_argument(name,type=Path)
    run(ap.parse_args())
