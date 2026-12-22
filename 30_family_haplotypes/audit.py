"""Independently sum over ancestral alleles and inspect coverage on the map."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path

import numpy as np

from freeze import OUT, read, require, write
from fourth import TRIO
from joint import assignments, windows
from scan import UNCLE, NAMES, get_data, single_calls, mask


def probabilities():
    # An independent calculation. Iterate over all founder bits first,
    # then use the fraction of each genotype carrying the observed allele.
    alphabet = "TUMVWXY"
    founders = np.array(list(product((0,1),repeat=7)))
    counts = founders.sum(axis=1)
    states = list(assignments())
    terms = np.empty((16,len(states),8))
    codes = np.array(list(product((0,1),repeat=4)))
    codes = codes[:,::-1]
    for k,(u,x) in enumerate(states):
        prob = np.stack([founders[:,[alphabet.index(ch) for ch in pair]].mean(axis=1)
                         for pair in ("TU","TM",u,x)],axis=1)
        option = np.where(codes[:,None,:],prob,1-prob).prod(axis=2)
        for i in range(8):
            terms[:,k,i] = option[:,counts==i].sum(axis=1)
    return terms


def recompute(alleles,f,terms):
    pattern = alleles @ np.array([1,2,4,8])
    basis = np.stack([f**i*(1-f)**(7-i) for i in range(8)],axis=1)
    v = np.empty((len(f),len(list(assignments()))))
    for code in range(16):
        hit = pattern==code
        v[hit]=basis[hit]@terms[code].T
    return np.log(v/v[:,0,None])


def run(archive, out):
    out.mkdir(exist_ok=False,parents=True)
    people = [r for r in read(OUT/"members.tsv") if r["hold"]==r["damage"]=="0"
              and "lake_sevan" in r["panels"].split(",")]
    raw,smap=get_data(archive, people)
    calls = single_calls(people,raw,smap)
    order = [TRIO[0],TRIO[1],UNCLE,TRIO[2]]
    states = list(assignments())
    common = np.array(["T" in u and "T" in x for u,x in states])
    terms = probabilities()
    scores = {(r["region"],r["reference"],r["markers"],r["uncle"],r["third"]):float(r["log_ratio"])
              for r in read(OUT/"assignments.tsv")}
    contrasts = {(r["region"],r["reference"],r["markers"],int(r["omit"])):float(r["difference"])
                 for r in read(OUT/"joint.tsv")}
    rows, errors, sides = [], [], []
    breaks = {}
    for region,(c,lo,hi) in windows():
        ix = np.flatnonzero(mask(smap)&(smap.chrom==c)&(smap.cm>=lo)&
                             ((smap.cm<=hi) if region in ("core","span") else (smap.cm<hi)))
        genotypes = np.column_stack([calls[k][ix] for k in order])
        for ref in ("panel","outside_site"):
            peers = np.column_stack([calls[r["master_id"]][ix] for r in people
                                     if r["master_id"] not in order and
                                     (ref=="panel" or r["site"]!="Bagheri-Tchala")])
            n = (peers<2).sum(axis=1)
            ones = (peers==1).sum(axis=1)
            keep = (genotypes.max(axis=1)<2)&(n>=14)&(ones>=2)&(n-ones>=2)
            for j,tag in enumerate(NAMES):
                ok = keep&(smap.tv[ix]==j)
                q = ix[ok]
                cm,bp = smap.cm[q],smap.bp[q]
                gap = np.argmax(np.diff(bp))
                rows.append(dict(region=region,reference=ref,markers=tag,n=len(q),
                    first_bp=bp.min(),last_bp=bp.max(),gap_left_bp=bp[gap],gap_right_bp=bp[gap+1],
                    gap_bp=bp[gap+1]-bp[gap],gap_cm=round(cm[gap+1]-cm[gap],5),
                    largest_gap_cm=round(np.diff(np.r_[lo,np.sort(cm),hi]).max(),5)))
                v = recompute(genotypes[ok],(ones[ok]+.5)/(n[ok]+1),terms)
                if region in ("peak","chr8_union"):
                    if ref=="panel" and tag=="ts":
                        breaks[region] = (int(bp[gap])+int(bp[gap+1]))//2
                    split = breaks[region]
                    require(bp[gap]<split<bp[gap+1] and bp[gap+1]-bp[gap]>3_000_000,
                            "Largest gap no longer common to the marker sets")
                    for side,on_side in (("left",bp<=split),("right",bp>split)):
                        total = v[on_side].sum(axis=0)
                        a,b = [np.argmax(np.where(choice,total,-np.inf)) for choice in (common,~common)]
                        sides.append(dict(region=region,reference=ref,markers=tag,side=side,split_bp=split,
                                          n=int(on_side.sum()),first_bp=bp[on_side].min(),last_bp=bp[on_side].max(),
                                          sparse=int(on_side.sum()<(35 if j else 120)),
                                          shared="/".join(states[a]),other="/".join(states[b]),
                                          best_shared=round(total[a],8),best_other=round(total[b],8),
                                          difference=round(total[a]-total[b],8)))
                values = v.sum(axis=0)
                for k,(u,x) in enumerate(states):
                    errors.append(abs(values[k]-scores[region,ref,tag,u,x]))
                parts = np.searchsorted(np.linspace(lo,hi,5)[1:-1],cm,side="right")+1
                for omit in range(5):
                    total = v[parts!=omit].sum(axis=0)
                    delta = total[common].max()-total[~common].max()
                    errors.append(abs(delta-contrasts[region,ref,tag,omit]))
    require(len(errors)==2000 and max(errors)<1e-7,"Different joint score")
    write(out/"map.tsv",rows)
    write(out/"flanks.tsv",sides)
    print("Checked",len(errors),"scores and differences. Largest absolute error",max(errors))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    run(args.archive,args.out)
