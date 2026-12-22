"""Joint observation likelihoods under alternative local sharing patterns."""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path

import numpy as np

from freeze import OUT, read, require, write
from fourth import TRIO, LOCI
from scan import UNCLE, NAMES, get_data, single_calls, mask
from model import prediction


def assignments():
    for uncle in ("VW","TV","UV","TU"):
        known = list(dict.fromkeys("TUM"+uncle))
        for x in ["XY"]+[k+"X" for k in known]+["".join(a) for a in combinations(known,2)]:
            yield uncle,x


def coefficients():
    # For each ordered observation pattern and assignment, count how many
    # draws require i distinct founder copies with 1 and j with 0.
    states = list(assignments())
    counts = np.zeros((16,len(states),25))
    for j,(u,x) in enumerate(states):
        for sampled in product("TU","TM",u,x):
            copies = sorted(set(sampled))
            for pattern in product((0,1),repeat=len(copies)):
                allele = dict(zip(copies,pattern,strict=True))
                row = sum(allele[label]*(1<<i) for i,label in enumerate(sampled))
                counts[row,j,sum(pattern)*5+len(copies)-sum(pattern)] += 1/16
    return states,counts


def basis(p):
    return np.column_stack([p**i*(1-p)**j for i,j in product(range(5),repeat=2)])


def numerical_check(states,c):
    for p in (.025,.1,.5,.71,.975):
        table = c @ basis(np.array([p]))[0]
        np.testing.assert_allclose(table.sum(axis=0),1,atol=1e-13)
        require((table>0).all(),"Missing observation probability")
        # With an independent uncle, marginalizing him must give the
        # three-observation predictions used in the original search.
        for a,b in product(range(2),repeat=2):
            use = np.arange(16)%4==a+2*b
            conditional = table[use & (np.arange(16)>=8)].sum(axis=0)/table[use].sum(axis=0)
            expect = prediction(np.array([p]),a,b)[0,:4]
            take = [states.index(("VW",x)) for x in ("TX","UX","MX","UM")]
            np.testing.assert_allclose(conditional[take],expect,atol=1e-13)


def calculate(freq,obs,c):
    result = np.empty((len(freq),c.shape[1]))
    terms = basis(freq)
    for j in range(16):
        same = obs==j
        result[same] = np.log(terms[same] @ c[j].T)
    return result - result[:,0,None]


def windows():
    yield from LOCI.items()
    regions = [(int(r["chrom"]),float(r["start_cm"]),float(r["end_cm"]))
               for r in read(OUT/"locations.tsv") if r["region"]=="background" and r["top"]==UNCLE]
    require([(c,x) for c,x,y in regions]==[(2,216),(4,12),(7,96),(8,36),(8,48),(8,60)],
            "Selected uncle windows changed")
    for c,x,y in regions:
        yield "chr%d_%d"%(c,x),(c,x,y)
    yield "chr8_union",(8,36.,72.)


def run(archive, out, states, coeff):
    out.mkdir(exist_ok=False,parents=True)
    roster = [r for r in read(OUT/"members.tsv") if "lake_sevan" in r["panels"].split(",")
              and r["damage"]=="0" and r["hold"]=="0"]
    raw,smap = get_data(archive,roster)
    g = single_calls(roster,raw,smap)
    subjects = [TRIO[0],TRIO[1],UNCLE,TRIO[2]]
    full = mask(smap)
    for k in subjects:
        full &= g[k]<2
    common = np.array(["T" in u and "T" in x for u,x in states])
    models, checks = [],[]
    for region,(chrom,lo,hi) in windows():
        ix = np.flatnonzero(full & (smap.chrom==chrom) & (smap.cm>=lo) &
                            ((smap.cm<=hi) if region in ("core","span") else (smap.cm<hi)))
        code = sum(g[t][ix].astype(int)*(1<<i) for i,t in enumerate(subjects))
        quarters = np.minimum(3,((smap.cm[ix]-lo)*4/(hi-lo)).astype(int))
        for ref in ("panel","outside_site"):
            peers = [g[r["master_id"]][ix] for r in roster if r["master_id"] not in subjects and
                     (ref=="panel" or r["site"]!="Bagheri-Tchala")]
            z,o = [sum((v==i).astype("i2") for v in peers) for i in (0,1)]
            use = (z>=2)&(o>=2)&(z+o>=14)
            for j,tag in enumerate(NAMES):
                keep = use&(smap.tv[ix]==j)
                f = (o[keep]+.5)/(o[keep]+z[keep]+1)
                ratio = calculate(f,code[keep],coeff)
                detail = dict(region=region,chrom=chrom,lo_cm=lo,hi_cm=hi,reference=ref,markers=tag)
                for omit in range(5):
                    vals = ratio if omit==0 else ratio[quarters[keep]!=omit-1]
                    total = vals.sum(axis=0)
                    if not omit:
                        for k,(u,x) in enumerate(states):
                            models.append(dict(**detail,n=len(vals),uncle=u,third=x,shared=int(common[k]),
                                               log_ratio=round(total[k],8)))
                    i,h = [int(np.argmax(np.where(selector,total,-np.inf))) for selector in (common,~common)]
                    checks.append(dict(**detail,omit=omit,n=len(vals),shared="/".join(states[i]),
                                       other="/".join(states[h]),best_shared=round(total[i],8),
                                       best_other=round(total[h],8),difference=round(total[i]-total[h],8)))
    write(out/"assignments.tsv",models)
    write(out/"joint.tsv",checks)


if __name__=="__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--archive",type=Path)
    ap.add_argument("--out",type=Path)
    args = ap.parse_args()
    states,c = coefficients()
    numerical_check(states,c)
    print(len(states),"models normalized and recovered the conditional predictions.")
    if args.archive:
        run(args.archive,args.out,states,c)
