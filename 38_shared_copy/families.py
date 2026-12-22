"""Mask unphased family genotypes. Score first, label from reserved transmissions."""
from pathlib import Path
import argparse

import numpy as np

from likelihood import score, loss
from prepare import HIST, pedigree, read, save, require
from simulate import SEED, LENGTHS, frequency, windows


def one(g, rng, availability):
    y = np.where(g==1,rng.integers(0,2,size=g.shape,dtype=np.int8),g//2)
    return np.where(rng.random(g.shape)<availability,y,-1).astype(np.int8)


def transmitted(child, other):
    # The other parent has two copies of the same allele.
    t = child - other//2
    valid = (other==0)|(other==2)
    clean = (t==0)|(t==1)
    return np.where(valid & clean,t,-1), valid & (child>=0) & ~clean


def label(g, early):
    p, q, a, b = g.T
    ta, ea = transmitted(a,q)
    tb, eb = transmitted(b,q)
    ok = (p==1)&(ta>=0)&(tb>=0)
    agree = int((ok & (ta==tb)).sum())
    left, right = int((ok & early).sum()),int((ok & ~early).sum())
    n = left+right
    truth = "ambiguous"
    if min(left,right)>=2 and n>=12:
        if agree/n>=.95:
            truth = "same"
        elif agree/n<=.05:
            truth = "opposite"
    return dict(truth=truth,left=left,right=right,agree=agree,
                label_errors=int(((ea.astype(int)+eb)*(p==1)).sum()))


def siblings(data, win, key, g, observed, freq, seed, rows, predictions):
    for arm in (0,1):
        full = g[:,[arm,1-arm,2,3]]
        for width in LENGTHS:
            for start,ix,q,anchors,held in win[width]:
                fields = dict(**key,length=width,start=start,parent=("father","mother")[arm])
                rng = np.random.default_rng([SEED,3,seed,arm,width,start])
                y = np.column_stack((full[ix,0],observed[ix]))
                comparison = score(y,1,freq[ix],data["tv"][ix],q,rng)
                # No child B or second parent in this prediction.
                pair = np.column_stack((full[held,0],observed[held,0]))
                ref, bad = transmitted(full[held,3],full[held,1])
                result = label(full[anchors],data["cm"][anchors] < start+width/2)
                rows.append(dict(**fields,**comparison,**result,check_errors=int(bad.sum())))
                if result["truth"]=="same":
                    for r in loss(pair,1,freq[held],data["tv"][held],ref):
                        predictions.append(dict(**fields,**r))


def control(data, key, g, role, window, freq, rng, daughter=None):
    start,ix,q,_,_ = window
    order = [role]+[x for x in range(3) if x!=role]
    y = g[ix][:,order].copy()
    y[:,1:] = one(y[:,1:],rng,.8 if daughter is None else 1.)
    if daughter is not None:
        require(role!=2,"daughter must be single allele")
        y[:,order.index(2)] = daughter[ix]
    return dict(**key,start=start,diploid=("father","mother","child")[role],
                **score(y,1,freq[ix],data["tv"][ix],q,rng))


def group_ids(families):
    # Collapse overlapping sibships including grandparents to one connected family.
    members = {}
    for parents,kids in families.items():
        group = set(parents)|set(kids)
        for person in list(group):
            group |= members.get(person,set())
        for person in group:
            members[person] = group
    return {k:min(members[k[0]]) for k in families}


def modern(inputs,panel,rows,predictions,controls,identities):
    people,pool,pop,families = pedigree(inputs)
    groups = group_ids(families)
    with np.load(panel/"modern.npz") as a:
        names = a["names"].tolist()
        data = {k:a[k] for k in ("cm","pos","tv")}
        h = a["hap"]
    win = windows(data)
    idx = {a:i for i,a in enumerate(names)}
    refs = {area:frequency(h,[idx[a] for a in pool if area=="pool" or pop[a][1]==area])
            for area in ("pool","AFR","AMR","EUR","EAS","SAS")}
    for num,(parents,kids) in enumerate(families.items()):
        family = groups[parents]
        persons = list(parents)+kids
        areas = {pop[p][1] for p in persons if p in pop}
        area = areas.pop() if len(areas)==1 else "pool"
        ids = [idx[a] for a in persons]
        g = h[:,ids,:].sum(axis=2,dtype=np.int8)
        key = dict(source="IGSR",family=family,chrom=22,reference=area,unit=num+1)
        for width in LENGTHS:
            rng = np.random.default_rng([SEED,1,num,width])
            window = win[width][rng.integers(len(win[width]))]
            controls.append(control(data,dict(**key,length=width),g,(num+2)%3,window,refs[area],rng))
        if len(kids)==2:
            identities.append(dict(**key,father=parents[0],mother=parents[1],first=kids[0],second=kids[1]))
            obs = one(g[:,2:], np.random.default_rng([SEED,2,num]),.8)
            siblings(data,win,key,g,obs,refs[area],num,rows,predictions)
    require(len(identities)==5 and len({k["family"] for k in identities})==5, "related sibships")


def medieval(panel,rows,predictions,controls,identities,alignment):
    info = read(Path(__file__).resolve().parents[1]/"13_parental_transmission/outputs/identity.tsv")
    require([r["person"] for r in info]==HIST and len({r["run"] for r in info})==5, "public runs")
    require([r["role"] for r in info[1:]]==["daughter","mother","father","son"],"roles")
    for c in (14,22):
        key = dict(source="Vasterhus",family="Vasterhus",chrom=c,reference="AF_ALL",unit=598)
        identities.append(dict(**key,father="mbv190",mother="mbv111",first="wes056",second="mbv250"))
        with np.load(panel/f"ancient{c}.npz") as z:
            data = dict(z)
        g, obs, freq = data["g"],data["observed"],data["freq"]
        hom = (obs>=0)&np.isin(g[:,2],[0,2])
        correct = obs == g[:,2]//2
        for group,keep in (("all",hom),("tv",hom&data["tv"])):
            row = dict(chrom=c,view=group,checked=int(keep.sum()),agree=int((correct&keep).sum()))
            require(row["checked"]>=100 and row["agree"]/row["checked"]>=.98,"check daughter orientation")
            alignment.append(row)
        win = windows(data)
        single = np.column_stack((obs,one(g[:,3],np.random.default_rng([SEED,4,c]),1.)))
        siblings(data,win,key,g,single,freq,1000+c,rows,predictions)
        for width in LENGTHS:
            for window in win[width]:
                for role in range(2):
                    rng = np.random.default_rng([SEED,5,c,width,window[0],role])
                    controls.append(control(data,dict(**key,length=width),g,role,window,freq,rng,obs))


def main():
    p = argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        p.add_argument(name,type=Path)
    args = p.parse_args()
    tables = {k:[] for k in ("siblings","family_loss","controls","families","orientation")}
    modern(args.inputs,args.panel,*list(tables.values())[:-1])
    medieval(args.panel,*tables.values())
    args.out.mkdir(exist_ok=True,parents=True)
    for name,table in tables.items():
        save(args.out/(name+".tsv"),table)
        print(name,len(table))


if __name__=="__main__":
    main()
