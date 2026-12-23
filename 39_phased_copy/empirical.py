"""Check phased-copy choice against transmissions inferred without using phase."""
from pathlib import Path
import argparse
import numpy as np

from panel import (SEED,LENGTHS,Panel,frequency,one,transmitted,label,group_ids,require,save)
from model import model,allele_loss


def encoded(h,x,change):
    return np.where(x>=change,h[:,0]+2*h[:,1],2*h[:,0]+h[:,1])


def run(a,supplement=None):
    panel=Panel(a.inputs,a.panel)
    groups=group_ids(panel.families)
    refs={k:frequency(panel.h,[panel.idx[p] for p in panel.eligible
                               if k=="pool" or panel.pops[p][1]==k])
          for k in ("pool","EUR","EAS","SAS","AFR","AMR")}
    tv=panel.meta["tv"]
    cm=panel.meta["cm"]
    outcomes,control,check,who=[],[],[],[]
    for unit,(parents,kids) in enumerate(panel.families.items(),1):
        persons=list(parents)+kids
        group={panel.pops[x][1] for x in persons if x in panel.pops}
        area=group.pop() if len(group)==1 else "pool"
        freq=refs[area]
        h=panel.h[:,[panel.idx[x] for x in persons]]
        g=h.sum(axis=2,dtype=np.int8)
        meta=dict(family=groups[parents],unit=unit,reference=area)
        for length in LENGTHS:
            rng=np.random.default_rng([SEED,701,unit,length])
            windows=panel.win[length]
            start,ix,_,_,_=windows[rng.integers(len(windows))]
            x=(cm[ix]-start)/length
            first=unit%2
            y=np.column_stack((encoded(h[ix,2],x,2),g[ix,first],one(g[ix,1-first],rng,.8)))
            result,_=model("PDS").compare(y,freq[ix],tv[ix],x)
            control.append(dict(**meta,length=length,layout="PDS",start=start,
                                diploid=("father","mother")[first],**result))
        if len(kids)!=2:
            continue
        who.append(dict(**meta,father=parents[0],mother=parents[1],first=kids[0],second=kids[1]))
        masked=one(g[:,2:],np.random.default_rng([SEED,702,unit]),.8)
        for arm in (0,1):
            for length in LENGTHS:
                for start,ix,_,anc,held in panel.win[length]:
                    truth=label(g[anc][:,[arm,1-arm,2,3]],cm[anc]<start+length/2)
                    t,err=transmitted(g[held,3],g[held,1-arm])
                    z=(cm[held]-start)/length
                    x=(cm[ix]-start)/length
                    cut=np.random.default_rng([SEED,703,unit,arm,start,length]).uniform(.3,.7)
                    for layout in ("PDS","PSS"):
                        first=g[:,2] if layout=="PDS" else masked[:,0]
                        for condition in ("ordinary","exchange"):
                            change=cut if condition=="exchange" else 2.
                            key=dict(**meta,length=length,start=start,parent=("father","mother")[arm],
                                     layout=layout,condition=condition)
                            y=np.column_stack((encoded(h[ix,arm],x,change),first[ix],masked[ix,1]))
                            result,_=model(layout).compare(y,freq[ix],tv[ix],x)
                            outcomes.append(dict(**key,**truth,check_errors=int(err.sum()),
                                            switch=round(cut,8) if change<1 else "NA",**result))
                            if truth["truth"]=="same":
                                # The third column is hidden. Only the first child is a predictor.
                                withheld=np.column_stack((encoded(h[held,arm],z,change),first[held],
                                                           np.full(len(held),-1)))
                                if supplement is not None and condition=="ordinary":
                                    supplement(key,withheld,freq[held],tv[held],t,g[held,arm]==1)
                                for stats in allele_loss(withheld,layout,freq[held],tv[held],z,t,
                                                         g[held,arm]==1,result,family=True):
                                    check.append(dict(**key,**stats))
    require(len(who)==len(set(r["family"] for r in who))==5,"two-child families")
    require(len(control)==1194 and len(set(r["family"] for r in control))==594,"controls")
    if supplement is not None:
        return
    for name,rows in (("siblings",outcomes),("families",who),("controls",control),("transmissions",check)):
        print(name,len(rows))
        save(a.out/(name+".tsv"),rows)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        ap.add_argument(name,type=Path)
    run(ap.parse_args())
