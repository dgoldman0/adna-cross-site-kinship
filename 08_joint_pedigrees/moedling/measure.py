"""Measure recorded arms only. Keep proposed and hidden connections out of the graph."""
from itertools import combinations
import numpy as np

from control import A,B,C,TRIO,require,pair


def arm_pairs(known):
    return sorted(k for k in known if set(k).intersection(TRIO))


def check_identity(archive, ids, pairs, sites):
    reference = sorted(x for x in archive.refs.values() if x not in ids)
    require(len(reference)==55,"Reference count")
    codes = sorted(set(reference).union(*pairs))
    calls = {k:archive.data[k][sites] for k in codes}
    def ratios(a,b):
        x,y = calls[a],calls[b]
        mask = (x<2)&(y<2)
        ch = chrom[mask]
        n = np.bincount(ch,minlength=23)[1:]
        d = np.bincount(ch[x[mask]!=y[mask]],minlength=23)[1:]
        return np.divide(d,n,out=np.full(22,np.nan),where=n>0),n
    chrom = archive.chrom[sites]
    base = np.nanmedian([ratios(x,y)[0] for x,y in combinations(reference,2)],axis=0)
    require(np.all(np.isfinite(base)&(base>0)),"Reference mismatch")
    for x,y in sorted(pairs):
        observed,n = ratios(x,y)
        norm = observed/base
        status = "hold" if not n.all() or np.nanmax(norm)<=.65 else "usable"
        yield dict(a=x,b=y,sites=int(n.sum()),min_chr_sites=int(n.min()),status=status,
                   **{f"chr{c}":round(value,6) if np.isfinite(value) else "NA"
                      for c,value in enumerate(norm,1)})


def intervals(archive,arms,tmp,summary):
    from pedigree_model import engine,grid,infer,observation,segments
    lib = engine(tmp)
    g = grid(archive)
    for x,y in arms:
        ones,zeros = archive.ones.copy(),archive.zeros.copy()
        for group in {archive.people[k]["family"] for k in (x,y)}:
            ref = archive.data[archive.refs[group]]
            ones -= ref==1
            zeros -= ref==0
        for mode in ("all","tv"):
            obs = observation(lib,archive,g,(ones,zeros),archive.data[x],archive.data[y],tv=mode=="tv")
            path,stats = infer(lib,g,obs.score)
            spans = list(segments(g,path))
            # The path resets whenever a half-centimorgan bin contains no data.
            best = peak = 0.
            for start,end in zip(g.edges[:-1],g.edges[1:]):
                empty = np.flatnonzero(obs.counts[start:end]==0)
                best = max(best, .5*(np.diff(np.r_[-1,empty,end-start]).max()-1))
                gain = 0.
                for score,count in zip(obs.score[start:end],obs.counts[start:end],strict=True):
                    gain = max(0.,gain+float(score)-.025) if count else 0.
                    peak = max(peak,gain)
            summary.append(dict(a=x,b=y,mode=mode,sites=len(obs.idx),occupied=int((obs.counts>0).sum()),
                                bins=g.size,continuous_cm=float(best),segments=len(spans),
                                total_cm=stats["total8"],longest_cm=stats["longest"],peak_gain=round(peak,6)))
            for i,(chrom,lo,hi,u,v) in enumerate(spans,1):
                start,end = np.searchsorted(g.bins,[u,v])
                shift = max(0.,-g.first[chrom-1]*.5)
                yield dict(a=x,b=y,mode=mode,number=i,chrom=chrom,start_bp=int(archive.bp[start]),
                           end_bp=int(archive.bp[end-1]),start_cm=float(lo),end_cm=float(hi),
                           shift_cm=float(shift),markers=int(obs.counts[u:v].sum()))


def search(people,known,measurements,held):
    from genetic_network.pedigrees.search import Layer
    from genetic_network.model import Panel
    require((A,C) not in known and all(pair(r["a"],r["b"]) in known for r in measurements),
            "Hidden endpoint in graph")
    ranks,alternatives,models = [],[],[]
    for mode in ("all","tv"):
        rows = [dict(kind="panel",schema=1,name="Mödling control",build="GRCh37",min_cm=4)]
        for x,r in sorted(people.items()):
            rows.append(dict(kind="person",id=x,assay=r["assay"],mean_ce=725,date=r["date"],
                             review=r["quality"],reserved=False,root=x==B))
        for r in measurements:
            if r["mode"]==mode:
                rows.append(dict(kind="link",a=r["a"],b=r["b"],span=[int(r["chrom"]),int(r["start_bp"]),
                                 int(r["end_bp"]),float(r["start_cm"])+float(r["shift_cm"]),
                                 float(r["end_cm"])+float(r["shift_cm"])],
                                 ref="{a}/{b}/{mode}/{number}".format(**r)))
        panel = Panel(rows)
        common = dict(release=panel.digest,source="AADR v66.p1")
        # Preserve the archive's U in people.tsv. The builder writes unknown as ?.
        dates = [dict(**common,kind="birth",person=x,early=550,late=800,
                      sex="?" if r["sex"]=="U" else r["sex"])
                 for x,r in sorted(people.items())]
        edges = [dict(**common,kind="arm",a=x,b=y,markers=None,copy="unknown",detection=None,
                      parent="unknown",evidence="hold" if (x,y) in held else "recorded")
                 for x,y in sorted(known)]
        layer = Layer(panel,dates+edges)
        for direction,options in (("forward",dict(via=B)),("reverse",dict(between=(A,C)))):
            choices = list(layer.rank(**options))
            best, = [r for r in choices if (r["a"],r["b"],r["c"])==TRIO]
            ranks.append(dict(markers=mode,direction=direction,candidates=len(choices),
                              two_measured=sum(r["measured"]==2 for r in choices),
                              rank=best["rank"],ties=sum(r["rank"]==best["rank"] for r in choices)))
            alternatives.extend(dict(markers=mode,direction=direction,**r) for r in choices)
        if mode=="all":
            for level in ("unlabelled","parent_child","directed"):
                records = list(dates)
                for x,y in ((A,B),(B,C)):
                    if level!="unlabelled":
                        records.append(dict(**common,kind="arm",a=x,b=y,markers=None,copy="unknown",
                                            detection=None,evidence="parent_child",
                                            parent=x if level=="directed" else "unknown"))
                _,possible = Layer(panel,records).inspect(TRIO)
                models.extend(dict(information=level,**r) for r in possible)
    return dict(ranks=ranks,candidates=alternatives,feasibility=models)


def match(austrian,guam):
    """Match SNP rows after each original map's filtering. Share the mask, retain local counts."""
    from dataclasses import replace
    first,idx = austrian
    second,jdx = guam
    shared,i,j = np.intersect1d(idx,jdx,assume_unique=True,return_indices=True)
    x,y = first.subset(i),second.subset(j)
    require(all(np.array_equal(getattr(x,k),getattr(y,k)) for k in ("cm","chrom","tv")),"Map mismatch")
    present = (x.calls<2)&(y.calls<2)
    valid = present.sum(axis=1)>=2
    def use(obs):
        data = np.where(present,obs.calls,2).astype(np.uint8)
        return replace(obs.subset(valid),calls=data[valid])
    return use(x),use(y),shared[valid]
