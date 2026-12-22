"""Assemble locally complete carrier groups and compare allele-sharing patterns."""
from itertools import combinations, product
from collections import Counter,defaultdict
from common import *
from support import outside


def state_table():
    # One shared allele, independence, one-pair and two-pair alternatives, then a cycle.
    states=[("AB","AC","AD"),("AB","CD","EF"),("AB","AC","DE"),
            ("AB","CD","AE"),("AB","CD","CE"),("AB","AC","BD"),("AC","AB","BD"),
            ("AC","BD","AB"),("AB","AC","BC")]
    table=np.zeros((8,len(states),4,4))
    for j,state in enumerate(states):
        for draw in product(*state):
            keys=sorted(set(draw))
            for values in product((0,1),repeat=len(keys)):
                lookup=dict(zip(keys,values,strict=True))
                obs=sum(lookup[v]<<i for i,v in enumerate(draw))
                table[obs,j,sum(values),len(values)-sum(values)]+=1/8
    # Index the likelihood by reference counts and observed pattern.
    z,o=np.indices((121,121))
    f=(o+.5)/(z+o+1)
    q=sum(table[None,None,:,:,a,b]*(f**a*(1-f)**b)[:,:,None,None]
          for a,b in product(range(4),repeat=2))
    np.testing.assert_allclose(q.sum(axis=2),1,atol=1e-12)
    return np.log(q/q[:,:,:,1:2])


def judge(g,s,lo,hi,members,refs,table):
    if len(refs)<20:
        return None
    r=g[refs,lo:hi]
    obs=g[list(members),lo:hi]
    z=(r==0).sum(axis=0)
    o=(r==1).sum(axis=0)
    valid=(z>=2)&(o>=2)&(z+o>=14)&(obs.max(axis=0)<2)
    tag=s.tv[lo:hi][valid]
    n,t=len(tag)-int(tag.sum()),int(tag.sum())
    if n<60 or t<15:
        return None
    codes=np.array([1,2,4])@obs[:,valid]
    v=table[z[valid],o[valid],codes]
    a,b=v[~tag].sum(axis=0),v[tag].sum(axis=0)
    return (n,t,a[0]-max(a[1:]),b[0],b[0]-max(b[1:]))


def cliques(data,grid,g,s,bounds):
    groups=data["groups"]
    graph=defaultdict(dict)
    for i,(x,y,t) in enumerate(data["jobs"]):
        if groups[x]!=groups[y]:
            graph[int(t)][int(x),int(y)]=i
    table=state_table()
    runs=defaultdict(list)
    outcomes=[]
    for t,edges in sorted(graph.items()):
        c,lo,_,hi=bounds[t]
        adj=defaultdict(set)
        ok={}
        trials=measurable=0
        for x,y in edges:
            adj[x].add(y)
            runs[(x,y)].append(t)
        for x,y in edges:
            for z in sorted(adj[x]&adj[y]):
                trial=x,y,z
                trials+=1
                ref=outside(data["peers"],groups,c,trial)
                result=judge(g,s,lo,hi,trial,ref,table)
                if result:
                    measurable+=1
                    if result[2]>0 and result[3]>0:
                        ok[trial]=result
                        runs[trial].append(t)
        four=0
        for x,y,z in ok:
            for u in sorted(adj[x]&adj[y]&adj[z]):
                q=x,y,z,u
                if all(key in ok for key in combinations(q,3)):
                    runs[q].append(t)
                    four+=1
        outcomes.append(dict(tile=t,pairs=len(edges),triangles=trials,testable=measurable,
            supported=len(ok),strict=sum(v[4]>0 for v in ok.values()),quartets=four))
        graph[t]=(edges,ok)
    units=[]
    for who,tiles in sorted(runs.items()):
        spans=[]
        for t in tiles:
            if not spans or t!=spans[-1][-1]+1 or grid[t][0]!=grid[spans[-1][-1]][0]:
                spans.append([t])
            else:
                spans[-1].append(t)
        chosen=max(spans,key=len)
        t=chosen[(len(chosen)-1)//2]
        edges,tri=graph[t]
        ix=[edges[p] for p in combinations(who,2)]
        val=data["scores"][ix]
        tests=[tri[q] for q in combinations(who,3)]
        strict=all(v[4]>0 for v in tests)
        units.append((who,t,len(chosen),chosen[0],float(np.min(val[:,3]+val[:,4])),
            int(val[:,7].min()),int(all(data["prior"][ix])),int(all(data["blind"][ix])),
            int(strict) if tests else -1,min((v[2] for v in tests),default=None),
            min((v[4] for v in tests),default=None)))
    return units,outcomes


def ordered(work):
    g,s=load(work)
    if (work/"reorder.npy").exists():
        order=np.load(work/"reorder.npy")
        g=np.ascontiguousarray(g[:,order])
        s=SimpleNamespace(**{k:v[order] for k,v in vars(s).items()})
    return g,s


def edges_for(grid,s):
    ends=np.zeros((max(grid)+1,6),np.int32)
    for t,(c,start) in grid.items():
        lo,hi=np.searchsorted(s.chrom,[c,c+1])
        pts=np.searchsorted(s.cm[lo:hi],[start-24,start,start+8,start+32])+lo
        ends[t]=[c-1,start,*pts]
    return ends
