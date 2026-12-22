"""Independent gene drops on observed maps. Keep transmissions separate from scoring."""
import numpy as np

from cohort import write
from model import Map, MODES, REPS, SEED, scores


class Family:
    """Generate four meioses, then sample one copy in each of the two people."""
    def __init__(self, sites, maps, cells):
        self.ix = np.union1d(maps['all'].ix, maps['tv'].ix)
        self.n = len(sites.cm)
        self.b = np.clip(sites.b[0,self.ix],.005,.495)
        self.roh = (sites.cm[self.ix] % 100) < 20
        chrom = np.concatenate((sites.chrom[self.ix], cells[0]))
        cm = np.concatenate((sites.cm[self.ix], cells[1]))
        order = np.lexsort((cm, chrom))
        rev = np.argsort(order)
        self.mark, self.cells = rev[:len(self.ix)],rev[len(self.ix):]
        # A fair independent switch at the start breaks dependence on the
        # final transmitted homolog of the previous chromosome.
        self.q = np.full(len(cm),.5)
        same = np.diff(chrom[order])==0
        self.q[1:][same] = -.5*np.expm1(-.02*np.diff(cm[order])[same])

    def sample(self, rng, label, stress):
        n = len(self.ix)
        switches = rng.random((4,len(self.q))) < self.q
        homolog = np.bitwise_xor.accumulate(switches.astype(np.uint8),axis=1)
        a,b,c,d = homolog
        if label=='sib':
            truth = ((a[self.cells]==c[self.cells]).astype(np.int8)
                     + (b[self.cells]==d[self.cells]))
        else:
            truth = np.ones(len(self.cells),np.int8)
        # Parent A carries 0 and 1, parent B carries 2 and 3.
        u,v = rng.integers(0,2,(2,n),dtype=np.uint8)
        x = np.where(u,a[self.mark],2+b[self.mark]) if label=='sib' else u
        y = np.where(v,c[self.mark],2+d[self.mark])
        if stress=='roh':
            # Collapse founder copy 1 onto 0 after recording transmissions.
            x[self.roh & (x==1)] = 0
            y[self.roh & (y==1)] = 0
        diff = (x!=y) & (rng.random(n)<self.b)
        if stress=='error':
            diff ^= (rng.random(n)<.01) ^ (rng.random(n)<.01)
        obs = np.full(self.n,-1,np.int8)
        obs[self.ix] = diff
        return obs,truth


def cases(target,dense):
    # Nested coverage losses before per-panel thinning.
    ranks = np.random.default_rng([SEED,100]).permutation(len(target.cm))
    for name,n in [('quarter',4),('half',2),('rumin',1)]:
        yield name,target,ranks<len(ranks)//n
    yield 'dense',dense,None
    yield 'error',target,None
    yield 'roh',target,None


def calibrate(target,dense,cells,lib,out):
    rows = []
    for j,(name,sites,mask) in enumerate(cases(target,dense)):
        maps = {mode:Map(sites,sites.select(lib,mode,eligible=mask),mode,cells) for mode in MODES}
        family = Family(sites,maps,cells)
        for i,label in enumerate(('pc','sib')):
            rng = np.random.default_rng([SEED,101,j,i])
            for rep in range(1,REPS+1):
                obs,truth = family.sample(rng,label,name)
                for mode,m in maps.items():
                    ll,post,sd = m.fit(lib,obs)
                    high = post[:,2]>=.8
                    rows.append(dict(mask=name,label=label,rep=rep,mode=mode,
                                     markers=len(m.ix),bins=len(truth),
                                     true_cm=int((truth==2).sum()),
                                     hit_cm=int((high & (truth==2)).sum()),
                                     correct_cm=int((post.argmax(axis=1)==truth).sum()),
                                     **scores(ll,post,sd)))
        print(name, {k:len(m.ix) for k,m in maps.items()},'markers',flush=True)
    write(out/'trials.tsv',rows)
