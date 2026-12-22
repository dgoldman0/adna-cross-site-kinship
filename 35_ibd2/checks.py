"""Paired omissions and diploid interval coordinates, conditional on the frozen run."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

from cohort import A, ROOT, RUMIN, digest, intervals, read, write
from model import MODES, REPS, SEED, Map, compile_kernel, scores
from run import load
from simulate import Family


def selections(sites, ix):
    pos = sites.cm[ix] % 100
    affected = pos < 20
    comparison = np.zeros(len(ix),bool)
    for c in range(1,23):
        chrom = sites.chrom[ix]==c
        size = (affected & chrom).sum()
        safe = np.flatnonzero(chrom & ~affected)
        if len(safe)<size:
            raise ValueError('Too few unaffected markers')
        order = np.argsort((pos[safe]-50)%100,kind='stable')
        comparison[safe[order[:size]]] = True
    assert comparison.sum()==affected.sum() and not np.any(affected & comparison)
    return {'exact':ix[~affected], 'control':ix[~comparison]}


def mask_test(out,work,lib):
    original = {(r['label'],int(r['rep']),r['mode']):r
                for r in read(out/'trials.tsv') if r['mask']=='roh'}
    target = load(work,RUMIN)
    with np.load(work/'grid.npz',allow_pickle=False) as z:
        cells = z['chrom'],z['cm']
    primary = {mode:Map(target,target.select(lib,mode),mode,cells) for mode in MODES}
    alternate = {mode:{name:Map(target,ix,mode,cells)
                       for name,ix in selections(target,m.ix).items()} for mode,m in primary.items()}
    family = Family(target,primary,cells)
    rows = []
    for i,label in enumerate(('pc','sib')):
        rng = np.random.default_rng([SEED,101,5,i])
        for rep in range(1,REPS+1):
            obs,truth = family.sample(rng,label,'roh')
            for mode in MODES:
                before = original[label,rep,mode]
                for name,m in [('roh',primary[mode]),*alternate[mode].items()]:
                    ll,post,sd = m.fit(lib,obs)
                    high = post[:,2]>=.8
                    row = dict(mask=name,label=label,rep=rep,mode=mode,markers=len(m.ix),
                               bins=len(truth),true_cm=int((truth==2).sum()),
                               hit_cm=int((high & (truth==2)).sum()),
                               correct_cm=int((post.argmax(axis=1)==truth).sum()),**scores(ll,post,sd))
                    if name=='roh':
                        for k,v in row.items():
                            if isinstance(v, str):
                                if v!=before[k]:
                                    raise ValueError(k)
                            elif abs(float(v)-float(before[k]))>1e-8:
                                raise ValueError((k, v, before[k]))
                    else:
                        rows.append(row)
    return rows


def convert(snp):
    if digest(snp)!=read(A/'viking/sources.tsv')[-1]['sha256']:
        raise ValueError('Wrong SNP map')
    groups = {c:{} for c in range(1,23)}
    with snp.open() as f:
        for line in f:
            _,c,g,p,*_ = line.split()
            c = int(c)
            if c in groups:
                groups[c][int(p)] = float(g)*100
    maps = {}
    for c,points in groups.items():
        bp = np.array(sorted(points))
        cm = np.array([points[p] for p in bp])
        if not np.isfinite(cm).all():
            raise ValueError('Nonfinite map')
        maps[c] = (bp,cm)
    rows = []
    for r in intervals():
        c = int(r['chrom'])
        x,y = maps[c]
        result = dict(chrom=c,state=r['state'])
        for name in ('start','end'):
            bp = int(r[name+'_bp'])
            result[name+'_bp'] = bp
            result[name+'_gp'] = float(r[name+'_cm'])
            result[name+'_aadr'] = np.interp(bp,x,y)
            result[name+'_clamped'] = int(bp<x[0] or bp>x[-1])
        rows.append(result)
    return rows


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('snp','work','out'):
        parser.add_argument('--'+key,type=Path,required=True)
    args = parser.parse_args()
    for entry in read(args.out/'inputs.tsv'):
        if entry['input_id'].startswith('35_ibd2/') and digest(ROOT.parent/entry['input_id'])!=entry['sha256']:
            raise ValueError('Original scoring code has changed')
    with tempfile.TemporaryDirectory() as tmp:
        data = mask_test(args.out,args.work,compile_kernel(tmp))
    write(args.out/'masked.tsv',data)
    print('Matched 1,024 original results. Wrote',len(data),'paired fits.',flush=True)
    write(args.out/'coordinates.tsv',convert(args.snp))
