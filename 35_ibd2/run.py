"""Fit the registered Viking comparisons on frozen Study 3 backgrounds."""
import argparse
import sys
from pathlib import Path
import tempfile
from time import monotonic

import numpy as np

from cohort import (A, ROSTER, RUMIN, cohort, digest, intervals, ledger, read, write)
from model import MODES, SEED, S3, Map, Sites, compile_kernel, grid, scores


def extract(archive, snp, regional, rows, work):
    sys.path.insert(0, str(S3))
    from panels import load_panel
    expected = read(A/'viking/sources.tsv')
    if [digest(p) for p in (ROSTER,archive,snp)] != [r['sha256'] for r in expected]:
        raise ValueError('Study 3 Viking inputs changed')
    panel = load_panel(ROSTER,archive,snp)
    inputs = []
    for name,path in [('viking.npz',archive),(snp.name,snp),('regional/viking.npz',regional)]:
        inputs.append(dict(input_id=name, public_source_accession='Study 3 Viking panel',
                           size_bytes=path.stat().st_size, sha256=digest(path)))
    cells = grid(panel)
    write(work/'source.tsv', inputs)
    np.savez(work/'grid.npz', chrom=cells[0], cm=cells[1])
    with np.load(regional,allow_pickle=False) as z:
        if (str(z['membership'])!=digest(A/'viking/memberships.tsv')
                or str(z['fingerprint'])!=panel.fingerprint()):
            raise ValueError('Incompatible regional fit')
        left, right, index, factor, ratio = (z[k] for k in ('i','j','index','factor','ratio'))
    checks = []
    for r in rows:
        if r['status']!='eligible':
            continue
        i,j = r['i'],r['j']
        if (panel.rows[i]['genetic_id'],panel.rows[j]['genetic_id'])!=(r['genetic_id1'],r['genetic_id2']):
            raise ValueError('Roster mismatch')
        k, = np.flatnonzero((left==i)&(right==j))
        x,y = panel.g[i],panel.g[j]
        mask = (x!=3)&(y!=3)
        if (mask.sum(),panel.tv[mask].sum())!=(r['overlap'],r['tv']):
            raise ValueError('Overlap changed')
        mask &= (x!=1)&(y!=1)
        ix = np.flatnonzero(mask)
        h = panel.hs[ix].astype(np.float32)
        scale = np.array([r['background'],r['background_tv']],float)
        b = (h*factor[:,k][:,index[ix]])*scale[:,None]
        obs = (x[ix]!=y[ix]).astype(np.int8)
        tv = panel.tv[ix]
        np.savez(work/(r['pair']+'.npz'), chrom=panel.chrom[ix], cm=panel.cm[ix],
                 tv=tv, b=b, obs=obs)
        checks.append(dict(pair=r['pair'], kept=len(ix), tv=int(tv.sum()),
                           heterozygous=r['overlap']-len(ix), regional=ratio[0,k],
                           regional_tv=ratio[1,k], mismatch=obs.mean()))
    write(work/'masks.tsv',checks)
    print('Extracted',len(checks),'pairs. Heterozygous observations omitted:',
          [(r['pair'],r['heterozygous']) for r in checks if r['heterozygous']], flush=True)


def load(work, pair):
    with np.load(work/(pair+'.npz'),allow_pickle=False) as z:
        return Sites(**dict(z))


def contrast(cells, post):
    c,t = cells
    out = {}
    for ch,lo,hi in [(3,22.88,66.94),(4,45.13,166.22)]:
        w = (c==ch)&(t>=lo)&(t<=hi)
        for k in range(3):
            out[f'chr{ch}_p{k}'] = post[w,k].mean()
    return out


def fit_rumin(sites, lib, cells, out):
    info, gp, track, chrom = [], [], [], []
    settings = [('primary',0,1.,0.),('low',0,.95,0.),('high',0,1.05,0.),
                ('error1',0,1.,.01),('error2',0,1.,.02)]
    settings += [('priority',n,1.,0.) for n in range(1,21)]
    c,t = cells
    for mode in MODES:
        for label, draw, scale, error in settings:
            ix = sites.select(lib,mode,draw)
            model = Map(sites,ix,mode,cells)
            ll,post,sd = model.fit(lib,sites.obs,scale,error)
            info.append(dict(mode=mode,setting=label,draw=draw,markers=len(ix),
                             **scores(ll,post,sd),**contrast(cells,post)))
            if label!='primary':
                continue
            for i,(ch,pos) in enumerate(zip(c,t)):
                track.append(dict(mode=mode,chrom=ch,mid_cm=pos,p0=post[i,0],p1=post[i,1],p2=post[i,2]))
            for ch, line in enumerate(ll,1):
                chrom.append(dict(mode=mode,chrom=ch,markers=int((sites.chrom[ix]==ch).sum()),
                                  ll_pc=line[0],ll_sib=line[1],ll_two=line[2],ll_zero=line[3],
                                  delta=line[1]-line[0],p2_cm=post[c==ch,2].sum()))
            for r in intervals():
                ch,lo,hi = int(r['chrom']),float(r['start_cm']),float(r['end_cm'])
                m = (c==ch)&(t>=lo)&(t<=hi)
                obs = (sites.chrom[ix]==ch)&(sites.cm[ix]>=lo)&(sites.cm[ix]<=hi)
                gp.append(dict(mode=mode,chrom=ch,start_cm=lo,end_cm=hi,reference=r['state'],
                               markers=int(obs.sum()),bins=int(m.sum()),p1=post[m,1].mean(),
                               p2=post[m,2].mean(),high_cm=int((post[m,2]>=.80).sum())))
    write(out/'rumin.tsv',info)
    write(out/'diploid.tsv',gp)
    write(out/'profile.tsv',track)
    write(out/'chromosomes.tsv',chrom)


def empirical(rows,work,cells,lib,out):
    fits = []
    for n,r in enumerate(rows):
        if r['status']!='eligible':
            continue
        sites = load(work,r['pair'])
        def run(mask,draw):
            for mode in MODES:
                ix = sites.select(lib,mode,eligible=mask)
                m = Map(sites,ix,mode,cells)
                fits.append(dict(pair=r['pair'],label=r['label'],component=r['component'],
                                 draw=draw,mode=mode,markers=len(ix),
                                 **scores(*m.fit(lib,sites.obs))))
        run(None,0)
        if r['pair']==RUMIN:
            fit_rumin(sites,lib,cells,out)
        ts,tv = np.flatnonzero(~sites.tv),np.flatnonzero(sites.tv)
        if r['label'] in ('sib','pc') and len(ts)>=13444 and len(tv)>=3784:
            rng = np.random.default_rng([SEED,n])
            for draw in range(1,21):
                mask = np.zeros(len(sites.cm),bool)
                for pool,count in ((ts,13444),(tv,3784)):
                    mask[rng.choice(pool,count,replace=False)] = True
                run(mask,draw)
    write(out/'observed.tsv',fits)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('archive','snp','regional','work','out'):
        p.add_argument('--'+name,type=Path,required=True)
    args = p.parse_args()
    start = monotonic()
    args.work.mkdir(parents=True,exist_ok=False)
    rows,omitted = cohort()
    extract(args.archive,args.snp,args.regional,rows,args.work)
    print('Panel prepared',round(monotonic()-start,2),'s',flush=True)
    from simulate import calibrate
    args.out.mkdir(parents=True,exist_ok=False)
    write(args.out/'cohort.tsv',rows)
    write(args.out/'omissions.tsv',omitted)
    write(args.out/'inputs.tsv',ledger()+read(args.work/'source.tsv'))
    write(args.out/'masks.tsv',read(args.work/'masks.tsv'))
    with np.load(args.work/'grid.npz') as z:
        cells = z['chrom'],z['cm']
    with tempfile.TemporaryDirectory() as tmp:
        lib = compile_kernel(tmp)
        empirical(rows,args.work,cells,lib,args.out)
        print('Empirical fits completed',round(monotonic()-start,2),'s',flush=True)
        dense = max((r for r in rows if r['label'] in ('sib','pc') and r['status']=='eligible'),
                    key=lambda r:r['overlap'])
        calibrate(load(args.work,RUMIN),load(args.work,dense['pair']),cells,lib,args.out)
    print('Completed in',round(monotonic()-start,2),'s')


if __name__=='__main__':
    main()
