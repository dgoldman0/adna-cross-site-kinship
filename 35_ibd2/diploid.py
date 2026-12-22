"""Replay the public Study 1 diploid scores on chromosomes 3 and 4 with scaled probabilities."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from cohort import ROOT, A, V, digest, intervals, read, write

SAMPLES = ['PCA0238','PCA0244','PCA0246','PCA0333','PCA0386']


def names(h):
    return [s.decode() for s in h['samples'][:]]


def posterior(cm,p,x,y):
    # Equivalent to the Study 1 genotype-pair ratios. For IBD1 integrate
    # the two sampled alleles over the genotype probability vectors.
    a,b = (g[:,1]*.5+g[:,2] for g in (x,y))
    u,v = (g[:,1]*.5+g[:,0] for g in (x,y))
    one = a*b/p + u*v/(1-p)
    two = (x*y / np.column_stack(((1-p)**2,2*p*(1-p),p**2))).sum(axis=1)
    n = len(cm)
    e = np.column_stack((np.ones(n),.995*one+.005,.995*two+.005))
    gap = np.maximum(1e-4,np.diff(cm))
    leave,enter = 1-np.exp(-.04*gap), 1-np.exp(-.001*gap)
    t = np.array([[1-enter,.9*enter,.1*enter],
                  [leave,1-leave-.1*enter,.1*enter],
                  [.5*leave,.5*leave,1-leave]]).transpose(2,0,1)
    forward = np.empty_like(e)
    forward[0] = [.98,.018,.002]*e[0]
    for k in range(1,n):
        row = (forward[k-1] @ t[k-1])*e[k]
        forward[k] = row/row.sum()
    back = np.ones_like(e)
    for k in reversed(range(n-1)):
        row = t[k] @ (e[k+1]*back[k+1])
        back[k] = row/row.sum()
    joint = forward*back
    return joint/joint.sum(axis=1)[:,None],np.log(e[:,1:].max(axis=1))


def records(ch,pos,cm,post,score):
    shared = (post[:,1]+post[:,2]>=.5)
    edges = np.flatnonzero(np.diff(np.r_[False,shared,False])).reshape(-1,2)
    runs = []
    for i,j in edges:
        if runs and cm[i]-cm[runs[-1][1]-1]<=1.5:
            runs[-1][1] = j
        else:
            runs.append([i,j])
    for i,j in runs:
        length = float(cm[j-1]-cm[i])
        llr = float(score[i:j].sum())
        if length>=8 and llr>=15:
            yield dict(chrom=ch,start_bp=pos[i],end_bp=pos[j-1],start_cm=round(float(cm[i]),2),
                       end_cm=round(float(cm[j-1]),2),len_cm=round(length,2),
                       state='IBD2' if post[i:j,2].mean()>=.5 else 'IBD1',llr=round(llr,2))


def replay(ch,inputs,reference,eur):
    with h5py.File(reference/f'chr{ch}.hdf5','r') as ref:
        if names(ref)!=[r['sample'] for r in eur]:
            raise ValueError('Reference sample order')
        select = np.array([r['super_pop']=='EUR' for r in eur])
        freq = ref['calldata/GT'][:][:,select,:].mean(axis=(1,2))
        mapping = dict(zip(ref['variants/POS'][:],freq))
    with h5py.File(inputs/f'ch{ch}.h5','r') as h:
        if names(h)!=SAMPLES:
            raise ValueError('Polish sample order')
        bp = h['variants/POS'][:]
        cm = h['variants/MAP'][:]*100
        gp = h['calldata/GP'][:].astype(float)
    f = np.array([mapping.get(x,-1.) for x in bp])
    keep = []
    last = -1.
    for i in np.flatnonzero((f>=.05)&(f<=.95)):
        if cm[i]-last>=.05:
            keep.append(i)
            last=cm[i]
    pos,cm = bp[keep],cm[keep]
    post,score = posterior(cm,f[keep],gp[keep,1],gp[keep,2])
    return pos,post,list(records(ch,pos,cm,post,score))


def main(snp,inputs,reference,out):
    files = [(reference/'meta_df_all.csv','1000 Genomes doi:10.1038/nature15393'),
             (snp,'AADR v66.p1 doi:10.7910/DVN/FFIDCW'),
             (V.parent/'stage3_postprocess_and_redteam_verification.py','Study 1 method')]
    for ch in (3,4):
        files += [(reference/f'chr{ch}.hdf5','1000 Genomes doi:10.1038/nature15393'),
                  (inputs/f'ch{ch}.h5','Study 1 PRJEB48333 imputed')]
    manifest = [dict(input_id=p.name,public_source_accession=src,size_bytes=p.stat().st_size,
                     sha256=digest(p)) for p,src in files]
    if manifest[1]['sha256']!=read(A/'viking/sources.tsv')[-1]['sha256']:
        raise ValueError('AADR version')
    maps = {3:{},4:{}}
    with snp.open() as f:
        for line in f:
            _,c,cm,pos,*_ = line.split()
            if c in ('3','4'):
                maps[int(c)][int(pos)] = float(cm)*100
    with files[0][0].open() as f:
        eur = list(csv.DictReader(f,delimiter='\t'))
    tract,profile = [],[]
    prior = read(out/'profile.tsv')
    for ch,lo,hi in [(3,22.88,66.94),(4,45.13,166.22)]:
        bp,post,segments = replay(ch,inputs,reference,eur)
        expected = [r for r in intervals() if int(r['chrom'])==ch]
        if len(segments)!=len(expected):
            raise ValueError('Tract count')
        for actual,saved in zip(segments,expected):
            for k,v in actual.items():
                if (v!=saved[k] if k=='state' else float(v)!=float(saved[k])):
                    raise ValueError((ch,k,v,saved[k]))
        tract.extend(segments)
        x = sorted(maps[ch])
        cm = np.interp(bp,x,[maps[ch][k] for k in x])
        if (np.diff(cm)<0).any():
            raise ValueError('Map order')
        for r in prior:
            t = float(r['mid_cm'])
            if r['mode']=='all' and int(r['chrom'])==ch and lo<=t<=hi:
                if not cm[0]<=t<=cm[-1]:
                    raise ValueError('Target outside diploid support')
                profile.append(dict(chrom=ch,mid_cm=t,**{f'p{k}':np.interp(t,cm,post[:,k]) for k in range(3)}))
    write(out/'diploid_inputs.tsv',manifest)
    write(out/'replayed.tsv',tract)
    write(out/'window_profile.tsv',profile)
    print('Reproduced',len(tract),'tracts and compared',len(profile),'bins.')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('snp','inputs','reference','out'):
        p.add_argument('--'+name,type=Path,required=True)
    args = p.parse_args()
    main(args.snp,args.inputs,args.reference,args.out)
