"""Offline integrity, source and arithmetic checks for Study 35. No genotype files required."""
from collections import Counter
from itertools import product
from math import isclose, log
from statistics import fmean
from tempfile import TemporaryDirectory
from pathlib import Path

from cohort import A, V, ROOT, cohort, digest, intervals, ledger, read, write
from summarize import derive, grouped

OUT = ROOT/'outputs'
MODES = ('all','tv')


def require(condition, why):
    if not condition:
        raise ValueError(why)


def near(a,b,tol=2e-8):
    require(isclose(float(a),float(b),abs_tol=tol,rel_tol=0), f'{a} differs from {b}')


def inputs(tmp):
    entries = read(OUT/'inputs.tsv')
    write(tmp/'inputs.tsv',ledger()+entries[-3:])
    require(digest(tmp/'inputs.tsv')==digest(OUT/'inputs.tsv'),'Input ledger')
    source = read(A/'viking/sources.tsv')
    require([r['sha256'] for r in entries[-3:-1]]==[r['sha256'] for r in source[1:]],'Viking panel')
    require(entries[-1]['sha256']=='5533f9fbae5614c8d4a51a190556952fb481f5cafd534f1a82809be17f4f18bb',
            'Regional background')
    rows, omitted = cohort()
    for k,v in [('cohort',rows),('omissions',omitted)]:
        write(tmp/(k+'.tsv'),v)
        require(digest(tmp/(k+'.tsv'))==digest(OUT/(k+'.tsv')),k)
    require(Counter(r['label'] for r in rows)==dict(sib=12,pc=13,rumin=1,mixture=1),'Cohort')
    require(len(omitted)==21 and all(r['status']=='eligible' for r in rows),'Holds')
    masks = read(OUT/'masks.tsv')
    require([r['pair'] for r in masks]==[r['pair'] for r in rows],'Mask order')
    for r,x in zip(rows,masks):
        require((int(x['kept']),int(x['tv']),x['heterozygous'])==(r['overlap'],r['tv'],'0'),'Masks')
    return rows


def check_empirical(rows):
    obs = read(OUT/'observed.tsv')
    expected = {}
    for r in rows:
        matched = r['label'] in ('sib','pc') and r['tv']>=3784 and r['overlap']-r['tv']>=13444
        for mode,draw in product(MODES,range(21 if matched else 1)):
            expected[r['pair'],mode,draw] = r['label'],r['component']
    require(len(expected)==len(obs)==974,'Pairs and resampling')
    for r in obs:
        require(expected.pop((r['pair'],r['mode'],int(r['draw'])))==(r['label'],r['component']),'Draw')
        require(float(r['loco_min'])<=float(r['loco_max']) and int(r['markers'])>0,'Omissions')
    for matched,mode,label,correct,n in [
             (False,'all','pc',13,13),(False,'all','sib',12,12),
             (True,'all','pc',219,220),(True,'all','sib',240,240),
             (True,'tv','pc',193,220),(True,'tv','sib',223,240)]:
        g = [float(r['delta']) for r in obs if (int(r['draw'])>0)==matched and
             r['mode']==mode and r['label']==label]
        require((len(g),sum(x*(1 if label=='sib' else -1)>0 for x in g))==(n,correct),'Control signs')


def check_case():
    data = read(OUT/'rumin.tsv')
    by_chr = grouped(read(OUT/'chromosomes.tsv'),'mode')
    curves = grouped(read(OUT/'profile.tsv'),'mode')
    baseline, = [r for r in read(A/'location/positives.tsv') if r['variant']=='plain_regional'
                 and r['id1']=='PCA0244.SG' and r['id2']=='PCA0246.SG']
    ref = intervals()
    coords = read(OUT/'coordinates.tsv')
    require(len(ref)==len(coords)==44 and sum(int(r['start_clamped'])+int(r['end_clamped'])
                                             for r in coords)==4,'References')
    for v,u in zip(ref,coords):
        for k in ('chrom','state','start_bp','end_bp'):
            require(v[k]==u[k],'Tract identity')
        for k in ('start','end'):
            near(v[k+'_cm'],u[k+'_gp'])
    for mode in MODES:
        g = [r for r in data if r['mode']==mode]
        main, = [r for r in g if r['setting']=='primary']
        require(len(g)==25 and sorted(int(r['draw']) for r in g if r['setting']=='priority')
                ==list(range(1,21)),'Selections')
        require(all(float(r['delta'])>0 for r in g),'Rumin sensitivities')
        chrs,curve = by_chr[mode,],curves[mode,]
        require([int(r['chrom']) for r in chrs]==list(range(1,23)),'Autosomes')
        require(sum(int(r['markers']) for r in chrs)==int(main['markers'])==
                {'all':12078,'tv':3430}[mode],'Rumin thinning')
        # Original Study 3 scanner uses IBD0 as its denominator.
        near(sum(float(r['ll_two'])-float(r['ll_zero']) for r in chrs),baseline['llr_'+mode],.005)
        near(sum(float(r['ll_sib'])-float(r['ll_pc']) for r in chrs),main['delta'])
        near(sum(float(r['ll_two'])-float(r['ll_pc']) for r in chrs),main['two'])
        near(float(main['delta'])-max(float(r['delta']) for r in chrs),main['loco_min'])
        require(float(main['loco_min'])>0 and len(curve)==3497,'Robust sign and grid')
        require(len({(r['chrom'],r['mid_cm']) for r in curve})==3497,'Grid duplicates')
        for r in curve:
            pr = [float(r['p'+i]) for i in '012']
            require(min(pr)>=0 and max(pr)<=1,'Probability bounds')
            near(sum(pr),1.)
        near(sum(float(r['p2']) for r in curve),main['p2_cm'],2e-6)
        require(sum(float(r['p2'])>=.8 for r in curve)==int(main['high_cm']),'Local calls')
        for ch,lo,hi in [('3',22.88,66.94),('4',45.13,166.22)]:
            part = [r for r in curve if r['chrom']==ch and lo<=float(r['mid_cm'])<=hi]
            for k in '012':
                near(fmean(float(r['p'+k]) for r in part),main['chr'+ch+'_p'+k])
        for table,unit in [('diploid','gp'),('converted','aadr')]:
            group = [r for r in read(OUT/(table+'.tsv')) if r['mode']==mode]
            require(len(group)==len(coords),'Interval coverage')
            for r,loc in zip(group,coords):
                require(r['reference']==loc['state'] and r['chrom']==loc['chrom'],'Diploid label')
                lo,hi = float(loc['start_'+unit]),float(loc['end_'+unit])
                part = [v for v in curve if v['chrom']==r['chrom'] and lo<=float(v['mid_cm'])<=hi]
                require(len(part)==int(r['bins']),'Bins per tract')
                for k in ('p1','p2'):
                    near(fmean(float(v[k]) for v in part),r[k])


def check_simulation():
    all_rows = read(OUT/'trials.tsv')+read(OUT/'masked.tsv')
    index = {(r['mask'],r['mode'],r['label'],int(r['rep'])):r for r in all_rows}
    masks = ('quarter','half','rumin','dense','error','roh','exact','control')
    require(len(index)==len(all_rows)==8192,'Trial count')
    for mask,label,rep in product(masks,('sib','pc'),range(1,257)):
        a,b = [index[mask,mode,label,rep] for mode in MODES]
        require(a['true_cm']==b['true_cm'],'Mismatched truth')
        for r in (a,b):
            hit,truth,pred = (int(r[k]) for k in ('hit_cm','true_cm','high_cm'))
            require(int(r['bins'])==3497 and 0<=hit<=min(truth,pred)<=max(truth,pred)<=3497,'Lengths')
            require((label=='pc')==(truth==0),'Parent and child share one copy')
            if mask in ('exact','control'):
                base = index['roh',r['mode'],label,rep]
                comp = index['control',r['mode'],label,rep]
                require(r['true_cm']==base['true_cm'] and r['markers']==comp['markers'],'Masked pair')
    sib = [r for r in all_rows if r['label']=='sib' and r['mode']=='all' and r['mask']=='rumin']
    hit = sum(int(r['hit_cm']) for r in sib)
    for num,key in [('high_cm','precision'),('true_cm','recall')]:
        value = hit/sum(int(r[num]) for r in sib)
        row, = [r for r in read(OUT/'calibration.tsv') if r['mask']=='rumin' and r['mode']=='all']
        near(value,row[key])
    for mask,correct in [('rumin',256),('roh',141),('exact',255),('control',72)]:
        cases = [float(index[mask,'all','pc',i]['delta']) for i in range(1,257)]
        require(sum(x<0 for x in cases)==correct,'Parent-child simulation')
        if mask=='roh':
            require(sum(x>=log(10) for x in cases)==72,'Strong false sibling calls')


def check_diploid():
    entries = read(OUT/'diploid_inputs.tsv')
    require(entries[1]['sha256']==read(A/'viking/sources.tsv')[-1]['sha256'] and
            entries[2]['sha256']==digest(V.parent/entries[2]['input_id']),'Diploid sources')
    saved = [r for r in intervals() if r['chrom'] in ('3','4')]
    replay = read(OUT/'replayed.tsv')
    require(len(replay)==len(saved)==4,'Diploid tract count')
    for prior,new in zip(saved,replay):
        for k,value in new.items():
            if k=='state':
                require(value==prior[k],'State mismatch')
            else:
                near(value,prior[k],0)
    curve = read(OUT/'window_profile.tsv')
    require([(r['chrom'],float(r['mid_cm'])) for r in curve]==
            [('3',k+.5) for k in range(23,67)]+[('4',k+.5) for k in range(45,166)],'Window map')
    for r in curve:
        p = [float(r[k]) for k in ('p0','p1','p2')]
        near(sum(p),1.)
        require(min(p)>=0 and max(p)<=1,'Diploid probability bounds')
    windows = read(OUT/'windows.tsv')
    for r in windows:
        if r['method']=='diploid':
            continue
        main, = [x for x in read(OUT/'rumin.tsv')
                 if x['setting']=='primary' and x['mode']==r['method']]
        for k in ('p0','p1','p2'):
            near(r[k],main['chr'+r['chrom']+'_'+k])


def verify():
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        rows = inputs(tmp)
        check_empirical(rows)
        check_case()
        check_simulation()
        check_diploid()
        for k,table in derive(OUT).items():
            write(tmp/(k+'.tsv'),table)
            require(digest(tmp/(k+'.tsv'))==digest(OUT/(k+'.tsv')),k)
    require(read(OUT/'decisions.tsv')==[dict(relationship='1',local='0',rumin='0')],'Decision tests')
    print('Verified 25 controls, 2 case comparisons, 460 matched draws, 44 diploid intervals,')
    print('3,072 simulated pairs on two marker sets, 2,048 masked fits, four replayed tracts,')
    print('165 matched diploid positions and all three decisions.')


if __name__=='__main__':
    verify()
