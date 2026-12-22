"""Derive pair and genome level summaries. Only Python's standard library is needed."""
from collections import defaultdict
from math import log, sqrt
from statistics import correlation, fmean, stdev
import argparse
from pathlib import Path

from cohort import ROOT, read, write


def grouped(rows, *fields):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[f] for f in fields)].append(row)
    return result


def auc(pos, neg, key):
    high, low = ([float(r[key]) for r in pool] for pool in (pos,neg))
    return fmean((x>y)+.5*(x==y) for x in high for y in low)


def correct(r):
    return float(r['delta'])*(1 if r['label']=='sib' else -1)


def rates(rows):
    return dict(right=fmean(correct(r)>0 for r in rows),
                strong=fmean(correct(r)>=log(10) for r in rows),
                wrong_strong=fmean(correct(r)<=-log(10) for r in rows),
                consistent=fmean(float(r['loco_min'])>0 if r['label']=='sib'
                                 else float(r['loco_max'])<0 for r in rows))


def controls(rows):
    bypair, overall = [], []
    for name,matched in [('full',False),('matched',True)]:
        for mode in ('all','tv'):
            data = [r for r in rows if r['label'] in ('pc','sib') and r['mode']==mode
                    and (int(r['draw'])>0)==matched]
            for (label,pair,family), group in grouped(data,'label','pair','component').items():
                bypair.append(dict(sample=name,mode=mode,label=label,pair=pair,component=family,
                                   draws=len(group),**rates(group),delta=fmean(float(r['delta']) for r in group)))
            # Each replicate contains each available pair once. Average
            # pairwise rank comparisons across the matched replicates.
            draws = grouped(data,'draw').values()
            def draw_auc(part,key):
                return auc([r for r in part if r['label']=='sib'],[r for r in part if r['label']=='pc'],key)
            summary = dict(sample=name,mode=mode)
            for key in ('delta','two','chr_sd'):
                summary['auc_'+key] = fmean(draw_auc(d,key) for d in draws)
            for label in ('sib','pc'):
                group = [r for r in bypair if r['label']==label and r['sample']==name and r['mode']==mode]
                families = grouped(group,'component')
                summary[label+'_n'] = len(group)
                summary[label+'_families'] = len(families)
                summary[label+'_balanced'] = fmean(fmean(r['right'] for r in g) for g in families.values())
                for key in ('right','strong','wrong_strong','consistent'):
                    summary[label+'_'+key] = fmean(r[key] for r in group)
            overall.append(summary)
    return bypair,overall


def bounds(n, p):
    # Wilson interval for the sign on independently simulated genomes.
    u = 1.96**2/n
    h = 1.96*sqrt(p*(1-p)/n+u/(4*n))
    return max(0.,(p+.5*u-h)/(1+u)), min(1.,(p+.5*u+h)/(1+u))


def ratio(rows,num,den):
    # Linearized standard error for a ratio of mean counts per genome.
    a,b = zip(*[(int(r[num]),int(r[den])) for r in rows])
    if not sum(b):
        return ('NA',)*3
    value = sum(a)/sum(b)
    se = stdev(x-value*y for x,y in zip(a,b))/(sqrt(len(rows))*fmean(b))
    return value, max(0.,value-1.96*se), min(1.,value+1.96*se)


def simulations(rows):
    output = []
    for (mask,mode), group in grouped(rows,'mask','mode').items():
        sib,pc = ([r for r in group if r['label']==label] for label in ('sib','pc'))
        data = dict(mask=mask,mode=mode,markers=int(group[0]['markers']),n_per_class=len(sib))
        for key in ('delta','two','chr_sd'):
            data['auc_'+key] = auc(sib,pc,key)
        for label,parts in [('sib',sib),('pc',pc)]:
            for k,v in rates(parts).items():
                data[label+'_'+k] = v
            data[label+'_lo'],data[label+'_hi'] = bounds(len(parts),data[label+'_right'])
        for name,parts,num,den in [('precision',sib,'hit_cm','high_cm'),('recall',sib,'hit_cm','true_cm'),
                                   ('pc_false',pc,'high_cm','bins'),('state_accuracy',sib,'correct_cm','bins')]:
            data[name],data[name+'_lo'],data[name+'_hi'] = ratio(parts,num,den)
        data['sib_true_cm'] = fmean(int(r['true_cm']) for r in sib)
        data['sib_p2_cm'] = fmean(float(r['p2_cm']) for r in sib)
        data['pc_p2_cm'] = fmean(float(r['p2_cm']) for r in pc)
        output.append(data)
    return output


def decisions(sim,observed,case,gp):
    s, = [r for r in sim if r['mask']=='rumin' and r['mode']=='all']
    m, = [r for r in observed if r['sample']=='matched' and r['mode']=='all']
    ranking = all(min(row['sib_right'],row['pc_right'])>=.80 and row['auc_delta']>row['auc_two']
                  for row in (s,m))
    local = s['precision']!='NA' and s['precision']>=.8 and s['recall']>=.5 and s['pc_false']<=.05
    test = []
    for mode in ('all','tv'):
        group = [r for r in case if r['mode']==mode]
        main, = [r for r in group if r['setting']=='primary']
        def both(r):
            return float(r['chr3_p2'])>.5 and float(r['chr4_p1'])>.5
        yes = sum(both(r) for r in group if r['setting']=='priority')
        high,low = ([r for r in gp if r['mode']==mode and r['reference']==state]
                    for state in ('IBD2','IBD1'))
        test.append(dict(mode=mode,primary=int(both(main)),priority=yes,passed=int(both(main) and yes>=16),
                         gp2_n=len(high),gp1_n=len(low),gp2_mean_p2=fmean(float(r['p2']) for r in high),
                         gp1_mean_p2=fmean(float(r['p2']) for r in low),gp_auc=auc(high,low,'p2')))
    return test, [dict(relationship=int(ranking),local=int(local),rumin=int(all(r['passed'] for r in test)))]


def supplementary(out):
    trials = [r for r in read(out/'trials.tsv') if r['mask']=='roh'] + read(out/'masked.tsv')
    original = {(r['label'],r['mode'],r['rep']):r for r in trials if r['mask']=='roh'}
    summaries = simulations(trials)
    for result in summaries:
        for label in ('pc','sib'):
            paired = [(correct(original[label,r['mode'],r['rep']]),correct(r))
                      for r in trials if r['mask']==result['mask'] and r['mode']==result['mode']
                      and r['label']==label]
            result[label+'_fixed'] = sum(a<=0<b for a,b in paired)
            result[label+'_lost'] = sum(b<=0<a for a,b in paired)
    groups = grouped(read(out/'profile.tsv'),'mode','chrom')
    converted,by_map = [],[]
    for mode in ('all','tv'):
        for ref in read(out/'coordinates.tsv'):
            lo,hi = float(ref['start_aadr']),float(ref['end_aadr'])
            within = [r for r in groups[mode,ref['chrom']] if lo<=float(r['mid_cm'])<=hi]
            converted.append(dict(mode=mode,chrom=ref['chrom'],lo=lo,hi=hi,reference=ref['state'],
                                  bins=len(within),p1=fmean(float(r['p1']) for r in within),
                                  p2=fmean(float(r['p2']) for r in within)))
        for name,table in [('direct',read(out/'diploid.tsv')),('physical',converted)]:
            high,low = ([r for r in table if r['mode']==mode and r['reference']==state]
                        for state in ('IBD2','IBD1'))
            by_map.append(dict(mode=mode,method=name,gp2_mean=fmean(float(r['p2']) for r in high),
                               gp1_mean=fmean(float(r['p2']) for r in low),auc=auc(high,low,'p2')))
    return dict(mask_check=summaries,converted=converted,maps=by_map)


def windows(out):
    reference = read(out/'window_profile.tsv')
    fits = {(r['mode'], r['chrom'], r['mid_cm']):r for r in read(out/'profile.tsv')}
    results = []
    for (ch,),ref in grouped(reference,'chrom').items():
        for mode in ('diploid','all','tv'):
            g = ref if mode=='diploid' else [fits[mode,ch,r['mid_cm']] for r in ref]
            data = dict(chrom=ch,method=mode,bins=len(ref))
            for state in ('p0','p1','p2'):
                data[state] = fmean(float(r[state]) for r in g)
                data['fraction_'+state] = fmean(
                    float(r[state])>max(float(r[t]) for t in ('p0','p1','p2') if t!=state) for r in g)
            data['correlation_p2'] = correlation([float(r['p2']) for r in ref],
                                                 [float(r['p2']) for r in g])
            results.append(data)
    return results


def derive(out):
    pairs,summary = controls(read(out/'observed.tsv'))
    calib = simulations(read(out/'trials.tsv'))
    contrast,result = decisions(calib,summary,read(out/'rumin.tsv'),read(out/'diploid.tsv'))
    return dict(pairs=pairs,controls=summary,calibration=calib,contrast=contrast,decisions=result,
                windows=windows(out),**supplementary(out))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=ROOT/'outputs')
    out = p.parse_args().out
    for name,rows in derive(out).items():
        write(out/(name+'.tsv'),rows)
