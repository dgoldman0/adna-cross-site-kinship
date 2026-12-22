"""Plot the fixed Rumin windows and genome-level simulation summaries."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np

from cohort import ROOT, read

INK, MUTED, TEAL, OCHRE = '#192f45', '#52677c', '#00756c', '#ad4a18'
BLUE = '#25599a'
plt.rcParams.update({'font.size': 11, 'text.color': INK, 'axes.labelcolor': MUTED,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.left': False,
                     'axes.spines.right': False, 'axes.edgecolor': '#bbcad6'})


def style(ax):
    ax.set_ylim(0,1)
    ax.set_yticks([0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(PercentFormatter(1,0))
    ax.tick_params(length=0,pad=7)
    ax.grid(axis='y',color='#dde4e8',linewidth=.8)
    ax.set_axisbelow(True)


def plot(target):
    fig = plt.figure(figsize=(11.6,8.1),facecolor='white')
    fig.text(.071,.944,'How many copies do the Rumin brothers share?',size=20,weight='bold')
    fig.text(.071,.90,'Probability of sharing both copies (IBD2) in the two test windows. The single-allele fits assume full siblings.',
             size=11.5,color=MUTED)
    series = [('all',TEAL,'-','Single allele, all markers'),('tv',OCHRE,'--','Single allele, transversions'),
              ('diploid',BLUE,'-','Imputed diploid comparison')]
    fig.legend(handles=[Line2D([0],[0],color=col,lw=2.6,ls=style,label=label) for _,col,style,label in series],
               loc='center left',bbox_to_anchor=(.06,.854),ncol=3,frameon=False,columnspacing=2)
    data = read(ROOT/'outputs/profile.tsv')
    data.extend(dict(**r,mode='diploid') for r in read(ROOT/'outputs/window_profile.tsv'))
    for x,ch,lo,hi in [(.076,3,22.88,66.94),(.562,4,45.13,166.22)]:
        a = fig.add_axes([x,.541,.406,.216])
        style(a)
        a.set_xlim(lo,hi)
        a.set_ylim(-.025,1.025)
        a.set_xticks([25,35,45,55,65] if ch==3 else [50,75,100,125,150])
        a.set_xlabel('Position (cM)',labelpad=6)
        for mode,col,ls,_ in series:
            rows = [r for r in data if r['mode']==mode and int(r['chrom'])==ch
                    and lo<=float(r['mid_cm'])<=hi]
            a.plot([float(r['mid_cm']) for r in rows],[float(r['p2']) for r in rows],
                   lw=2.1,color=col,linestyle=ls)
        a.set_title('Chromosome '+str(ch),weight='bold',loc='left',pad=11,size=13)
    fig.text(.071,.419,'What the model recovered in simulations',size=16,weight='bold')
    fig.text(.071,.382,'Each group includes 256 sibling pairs and 256 parent–child pairs. Local calls require at least 80% support.',
             size=11,color=MUTED)
    rows = [r for r in read(ROOT/'outputs/calibration.tsv') if r['mode']=='all'
            and r['mask'] in ('quarter','half','rumin','dense')]
    a = fig.add_axes([.076,.096,.892,.207])
    style(a)
    a.set_ylim(0,1.16)
    ticks = np.arange(len(rows))
    a.set_xticks(ticks,[f"{int(r['markers']):,} markers"+(' (Rumin)' if r['mask']=='rumin' else '')
                       for r in rows])
    for j,(label,col) in enumerate([('Correct relationship',BLUE),('IBD2 precision',TEAL),('IBD2 recall',OCHRE)]):
        values = [((float(r['sib_right'])+float(r['pc_right']))/2 if not j else
                   float(r['precision' if j==1 else 'recall'])) for r in rows]
        bars = a.bar(ticks+(j-1)*.245,values,width=.22,color=col,label=label)
        a.bar_label(bars,labels=[f'{v:.1%}' if 0<v<1 else f'{v:.0%}' for v in values],
                    color=col,padding=4,fontsize=10.5,weight='bold')
    a.legend(frameon=False,loc='center left',bbox_to_anchor=(-.015,1.16),ncol=3,columnspacing=2)
    fig.text(.071,.023,'Among siblings, precision measures how often an IBD2 call is right. Recall measures how much true IBD2 it finds.',
             color=MUTED,fontsize=10.3)
    target.parent.mkdir(exist_ok=True)
    fig.savefig(target,dpi=150)
    plt.close(fig)


if __name__=='__main__':
    plot(ROOT/'figures/resolution.png')
