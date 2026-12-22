"""Plot the frozen interval comparisons from the public performance table."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from summarize import ROOT, indexed, read

data = indexed(read(ROOT/"outputs/performance.tsv"),("condition","n","length","method"))
ink,muted,teal,orange,blue="#142E42","#4E6170","#057566","#BC491A","#4759AB"
fig,(left,right)=plt.subplots(1,2,figsize=(11.8,5.55))
fig.subplots_adjust(top=.725,bottom=.235,wspace=.18,left=.144,right=.966)
fig.text(.033,.927,"How often did the model identify the whole shared interval?",
         fontsize=17,weight="bold",color=ink)
fig.text(.033,.865,"Each comparison used 4,000 simulated intervals. In 800, everyone shared a copy across the full span.",
         fontsize=11,color=muted)
order=[("3","5"),("3","10"),("4","5"),("4","10")]
for ax,title,bound,maximum,ticks in (
        (left,"Shared intervals recovered",50,100,[0,25,50,75,100]),
        (right,"Fraction of calls that were false",5,22,[0,5,10,15,20])):
    ax.set_title(title,loc="left",pad=12,weight="bold",fontsize=12.5,color=ink)
    ax.set_xlim(0,maximum)
    ax.set_ylim(-.52,3.52)
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(PercentFormatter(100,decimals=0))
    ax.tick_params(axis="both",length=0,labelcolor=muted,labelsize=10.5,pad=7)
    ax.set_yticks([3,2,1,0],["3 people    5 cM","3 people  10 cM","4 people    5 cM",
                               "4 people  10 cM"] if ax is left else [""]*4)
    ax.grid(axis="x",color="#DFE5EB",linewidth=.75)
    ax.set_axisbelow(True)
    ax.axvline(bound,lw=1.15,ls=(0,(3,2)),color=muted)
    for y in (1,3):
        ax.axhspan(y-.49,y+.49,facecolor="#F4F7F9",zorder=-1)
    for spine in ax.spines.values():
        spine.set_visible(False)

def series(ax,method,condition,shift,metric,label,color,symbol):
    for i,(n,length) in enumerate(order):
        if (method,n,length)==("pairwise","3","5"):
            continue
        r=data[condition,n,length,method]
        x,lo,hi=[100*float(r[metric+suffix]) for suffix in ("","_lo","_hi")]
        ax.errorbar(x,3-i+shift,xerr=[[x-lo],[hi-x]],color=color,fmt=symbol,ms=6.8,
                    lw=1.7,capsize=2.6,label=label if i==2 else None)

series(left,"mixed","ordinary",.23,"recall","Mixed",teal,"o")
series(left,"single","ordinary",0,"recall","Single allele",blue,"s")
series(left,"pairwise","ordinary",-.23,"recall","All pairs",muted,"^")
series(right,"mixed","ordinary",.145,"fdf","Mixed",teal,"o")
series(right,"mixed","stress",-.145,"fdf","Mixed under stress",orange,"D")
for ax in (left,right):
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.128),ncol=3,frameon=False,
              fontsize=10,labelcolor=ink,columnspacing=1.2,handlelength=1.4,handletextpad=.45)
fig.text(.033,.062,"Dashed lines mark 50% recovery and 5% false calls. Bars show 95% Wilson intervals conditional on the donor pools.",
         fontsize=9.6,color=muted)
fig.text(.033,.02,"The pairwise control abstained for 5 cM triples. The two lengths overlap. cM measures genetic distance in centimorgans.",
         fontsize=9.6,color=muted)
(ROOT/"figures").mkdir(exist_ok=True)
fig.savefig(ROOT/"figures/intervals.png",dpi=150,facecolor="white")
