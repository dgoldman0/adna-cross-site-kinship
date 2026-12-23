"""Draw the paired comparison using only the checked result tables."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from report import ROOT,read,key

dec={key(r,("condition","layout","length")):r for r in read(ROOT/"outputs","decision")}
perf={key(r,("condition","layout","length")):r for r in read(ROOT/"outputs","performance")
      if r["method"]=="phase"}
order=[(layout,w) for layout in ("PDS","PSS","PDDS") for w in ("5","10")]
ink="#112D40"
gray="#456077"
blue="#006C71"
orange="#B74216"
fig,(a,b)=plt.subplots(1,2,figsize=(12.2,6.3))
fig.subplots_adjust(top=.745,bottom=.228,left=.243,right=.967,wspace=.18)
fig.text(.036,.922,"How much did retaining phase improve interval recovery?",fontsize=18,
         fontweight="bold",color=ink)
fig.text(.036,.86,"Each group includes one person with phased data. Rows describe the other participants and the interval length.",
         fontsize=11,color=gray)
labels={"PDS":"1 diploid, 1 sparse","PSS":"2 sparse","PDDS":"2 diploid, 1 sparse"}
for ax,title,ticks,lim,goal in (
        (a,"Recovery gain in percentage points",[-10,0,10,20,30,40,50],(-10,51),10),
        (b,"False fraction among phased calls",[0,2,4,6,8],(0,8.2),5)):
    ax.set_title(title,fontsize=12,color=ink,weight="bold",loc="left",pad=11)
    ax.set_ylim(-.51,5.5)
    ax.set_yticks(range(5,-1,-1),[f"{labels[l]}    {w} cM" for l,w in order] if ax is a else [""]*6)
    ax.set_xticks(ticks)
    ax.set_xlim(*lim)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#DFE7EC",lw=.8)
    if ax is b:
        ax.xaxis.set_major_formatter(PercentFormatter(100,decimals=0))
    else:
        ax.axvline(0,color="#A0AEB9",lw=1)
    ax.axvline(goal,color=gray,linestyle=(0,(4,3)),lw=1.15)
    ax.axhspan(1.5,3.5,facecolor="#EDF4F6",zorder=-1)
    ax.tick_params(axis="both",length=0,pad=9,labelcolor=gray,labelsize=10.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
for i,(l,w) in enumerate(order):
    for cond,name,color,marker,shift in (("ordinary","Original order",blue,"o",.16),
                                        ("exchange","One introduced phase switch",orange,"D",-.16)):
        for ax,record,field in ((a,dec[cond,l,w],"gain"),(b,perf[cond,l,w],"fdf")):
            x,lo,hi=[100*float(record[field+s]) for s in ("","_lo","_hi")]
            ax.errorbar(x,5-i+shift,xerr=[[x-lo],[hi-x]],fmt=marker,ms=6,capsize=2.5,
                        color=color,lw=1.6,label=name if i==0 else None)
a.legend(bbox_to_anchor=(1.0,-.125),loc="upper center",frameon=False,ncol=2,fontsize=11,labelcolor=ink)
fig.text(.036,.066,"Dashed lines mark the required 10-point gain over the unphased control and the 5% limit on false calls. Bars show 95% intervals.",
         fontsize=9.8,color=gray)
fig.text(.036,.027,"Each row uses 480 true shared intervals per condition. Thresholds were calibrated separately. The two lengths overlap on chromosome 21.",
         fontsize=9.8,color=gray)
(ROOT/"figures").mkdir(exist_ok=True)
fig.savefig(ROOT/"figures/phase.png",dpi=136,facecolor="white")
