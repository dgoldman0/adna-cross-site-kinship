"""Plot the earlier reported matches above the readout from direct observations."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify_intervals import read

INK, NOTE, RULE = "#142f42", "#435d6e", "#cedbe1"
TEAL, BLUE, AMBER = "#076961", "#527088", "#a84e24"


def draw():
    prior = HERE.parents[1]/"01_viking_age_pilot/outputs/k1_ancibd_tracts.tsv"
    tracts = {r["iid2"]:r for r in read(prior) if r["dataset"]=="anc5_chr14_22"
              and r["iid1"]=="VK20" and r["chrom"]=="14"}
    rows = {r["comparison"]:r for r in read(HERE/"outputs/comparisons.tsv") if r["pool"]=="primary"}
    direction = next(r for r in read(HERE/"outputs/direction.tsv") if r["comparison"]=="different")
    plt.rcParams.update({"pdf.fonttype":42, "font.family":"DejaVu Sans"})
    fig = plt.figure(figsize=(11.2, 5.9))

    def label(x,y,s,size=11,c=INK,bold=False,ha="left"):
        fig.text(x,y,s,ha=ha,va="center",color=c,fontsize=size,weight="bold" if bold else "normal")

    def box(x,y,w,h,color):
        fig.add_artist(Rectangle((x,y),w,h,fc=color,ec="none",transform=fig.transFigure,zorder=0))

    def pos(v):
        return .202 + .72*(float(v)/1e6-30)/61

    label(.043,.927,"Västerhus    /    Chromosome 14",18,bold=True)
    label(.043,.852,"Reported stretches of shared DNA with the Staraya Ladoga man (VK20), in millions of bases",12,NOTE)
    start,split,end = [pos(x) for x in (30575473,57306910,90082265)]
    box(start,.543,split-start,.23,"#faeee6")
    box(split,.543,end-split,.23,"#e4f2ef")
    for x,t in zip((start,split,end),("30.58","57.31","90.08")):
        label(x,.505,t,10.4,NOTE,ha="center")
    for person,name,y in (("mbv111","Mother",.732),("wes056","Daughter",.659),("mbv250","Son",.586)):
        r = tracts[person]
        x = pos(r["start_bp"])
        label(.043,y,name,11.8,bold=True)
        box(x,y-.023,pos(r["end_bp"])-x,.046,BLUE)
        label(x+.012,y,f'{float(r["len_cm"]):.2f} cM',10.5,"white",True)
    fig.add_artist(plt.Line2D([split,split],[.537,.778],lw=1.4,color=INK,ls=(0,(2,2))))
    box(.043,.447,.914,.002,RULE)
    for x,k,c,title in ((.043,"different",AMBER,"Siblings received different alleles"),
                        (.528,"shared",TEAL,"Siblings received the same allele")):
        r = rows[k]
        different = k=="different"
        label(x,.384,title,12.6,c,True)
        label(x,.298,(f'{direction["daughter"]} daughter  /  {direction["son"]} son' if different
                       else f'{r["matches"]} of {r["calls"]} agreed'),16,INK,True)
        label(x,.226,(f'Transversions favored the daughter {direction["tv_daughter"]} to {direction["tv_son"]}.'
                       if different else f'{r["tv_matches"]} of {r["tv_calls"]} transversions agreed.'),11.1)
        label(x,.159,f'VK20 beat {r["wins"]} of {r["usable"]} peers by {float(r["difference"])*100:.1f} points on average.',10.8,NOTE)
    box(.043,.107,.914,.002,RULE)
    label(.043,.056,"Each count uses directly observed alleles at informative sites. Leads are in percentage points. The intervals were known in advance.",9.9,NOTE)
    path = HERE/"figures"
    path.mkdir(exist_ok=True)
    fig.savefig(path/"vasterhus_chr14.pdf",metadata={"CreationDate":None})
    fig.savefig(path/"vasterhus_chr14.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw()
