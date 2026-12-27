"""Compare the original selection markers with the new maternal predictions."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"13_parental_transmission"))
from verify_intervals import read

INK, NOTE, RULE = "#142f42", "#435d6e", "#cedbe1"
TEAL, BLUE, AMBER = "#076961", "#527088", "#a84e24"


def draw():
    rows = {r["comparison"]: r for r in read(HERE/"outputs/comparisons.tsv") if r["pool"]=="primary"}
    trials = [r for r in read(HERE/"outputs/halves.tsv")[1:] if r["either"]!="."]
    strong = sum(int(r["at_least_target"]) for r in trials)
    plt.rcParams.update({"pdf.fonttype":42, "font.family":"DejaVu Sans"})
    fig = plt.figure(figsize=(11.2, 5.75))

    def label(x,y,s,size=11,c=INK,bold=False,ha="left"):
        fig.text(x,y,s,ha=ha,va="center",color=c,fontsize=size,weight="bold" if bold else "normal")

    def box(x,y,w,h,color):
        fig.add_artist(Rectangle((x,y),w,h,fc=color,ec="none",transform=fig.transFigure,zorder=0))

    label(.043,.921,"Asparn-Schletz    /    Chromosome 1",18,bold=True)
    label(.043,.847,"The father resolved 128 maternal alleles that the original family comparison left open.",12,NOTE)
    for x,t in [(.044,"Positions"),(.258,"Agreement"),(.408,"Peers beaten"),(.765,"Mean lead"),(.873,"TV lead")]:
        label(x,.739,t,11,NOTE,True)
    box(.043,.694,.914,.002,RULE)
    box(.034,.410,.932,.124,"#ecf3f6")
    start,width = .408,.24
    for k,y,name,sub in [
        ("core_template",.616,"Original template","52–60 cM"),
        ("core",.473,"New predictions","52–60 cM  ·  primary"),
        ("left",.331,"First half","52 to <56 cM"),
        ("right",.195,"Second half","56–60 cM")]:
        r = rows[k]
        u,w = int(r["usable"]),int(r["wins"])
        assert u==45
        color = BLUE if k=="core_template" else TEAL if r["criterion"]=="met" else AMBER
        label(.044,y+.019,name,11.5,bold=True)
        label(.044,y-.028,sub,10.5,NOTE)
        label(.258,y,f'{int(r["matches"]):,} / {int(r["calls"]):,}',11.7)
        box(start,y-.019,width,.038,"#dce6ea")
        box(start,y-.019,width*w/u,.038,color)
        label(.666,y,f"{w} / {u}",11.5,color,True)
        for x,field in ((.765,"difference"),(.873,"tv_difference")):
            label(x,y,f'{100*float(r[field]):+.1f} pp',11.3)
    x = start+.8*width
    fig.add_artist(plt.Line2D([x,x],[.146,.682],lw=1.4,ls=(0,(2,2)),color=INK))
    label(x,.738,"36 required",10,INK,ha="center")
    box(.043,.122,.914,.002,RULE)
    label(.043,.081,"Each lead is the average difference in agreement on jointly observed sites, in percentage points (pp). TV uses transversions.",9.9,NOTE)
    label(.043,.036,f"Of {len(trials)} peers with two assessable halves, {strong} met the rule and equaled or exceeded her winning fraction on at least one half.",10.1,INK)
    path = HERE/"figures"
    path.mkdir(exist_ok=True)
    fig.savefig(path/"asparn_schletz.pdf",metadata={"CreationDate":None})
    fig.savefig(path/"asparn_schletz.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw()
