"""Show every observed draw for the strongest lead, in date order."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
INK, BODY, TEAL, FAINT = "#172f45", "#41576b", "#006d6c", "#edf1f3"
LABEL = {"Guam_Latte": "Guam", "USA_NorthernMariana_Latte_Chamoru": "Northern Mariana Is."}


def years(row):
    a, b = int(row["first"]), int(row["last"])
    if b < 0:
        return f"{-a:,}–{-b:,} BCE"
    if a < 0:
        return f"{-a:,} BCE–{b:,} CE"
    return f"{a:,}–{b:,} CE"


def main():
    with (ROOT / "outputs/lead.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    mpl.rcParams.update({"font.family":"DejaVu Sans", "text.color":INK, "pdf.fonttype":42})
    fig = plt.figure(figsize=(11, 13.8))
    ax = fig.add_axes([.025,.014,.955,.971])
    ax.set(xlim=(0,100),ylim=(42.8,-6.3))
    ax.axis("off")
    def text(x,y,label,size=10,**kwargs):
        ax.text(x,y,label,fontsize=size,va="center",**kwargs)
    text(1,-5.4,"The chromosome 2 candidate in 39 ancient genomes",18,weight="bold")
    text(1,-4.1,"The model assigns the same pattern to all 39 people. Only two show the rare allele at all four shaded positions.",
         10.5,color=BODY)
    for x, marker, meaning in [(1,"1","Rare allele"), (20,"0","Other allele"), (40,"?","Missing or ambiguous")]:
        text(x,-2.8,marker,11,weight="bold",color=TEAL if marker=="1" else BODY)
        text(x+2,-2.8,meaning,color=BODY)
    ax.axhline(-2.08,color=INK,lw=.9)
    for x, name in [(1,"Person"),(15,"Location"),(36,"Birth interval"),(59,"Position in pattern"),(84,"Comparisons")]:
        text(x,-1.45,name,10,weight="bold")
    for j in range(8):
        text(60+2.8*j,-.57,j+1,9,ha="center",color=BODY)
    for i, r in enumerate(rows):
        y = i+.38
        if i%2 == 0:
            ax.add_patch(Rectangle((0,y-.5),100,1,color=FAINT,lw=0))
        ax.add_patch(Rectangle((58.6,y-.5),11.2,1,color="#d5eeea",lw=0))
        text(1,y,r["master_id"],9.8,weight="bold" if i==0 else "normal")
        text(15,y,LABEL.get(r["country"],r["country"]),9.6)
        text(36,y,years(r),9.6,color=BODY)
        for j, v in enumerate(r["minor_draws"]):
            text(60+2.8*j,y,v,10.3,ha="center",weight="bold" if v=="1" else "normal",
                 color={"1":TEAL, "0":BODY, "?":"#77828c"}[v])
        text(86.5,y,r["comparisons"],9.5,ha="right",color=BODY)
        ax.barh(y,int(r["comparisons"])*.39,height=.38,left=87.5,color=TEAL)
    ax.axhline(39,color=INK,lw=.8)
    text(1,39.95,"Counts show how often each person contributed to the comparison at gaps of 2,000 to 4,999 years.",10,color=BODY)
    text(1,40.92,"The time band uses the smallest possible gap. Each pair appears in two rows. The Ranis burial had no eligible control.",10,color=BODY)
    text(1,41.89,"The eight positions are ordered along chromosome 2. Single observations cannot establish which variants shared a copy.",10,color=BODY)
    dest = ROOT / "figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/"chromosome_2.png",dpi=145)
    fig.savefig(dest/"chromosome_2.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__ == "__main__":
    main()
