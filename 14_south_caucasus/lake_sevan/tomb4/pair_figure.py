"""Compare simulated lengths across pedigrees at the men's observed read depths."""
from html import escape

from summary import HERE, read, require

INK, SOFT, SEA, RUST = "#142f40","#445b68","#006a68","#aa461c"
MODELS = [("direct_1","Father and son"),("full_1","Full brothers"),
          ("direct_2","Grandfather and grandson"),("full_2","Uncle and nephew"),
          ("half_2","Half-brothers"),("direct_3","Three generations apart"),
          ("full_3","First cousins"),("half_3","Half-uncle and nephew"),
          ("background","Local background alone")]


def figure(folder):
    fits = {r["model"]:r for r in read(folder/"fits.tsv") if r["arm"]=="reads"}
    require(len(fits)==31 and len({(r["total8"],r["n12"]) for r in fits.values()})==1,"Primary fits")
    observed = float(fits["background"]["total8"])
    count = int(float(fits["background"]["n12"]))
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1220" height="624" viewBox="0 0 1220 624" role="img">',
             '<title>How much DNA did the two men share?</title>',
             f'<desc>The total across stretches of at least eight centimorgans was {observed:g} cM. '
             f'{count} stretches reached twelve centimorgans. The bars show nine candidate relationships.</desc>',
             '<rect width="1220" height="624" fill="#fff"/>']

    def label(x,y,s,size=17,weight=400,color=INK,anchor="start"):
        items.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" text-anchor="{anchor}" '
                     f'font-size="{size}" font-weight="{weight}" fill="{color}">{escape(s)}</text>')

    def x(v):
        return round(316+float(v)*.102,2)

    def ycount(v):
        return round(739+float(v)*5.7,2)

    def line(x1,x2,y1,y2,color,w=1):
        items.append(f'<line x1="{x1}" x2="{x2}" y1="{y1}" y2="{y2}" stroke="{color}" stroke-width="{w}"/>')

    label(32,46,"The Lchashen son and the man from Noratus Tomb 4",29,700)
    label(34,82,"Bars show the middle 90% of 8,192 simulations per relationship at the two men’s read depths. Dots mark medians.",18,400,SOFT)
    label(34,126,"Relationship tested",17,700)
    label(x(observed),126,f"Observed  {observed:,g} cM",17,700,RUST,"middle")
    label(ycount(count),126,f"Observed  {count}",17,700,RUST,"middle")
    label(1132,126,"Pair test",17,700,INK,"middle")
    for y in (231,351,471):
        line(33,1187,y,y,"#d8e2e5")
    for v in range(0,3501,500):
        line(x(v),x(v),144,513,"#d8e2e5")
        label(x(v),535,f"{v:,}",14,400,SOFT,"middle")
    for v in range(0,51,10):
        line(ycount(v),ycount(v),144,513,"#d8e2e5")
        label(ycount(v),535,str(v),14,400,SOFT,"middle")
    for i,(name,title) in enumerate(MODELS):
        row = fits[name]
        keep = row["compatible"] == "1"
        y = 171+i*40
        label(34,y+6,title,17,700 if keep else 400)
        for scale,field,limit in [(x,"total8_",3500),(ycount,"n12_",50)]:
            lo,mid,hi = [scale(row[field+k]) for k in ("05","50","95")]
            require(scale(0) <= lo <= mid <= hi <= scale(limit),"Plot scale")
            line(lo,hi,y,y,SEA if keep else "#8ea5ae",7)
            items.append(f'<circle cx="{mid}" cy="{y}" r="5.5" fill="{INK}" stroke="#fff" stroke-width="1.4"/>')
        label(1132,y+6,"Compatible" if keep else "Poor fit",16,700 if keep else 400,SEA if keep else SOFT,"middle")
    line(x(observed),x(observed),143,512,RUST,2.5)
    line(ycount(count),ycount(count),143,512,RUST,2.5)
    label(494,562,"Total length of segments ≥8 cM",17,700,INK,"middle")
    label(880,562,"Count of segments ≥12 cM",17,700,INK,"middle")
    label(34,598,"The pair test also uses the total length at 12 centimorgans (cM) and the longest segment. Nine of 31 models are shown.",16,400,SOFT)
    items.append("</svg>")
    return "\n".join(items)+"\n"


if __name__=="__main__":
    dest = HERE/"figures"
    dest.mkdir(exist_ok=True)
    (dest/"pedigrees.svg").write_text(figure(HERE/"outputs"),encoding="utf-8")
