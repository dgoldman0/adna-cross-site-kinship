"""Plot every main genome-wide lead, using the registered segment subset as edges."""
from html import escape
import json
from cohort_east import HERE, OUT, read, pair, require
from report import decision

FIGURE = HERE/"figures/network.svg"
POSITIONS = {
    "I1946":(100,274), "I1947":(326,274),
    "I2323":(100,506), "I4349":(326,506), "I4351":(213,394),
    "I2512":(100,667), "I2925":(326,667),
    "I20693":(505,273), "I20695":(505,505), "I20694":(755,389), "I20691":(610,389),
    "I20692":(840,273), "I20706":(911,389), "I20708":(840,505),
    "I20698":(1018,273), "I20710":(1270,273), "I20699":(1144,348),
    "I20705":(1144,455), "I20704":(1144,547), "I20697":(972,547),
    "I20702":(505,569), "I21108":(755,569), "I20723":(505,690), "I21117":(755,690)
}


def draw():
    people = {r["master_id"]:r for r in read(OUT/"people.tsv")}
    ids = {p["genetic_id"]:k for k,p in people.items()}
    leads = {pair(r) for r in read(OUT/"main.tsv") if decision(r)["lead"]}
    links = {tuple(ids[x] for x in pair(r)) for r in map(json.loads,(OUT/"panel.jsonl").read_text().splitlines())
             if r["kind"]=="link"}
    require(links <= leads and len(links)==16 and len(leads)==25 and
            {k for k,l in leads} | {l for k,l in leads} == set(POSITIONS), "Diagram membership")
    ink, muted, solid, dash = "#182f43", "#506476", "#006d6b", "#ad5827"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1360" height="795" viewBox="0 0 1360 795">',
           '<title>Middle East network, main sample</title>',
           '<desc>Twenty-five genome-wide leads involve 24 people. Sixteen have reproducible intervals. '
           'Every pair is from one site in Iran or on the Yemeni island of Soqotra.</desc>',
           '<rect width="1360" height="795" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif">']
    def label(x,y,text,size=18,weight=400,color=ink,align="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" '
                   f'text-anchor="{align}">{escape(text)}</text>')
    def line(a,b,color,width,dotted=False):
        dashed = ' stroke-dasharray="8 6"' if dotted else ''
        svg.append(f'<line x1="{a[0]}" y1="{a[1]}" x2="{b[0]}" y2="{b[1]}" stroke="{color}" '
                   f'stroke-width="{width}"{dashed}/>')
    label(35,50,"The 25 genome-wide leads all fall within burial sites",34,700)
    line((37,94),(99,94),solid,5)
    label(114,101,"16 with a reproducible segment",20,600)
    line((532,94),(594,94),dash,3,True)
    label(610,101,"9 without a reproducible segment",20,600)
    line((418,137),(418,716),"#c9d7e1",2)
    label(35,166,"Iran",25,700)
    label(458,166,"Soqotra, Yemen",25,700)
    for x,y,text in ((35,215,"Ganj Dareh"),(35,350,"Hajji Firuz"),(35,611,"Tepe Hissar"),
                     (458,215,"Zaflah"),(458,640,"Sayiher Di Hadiboh")):
        label(x,y,text,21,600,muted)
    for key in sorted(leads):
        a,b = key
        require(people[a]["site"] == people[b]["site"], "Cross-site lead")
        line(POSITIONS[a],POSITIONS[b],solid if key in links else dash,
             5 if key in links else 3,key not in links)
    for k,(x,y) in POSITIONS.items():
        svg.append(f'<rect x="{x-45}" y="{y-18}" width="90" height="36" rx="8" fill="#eef3f6" '
                   'stroke="#a8b9c6" stroke-width="1.3"/>')
        label(x,y+6,k,17,600,align="middle")
    label(902,654,"24 of 137 people appear here.",20,600)
    label(902,687,"Each label identifies one person.",18,400,muted)
    line((35,740),(1325,740),"#c9d7e1",1.5)
    label(35,774,"Lines show pairwise evidence. Their placement gives no direction of descent or relationship degree.",19,400,muted)
    return "\n".join(svg+["</g>", "</svg>", ""])


if __name__ == "__main__":
    FIGURE.parent.mkdir(exist_ok=True)
    FIGURE.write_text(draw(),encoding="utf-8")
