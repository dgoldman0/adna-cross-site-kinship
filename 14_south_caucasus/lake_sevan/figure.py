"""Draw the six connected groups in the Lake Sevan review on a fixed reading grid."""
from html import escape
from cohort import HERE, read, require

INK, SOFT, SEA, RUST = "#142f40", "#445b68", "#006a68", "#aa461c"


def figure():
    out = HERE/"outputs"
    people = {r["master_id"]:r for r in read(out/"people.tsv")}
    links = {tuple(sorted((r["a"],r["b"]))):r for r in read(out/"cases.tsv") if r["lead"]=="1"}
    models = [r for r in read(out/"comparisons.tsv") if r["view"]=="joint"]
    require(len(people)==52 and len(models)==46 and all(r["groups"]=="paternal" for r in models),
            "Revisit family interpretation")
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="760" viewBox="0 0 1060 760" role="img">',
             '<title>Families around Lake Sevan</title>',
             '<desc>Seven recorded relationships and one tentative comparison in six groups. '
             'The Noratus Tomb 4 occupants each have a connection to the son at Lchashen.</desc>',
             '<rect width="1060" height="760" fill="#ffffff"/>']

    def text(x,y,s,size=18,weight=400,color=INK,align="start"):
        items.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" text-anchor="{align}" '
                     f'font-size="{size}" font-weight="{weight}" fill="{color}">{escape(s)}</text>')

    def line(a,b,y,color,width=3,dashes=""):
        style = f' stroke-dasharray="{dashes}"' if dashes else ""
        items.append(f'<line x1="{a}" x2="{b}" y1="{y}" y2="{y}" stroke="{color}" '
                     f'stroke-width="{width}"{style}/>')

    def node(x,y,key,label=None):
        p = people[key]
        items.append(f'<circle cx="{x}" cy="{y}" r="8" fill="{INK}"/>')
        text(x,y-20,key,19,700,align="middle")
        text(x,y+34,label or p["site"],17,400,SOFT,"middle")

    def edge(a,b,x,z,y,caption=None):
        row = links.pop(tuple(sorted((a,b))))
        tentative = row["recorded"] == "unlisted"
        color = RUST if tentative else SEA
        line(x+11,z-11,y,color,4,"10 7" if tentative else "")
        if caption:
            text((x+z)//2,y-13,caption,16 if z-x>300 else 14,600,color,"middle")

    text(38,46,"Families around Lake Sevan",31,700)
    text(40,79,"14 of the 52 people screened appear in these six groups.",19,400,SOFT)
    line(40,95,110,SEA,4)
    text(106,116,"Published relationship recovered",17)
    line(463,518,110,RUST,4,"10 7")
    text(530,116,"Additional comparison under review",17)
    line(40,1020,140,"#c6d6da",1)
    for top,title,keys,labels,captions,detail in (
        (173,"Noratus, Tomb 4 and Lchashen",("I18483","I18276","I19326"),
         ("Mother at Noratus","Son at Lchashen","Man at Noratus"),
         ("Mother and son","Second or third degree"),
         "The joint fit favors the father’s side. The direct scan found no shared segment for the two people in Tomb 4."),
        (357,"Noratus, Tomb 1",("I19321","I18470","I18481"),
         ("Specimen P5852","Specimen P5781","Specimen P5810"), ("Second or third degree","Date conflict"),
         "The paper places all three in 1150–1050 BCE. The archive places I18470 earlier using a relative’s date.")):
        text(40,top,title,21,700)
        for x,key,label in zip((152,530,908),keys,labels,strict=True):
            node(x,top+64,key,label)
        for i,x in enumerate((152,530)):
            edge(keys[i],keys[i+1],x,x+378,top+64,captions[i])
        text(40,top+137,detail,17,400,SOFT)
        line(40,1020,top+153,"#c6d6da",1)
    text(40,544,"Four other pairs",21,700)
    for a,b,x,y in (("I18166","I15731",148,603), ("I19329","I20440",657,603),
                    ("I15733","I15749",148,695), ("I18467","I19323",657,695)):
        node(x,y,a)
        node(x+254,y,b)
        edge(a,b,x,x+254,y,"Mother and son" if a=="I18166" else "2nd or 3rd degree")
    require(not links, "Unplotted relationship")
    return "\n".join(items+["</svg>",""])


if __name__ == "__main__":
    path = HERE/"figures/families.svg"
    path.parent.mkdir(exist_ok=True)
    path.write_text(figure(), encoding="utf-8")
