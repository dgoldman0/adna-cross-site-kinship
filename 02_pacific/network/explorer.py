"""Embed the public archive maps and comparisons in one offline viewer."""
from collections import defaultdict
import json

from study import CASES, OUT, OLD, ROOT, key, pair, read


def render(folder):
    people = read(folder/"people.tsv")
    labels = {key(r): r["aadr"] for r in read(folder/"relationships.tsv")}
    counts = {key(r): float(r["total8"]) for r in read(folder/"pairs.tsv") if r["mode"] == "all"}
    maps = defaultdict(list)
    for r in read(folder/"segments.tsv"):
        maps[key(r), int(r["chrom"])].append([r["mode"], float(r["start_cm"]), float(r["end_cm"])])
    cases = set(CASES)

    def short(person):
        return person.split(".")[0]

    def edge(q):
        return "-".join(map(short, q))

    def value(r, name):
        return None if r[name] == "NA" else float(r[name])

    data = dict(people={short(r["person"]): [r["island"], r["sex"], r["full_date"]] for r in people},
                recorded={edge(q): v for q, v in labels.items()}, cases=sorted(edge(q) for q in cases),
                axes={r["chrom"]: [float(r["start"]), float(r["end"])] for r in read(OLD/"maps.tsv")},
                totals={edge(q): v for q, v in counts.items()},
                runs={edge(q)+"/"+str(c): spans for (q, c), spans in maps.items()},
                trios=defaultdict(list), windows=defaultdict(list), suggestions=[])
    # The person at the opposite end of a suggested comparison is the third
    # person in a triangle formed with each of its recorded witnesses.
    ranked = {key(r): r for r in read(folder/"suggestions.tsv")
              if r["scenario"] == "recorded" and r["minimum"] == "4"}
    for r in read(folder/"witnesses.tsv"):
        if r["scenario"] == "recorded" and r["minimum"] == "4":
            data["suggestions"].append([int(ranked[key(r)]["rank"]), edge(key(r)), short(r["contact"])])
    data["local"] = {edge(key(r))+"/"+short(r["replace"]):
                     [int(r["higher"])+int(r["equal"]), int(r["peers"])]
                     for r in read(folder/"local_contacts.tsv") if r["scenario"] == "recorded"}
    starts, repeated = defaultdict(dict), {}
    for r in read(folder/"overlaps.tsv"):
        k = key(r), r["person"]
        if r["mode"] == "all":
            group = edge(k[0])+"/"+short(k[1])+"/"+r["chrom"]
            data["windows"][group].append([float(r["start_cm"]), float(r["end_cm"])])
        if r["interval"] == "1":
            starts[k][r["mode"]] = int(r["chrom"])
            if r["mode"] == "all_split":
                repeated[short(r["person"])+"/"+edge(key(r))] = [
                    int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"])]
    data["repeated"] = repeated
    for r in read(folder/"trios.tsv"):
        q, who = key(r), r["person"]
        chroms = starts[q, who]
        first = next((chroms[m] for m in ("all", "ts", "tv") if m in chroms), None)
        group = ("cases" if q in cases else "family" if r["family"] == "inside" else r["location"])
        data["trios"][short(who)].append([
            edge(q), group, first, float(r["all_cm"]), float(r["all_split_cm"]),
            value(r, "peers"), value(r, "higher"), value(r, "equal")])
    data["maxima"] = {short(r["person"])+"/"+r["location"]:
                      [float(r["maximum_cm"]), int(r["anchors"]), int(r["peers"]),
                       int(r["higher"])+int(r["equal"])] for r in read(folder/"maxima.tsv")}
    data["recurring"] = []
    for (a, b), r in ranked.items():
        cm = float(r["all_split_cm"])
        if cm:
            route = next(who for _, q, who in data["suggestions"] if q == edge((a, b))
                         and any(row[0] == "-".join(pair(short(b), who)) and row[4] == cm
                                 for row in data["trios"][short(a)]))
            data["recurring"].append([int(r["rank"]), short(a), short(b), route, cm])
    compact = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    template = (ROOT/"viewer.html.in").read_text(encoding="utf-8")
    return template.replace("/*PUBLIC_TABLES*/", compact.replace("<", r"\u003c"))


if __name__ == "__main__":
    (OUT/"explorer.html").write_text(render(OUT), encoding="utf-8")
