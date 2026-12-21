"""Build one offline search table. No scripts, fonts or data are fetched by the browser."""

import argparse
import json
from pathlib import Path

from shared import HERE, Network, check, table
from synthesis import gap, label


def build(net, folder, target, *, study=22, armenia="Lake Sevan",
          screens="the three archived comparisons from Studies 9 and 20"):
    p = net.p
    location = {
        r["person"]: r["locality"] for r in table(net.root / "release/context/pacific/people.tsv")
    }
    people = {}
    for w, v in sorted(p.people.items()):
        people[w] = [v.get("site") or location[w], v["date"], sorted(v["networks"])]
    links = {(r["a"], r["b"]): r for r in table(folder / "joint.tsv")}
    cross = {(r["a"], r["b"]): r for r in table(folder / "cross_panel.tsv")}
    pairs = []
    for row in table(folder / "matches.tsv"):
        a, b = row["a"], row["b"]
        names = []
        for s in ("Y", "mt"):
            names.append([label(net, a, s), label(net, b, s)] if row[s] != ".." else None)
        k = a, b
        extra = links.get(k)
        if k in cross:
            check(not extra, "Unexpected cross-panel link")
            source = cross[k]["archived_scores"]
            status = "Screened" if source != ".." else "No score listed"
        elif extra:
            if extra["direct_segment"] == "1":
                status = "Measured pair"
            elif extra["record"] != "none":
                status = "Family file"
            elif float(extra["family_cm"]) >= 4:
                status = "Path with overlap"
            else:
                status = "Indirect path"
        else:
            status = "No path"
        pairs.append([a, b, *names, gap(net.times, a, b), k in cross, status])
    data = json.dumps(dict(people=people, pairs=pairs), ensure_ascii=False, separators=(",", ":"))
    html = (HERE / "explorer.html.in").read_text()
    for key, value in {
        "STUDY": str(study), "PEOPLE": str(len(people)), "PAIRS": f"{len(pairs):,}",
        "ARMENIA": armenia, "SCREENS": screens,
    }.items():
        marker = f"__{key}__"
        check(html.count(marker) == 1, marker)
        html = html.replace(marker, value)
    check(html.count("__DATA__") == 1, "Template")
    with target.open("x", encoding="utf-8") as f:
        f.write(html.replace("__DATA__", data.replace("<", "\\u003c")))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    build(Network(args.root), args.folder, args.folder / "explorer.html")
