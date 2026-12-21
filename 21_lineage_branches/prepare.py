"""Extract reviewed ancestor paths and predeclared Y sites from pinned public files."""

import csv
import json
import xml.etree.ElementTree as ET
from collections import defaultdict

from study import REFS, TAGS, Path, load, parser, require, sha, url, write


def parents(refs):
    y = json.loads((refs / "y.json").read_text())
    mt = ET.parse(refs / "mt.xml").getroot()
    trees = {
        "Y": y,
        "mt": {
            n.get("name"): [c.get("name") for c in n.findall("haplogroup")]
            for n in mt.iter("haplogroup")
        },
    }
    require(len(trees["mt"]) == sum(1 for _ in mt.iter("haplogroup")), "Repeated mt node")
    for system, children in trees.items():
        origin = 'ROOT (Y-Chromosome "Adam")' if system == "Y" else "mtMRCA"
        parent = {origin: None}
        for node, kids in children.items():
            for child in kids:
                require(child not in parent, "Ambiguous branch " + child)
                parent[child] = node
        require(children.keys() == parent.keys(), "Missing reference node")
        for node in parent:
            require(origin in path(parent, node), "Disconnected reference")
        yield system, parent


def path(parent, name):
    seen = set()
    while name is not None:
        require(name not in seen, "Cycle")
        seen.add(name)
        yield name
        name = parent[name]


def projection(panel, evidence, trees):
    from genetic_network.lineages.projection import projection_header

    result = [projection_header(panel, evidence)]
    review = []
    for system, parent in trees.items():
        nodes, mapped = {}, {}
        for key, r in sorted(evidence.observations.items()):
            if r["system"] != system:
                continue
            label = r["branch"]
            if not label:
                state = "missing"
            elif r["flags"] or r["support"] != "reported":
                state = "flagged"
            elif (r["tree"], r["version"]) != (
                ("YFull", "12.03") if system == "Y" else (None, None)
            ):
                state = "other_source"
            elif label not in parent:
                state = "unmapped"
            else:
                state = "mapped"
                mapped[key] = label
                for node in path(parent, label):
                    nodes[node] = parent[node]
            review.append(
                dict(person=r["person"], system=system, label=label or "..", state=state, key=key)
            )
        tree, version = TAGS[system]
        file = "y.json" if system == "Y" else "mt.xml"
        result += [
            dict(
                kind="tree",
                system=system,
                tree=tree,
                version=version,
                source=url(file),
                source_sha256=REFS[file][-1],
                parents=nodes,
                aliases={},
            ),
            dict(kind="project", system=system, tree=tree, version=version, observations=mapped),
        ]
    return result, sorted(review, key=lambda r: (r["person"], r["system"]))


def sites(file, parent):
    route = list(path(parent, "J-FT263689"))
    route = route[: route.index("J-M205") + 1][::-1]
    require("J-Y45546" in route, "Zaflah branch absent")
    by_pos = defaultdict(lambda: defaultdict(set))
    with file.open() as f:
        for chrom, marker, branch, pos, change, a, b in csv.reader(f, delimiter="\t"):
            if chrom.lower() == "chry" and pos.isdigit() and 2649521 <= int(pos) <= 59034049:
                by_pos[int(pos)][branch, a, b].add(marker)
    for pos, group in sorted(by_pos.items()):
        if len(group) != 1:
            continue
        (branch, a, b), names = next(iter(group.items()))
        if branch not in route or {a, b} - set("ACGT") or a == b:
            continue
        yield dict(
            branch=branch,
            depth=route.index(branch),
            pos=pos,
            marker=",".join(sorted(names)),
            ancestral=a,
            derived=b,
            tv=int((a in "AG") != (b in "AG")),
        )


def prepare(panel, evidence, refs, out):
    from genetic_network.model import encode

    for name, meta in REFS.items():
        require(sha(refs / name) == meta[-1], name)
    trees = dict(parents(refs))
    rows, review = projection(panel, evidence, trees)
    with (out / "projection.jsonl").open("x") as f:
        for r in rows:
            f.write(encode(r) + "\n")
    write(out / "coverage.tsv", review)
    write(out / "y_sites.tsv", sites(refs / "markers.txt", trees["Y"]))


if __name__ == "__main__":
    p = parser()
    p.add_argument("--refs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    panel, _, _, _, evidence = load(args.registry, args.tool)
    prepare(panel, evidence, args.refs, args.out)
