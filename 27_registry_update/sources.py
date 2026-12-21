"""Prepare reference paths and published Iranian reviews for the public registry."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "26_chaocheng"))
from publication import sheets, prior
from prepare import parents, path
from study import require, table, write, REFS, url

IRAN = "41598_2025_99743_MOESM1_ESM.xlsx"
PAPER = "https://doi.org/10.1038/s41598-025-99743-w"
BASE = "087a497c77edcf0b4a0d2f32140f31f086d3c5e9"
ARM = ROOT / "14_south_caucasus/armenia/outputs"
MED = ROOT / "04_eastern_mediterranean/levant/iron_age/outputs"


def build(iran, refs, out):
    out.mkdir(parents=True, exist_ok=False)
    inputs = [prior.item(refs / n, url(n), REFS[n][-1]) for n in ("y.json", "mt.xml")]
    inputs.append(prior.item(iran, PAPER + " Supplementary Tables S1, S3 and S4",
                             "45441d27df10282a5b81ba2e4976f8b149a63099a383bba524c97dd330bfc8b4"))

    def local(file):
        name = str(file.relative_to(ROOT))
        inputs.append(prior.item(file, "adna-cross-site-kinship " + BASE, prior.sha(file), name))
        return table(file)

    people = {r["master_id"]: r for r in local(ROOT / "20_middle_east/outputs/people.tsv")}
    context, capture, combined = sheets(iran, (1, 3, 4))
    results = []
    for k in ("IRN02", "IRN31", "IRN85"):
        p = people[k]
        a, = [r for r in context if r.get("A") == k]
        b, = [r for r in combined if r.get("A") == k]
        c = [r for r in capture if r.get("A") == k]
        libs = {b["E"], *(r["E"] for r in c)}
        require(p["assessment"] == "PROVISIONAL_PASS" and p["mt"] == p["y"] == ".." and
                p["sex"] == b["Z"].upper()[0] and libs <= set(p["libraries"].split(",")) and
                a["B"] == "Iran" and all(r["Y"] == b["S"] for r in c), k)
        results.append(dict(person=p["genetic_id"], master_id=k, site=p["site"], date=p["date"],
                            sex=p["sex"], archive=p["assessment"], libraries=",".join(sorted(libs)),
                            mt=b["S"], Y=b["AB"], marker=b["AC"], source=PAPER,
                            tables="S1,S3,S4" if c else "S1,S4", status="review_only"))
    write(out / "iran.tsv", results)
    # Rebuild paths from both complete trees. Keep all Study 21 placements.
    old = local(prior.COV)
    extra = [r for r in local(ARM / "people.tsv") if r["group"] == "outside"]
    extra += local(MED / "additions.tsv")
    require(len(extra) == 74, "Expanded profiles")
    nodes = []
    for system, parent in parents(refs):
        labels = {r["label"] for r in old if r["system"] == system and r["state"] == "mapped"}
        require(labels <= parent.keys(), "Previous placement")
        labels.update(r[system.lower()] for r in extra if r[system.lower()] in parent)
        selected = {node for b in labels for node in path(parent, b)}
        for node in sorted(selected):
            nodes.append(dict(system=system, branch=node, parent=parent[node] or "",
                              depth=len(list(path(parent, node))) - 1))
    write(out / "trees.tsv", nodes)
    write(out / "inputs.tsv", inputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("iran", "refs", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    build(**vars(parser.parse_args()))
