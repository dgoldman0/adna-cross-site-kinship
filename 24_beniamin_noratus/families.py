"""Frozen comparisons and ancestry paths. A is the first person, C the second."""

from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
ARMENIA = HERE.parent / "14_south_caucasus" / "armenia"
sys.path.insert(0, str(ARMENIA))
from armenia import OUT as BASE, ROOT, BEN, TESTS, pair, read, require, digest, write  # noqa: E402, F401

T1 = {"I18468", "I18470", "I18481", "I19321"}
T19 = {"I18467", "I18486", "I19329"}
OLD = ("I18470", "I18481")
ANCHOR = {"I18470": "I19321", "I18467": "I19323"}
COMPLEX = ("I18467", "R11536")
SHARED_MT = ("I18470", "I19328")


def roster():
    return {p["master_id"]: p for p in read(BASE / "people.tsv")}


def controls():
    return {
        pair(r): r for r in read(BASE / "relationships.tsv") if r["group"] in ("outside", "sevan")
    }


def pairs():
    p = roster()
    nor = {k for k, v in p.items() if v["site"] == "Noratus" and v["group"] != "lower"}
    require(len(nor) == 19 and (T1 | T19) <= nor and len(controls()) == 12, "Roster")
    keys = {tuple(sorted(q)): "cross_site" for q in product(nor, BEN)}
    keys.update({q: "target" for q in TESTS})
    for site, ids in [("tomb1", T1), ("tomb19", T19)]:
        keys.update({q: site for q in combinations(sorted(ids), 2)})
    keys[SHARED_MT] = "mt_label"
    keys.update({q: "control" for q in controls()})
    require(len(keys) == 97 and all(x < y for x, y in keys), "Pair census")
    return dict(sorted(keys.items()))


def branch(parent, child, n, stem):
    path = [parent] + [stem + str(i) for i in range(1, n)] + [child]
    return tuple(zip(path, path[1:]))


def templates():
    # For full relatives the first children on the two branches
    # descend from the same couple. Half relatives share one ancestor.
    yield "background", 0, ()
    for d in range(1, 5):
        yield f"line{d}", d, branch("A", "C", d, "u")
        yield f"reverse{d}", d, branch("C", "A", d, "u")
        for kind, total, roots in (("full", d + 1, "XY"), ("half", d, "X")):
            for left in range(1, total):
                right = total - left
                edges = branch("X", "A", left, "l") + branch("X", "C", right, "r")
                if len(roots) == 2:
                    edges += tuple(("Y", c) for k, c in edges if k == "X")
                yield f"{kind}{left}_{right}", d, edges


def stress():
    # Parents U and V descend from the full siblings S and T.
    common = tuple(product("GH", "ST")) + (("S", "U"), ("T", "V"), ("U", "A"), ("V", "A"))
    yield "loop_unrelated", common
    yield "loop_grandchild", common + (("A", "W"), ("W", "C"))
    yield "loop_half_sibling", common + (("U", "C"),)
    yield "loop_parent_sibling", common + (("S", "C"), ("J", "C"), ("J", "U"))
    yield "loop_shared_ancestor", tuple(("C" if a == "G" else a, b) for a, b in common)
    yield "loop_great_uncle", common + (("G", "C"), ("H", "C"))
    yield "loop_cousin", common + (("G", "W"), ("H", "W"), ("W", "C"))


def model_table():
    for name, degree, edges in templates():
        yield dict(model=name, degree=degree, edges=",".join(x + ">" + y for x, y in edges) or "..")
    for name, edges in stress():
        yield dict(model=name, degree="..", edges=",".join(x + ">" + y for x, y in edges))


def exclusions(q, p, kind):
    omitted = set(q)
    if omitted & (T1 | {"R11675"}):
        omitted.update(T1)
    if kind == "omit_sites":
        omitted.update(k for k, r in p.items() if r["site"] in ("Noratus", "Beniamin"))
    return {p[k]["family"] for k in omitted}


def contrasts():
    for q, role in pairs().items():
        yield q, role, "primary"
        if role == "target":
            yield q, role, "omit_sites"
            yield q, role, "sparse"


def file_pins(builder):
    for r in read(BASE / "dependencies.tsv"):
        path = (ROOT if r["source"] == "study" else builder) / r["path"]
        require(digest(path) == r["sha256"], r["path"])
    for f in sorted((builder / "genetic_kinship").glob("*")):
        if f.suffix in (".py", ".cpp"):
            yield dict(path="genetic_kinship/" + f.name, sha256=digest(f))
