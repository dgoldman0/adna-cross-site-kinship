"""Public case roster, dated source records and bounded outbred family trees."""

from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
sys.path.insert(0, str(HERE.parent))
from families import BASE, OUT as PRIOR, read, require, write, roster, digest, templates, branch  # noqa: E402, F401

TRIOS = {
    "tomb19": ("I18467", "I19323", "R11536"),
    "tomb1": ("I18470", "I19321", "R11675"),
    "tomb1_extra": ("I18470", "I18481", "R11675"),
    "uncle": ("I14065", "I14619", "I14617"),
    "other19": ("I18467", "I19323", "R11675"),
    "other1": ("I18470", "I19321", "R11536"),
}
PRIMARY = ("tomb19", "tomb1")
CASE = set().union(*(set(TRIOS[k]) for k in (*PRIMARY, "tomb1_extra")))
TOL = 1e-5
NAMES = "ABC"
PAIRS = ("AB", "BC", "AC")


def attach(edges, left, right, prefix):
    def rename(person):
        return {"A": left, "C": right}.get(person, prefix + person)

    return tuple((rename(p), rename(c)) for p, c in edges)


def shared(root, children, couple):
    edges = sum((branch(root, k, n, "p" + k) for k, n in children), ())
    if couple:
        edges += tuple(("V", c) for p, c in edges if p == root)
    return edges


def possible():
    choices = list(templates())[1:]
    for x, y in PAIRS:
        for _, _, edges in choices:
            yield "one_pair", attach(edges, x, y, "i")
    # Independent arms on the two sides of a single person, or continuing a line.
    for x, y, z in ("ABC", "BAC", "CAB"):
        for (_, _, e1), (_, _, e2) in product(choices, repeat=2):
            yield "pivot", attach(e1, x, y, "i") + attach(e2, x, z, "j")
    # An unobserved ancestor of two people connects the third through one branch.
    for x, y, z in ("ABC", "ACB", "BCA"):
        for full in (False, True):
            for m, n in product(range(1, 5), repeat=2):
                if m + n - int(full) > 4:
                    continue
                pair = shared("U", ((x, m), (y, n)), full)
                for _, _, e in choices:
                    yield "fork", pair + attach(e, "U", z, "k")
    for full in (False, True):
        for lengths in product(range(1, 5), repeat=3):
            if max(a + b - int(full) for a, b in combinations(lengths, 2)) <= 4:
                yield "three_lines", shared("U", zip(NAMES, lengths), full)


def parents(edges):
    tree = {p: [] for p in NAMES}
    for p, c in edges:
        tree.setdefault(p, [])
        tree.setdefault(c, []).append(p)
    if any(len(v) > 2 or len(v) != len(set(v)) for v in tree.values()):
        return None
    ordered = {}
    while tree:
        ready = sorted(k for k, pp in tree.items() if all(p in ordered for p in pp))
        if not ready:
            return None
        for k in ready:
            ordered[k] = tuple(tree.pop(k))
    return ordered


def describe(edges):
    tree = parents(edges)
    if tree is None:
        return None
    kids = {x: tuple(k for k, v in tree.items() if x in v) for x in tree}
    bits = sum(1 for p, c in edges if tree[p] or len(kids[p]) > 1)
    if bits > 8:
        return None
    ancestors = {}
    for child, pp in tree.items():
        if len(pp) == 2 and ancestors[pp[0]] & ancestors[pp[1]]:
            return None
        ancestors[child] = {child}.union(*(ancestors[k] for k in pp))
    # Canonical signature for these simple branches. Over-retaining equivalent
    # orientations affects only the size of the catalogue, never the maxima.
    desc = {}
    for k in reversed(list(tree)):
        desc[k] = (
            (k if k in NAMES else "_") + "(" + ",".join(sorted(desc[c] for c in kids[k])) + ")"
        )
    key = tuple(sorted((desc[k], tuple(sorted(desc[p] for p in pp))) for k, pp in tree.items()))
    return key, bits, bool(set.intersection(*(ancestors[x] for x in NAMES)))


def catalogue():
    from genetic_network.pedigrees.families import Family, families

    seen = set()
    original = [("discovery", f.edges) for f in families()]
    result = []
    for kind, edges in original + list(possible()):
        details = describe(edges)
        if details is None:
            require(kind != "discovery", "Invalid standard template")
            continue
        key, bits, common = details
        if key in seen:
            continue
        seen.add(key)
        f = Family(f"F{len(seen):04}", edges)
        ab, bc, ac = f.degrees()
        result.append(
            (
                f,
                dict(
                    model=f.name,
                    kind=kind,
                    ab=ab,
                    bc=bc,
                    ac=ac,
                    common=int(common),
                    bits=bits,
                    edges=",".join(a + ">" + b for a, b in edges) or "..",
                ),
            )
        )
    return result


def edges(r):
    return tuple(tuple(x.split(">")) for x in r["edges"].split(",") if x != "..")
