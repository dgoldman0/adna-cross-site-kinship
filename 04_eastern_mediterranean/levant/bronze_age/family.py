"""Prespecified inheritance models at Baq'ah, Family 6 in Table S1."""
from roster import TRIO, write, require

A, B, C = TRIO


def histories():
    def parents(x, y, *children):
        return tuple((p, child) for p in (x, y) if p for child in children)
    full = parents("P", "Q", A, B)
    half = parents("P", None, A, B)
    yield "unrelated", ()
    yield "siblings_only", full
    yield "three_siblings", full + parents("P", "Q", C)
    yield "half_sibling", full + parents("P", None, C)
    yield "uncle", full + parents("G", "H", "P", C)
    yield "nephew", full + parents("P", "Q", "S") + (("S", C),)
    yield "first_cousin", full + parents("G", "H", "P", "U") + (("U", C),)
    yield "grandfather", full + ((C, "P"),)
    yield "half_uncle", full + parents("G", None, "P", C)
    yield "half_nephew", full + (("P", "S"), ("S", C))
    yield "half_AB_only", half
    yield "half_AB_shared_uncle", half + parents("G", "H", "P", C)
    yield "half_AB_B_uncle", half + (("Q", B),) + parents("G", "H", "Q", C)
    yield "half_AB_B_cousin", half + (("Q", B), ("U", C)) + parents("G", "H", "Q", "U")


def fit(archive, out):
    import numpy as np
    from genetic_kinship.experimental import Comparison, Pedigree
    comparison = Comparison(TRIO, [Pedigree(name, edges) for name, edges in histories()])
    family = archive.people[A]["family"]
    require(all(archive.people[k]["family"] == family for k in TRIO), "Trio membership")
    omit = archive.data[archive.refs[family]]
    mask = archive.chrom != 18
    data = {name: getattr(archive, name)[mask] for name in ("chrom", "cm", "bp", "tv")}
    data.update(people=TRIO, marker_stage="unspaced", ones=(archive.ones - (omit == 1))[mask],
                zeros=(archive.zeros - (omit == 0))[mask],
                calls=np.column_stack([archive.data[k][mask] for k in TRIO]))
    results, audit = comparison.fit(data)
    write(out, "maps", [dict(states=comparison.states, references=len(archive.refs)-1, **audit)])
    rows = []
    for mode, result in results.items():
        require(result.status == "review_only" and len(result.chromosomes) == 21, "Insufficient trio data")
        for name, contributions in result.contributions.items():
            for c in result.chromosomes:
                rows.append(dict(markers=mode, model=name, chrom=c, log_ratio=contributions[c-1]))
    write(out, "likelihood", rows)
