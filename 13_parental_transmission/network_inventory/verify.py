"""Rebuild the child combinations and reconcile every archived overlap."""
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify_intervals import check_files, nums, read


def verify(out):
    check_files(HERE, out)
    counts, = read(out/"counts.tsv")
    assert nums(counts, "main evidence people links modern_entries") == (43, 12, 13955, 7591, 1918)
    d,u,one,two = nums(counts, "directed undirected one_parent two_parents")
    assert (d+u, d, d-two*2, one, two) == (878, 670, 358, 358, 156)
    families = read(out/"families.tsv")
    assert len(families) == len({(r["parent1"],r["parent2"]) for r in families})
    expected, unique, multi = {}, set(), 0
    for row in families:
        pair = (row["parent1"], row["parent2"])
        kids = row["children"].split(",")
        multi += len(kids)>1
        assert len(kids) == int(row["children_count"]) and not unique.intersection(kids)
        unique.update(kids)
        calls = row["direct_by_member"].split(";")
        assert len(calls)==len(kids)+2
        for i,j in combinations(range(len(kids)),2):
            key = pair+(kids[i],kids[j])
            assert len(set(key))==4
            data = calls[:2]+[calls[i+2],calls[j+2]]
            expected[key] = (4-data.count("unknown")-data.count("none"), data.count("unknown"))
    assert len(unique)==two
    assert nums(counts, "families multiple quartets")== (len(families),multi,len(expected))==(95,37,95)
    assert Counter(expected.values()) == {(4,0):1,(0,0):86,(0,4):8}
    assert [k for k,v in expected.items() if v[0]==4]==[("I3388.SG","I3950.SG","I3949.SG","I6714.SG")]
    assert int(counts["direct_quartets"])==1

    def family(r):
        return tuple(r[k] for k in ("parent1","parent2","child1","child2"))

    intersections = read(out/"intersections.tsv")
    assert len(intersections)==int(counts["overlaps"])==35
    groups = defaultdict(list)
    outside = set()
    for r in intersections:
        key = family(r)
        assert key in expected and r["outside"] not in key
        assert r["member_a"] in key and r["member_b"] in key and r["member_a"]!=r["member_b"]
        assert r["kind"]=="link" and r["source_a"]!=r["source_b"] and r["map_id"]
        assert int(r["start_bp"])<=int(r["end_bp"]) and 1<=int(r["chrom"])<=22
        assert Decimal(r["end_cm"])-Decimal(r["start_cm"])==Decimal(r["length_cm"])>=4
        assert r["any_hold"]=="0" and r["family_component"] in ("0","1")
        groups[key].append(r)
        if r["family_component"]=="0":
            evidence = "screen_segment" if r["outside"]=="NDW088" else "recorded"
            assert r["evidence_a"]==r["evidence_b"]==evidence
            outside.add((r["outside"],r["source_a"],r["source_b"],r["start_bp"],r["end_bp"]))
    assert sum(int(r["family_component"]) for r in intersections)==28
    assert len(groups)==25 and len({key[:2] for key in groups})==15
    assert len(outside)==5 and {x[0] for x in outside}=={
        "MGS457.AG","MGS017.AG","MGS128.AG","NDW088","RKF131.AG"}
    rows = read(out/"quartets.tsv")
    assert len(rows)==len(expected) and set(map(family,rows))==set(expected)
    for r in rows:
        key = family(r)
        assert nums(r,"n_diploid unknown")==expected[key] and r["any_hold"]=="0"
        hits = groups.get(key, [])
        assert nums(r,"historical modern_pairs intersections")==(
            len({x["outside"] for x in hits}),0,len(hits))
    print("Verified 95 combinations in 37 families, 35 overlaps and five distinct outside comparisons.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"outputs")
