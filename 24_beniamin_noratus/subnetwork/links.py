"""Extract the seven-person panel and search for routes without the disputed links."""

from itertools import combinations, product
from collections import defaultdict
import json
import sys

from cases import CASE, BASE, TRIOS, read, require, write, digest, roster


def jsonrows(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


def encode(rows):
    return "".join(
        json.dumps(r, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))
        + "\n"
        for r in rows
    ).encode("utf-8")


def projection(out):
    head, *rows = jsonrows(BASE / "panel.jsonl")
    keep = {r["id"] for r in rows if r["kind"] == "person" and r["master_id"] in CASE}
    require(len(keep) == 7, "Seven cases")
    chosen = [
        r
        for r in rows
        if (r["kind"] == "person" and r["id"] in keep)
        or (r["kind"] == "link" and {r["a"], r["b"]} <= keep)
    ]
    panel = [
        dict(
            head,
            name="Noratus and Beniamin, seven-person case study",
            protocol="study24-measured-subset-v1",
            baseline=digest(BASE / "panel.jsonl"),
        ),
        *chosen,
    ]
    (out / "case.jsonl").write_bytes(encode(panel))
    return panel


def search(out, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer
    from families import file_pins
    from cases import PRIOR

    require(list(file_pins(builder)) == read(PRIOR / "kinship_code.tsv"), "Toolkit code")
    people = roster()
    results = []
    for sample, path in [("regional", BASE / "panel.jsonl"), ("case", out / "case.jsonl")]:
        panel = Panel(jsonrows(path))
        require(panel.digest == digest(path), "Panel changed")
        for group, trio in TRIOS.items():
            if group == "uncle" and sample == "case":
                continue
            a, b, c = [people[p]["genetic_id"] for p in trio]
            layer = Layer(panel, hide=[(a, c)])
            candidates = list(layer.rank(between=(a, c)))
            (selected,) = [r for r in candidates if r["b"] == b]
            results.append(
                dict(
                    sample=sample,
                    case=group,
                    a=a,
                    b=b,
                    c=c,
                    people=len(panel.people),
                    candidates=len(candidates),
                    two_arms=sum(row["measured"] == 2 for row in candidates),
                    one_arm=sum(row["measured"] == 1 for row in candidates),
                    via_rank=selected["rank"],
                    ab=selected["ab"],
                    bc=selected["bc"],
                    next=selected["next"],
                )
            )
    write(out, "search", results)


def intersections(out):
    """Intersect earlier pair scans without admitting their segments into the panel."""
    segments = defaultdict(list)
    for r in read(BASE / "measurements/segments.tsv"):
        segments[r["a"], r["b"], r["mode"], r["chrom"]].append(r)
    rows = []
    for case, trio in TRIOS.items():
        keys = [tuple(sorted(k)) for k in combinations(trio, 2)]
        for mode in ("all", "tv"):
            for chrom in map(str, range(1, 23)):
                for group in product(*(segments[a, b, mode, chrom] for a, b in keys)):
                    start = max(float(r["start_cm"]) for r in group)
                    stop = min(float(r["end_cm"]) for r in group)
                    first = max(int(r["first_bp"]) for r in group)
                    last = min(int(r["last_bp"]) for r in group)
                    if stop <= start or last < first:
                        continue
                    rows.append(
                        dict(
                            case=case,
                            markers=mode,
                            chrom=chrom,
                            start=start,
                            end=stop,
                            cm=stop - start,
                            first_bp=first,
                            last_bp=last,
                            ab=group[0]["segment"],
                            ac=group[1]["segment"],
                            bc=group[2]["segment"],
                        )
                    )
    write(out, "overlaps", rows)
