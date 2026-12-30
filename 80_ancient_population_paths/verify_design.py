"""Recount possible triples from Atlas definitions alone. No observation scores."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRAPH = "d447b2b9338fa55b037248c49cf382784698de7a27bd3b0ac7bdef37413c3d1e"
STORE = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
GROUP = "hpat_a23560e85d63"
PARENT = "hpat_e7a7b55f1bc9"
# Early partition reported in the Atlas modularity study, not inferred from the paths.
EARLY_NINE = {4, 5, 6, 7, 9, 12, 14, 16, 18}
ENDPOINTS = ("hpat_ea2a85531a56", "hpat_f6be7255ca5a")
MIDDLES = ("hpat_0772317e2271", "hpat_feaae48bdd12")


def checked(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Wrong Atlas input: {path.name}")
    return data


def inventory(graph_path, store):
    graph = json.loads(checked(graph_path, GRAPH))
    manifest = json.loads(checked(store / "manifest.json", STORE))
    if graph["catalog_manifest_sha256"] != STORE:
        raise ValueError("Incompatible snapshots")
    source = next(x for x in manifest["files"] if x["file"] == "pattern_vertices.jsonl.gz")
    chrom = {}
    with gzip.GzipFile(fileobj=io.BytesIO(checked(store / source["file"], source["sha256"]))) as f:
        for record in map(json.loads, f):
            chrom[record["vertex_id"]] = record["chrom"]

    def chromosome(part):
        return chrom[part.split(":")[1]]

    def chromosomes(parts):
        return {chromosome(part) for part in parts}

    def display(parts):
        return ",".join(map(str, sorted(chromosomes(parts)))) or "."

    patterns = {k: frozenset(v) for k, v in graph["patterns"].items()}
    quartet = patterns[GROUP]
    parent = patterns[PARENT]
    nine = frozenset(p for p in parent if chromosome(p) in EARLY_NINE)
    if len(parent) != 16 or set(range(1, 23)) - chromosomes(parent) != {8, 13, 17, 19, 20, 21}:
        raise ValueError("Wrong chromosomes for the reserved ancestry measurement")
    if len(nine) != 9 or not quartet < nine or chromosomes(quartet) != {5, 6, 7, 12}:
        raise ValueError("Wrong four-member definition")
    a_state, c_state = (patterns[key] for key in ENDPOINTS)
    small, large = (patterns[key] for key in MIDDLES)
    if not (quartet < small < large and large & parent == nine
            and chromosomes((large - small) & a_state) == {1, 9}
            and chromosomes((large - small) & c_state) == {10, 16}
            and chromosomes((large - small) & nine) == {9, 16}):
        raise ValueError("The two proposed intermediate definitions differ from the design")
    triples, counts = [], []
    for scope in ("Global", "WestEurasia"):
        contexts = {f"prediction:{scope}"} | {
            f"{source}:{scope}_PoolM_Track{track}"
            for source in ("hierarchy", "evolution") for track in ("A", "B")}
        ids = sorted({t["pattern_id"] for t in graph["timelines"] if t["context"] in contexts})
        nodes = {k: patterns[k] for k in ids if len(patterns[k]) >= 4
                 and all(x.startswith(("lc:", "sld:")) for x in patterns[k])}
        if any(len(chromosomes(v)) != len(v) for v in nodes.values()):
            raise ValueError("Non-distinct chromosomes")
        neighbors = {k: [] for k in nodes}
        for a, b in itertools.combinations(nodes, 2):
            p, q = nodes[a], nodes[b]
            if p - q and q - p and 2 * len(p & q) >= max(len(p), len(q)):
                neighbors[a].append(b)
                neighbors[b].append(a)
        paths = []
        for b, adj in neighbors.items():
            for a, c in itertools.combinations(sorted(adj), 2):
                if nodes[a] & nodes[c]:
                    continue
                left, right = nodes[a] & nodes[b], nodes[c] & nodes[b]
                if left | right != nodes[b] or len(left) != len(right):
                    raise ValueError("Middle must partition into equal halves")
                common = chromosomes(nodes[a]) & chromosomes(nodes[c])
                paths.append((a, b, c, not common))
                triples.append((scope, a, b, c, display(nodes[a]), display(nodes[b]),
                                display(nodes[c]), display(left), display(right), len(common),
                                display(left & quartet), display(right & quartet)))
        if scope == "Global":
            primary = [(a, b, c) for a, b, c, ok in paths if ok]
            if {b for a, b, c in primary if (a, c) == ENDPOINTS} != set(MIDDLES):
                raise ValueError("Wrong candidates for the worked example")
            if any(not {5, 6} <= chromosomes(nodes[b] & quartet) for _, b, _ in primary):
                raise ValueError("Different common states")
            split = [(a, b, c) for a, b, c in primary if quartet <= nodes[b]]
            if len(split) != 10 or any(
                {display(nodes[a] & quartet), display(nodes[c] & quartet)} != {"5,6", "7,12"}
                for a, _, c in split
            ):
                raise ValueError("Different quartet overlap")
            used = set().union(*(chromosomes(nodes[k]) for row in split for k in row))
            if set(range(1, 23)) - used != {8, 17, 19, 20, 21, 22}:
                raise ValueError("Different chromosomes for the quartet replication")
        counts.append((scope, len(nodes), sum(map(len, neighbors.values())) // 2, len(paths),
                       len({(a, c) for a, b, c, _ in paths}), len({b for _, b, _, _ in paths}),
                       sum(ok for _, _, _, ok in paths)))
    return counts, triples


def render(header, rows):
    f = io.StringIO()
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    return f.getvalue().encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--create", action="store_true", help="Create new design tables without overwriting")
    args = parser.parse_args()
    counts, triples = inventory(args.graph, args.store)
    files = {
        "definition_counts.tsv": render("scope definitions links triples endpoint_pairs middles disjoint_chromosomes", counts),
        "definition_triples.tsv": render(
            "scope a b c chr_a chr_b chr_c shared_ab shared_bc common_endpoint_chromosomes quartet_ab quartet_bc",
            triples),
    }
    for name, data in files.items():
        path = ROOT / name
        if args.create:
            with path.open("xb") as f:
                f.write(data)
        elif path.read_bytes() != data:
            raise ValueError(f"Different inventory: {name}")
    print(files["definition_counts.tsv"].decode(), end="")


if __name__ == "__main__":
    main()
