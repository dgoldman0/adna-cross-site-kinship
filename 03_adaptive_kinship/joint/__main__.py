"""Compare a trio on all markers and transversions selected before spacing."""
import argparse
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from .markers import FIELDS, trio_scores
from .model import engine
from .review import review


def load(path,panel,ids):
    with np.load(path,allow_pickle=False) as src:
        if (src["release"].item()!=panel.digest or src["people"].tolist()!=list(ids) or
                src["assays"].tolist()!=[panel.people[x]["assay"] for x in ids]):
            raise ValueError("Observation release, people or assays do not match the panel")
        data = {name:src[name] for name in FIELDS}
        if "bp" in src:
            data["bp"] = src["bp"]
        stage = src["marker_stage"].item() if "marker_stage" in src else None
    if data["calls"].ndim != 2 or data["calls"].shape[1] != len(ids):
        raise ValueError("Expected one column of calls per listed person")
    if stage is None:
        print("Unmarked input. Spacing uses the supplied rows only. Rebuild previously "
              "spaced observations to recover omitted transversions.",file=sys.stderr)
        stage = "unspecified"
    elif stage != "unspaced":
        raise ValueError("Supply unspaced observations or use joint.legacy for an earlier trio")
    return data,stage


def path_start(panel, records, ids, trio):
    from genetic_network.pedigrees.search import Layer
    if not 4 <= len(ids) <= 6 or len(set(ids)) != len(ids):
        raise ValueError("Supply a path of four to six distinct people")
    start = ids.index(trio[0]) if trio[0] in ids else -1
    if start < 0 or ids[start:start+3] != trio:
        raise ValueError("The trio must be consecutive and in path order")
    layer = Layer(panel, records, hide=[trio[::2]])
    for a, b in combinations(ids, 2):
        if layer.held(layer.check(a, b)):
            raise ValueError("Identity hold on path")
    for a, b in zip(ids, ids[1:]):
        if layer.evidence.get(layer.check(a, b), {}).get("evidence") != "parent_child":
            raise ValueError(f"Expected a reviewed parent_child link between {a} and {b}")
    return start


def main():
    cli = argparse.ArgumentParser(prog="python3 -m joint", description=__doc__)
    cli.add_argument("panel",type=Path)
    cli.add_argument("--builder",required=True,type=Path)
    cli.add_argument("--trio",required=True,nargs=3,metavar=("A","B","C"))
    cli.add_argument("--path",nargs="+",metavar="PERSON",
                     help="Also compare nested views of a reviewed 4-6 person parent-child path")
    cli.add_argument("--evidence",type=Path)
    cli.add_argument("--observations",required=True,type=Path,
                     help="Unspaced single-allele NPZ in path order, or trio order without --path")
    cli.add_argument("--out",type=Path,required=True)
    args = cli.parse_args()
    sys.path.insert(0,str(args.builder.resolve()))
    from genetic_network.model import Panel, decode, encode
    from genetic_network.pedigrees.search import report
    from genetic_network.pedigrees.families import families
    from genetic_network.workflow import export
    if args.out.exists():
        cli.error("Use a fresh output directory")
    panel = Panel.read(args.panel)
    records = [decode(line) for line in args.evidence.read_text().splitlines()] if args.evidence else []
    tables = report(panel,trio=args.trio,records=records,hide=[args.trio[::2]])
    ids = args.path or args.trio
    start = path_start(panel,records,ids,args.trio) if args.path else 0
    data,stage = load(args.observations,panel,ids)
    trio = dict(data,calls=data["calls"][:,start:start+3])
    with TemporaryDirectory() as tmp:
        rows,selection = trio_scores(engine(tmp),trio,families())
        if args.path:
            # Only the path diagnostic needs the larger Study 18 recursion.
            sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"18_joint_families"/"extension"))
            from diagnostic import path_tables
            tables.update(path_tables(Path(tmp),data,start))
            tables["summary"][0][0].update(path=encode(ids), path_status="review_only",
                                            path_model="simple_parent_child", path_directions="hidden")
    checks = list(review(rows,tables["models"][0]))
    tables["summary"][0][0].update(observations_sha256=sha256(args.observations.read_bytes()).hexdigest(),
                                   marker_stage=stage, **selection, joint_status=checks[-1]["status"])
    tables["scores"] = (rows,None)
    tables["assessment"] = (checks,None)
    export(tables,args.out)
    print(checks[-1]["status"],"review only")


if __name__=="__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit(str(exc))
