"""Score three historical samples from a prepared public single-allele assay."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from .inference import Observations, scores
from .model import engine
from .review import review


def load(path,panel,ids):
    with np.load(path,allow_pickle=False) as src:
        if (src["release"].item()!=panel.digest or src["people"].tolist()!=list(ids) or
                src["assays"].tolist()!=[panel.people[x]["assay"] for x in ids]):
            raise ValueError("Observation release, people or assays do not match the panel")
        obs = Observations(*(src[name] for name in ("chrom","cm","ones","zeros","calls","tv")))
    obs.validate()
    return obs


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("panel",type=Path)
    cli.add_argument("--builder",required=True,type=Path)
    cli.add_argument("--trio",required=True,nargs=3,metavar=("A","B","C"))
    cli.add_argument("--evidence",type=Path)
    cli.add_argument("--observations",required=True,type=Path)
    cli.add_argument("--out",type=Path,required=True)
    args = cli.parse_args()
    sys.path.insert(0,str(args.builder.resolve()))
    from genetic_network.model import Panel, decode
    from genetic_network.pedigrees.search import report
    from genetic_network.pedigrees.families import families
    from genetic_network.workflow import export
    if args.out.exists():
        cli.error("Use a fresh output directory")
    panel = Panel.read(args.panel)
    records = [decode(line) for line in args.evidence.read_text().splitlines()] if args.evidence else []
    tables = report(panel,trio=args.trio,records=records,hide=[args.trio[::2]])
    obs = load(args.observations,panel,args.trio)
    with TemporaryDirectory() as tmp:
        rows = list(scores(engine(tmp),obs,families()))
    checks = list(review(rows,tables["models"][0]))
    tables["summary"][0][0].update(observations_sha256=sha256(args.observations.read_bytes()).hexdigest(),
                                   joint_status=checks[-1]["status"])
    tables["scores"] = (rows,None)
    tables["assessment"] = (checks,None)
    export(tables,args.out)
    print(checks[-1]["status"],"review only")


if __name__=="__main__":
    main()
