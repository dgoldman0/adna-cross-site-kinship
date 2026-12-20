"""Prepare the public Pacific rectangles for the network toolkit's group command."""
from argparse import ArgumentParser
from pathlib import Path

from study import PAC, HERE, ROOT, read, require, digest, cohort


def prepare(out):
    from genetic_network.model import Panel
    from genetic_network.workflow import export
    for r in read(HERE/"outputs/inputs.tsv"):
        if r["input_id"].startswith("02_pacific/"):
            require(digest(ROOT/r["input_id"])==r["sha256"],r["input_id"])
    panel = Panel.read(PAC/"panel.jsonl")
    people,scores,_,_ = cohort(panel)
    values = [dict(release=panel.digest,a=x,b=y,mode=mode,value=v)
              for mode,block in scores.items() for (x,y),v in block.items()]
    cov = [dict(release=panel.digest,person=x,family=r["family"],stratum=r["island"],
                markers=r["markers"]) for x,r in people.items()]
    export({"measurements":(values,None),"covariates":(cov,None)},out)


if __name__=="__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,required=True)
    prepare(cli.parse_args().out)
