"""Reduce the saved likelihoods and coverage-matched simulations without genomic data."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from cohort import read, write, require

BASE = HERE.parent/"outputs"
TOL = .00001


def contrasts(src):
    models = {r["model"]:r for r in read(BASE/"models.tsv")}
    full,parts = defaultdict(dict),defaultdict(dict)
    for r in read(src/"joint.tsv"):
        full[r["setting"],r["markers"]][r["model"]] = float(r["log_ratio"])
    for r in read(src/"chromosomes.tsv"):
        parts[r["markers"],int(r["chrom"])][r["model"]] = float(r["log_ratio"])
    for (setting,markers),fits in full.items():
        require(fits.keys()==models.keys(), "Incomplete histories")
        for c in range(23 if setting == "primary" else 1):
            scores = {k:v-(parts[markers,c][k] if c else 0.) for k,v in fits.items()}
            best = max(scores.values())
            leaders = sorted(k for k,v in scores.items() if best-v <= TOL)

            def margin(key, label):
                inside = max(v for k,v in scores.items() if models[k][key] == label)
                outside = max(v for k,v in scores.items() if models[k][key] != label)
                return round(inside-outside,7)

            uncle = scores["paternal_uncle"]
            yield dict(setting=setting,markers=markers,omitted=c,best=",".join(leaders),
                       side_gap=margin("group","paternal"),second_degree_gap=margin("bc","2"),
                       uncle_minus_half=round(uncle-scores["paternal_half_brother"],7),
                       uncle_minus_grandfather=round(uncle-scores["paternal_grandfather"],7))


def compatibility(src):
    groups = defaultdict(dict)
    for r in read(src/"fits.tsv"):
        groups[r["arm"]][r["model"]] = r
    for arm,fits in groups.items():
        eligible = [k for k,r in fits.items() if int(r["compatible"])]
        yield dict(arm=arm,count=len(eligible),compatible=",".join(eligible) or "none",
                   grandfather=fits["direct_2"]["tail"],uncle=fits["full_2"]["tail"],
                   half_brother=fits["half_2"]["tail"],background=fits["background"]["tail"])


def build(src,out):
    out.mkdir(parents=True,exist_ok=True)
    write(out,"contrasts",contrasts(src))
    write(out,"compatibility",compatibility(src))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--src",type=Path,default=HERE/"outputs")
    cli.add_argument("--out",type=Path,required=True)
    build(**vars(cli.parse_args()))
