"""Compute-host scoring for both dated comparisons with the same chromosome mask."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from design import DEST, FITS, fit, inputs, read, require, roster, targets
from cohort_east import ANNO, IND, SNP, GENO, check, digest
from score import (Archive, PILOT_FILE, PILOT_HASH, identity, log, pack, screen, stream_aadr)


def run(archive, out, workers, reverse):
    require(__debug__ and digest(PILOT_FILE)==PILOT_HASH,"Pilot mismatch")
    require(read(DEST/"inputs.tsv")==inputs(),"Changed public sources")
    for r in inputs()[:4]:
        check(archive/r["input_id"],r)
    people=roster()
    plan=read(DEST/"plan.tsv")
    require(list(people.values())==read(DEST/"people.tsv") and plan==
            [{k:str(v) for k,v in r.items()} for r in targets(people)],"Changed roster or plan")
    with (archive/IND).open() as f:
        ids=[line.split()[0] for line in f]
    indexes=[dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people.values()]
    require(all(ids[r["source_row"]]==r["genetic_id"] for r in indexes),"Source index")
    snp=archive/SNP
    with snp.open() as f:
        m=sum(1 for line in f)
    out.mkdir(parents=True,exist_ok=False)
    raw=stream_aadr(archive/GENO,len(ids),m,indexes)
    log("Rechecked the public archive and extracted",len(people),"assays")
    with TemporaryDirectory(dir=out.parent) as temp:
        tmp=Path(temp)
        source=Archive.__new__(Archive)
        labels={r["genetic_id"]:k for k,r in people.items()}
        source.decode(pack(tmp,people,raw,snp),snp,people,{"study":list(people)},labels,501)
        held=identity(source,people,out,expected_alerts={("IRN23","IRN25")})
        log("Identity holds", sorted(held))
        del source
        for name in FITS:
            subset, pairs=fit(people,plan,name)
            screen(name,subset,pairs,held,raw,snp,tmp,out,workers,reverse,omit18=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for flag in ("archive","out"):
        cli.add_argument("--"+flag,type=Path,required=True)
    cli.add_argument("--workers",type=int,choices=range(1,13),default=12)
    cli.add_argument("--reverse",action="store_true")
    run(**vars(cli.parse_args()))
