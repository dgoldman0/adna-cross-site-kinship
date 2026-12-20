"""Digest the computation sources and compact outputs on the measurement host."""
import argparse
from pathlib import Path

from summary import HERE, BASE, read, write, require
from cohort import ROOT, digest

MEASURES = ("inputs quality recounts identity scans segments reductions pair_reductions joint "
            "chromosomes calendar local transmission banks fits confusion controls matched").split()
EXTRA = ("pedigree pedigree_checks pedigree_scan saipan saipan_regions saipan_selection "
         "saipan_stats saipan_download epi_reads epi_case epi_alignments epi_download toolkit").split()


def sources(builder,folder):
    seen = set()

    def pin(role,relative,base):
        key = role,str(relative)
        require(key not in seen, "Repeated source")
        seen.add(key)
        return dict(role=role,path=str(relative),sha256=digest(base/relative))

    for r in read(BASE/"provenance.tsv"):
        base = builder if r["role"] == "discovery" else ROOT
        row = pin("builder" if r["role"] == "discovery" else "research",r["path"],base)
        require(r["sha256"] == row["sha256"], "Prior dependency changed "+row["path"])
        yield row
    yield pin("builder","genetic_network/chronology.py",builder)
    for path in [ROOT/"03_adaptive_kinship/read_stats.py", ROOT/"02_pacific/adaptive/epi_counts.cpp",
                 *(ROOT/"02_pacific/adaptive"/(name+".py") for name in EXTRA),
                 BASE/"source_review.tsv",BASE/"identity.tsv",BASE/"provenance.tsv",
                 HERE/"runs.tsv",HERE/"DESIGN.md",
                 *(HERE/(k+".py") for k in ("preprocess","assess","diploid","dates","pair_check",
                                           "selftest","provenance","summary"))]:
        yield pin("research",path.relative_to(ROOT),ROOT)
    require({p.stem for p in folder.glob("*.tsv")} == set(MEASURES),"Unexpected result files")
    for name in MEASURES:
        yield pin("result",name+".tsv",folder)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    args = cli.parse_args()
    write(args.out,"provenance",sources(args.builder.resolve(),args.out))
