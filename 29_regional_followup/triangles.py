"""Retain the entire set of 12 cM starts shared across the selected triangles."""
import argparse
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from review import OUT, inputs, old, regional, regional_screen, segment, stability, write
from review import load_panel, pack_npz
from directions import direction, RightSelection

TRIOS = {"lake_sevan": ("I14601","I14617","I14619"),
         "mediterranean": ("I3703","I6464","I6567")}


def run(archive, out):
    jobs = [j for j in old() if j[0] in TRIOS]
    raw, snp, _, checksum = inputs(archive, jobs)
    ranges = []
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        lib, priority, peers = segment.compile_hmm(tmp), stability.compile_priority(tmp), regional.compiler(tmp)
        for name, _, rows, holds, _ in jobs:
            write(tmp/"people.tsv", rows)
            npz = pack_npz(tmp/"packed.npz",rows,raw,checksum)
            panel = load_panel(tmp/"people.tsv",npz,snp)
            fit, data = regional_screen(panel, holds, peers)
            keys = {tuple(sorted((rows[i]["master_id"], rows[j]["master_id"]))):k
                    for k,(i,j) in enumerate(zip(data["i"],data["j"],strict=True))}
            for a,b in combinations(TRIOS[name],2):
                for arm,cls in (("left",stability.Selection),("right",RightSelection)):
                    stats,starts = direction(cls(lib, priority),panel,fit,data,keys[a,b])
                    for c,lo,end in starts:
                        ranges.append(dict(panel=name,a=a,b=b,arm=arm,peak=stats["votes"],
                                           peak_window=stats["window"],chrom=c,
                                           first_start=lo/100,last_start=(end-1)/100))
    write(out, ranges)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    run(args.archive,args.out)
