"""Validate the historical panel in the toolkit environment before testing inheritance."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from interval_review import ROOT, archive, audit, cli, local, read, setup, write

PRIOR = ROOT/"01_viking_age_pilot/outputs"


def prepare(args):
    pins, linked, held, _, sc, pg = setup(HERE, args)
    prev = HERE.parent/"outputs"
    hashes = {r["file"]: r["sha256"] for r in read(prev/"inputs.tsv")}
    for name in ["inputs", "identity", "orientation", "candidates", "validation"]:
        local(prev/(name+".tsv"), pins)
    for name in ["viking_roster", "cross_site_candidates", "k1_ancibd_tracts",
                 "c1_ena_provenance", "k1_ena_provenance", "c1_bam_qc", "k1_bam_qc"]:
        local(PRIOR/(name+".tsv"), pins, hashes[name+".tsv"])
    for name in ("family.py", "reads.py", "fetch.py", "search.py"):
        local(HERE.parent/name, pins)
    runs, sex = {}, {}
    for prefix in ("c1", "k1"):
        for r in read(PRIOR/(prefix+"_ena_provenance.tsv")):
            runs[r["sample_id"]] = r["run_accession"]
        for r in read(PRIOR/(prefix+"_bam_qc.tsv")):
            sex[r["sample_id"]] = r.get("sex", r.get("inferred_sex"))
    pedigree = read(prev/"identity.tsv")
    assert [r["person"] for r in pedigree] == ["VK20", "wes056", "mbv111", "mbv190", "mbv250"]
    assert [r["role"] for r in pedigree] == ["comparison", "daughter", "mother", "father", "son"]
    for r in pedigree:
        assert (runs[r["person"]], sex[r["person"]]) == (r["run"], r["sex"])
    assert len(set(runs.values())) == 5
    write(args.out/"roles.tsv", pedigree)
    viking = {r["genetic_id"]: r for r in read(PRIOR/"viking_roster.tsv")}
    planned = [r["genetic_id"] for r in read(prev/"candidates.tsv")]
    assert len(planned) == 72
    ids = planned+["wes056.SG"]
    assert len({viking[g]["master_id"] for g in ids}) == len(ids)
    assert not held.intersection(ids)
    roster = []
    for g in ids:
        role = ("target" if g == "VK20.SG" else "daughter" if g == "wes056.SG"
                else "excluded_link" if g in linked else "peer")
        keys = "genetic_id master_id sex locality country date_ce full_date data_type udg snps_1240k pub mt_haplo y_haplo"
        roster.append(dict(role=role, **{k: viking[g][k] for k in keys.split()}))
    write(args.out/"roster.tsv", roster)
    name = "viking_aadr_2m.npz"
    archive(args.genotypes, name, "Study 1 public AADR v66.p1 doi:10.7910/DVN/FFIDCW", pins, hashes[name])
    smap = sc.load_allelic_map(args.snp, exclude_regions=False)
    with np.load(args.genotypes, allow_pickle=False) as z:
        raw = sc.unpack_subset(z["packed_mat"], np.array([int(viking[g]["idx"]) for g in ids]), smap.idx)
    audit(pg, smap, ids, raw, args.out)
    write(args.out/"prepared.tsv", pins)


if __name__ == "__main__":
    prepare(cli("toolkit", "release", "genotypes", "snp"))
