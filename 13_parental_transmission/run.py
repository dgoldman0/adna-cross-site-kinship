"""Run all registered comparisons using the public Study 1 archive."""
import argparse
from collections import defaultdict
from hashlib import file_digest, sha256
from pathlib import Path
import platform

import h5py
import numpy as np
import pysam

from family import Grid, PEOPLE, compare_reads, rows, save, test_infer, withhold
from fetch import RANGES, path
from reads import require
from search import Panel, check, previous, score

VIKING = "c4d24191c41cb7f6b2ede3645ef0b02827386262f603be3f1bba876a65c28612"
SNP = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
PRIOR = """inputs viking_roster k1_bam_qc k1_ena_provenance c1_bam_qc c1_ena_provenance
k1_mbv190_chr1_and_clean_qc cross_site_candidates k1_trio_phasing_by_segment c1_ibd_tracts
k1_ancibd_tracts k1_anchor_comparison_summary k1_raw_bam_anchor_verification""".split()
SCRIPTS = """stage1_extract_viking_aadr stage3_cluster1_bam_validation
stage3_kindred1_mendelian_validation stage3_postprocess_and_redteam_verification
stage3_review_revisions""".split()


def manifest(opts, tables):
    def add(f, source, expected=None):
        with f.open("rb") as inp:
            sha = file_digest(inp, "sha256").hexdigest()
        require(expected is None or expected == sha, f.name)
        tables["inputs"].append(dict(file=f.name, source=source,
                                     bytes=f.stat().st_size, sha256=sha))
    for name in PRIOR:
        add(opts.prior/"outputs"/(name+".tsv"), "Study 1 public archive")
    for entry in rows(opts.prior/"outputs"/"inputs.tsv"):
        tables["inputs"].append(dict(file=entry["input_id"], source="Study 1 upstream record",
                                     bytes=entry["size_bytes"], sha256=entry["sha256"]))
    for name in SCRIPTS:
        add(opts.prior/(name+".py"), "Study 1 provenance")
    add(opts.genotypes, "Study 1 public Viking subset of AADR v66.p1", VIKING)
    add(opts.markers, "AADR v66.p1 2M public SNP manifest", SNP)
    for ch in range(1, 23):
        add(opts.archive/f"full111_ch{ch}.h5", "ERR4059487 ERR10643317 ERR16680370")
    for ch in (14, 22):
        add(opts.archive/f"anc5_ch{ch}.h5", "ERR4059487 ERR10643317 ERR16680370 ERR16680394 ERR16680404")
    for a, b in RANGES:
        add(path(opts.ranges, a, b), f"ERR16680394 BAM bytes [{a},{b})")
    # Fingerprint the arrays themselves, independently of ZIP metadata.
    with np.load(opts.counts) as data:
        for name in sorted(data.files):
            arr = data[name]
            tables["inputs"].append(dict(file="counts."+name, source="ERR16680394 derived "+arr.dtype.str,
                                         bytes=arr.nbytes, sha256=sha256(arr.tobytes()).hexdigest()))
    tables["versions"].append(dict(python=platform.python_version(), numpy=np.__version__,
                                   h5py=h5py.__version__, pysam=pysam.__version__))


def identities(prior, tables):
    runs, sex = {}, {}
    for prefix in ("c1", "k1"):
        for r in rows(prior/(prefix+"_ena_provenance.tsv")):
            runs[r["sample_id"]] = r["run_accession"]
        for r in rows(prior/(prefix+"_bam_qc.tsv")):
            sex[r["sample_id"]] = r.get("sex", r.get("inferred_sex"))
    roles = ("comparison", "daughter", "mother", "father", "son")
    expected = ("ERR4059487", "ERR10643317", "ERR16680370", "ERR16680394", "ERR16680404")
    for i, person in enumerate(PEOPLE):
        require(runs[person] == expected[i] and sex[person] == "MFFMM"[i], person)
        tables["identity"].append(dict(person=person, role=roles[i], sex=sex[person],
                                       run=runs[person], autosomes="1-22" if i < 3 else "14,22"))


def run(opts):
    test_infer()
    tables = defaultdict(list)
    prior = opts.prior/"outputs"
    identities(prior, tables)
    manifest(opts, tables)
    print("Public inputs identified")
    panel = Panel(opts.genotypes, opts.markers, prior, tables)
    print("Candidate roster", len(panel.ids))
    tracts = defaultdict(list)
    for r in rows(prior/"c1_ibd_tracts.tsv"):
        if r["engine"] == "ancIBD_v0.8":
            tracts[int(r["chrom"])].append((int(r["start_bp"]), int(r["end_bp"]), float(r["len_cm"])))
    background = dict(all=[0, 0], tv=[0, 0])
    for ch in range(1, 23):
        g = Grid(opts.archive/f"full111_ch{ch}.h5")
        if ch in (14, 22):
            five = Grid(opts.archive/f"anc5_ch{ch}.h5", five=True)
            g.match(five)
            withhold(ch, five, tables)
        if ch == 1:
            compare_reads(g, opts.counts, rows(prior/"k1_mbv190_chr1_and_clean_qc.tsv"), tables)
        previous(ch, g, tracts[ch], tables, background)
        score(ch, g, panel, tracts[ch], tables)
    check(tables, prior, background)
    print(tables["budget"])
    opts.out.mkdir(parents=True, exist_ok=True)
    for name, records in sorted(tables.items()):
        save(opts.out, name, records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("prior", "genotypes", "markers", "archive", "ranges", "counts", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    run(parser.parse_args())
