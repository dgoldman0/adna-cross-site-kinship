"""Record input and intermediate provenance, then collect sample-level checks."""
import argparse
import importlib.metadata as metadata
import json
import os
from pathlib import Path

import pysam

from phase2_common import AADR, CTRL, HAP, JAR, OUT, PANEL, PREV, RUNS, TOOLS, WORK, read, sha, write


def references():
    """Fingerprint the exact 22 reference panels, chunk definitions and binary shards."""
    assets = []
    for c in range(1, 23):
        chunks = PANEL / f"glimpse2_chunks/chunks_chr{c}.txt"
        assets.extend([(HAP / f"chr{c}.hdf5", "hapROH_1000G"),
                       (PANEL / f"gmaps/chr{c}.b37.gmap.gz", "GRCh37_map"),
                       (chunks, "GLIMPSE2_chunks"),
                       (CTRL / f"ancibd_h5/ch{c}.h5", "Study52_template")])
        for row in chunks.read_text().splitlines():
            region = row.split("\t")[2].replace(":", "_").replace("-", "_")
            assets.append((PANEL / f"glimpse2_ref/chr{c}/1000G_chr{c}_{region}.bin", "GLIMPSE2_binary"))
    assets.extend([(CTRL / "checkpoints/I11095.npz", "Study52_control"),
                   (Path(os.environ["REF"]) / "refs/hs37d5/hs37d5.fa", "GRCh37"),
                   (JAR, "Beagle"),
                   (PREV / "stage2_ancient_bam_and_ibd.py", "Study52"),
                   (PREV / "stage2_phase_moderns.py", "Study52")])
    for program in ("glimpse2/GLIMPSE2_phase_native", "glimpse2/GLIMPSE2_phase_avx512",
                    "glimpse2/GLIMPSE2_ligate_static", "mamba_bio/bin/samtools",
                    "mamba_sra/bin/sam-dump", "mamba_bio/bin/bcftools", "mamba_bio/bin/aria2c"):
        assets.append((TOOLS / program, "binary"))
    rows = [dict(group=k, filename=p.name, size_bytes=p.stat().st_size, sha256=sha(p)) for p, k in assets]
    assert len({r["filename"] for r in rows}) == len(rows)
    print("Reference assets", len(rows), sum(r["size_bytes"] for r in rows))
    write(OUT / "p2_references.tsv", rows)
    write(OUT / "p2_versions.tsv", [dict(package=name, version=metadata.version(name))
                                    for name in ("numpy", "ancIBD", "pysam", "h5py", "cyvcf2")])


def read_report(sid, anno):
    r = read(WORK / f"reports/{sid}.tsv")[0]
    r.pop("site")
    r.pop("era")
    r["study52_depth_proxy"] = r.pop("inferred_sex")
    a = anno[r["genetic_id"]]
    assert a[2] == sid and a[30] == r["sex"]
    r.update(archive_project=a[8], date_basis=a[9], date=a[12].strip('"'), data_type=a[21])
    # Capture probes can favor autosomes over X. Give actual counts for checking
    # the crude chromosome depth proxy separately from the archived annotation.
    with pysam.AlignmentFile(WORK / f"filtered/{sid}.mq30.bam", "rb") as f:
        mapped = {s.contig.removeprefix("chr"): s.mapped for s in f.get_index_statistics()}
    r["reads_x"] = mapped["X"]
    r["reads_y"] = mapped["Y"] if sid != "EPS001" else "NA"
    return r


def collect():
    samples = [r["sample"] for r in RUNS]
    rows = read(OUT / "inputs.tsv")
    inputs = {r["input_id"]: r for r in rows}

    def add(name, source, digest, notes):
        if name in inputs:
            assert inputs[name]["sha256"] == digest, name
        inputs[name] = dict(input_id=name, source=source, sha256=digest, notes=notes)

    for r in read(WORK / "source.tsv"):
        if r["file"] == JAR.name:
            add(JAR.name, "Beagle 5.5", r["sha256"], "Two modern phase estimates")
        else:
            add(r["file"], rows[0]["source"], r["sha256"], "Public TGENO archive")
    add("p2_references.tsv", "1000 Genomes Phase 3 GRCh37 and Study 52",
        sha(OUT / "p2_references.tsv"), "Per-file hashes of all reference files and executables")
    add("I11095.npz", "Study 52 Tell el-Hesi", sha(CTRL / "checkpoints/I11095.npz"),
        "Ancient chromosome 13 control and genome-wide check")
    for rec, src in zip(RUNS, read(OUT / "p2_sources.tsv"), strict=True):
        assert all(src[key] == v for key, v in rec.items())
        local = json.loads((WORK / ("source/" + rec["sample"] + ".json")).read_text())
        assert local == dict(src, bam_bytes=int(src["bam_bytes"]))
        name = src["run"] + (".bam" if src["run"].startswith("HRR") else ".sra")
        assert sha(WORK / "source" / name) == src["sha256"]
        add(name, rec["study"] + " doi:" + rec["doi"], src["sha256"], rec["genetic_id"])
    write(OUT / "inputs.tsv", list(inputs.values()))
    with (AADR / "v66.p1_1240K.aadr.PUB.anno").open(errors="replace") as f:
        anno = {a[0]: a for a in (line.rstrip("\n").split("\t") for line in f)
                if a[0] in {r["genetic_id"] for r in RUNS}}
    write(OUT / "p2_reads.tsv", [read_report(sid, anno) for sid in samples])
    write(OUT / "p2_identity.tsv", [r for sid in samples for r in read(WORK / f"identity/{sid}.tsv")])
    write(OUT / "p2_imputation.tsv", [read(WORK / f"reports/{sid}_gp.tsv")[0] for sid in samples[:2]])
    cache = [p for kind in ("counts", "checkpoints", "modern_ckpts", "typed")
             for p in sorted((WORK / kind).glob("*.npz"))]
    write(OUT / "p2_checkpoints.tsv", [dict(file=p.relative_to(WORK), size_bytes=p.stat().st_size,
                                            sha256=sha(p)) for p in cache])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--references", action="store_true")
    args = ap.parse_args()
    if args.references:
        references()
    else:
        collect()
