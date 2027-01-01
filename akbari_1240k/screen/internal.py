"""Compare two maps using a single, capture-only set of ancestry basis rows."""
import argparse
from pathlib import Path
import numpy as np
from tools import pack_panel
from fit import (INTAKE, CHECKS, check_panel, file_pin, fill, fit, load_autosomal_map,
                 query_map, read, read_bundle, require, save_panel, versions, write)
from ingest import GENO_BYTES, MAP, PREFIX, ROW_BYTES

WIDTH = {"common": 704968, "native": 1139235}


def prepare(panel, work, inputs, mode):
    out = work / "outputs"
    out.mkdir(parents=True)
    source = INTAKE / "outputs"
    pins = [file_pin(INTAKE / "checksums.tsv", "intake_checksums.tsv", "Akbari intake", CHECKS)]
    for item in read(INTAKE / "checksums.tsv"):
        name = item["file"]
        if name in {"inputs.tsv", "identity_counts.tsv", "identity_review.tsv", "bundle.tsv"}:
            pins.append(file_pin(source / name, name, "Akbari intake", item["sha256"]))
    require(read(source / "identity_counts.tsv")[0] == dict(
        pool="capture_capture", tested="44420025", assessable="44420025", sparse="0", flagged="0"),
        "Within-cohort guard incomplete")
    reviewed = {r["capture"] for r in read(source / "identity_review.tsv")}
    query = read_bundle(panel)
    require(len(query.rows) == 9426 and query.digests ==
            {r["name"]: r["sha256"] for r in read(source / "bundle.tsv")}, "Imported matrix changed")
    grid = panel / "markers.snp"
    smap = query_map(load_autosomal_map(grid), query.packed)
    require(len(smap.idx) == WIDTH["common"], "Different common mask")
    shared = np.empty((9426, len(smap.idx)), np.uint8)
    fill(shared, query.packed, range(9426), smap.idx)
    if mode == "native":
        p = {r["name"]: r["sha256"] for r in read(source / "inputs.tsv")}
        snp = inputs / (PREFIX + ".snp")
        geno = inputs / (PREFIX + ".geno")
        pins += [file_pin(snp, "TGENO.snp", "DVN/7RVV9N v4.0", MAP),
                 file_pin(geno, "TGENO.geno", "DVN/7RVV9N v4.0", p["TGENO.geno"])]
        require(geno.stat().st_size == GENO_BYTES, "TGENO changed")
        _, src, dst, flip, _ = pack_panel.build_alignment(pack_panel.read_snp(snp), grid, False, "morgans")
        subset = np.isin(dst, smap.idx)
        require(np.array_equal(dst[subset], smap.idx) and not flip.any(), "Incorrect target map")
        smap = load_autosomal_map(snp)
        idx = np.searchsorted(smap.idx, src[subset])
        require(np.array_equal(smap.idx[idx], src[subset]) and len(smap.idx) == WIDTH["native"],
                "Missing native markers")
        raw = np.memmap(geno, dtype=np.uint8, mode="r", offset=48, shape=(16339, ROW_BYTES))
        calls = np.empty((9426, len(smap.idx)), np.uint8)
        fill(calls, raw, [int(r["source_row"]) - 1 for r in query.rows], smap.idx)
        for row, expected in zip(calls, shared):
            require(np.array_equal(row[idx], expected), "Native to common call mismatch")
        grid = snp
        print("Matched all shared genotype slots", shared.size, flush=True)
    else:
        calls = shared
    rows = []
    for i, r in enumerate(query.rows):
        name = r["genetic_id"]
        focus = r["region"] == "SE" and r["mean_bp"] in ("2075", "2026")
        mask = calls[i] != 2
        n, tv = int(mask.sum()), int((mask & smap.tv).sum())
        basis = (r["unrelated_set"] == "1" and r["tv_only_guard"] == "0" and
                 name not in reviewed and n >= 20000 and tv >= 4000)
        rows.append(dict(genetic_id=name, master_id=r["master_id"], role="PRIMARY",
                         panel="akbari4", cohort_role="isolated" if basis else "query",
                         region=r["region"], mean_bp=r["mean_bp"], sex=r["sex"], mt=r["mt_library_labels"],
                         tv_only_guard=r["tv_only_guard"], unrelated=r["unrelated_set"], focus=int(focus),
                         prior_component="", prior_size=0, review_counterpart=int(name in reviewed),
                         control=int(r["source_master_id"] in {"I22103", "I23273"}),
                         called=n, called_tv=tv, basis=int(basis)))
    require(sum(r["basis"] for r in rows) == 7965 and sum(r["focus"] for r in rows) == 27
            and sum(r["control"] for r in rows) == 2, "Internal sample selection changed")
    save_panel(work / "panel", rows, smap, grid, calls)
    write(out / "inputs.tsv", pins)
    check_panel(work, calls, rows)
    print("Ready", mode, calls.shape, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("step", choices=("prepare", "fit"))
    ap.add_argument("mode", choices=tuple(WIDTH))
    ap.add_argument("--capture", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--backend", choices=("rocm", "numpy"), default="numpy")
    args = ap.parse_args()
    versions()
    if args.step == "prepare":
        prepare(args.capture, args.work, args.inputs, args.mode)
    else:
        fit(args.work, args.backend, nq=9426, nr=0, width=WIDTH[args.mode])
