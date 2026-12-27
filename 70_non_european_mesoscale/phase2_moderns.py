"""Build modern phase estimates and chromosome slices. Use the Study 52 Beagle settings."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed

import h5py
import numpy as np

from phase2_common import AADR, HAP, HITS, JAR, OUT, PANEL, RUNS, WORK, read, roster, sha, write
from run_module3c_roh_anchored_probes import load_2m_snp_info, stream_aadr_uint8
from stage2_phase_moderns import _phase_one_chr


def extract():
    core, panel = roster()
    write(OUT / "p2_modern_panel.tsv", panel)
    inputs = read(OUT / "inputs.tsv")
    for r in inputs[:3]:
        assert sha(AADR / r["input_id"]) == r["sha256"]
    snp = load_2m_snp_info(AADR / inputs[2]["input_id"])
    index = [line.split()[0] for line in (AADR / inputs[1]["input_id"]).read_text().splitlines()]
    ids = [r["genetic_id"] for r in panel]
    assert {h["modern_id"] for h in HITS} <= set(ids)
    with h5py.File(HAP / "chr20.hdf5") as hf:
        donors = {s.decode() if isinstance(s, bytes) else s for s in hf["samples"][:]}
        assert not (donors & {g.split(".")[0] for g in ids})
    raw_ids = [r["genetic_id"] for r in core] + [r["genetic_id"] for r in RUNS]
    wanted = set(raw_ids)
    assert len(wanted) == len(raw_ids)
    by_idx = {i: name for i, name in enumerate(index) if name in wanted}
    assert len(by_idx) == len(wanted)
    print("Extracting", len(wanted), "public genomes for", len(ids), "modern comparisons", flush=True)
    geno = AADR / "2M.geno.zst"
    raw = stream_aadr_uint8(geno, len(index), snp["n_2m"], by_idx)
    a1, a2 = np.asarray(snp["a1"], "U1"), np.asarray(snp["a2"], "U1")
    (WORK / "slices").mkdir(parents=True, exist_ok=True)
    for c in range(1, 23):
        j = np.flatnonzero(snp["chr"] == c)
        x = dict(bp=snp["bp"][j], cm=snp["cm"][j], a1=a1[j], a2=a2[j], tv=snp["tv"][j])
        def save(prefix, samples):
            np.savez(WORK / "slices" / f"{prefix}{c}.npz", **x, gids=samples,
                     G=np.stack([raw[g][j] for g in samples]))
        save("modern", ids)
        save("ancient", raw_ids[-len(RUNS):])
        if c in (8, 20):
            save("core", raw_ids[:-len(RUNS)])
    write(WORK / "source.tsv", [dict(file=p.name, sha256=sha(p)) for p in (geno, JAR)])
    print("Extraction complete", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    if args.extract:
        extract()
    assert 1 <= args.threads * args.workers <= 16
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [pool.submit(_phase_one_chr, (ch, str(WORK / f"slices/modern{ch}.npz"), str(HAP),
                                            str(PANEL / "gmaps"), str(JAR), str(WORK), args.threads))
                for ch in [20, 8, 13] + [i for i in range(1, 23) if i not in (20, 8, 13)]]
        for job in as_completed(jobs):
            row = job.result()
            print(row, flush=True)
            rows.append(row)
            write(OUT / "p2_modern_qc.tsv", sorted(rows, key=lambda r: r["chrom"]))


if __name__ == "__main__":
    main()
