"""Study 6 development pilot. Run one stage on the compute host in an isolated directory."""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "05_americas/sweep"), str(ROOT / "03_adaptive_kinship")]
from panels import digest, load_panel, read, write, primary_rows

ROSTER = "5ed83aa5a73ced22fe924b36b133747e11f6e0e4e9d907e6c40a8eed4c1000af"
CALLS = "e755fedd68cb442a7b22a53de406c9a02b676d617dab55b9bced25b7e975d936"
MAP = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
RANKED = ("adaptive_top", "plink_top", "adaptive_top_stable", "plink_top_stable")


def check(ok, what):
    if not ok:
        raise ValueError(what)


def prepare(a):
    import hashlib
    roster, archive = a.source / "all.tsv", a.source / "all.npz"
    check((digest(roster), digest(archive), digest(a.snp)) == (ROSTER, CALLS, MAP),
          "Study 5 inputs changed")
    with np.load(archive) as z:
        rows, keep = primary_rows(read(roster), z["genetic_id"].astype(str))
        check(len(rows) == 1223 and keep == list(range(1223)), "Unexpected source roster")
        if "snp_sha256" in z:
            check(str(z["snp_sha256"]) == MAP, "Marker map mismatch")

        def order(i):
            key = rows[i]["master_id"]
            return hashlib.sha256(("study6-scale-v1|" + key).encode()).digest(), key

        take = sorted(sorted(keep, key=order)[:a.size])
        packed = z["packed_mat"][take]
    # Exclude every occurrence of a repeated autosomal position before fitting.
    with a.snp.open() as f:
        coord = np.fromiter((int(c) * 10**9 + int(float(bp))
                             for _, c, _, bp, _, _ in map(str.split, f)), dtype=np.int64)
    _, inverse, n = np.unique(coord, return_inverse=True, return_counts=True)
    repeats = np.flatnonzero((n[inverse] > 1) & (coord >= 10**9) & (coord < 23*10**9))
    check((len(coord) + 3)//4 == packed.shape[1], "Map width")
    hets = 0
    for offset, shift in enumerate((6, 4, 2, 0)):
        het = ((packed >> shift) & 3) == 1
        hets += int(het.sum())
        packed[het] |= 3 << shift
        packed[:, repeats[repeats % 4 == offset] // 4] |= 3 << shift
    sample = [rows[i] for i in take]
    write("panel.tsv", sample)
    np.savez("panel.npz", genetic_id=np.array([r["genetic_id"] for r in sample]),
             packed_mat=packed, snp_sha256=MAP)
    write("prepared.tsv", [dict(people=len(take), repeated_positions=len(repeats),
                                masked_hets=hets, roster_sha256=digest("panel.tsv"),
                                packed_sha256=digest("panel.npz"))])


def panel(a):
    return load_panel(a.base / "panel.tsv", a.base / "panel.npz", a.snp)


def convert(a, p=None):
    if p is None:
        p = panel(a)
    check(not np.any(p.g == 1), "Diploid heterozygotes")
    # EIGENSTRAT counts copies of the first allele. BED code 00 represents A1/A1.
    with open("calls.fam", "w") as f:
        for i in range(a.size):
            f.write(f"0 P{i:04d} 0 0 0 -9\n")
    j = 0
    with a.snp.open() as snp, open("calls.bim", "w") as bim:
        for line in snp:
            if j == len(p.bp):
                break
            _, c, _, pos, left, right = line.split()
            if int(c) == p.chrom[j] and int(float(pos)) == p.bp[j]:
                bim.write(f"{c}\tM{j}\t{p.cm[j]:.10g}\t{p.bp[j]}\t{right}\t{left}\n")
                j += 1
    check(j == len(p.bp), "Marker order")
    codes = np.array([0, 2, 3, 1], dtype=np.uint8)
    check(a.size == len(p.rows), "BED sample count")
    with open("calls.bed", "wb") as bed:
        bed.write(bytes([108, 27, 1]))
        for start in range(0, j, 8192):
            block = codes[p.g[:, start:start+8192].T]
            # Pad the final byte only. No extra individuals enter the FAM file.
            if a.size % 4:
                block = np.pad(block, ((0, 0), (0, -a.size % 4)))
            bed.write((block[:, 0::4] | (block[:, 1::4] << 2) |
                       (block[:, 2::4] << 4) | (block[:, 3::4] << 6)).tobytes())
    write("conversion.tsv", [dict(markers=j, transversions=int(p.tv.sum()),
                                  calls_sha256=digest("calls.bed"),
                                  bim_sha256=digest("calls.bim"), fam_sha256=digest("calls.fam"))])


def roundtrip(a, p=None):
    if p is None:
        p = panel(a)
    raw = np.fromfile("calls.bed", dtype=np.uint8, offset=3).reshape(len(p.bp), -1)
    decode = np.array([0, 3, 1, 2], dtype=np.uint8)
    for i, person in enumerate(p.g):
        recovered = decode[(raw[:, i//4] >> (2*(i % 4))) & 3]
        check(np.array_equal(person, recovered), "Changed call or missingness")
    check(len(np.unique(p.chrom.astype(np.int64)*10**9 + p.bp)) == len(p.bp), "Duplicate locus")
    check(len(p.rows) == a.size and raw.shape[1] == (a.size+3)//4, "Sample count")
    if a.size % 4:
        check(not np.any(raw[:, -1] >> (2*(a.size % 4))), "BED padding")
    if a.stage == "plink_check":
        check_panel_lock(a.base, a.size)
    print("BED round trip OK", p.g.shape)


def check_panel_lock(base, size):
    """Require the same prepared panel and PLINK files as the original cost pilot."""
    lock, = (r for r in read(HERE/"outputs/calibration_panels.tsv") if int(r["people"]) == size)
    for name, key in (("panel.tsv", "roster"), ("panel.npz", "packed"),
                      ("plink/calls.bed", "calls"), ("plink/calls.bim", "bim"),
                      ("plink/calls.fam", "fam")):
        check(digest(base/name) == lock[key + "_sha256"], f"Pilot input changed: {name}")
    return lock


def sweep(a):
    import scan
    check(digest(a.pilot) == scan.PILOT_HASH, "Pilot version")
    for ext in ("tsv", "npz"):
        Path(f"panel.{ext}").symlink_to(a.base / f"panel.{ext}")
    scan.run("panel", a.snp, 15, a.pilot, work=Path.cwd())


def native_calls(p, result, data, pilot, indices):
    """Run the existing regional allele and identity checks without resampling."""
    import multiprocessing as mp
    import regional_segments as segments
    if not indices:
        return []
    with tempfile.TemporaryDirectory() as tmp:
        lib, hmm = segments.engine(pilot, tmp)
        modes, context = segments.MODES, segments._CONTEXT
        try:
            segments.MODES = ("plain_regional",)
            segments._CONTEXT = p, result, data, lib, hmm, p.hs.astype(np.float32), p.slices
            with mp.get_context("fork").Pool(15) as pool:
                batch = pool.map(segments.inspect_one, indices, chunksize=1)
        finally:
            segments.MODES, segments._CONTEXT = modes, context
    return [dict(index=k, original=row["plain_regional"]) for k, row, _ in batch]


def read_route(base, data):
    # Use only the native degree calls. Uncertain third-degree calls stay out.
    chosen = set()
    for row in read(base/"read/Read_Results.tsv"):
        if row["Rel"] in ("First Degree", "Second Degree", "Third Degree"):
            chosen.add(tuple(int(x[1:]) for x in row["PairIndividuals"].split(",")))
    return np.array([(i, j) in chosen for i, j in zip(data["i"], data["j"], strict=True)])


def ranked_route(a, result, data):
    from plink_screen import distances, shortlist
    i, j = data["i"], data["j"]
    plink = a.stage.startswith("plink_")
    if plink:
        scores = distances(a.base/"plink", result.overlap[0])[i, j]
    else:
        scores = data["z"][0]
    order = shortlist(i, j, scores, lower=plink)
    write("rank.tsv", [dict(rank=r, index=k, i=i[k], j=j[k], score=float(scores[k]))
                       for r, k in enumerate(order, 1)], ["rank", "index", "i", "j", "score"])
    np.savez("scores.npz", i=i, j=j, scores=scores)
    return sorted(order.tolist())


def routed(a):
    from adaptive import PILOT_HASH, cross_fit, apply_quality
    from panels import moments
    from regional import compiler, regional_fit
    from stability import execute
    from background_measures import plan
    check(digest(a.pilot) == PILOT_HASH, "Pilot version")
    p = panel(a)
    sums = moments(p)
    result = cross_fit(sums)
    apply_quality(result, p.rows)
    if a.stage == "plink_top":
        # Global eligibility requires the quality fit. Regional scores play no part here.
        i, j = np.where(np.triu(result.reason == 0, 1))
        data = dict(i=i, j=j)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            data, _ = regional_fit(p, sums, result, compiler(tmp))
    if a.stage in RANKED:
        indices = ranked_route(a, result, data)
        if not a.stage.endswith("_stable"):
            return
    else:
        route = data["trigger"]
        if a.stage == "wide":
            route = plan(p, data)[1]
        if a.stage == "follow":
            route = read_route(a.base, data)
        indices = np.flatnonzero(route).tolist()
    if a.stage == "native":
        write("native.tsv", native_calls(p, result, data, a.pilot, indices), ["index", "original"])
        return
    batch = execute("panel", p, result, data, indices, a.pilot, 15)
    write("routed.tsv", [dict(index=k, original=r["original"], joint=r["joint"],
                              votes=r["priority_votes"], density=r["density_votes"],
                              intervals=r["baseline"]) for k, (r, _, _, _) in zip(indices, batch, strict=True)],
          ["index", "original", "joint", "votes", "density", "intervals"])
    write("counts.tsv", [dict(scored=len(data["i"]), referred=len(indices), markers=len(p.bp))])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    stages = dict(prepare=prepare, convert=convert, roundtrip=roundtrip, plink_check=roundtrip,
                  sweep=sweep, ordinary=routed, wide=routed, native=routed, follow=routed)
    stages.update(dict.fromkeys(RANKED, routed))
    cli.add_argument("stage", choices=stages)
    cli.add_argument("--size", type=int, choices=(64, 128, 256), required=True)
    for key in ("source", "base", "snp", "pilot"):
        cli.add_argument("--" + key, required=True, type=Path)
    args = cli.parse_args()
    stages[args.stage](args)
