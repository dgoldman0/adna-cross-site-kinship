"""Compute host only. Measure Lake Sevan, preserving all withheld pairs."""
import argparse
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np
from cohort import (HERE, ROOT, ANNO, GENO, IND, SNP, TRIO, check, digest, read,
                    require, select, write)

sys.path[:0] = [str(ROOT / p) for p in ("02_pacific", "03_adaptive_kinship", "08_joint_pedigrees")]
from prepare import stream_aadr
from observations import Archive
from adaptive import REASONS, PILOT_FILE, PILOT_HASH, apply_quality, cross_fit
from panels import load_panel, moments
from regional import compiler, regional_fit
from stability import RUN_FIELDS, execute
import pedigree_model as pm


def extract(folder, src, people, tmp):
    for row in read(src/"inputs.tsv"):
        if row["input_id"] in (ANNO, IND, SNP, GENO):
            check(folder/row["input_id"], row)
    chosen, _ = select(folder/ANNO, folder/IND)
    require(list(people) == list(chosen) and all(str(value) == people[k][field]
            for k, p in chosen.items() for field, value in p.items()), "Archive rows changed")
    with (folder/IND).open() as f:
        n = sum(1 for _ in f)
    with (folder/SNP).open() as f:
        m = sum(1 for _ in f)
    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()]
    raw = stream_aadr(folder/GENO, n, m, order)
    path = tmp/"lake.npz"
    assays = [x["genetic_id"] for x in order]
    np.savez(path, genetic_id=assays, packed_mat=np.stack([raw[k] for k in assays]),
             snp_sha256=digest(folder/SNP))
    return path


class Lake(Archive):
    def __init__(self, packed, snp, people):
        aliases = {p["genetic_id"]: k for k, p in people.items()}
        self.decode(packed, snp, people, {"lake": list(people)}, aliases, 45)


def identity(p, people, out):
    """Count all jointly observed mismatches before allele-frequency or distance filtering."""
    n = len(people)
    counts = np.zeros((22, 2, n, n), np.int64)
    for c in range(1, 23):
        lo, hi = np.searchsorted(p.chrom, (c, c+1))
        for start in range(lo, hi, 16384):
            calls = np.stack([p.data[k][start:min(start+16384, hi)] for k in people])
            valid = (calls < 2).astype(np.float32)
            d = (calls == 1).astype(np.float32) @ (calls == 0).astype(np.float32).T
            counts[c-1, 0] += (d + d.T).astype(np.int64)
            counts[c-1, 1] += (valid @ valid.T).astype(np.int64)
    rows = []
    for (i, a), (j, b) in combinations(enumerate(people), 2):
        rows.append(dict(a=a, b=b, **{f"chr{c+1}": f"{x}/{y}"
                                      for c, (x, y) in enumerate(counts[:, :, i, j])}))
    write(out, "mismatch", rows)
    from report import identities
    checks = list(identities(people, read(out/"mismatch.tsv")))
    require(len(checks) == 1326 and all(r["status"] == "usable" for r in checks),
            "Review identity holds before analysis")


def screen(src, packed, snp, tmp, workers, out):
    require(digest(PILOT_FILE) == PILOT_HASH, "Changed segment model")
    panel = load_panel(src/"people.tsv", packed, snp)
    sums = moments(panel)
    result = cross_fit(sums)
    apply_quality(result, panel.rows)
    write(out, "fit", result.quality)
    write(out, "setup", [dict(people=len(panel.rows), floor=panel.floor, markers=len(panel.hs),
                              transversions=panel.tv.sum(), rotations=len(result.predictions))])
    scored, draws = {}, []
    if np.triu(result.reason == 0, 1).any():
        data, _ = regional_fit(panel, sums, result, compiler(tmp))
        batch = execute("lake_sevan", panel, result, data, list(range(len(data["i"]))), PILOT_FILE, workers)
        for k, (row, repeat, _, _) in enumerate(batch):
            i, j = int(data["i"][k]), int(data["j"][k])
            require((row["id1"], row["id2"]) == (panel.rows[i]["genetic_id"], panel.rows[j]["genetic_id"]),
                    "Regional index mismatch")
            require(row["original"] != "check_identity", "Review duplicate before interpretation")
            scored[i, j] = dict(z=float(data["z"][0, k]), z_tv=float(data["z"][1, k]),
                ratio=float(data["ratio"][0, k]), ratio_tv=float(data["ratio"][1, k]),
                **{key: row[key] for key in ("trigger", "original", "joint", "baseline", "priority_votes",
                                             "priority_window", "density_votes", "density_window")})
            draws.extend(repeat)
    rows = []
    for i, j in combinations(range(len(panel.rows)), 2):
        status = REASONS[result.reason[i, j]]
        require(((i, j) in scored) == (status == "scored"), "Missing pair")
        values = scored.get((i, j), dict.fromkeys(("z", "z_tv", "ratio", "ratio_tv", "trigger", "original",
            "joint", "baseline", "priority_votes", "priority_window", "density_votes", "density_window"), "NA"))
        rows.append(dict(a=panel.rows[i]["master_id"], b=panel.rows[j]["master_id"], status=status,
                         overlap=int(result.overlap[0, i, j]), tv=int(result.overlap[1, i, j]), **values))
    write(out, "screen", rows)
    write(out, "draws", draws, RUN_FIELDS)


def intervals(p, controls, tmp, out):
    pairs = sorted([(r["a"], r["b"]) for r in controls] + [(TRIO[0], TRIO[2])])
    lib, g = pm.engine(tmp), pm.grid(p)
    ts = SimpleNamespace(tv=~p.tv, chrom=p.chrom, cm=p.cm)
    write(out, "map", [dict(chrom=i+1, first_cm=v/2, offset_cm=max(0., -v/2))
                       for i, v in enumerate(g.first)])
    measures, spans = [], []
    for a, b in pairs:
        blocked = {p.people[k]["family"] for k in (a, b)}
        ones, zeros = p.ones.copy(), p.zeros.copy()
        for key in blocked:
            omitted = p.data[p.refs[key]]
            ones -= omitted == 1
            zeros -= omitted == 0
        for mode in ("all", "ts", "tv"):
            obs = pm.observation(lib, ts if mode == "ts" else p, g, (ones, zeros),
                                 p.data[a], p.data[b], tv=mode != "all")
            require(mode == "all" or np.all(p.tv[obs.idx] == (mode == "tv")), "Marker class")
            path, stats = pm.infer(lib, g, obs.score)
            parts = list(pm.segments(g, path))
            measures.append(dict(a=a, b=b, mode=mode, refs=len(p.refs)-len(blocked),
                                 markers=len(obs.idx), segments=len(parts), **stats))
            for number, (c, lo, hi, start, stop) in enumerate(parts, 1):
                left, right = np.searchsorted(g.bins, (start, stop))
                spans.append(dict(a=a, b=b, mode=mode, segment=number, chrom=c,
                    start_cm=lo, end_cm=hi, first_bp=p.bp[left], last_bp=p.bp[right-1],
                    markers=obs.counts[start:stop].sum()))
    write(out, "measures", measures)
    write(out, "segments", spans, "a b mode segment chrom start_cm end_cm first_bp last_bp markers".split())


def run(archive, builder, out, workers, src):
    start = monotonic()

    def report(label):
        print(f"{monotonic()-start:.1f} s  {label}", flush=True)

    require(__debug__, "Use normal interpreter assertions for archive extraction")
    sys.path.insert(0, str(builder.resolve()))
    from hypotheses import evaluate
    from genetic_network.pedigrees import families
    require(Path(families.__file__).resolve().is_relative_to(builder.resolve()), "Unexpected pedigree code")
    people = {r["master_id"]: r for r in read(src/"people.tsv")}
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=out.parent) as folder:
        tmp = Path(folder)
        packed = extract(archive, src, people, tmp)
        report("Verified inputs and extracted public calls")
        lake = Lake(packed, archive/SNP, people)
        identity(lake, people, out)
        report("Checked all 22 autosomes")
        screen(src, packed, archive/SNP, tmp, workers, out)
        report("Regional screen and segment checks")
        intervals(lake, read(src/"relationships.tsv"), tmp, out)
        report("Measured recorded pairs and Tomb 4 endpoints")
        evaluate(lake, people, tmp, out)
        report("Joint comparison and chromosome omissions")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("archive", "builder", "out"):
        cli.add_argument("--"+flag, type=Path, required=True)
    cli.add_argument("--src", type=Path, default=HERE/"outputs")
    cli.add_argument("--workers", type=int, choices=range(1, 16), default=6)
    run(**vars(cli.parse_args()))
