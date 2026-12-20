"""Run a fixed marker selection experiment on a new public panel or the frozen benchmark."""
import argparse
from collections import defaultdict
from contextlib import contextmanager
import ctypes as ct
import multiprocessing as mp
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from adaptive import (PILOT_FILE, PILOT_HASH, apply_quality, cross_fit, profile,
                      segment_disposition)
from benchmark import OUT, key
from location import DEST as LOCATION, MINIMUM, audit, coincident
from panels import ROOT, digest, load_panel, moments, read, write
from regional import STUDIES, compiler, regional_fit
from study_paths import regional_dir
from regional_segments import engine, frozen_context
from stability_rules import ARMS, DRAWS, MAJORITY, WIDTH, encode, frequencies, outcomes

BASE_SEED = 0x41444E4100000000
DEST = OUT/"stability"
PAIR = ["study", "id1", "id2"]
PAIR_FIELDS = PAIR + " trigger ratio z z_tv original joint all_n tv_n baseline".split() + [
    arm+"_"+k for arm in ARMS for k in ("passes", "votes", "window")] + ["evidence"]
RUN_FIELDS = PAIR + " arm draw all_n tv_n original joint llr_all llr_tv intervals".split()
TRACK_FIELDS = PAIR + ["arm", "chrom", "intervals"]
_CONTEXT = None


def compile_priority(folder):
    out = Path(folder)/"priority.so"
    subprocess.run(["gcc", "-std=c99", "-Wall", "-O3", "-fPIC", "-shared",
                    str(ROOT/"marker_priority.c"), "-o", str(out)], check=True)
    draw = ct.CDLL(str(out)).marker_draw
    ip = ct.POINTER(ct.c_int)
    draw.argtypes = [ct.c_int, ct.POINTER(ct.c_double), ct.c_double, ct.c_uint64,
                     ct.c_int, ip, ip, ip]
    draw.restype = ct.c_int
    return draw


def pointer(x):
    return x.ctypes.data_as(ct.POINTER(ct.c_int))


def seed(draw, mode, chrom):
    return BASE_SEED | (int(draw) << 8) | (int(mode == "tv") << 6) | int(chrom)


class Selection:
    """Keep the original inference engine and override only the index selection."""
    def __init__(self, lib, select):
        self.phmm_chr_hs = lib.phmm_chr_hs
        self.forward = lib.greedy_thin_cm
        self.select = select
        self.indices = {}
        self.controls = {}

    def begin(self, arm, draw):
        if arm not in ("forward", *ARMS):
            raise ValueError("Unknown marker selection")
        if self.controls and arm != "density":
            raise ValueError("Unconsumed marker controls")
        self.arm, self.draw = arm, draw
        self.sizes = {}

    def thin(self, mode, chrom, n, cm, gap, output):
        key = mode, chrom
        if self.arm == "forward":
            count = self.forward(n, cm, gap, output)
            self.indices[key] = np.ctypeslib.as_array(output, shape=(count,)).copy()
        elif self.arm == "priority":
            base = self.indices[key]
            control = np.empty_like(base)
            count = self.select(n, cm, gap, seed(self.draw, mode, chrom),
                                len(base), pointer(base), output, pointer(control))
            if count <= 0:
                raise ValueError(f"Invalid map or marker selection on {key}, code {count}")
            self.controls[key] = control[:count]
        else:
            control = self.controls.pop(key)
            count = len(control)
            np.ctypeslib.as_array(output, shape=(count,))[:] = control
        self.sizes[key] = count
        return count

    def counts(self):
        return {m+"_n": sum(n for (mode, _), n in self.sizes.items() if m == mode)
                for m in ("all", "tv")}


def recurrent_ticks(anchor, repeats):
    """Sum retained hundredths of a cM across draws, counting full-length overlaps."""
    total = 0
    for spans in repeats:
        for c, a, b in anchor:
            for d, x, y in spans:
                if c == d:
                    length = min(b, y)-max(a, x)
                    if length >= WIDTH:
                        total += length
    return total


def inspect(k, *, background=False):
    name, p, result, data, lib, hmm, select, hs, slices = _CONTEXT
    i, j = int(data["i"][k]), int(data["j"][k])
    if not i < j or result.reason[i, j]:
        raise ValueError("Invalid pair supplied to segment model")
    ids = dict(study=name, id1=p.rows[i]["genetic_id"], id2=p.rows[j]["genetic_id"])
    values = [v for v in profile(p, result, i, j) if v is not None]
    scales = result.adjustment[:, i, j]
    tv = int(result.overlap[1, i, j])
    sampler = Selection(lib, select)

    def markers(mode, c, start, end, indices):
        factor = data["factor"][int(mode == "tv"), k, data["index"][start:end][indices]]
        return np.ascontiguousarray(hs[start:end][indices]*factor, np.float32)

    def run(arm, draw):
        sampler.begin(arm, draw)
        h, tracts = hmm(sampler, p.g[i], p.g[j], slices, p.cm, p.freq, markers, p.tv,
                        float(scales[0]), float(scales[1]), tv)
        call = segment_disposition(h, values, data["ratio"][1, k])
        a = audit(h, tracts, call)
        spans = []
        if a and a["joint"]:
            spans = [(c, x, y) for c, x, y in coincident(tracts) if y-x >= WIDTH]
        record = dict(original=call, joint=int(bool(spans)), **sampler.counts())
        if background and draw == 0:
            lengths = [y-x for _, x, y in coincident(tracts) if y-x >= WIDTH]
            record.update(total=sum(lengths), longest=max(lengths, default=0))
        return record, spans, h, a

    record, anchor, _, baseline = run("forward", 0)
    if background:
        # The density control diagnoses the sampler. Only priority draws vote.
        repeats = []
        if anchor:
            for draw in range(1, DRAWS+1):
                _, spans, _, _ = run("priority", draw)
                repeats.append(spans)
                sampler.controls.clear()
        tally = frequencies(anchor, repeats)[0] if anchor else dict(passes=0, votes=0)
        return dict(index=k, original=record["original"], total=record["total"],
                    longest=record["longest"], joint=record["joint"], passes=tally["passes"],
                    votes=tally["votes"], retained=recurrent_ticks(anchor, repeats),
                    intervals=encode(anchor))
    row = dict(**ids, trigger=int(data["trigger"][k]), ratio=round(float(data["ratio"][0, k]), 7),
               z=round(float(data["z"][0, k]), 6), z_tv=round(float(data["z"][1, k]), 6),
               **record, baseline=encode(anchor))
    records, profiles = [], []
    if not anchor:
        row.update({arm+"_"+f: "NA" for arm in ARMS for f in ("passes", "votes", "window")})
        row["evidence"] = "genome" if record["original"] == "segment" else record["original"]
        return row, records, profiles, baseline
    results = {arm: [] for arm in ARMS}
    for draw in range(1, DRAWS+1):
        for arm in ARMS:
            measurement, spans, h, _ = run(arm, draw)
            if arm == "priority":
                sizes = sampler.sizes
            elif sampler.sizes != sizes or sampler.controls:
                raise ValueError("Marker count control failed")
            results[arm].append(spans)
            records.append(dict(**ids, arm=arm, draw=draw, **measurement,
                                llr_all=h["llr_all"], llr_tv=h["llr_tv"], intervals=encode(spans)))
    for arm in ARMS:
        counts, tracks = frequencies(anchor, results[arm])
        row.update({arm+"_"+field: value for field, value in counts.items()})
        profiles.extend(dict(**ids, arm=arm, **track) for track in tracks)
    row["evidence"] = "stable" if row["priority_votes"] >= MAJORITY else "unstable"
    return row, records, profiles, baseline


@contextmanager
def worker_pool(name, panel, result, data, pilot, workers):
    """Share read-only arrays and the checked segment engine across workers."""
    global _CONTEXT
    if WIDTH != MINIMUM:
        raise ValueError("The frozen minimum interval has changed")
    with tempfile.TemporaryDirectory() as tmp:
        lib, hmm = engine(pilot, tmp, thinning=True)
        select = compile_priority(tmp)
        _CONTEXT = (name, panel, result, data, lib, hmm, select,
                    panel.hs.astype(np.float32, copy=False), panel.slices)
        try:
            with mp.get_context("fork").Pool(workers) as pool:
                yield pool
        finally:
            _CONTEXT = None


def execute(name, panel, result, data, selected, pilot, workers, reverse=False):
    if not selected:
        return []
    print(name, "baseline comparisons", len(selected), flush=True)
    with worker_pool(name, panel, result, data, pilot, workers) as pool:
        batch = pool.map(inspect, selected[::-1] if reverse else selected, chunksize=1)
    return batch[::-1] if reverse else batch


def summarize(name, tag, rows, possible, scored, flags, complete):
    direct = [r for r in rows if r["joint"]]
    screen = [r for r in direct if r["trigger"]]
    row = dict(study=name, group=tag, possible=possible, unscored=possible-scored,
               scored=scored, flags=flags)
    for label, series in (("direct", direct), ("screen", screen)):
        applicable = label == "screen" or complete
        row[label+"_joint"] = len(series) if applicable else "NA"
        for k, n in outcomes(series, label+"_").items():
            row[k] = n if applicable else "NA"
    return row


def benchmark(name, args):
    """Audit every and only the previously qualified comparisons in this panel."""
    panel, result, data = frozen_context(name, args.snp)
    baseline = {key(r): r for r in read(LOCATION/"positives.tsv") if r["study"] == name
                and r["variant"] == "plain_regional" and r["joint"] == "1"}
    frozen = {key(r): r for r in read(regional_dir(name)/"checks.tsv")}
    ids = [r["genetic_id"] for r in panel.rows]
    lookup = {label: k for k, label in enumerate(ids)}
    selected = []
    for r in baseline.values():
        i, j = lookup[r["id1"]], lookup[r["id2"]]
        first = int(np.searchsorted(data["i"], i))
        stop = int(np.searchsorted(data["i"], i, side="right"))
        k = first + int(np.searchsorted(data["j"][first:stop], j))
        if k >= stop or data["j"][k] != j:
            raise ValueError("Location baseline contains an ineligible comparison")
        selected.append(k)
    batch = execute(name, panel, result, data, sorted(selected), args.pilot, args.workers, args.replay)
    groups = defaultdict(list)
    for row, _, _, audit_row in batch:
        original = baseline.pop(key(row))
        archived = frozen[key(row)]
        if not row["joint"] or str(row["trigger"]) != original["trigger"] or any(
                str(v) != original[field] for field, v in audit_row.items()) or any(
                str(row[k]) != archived["new_"+k] for k in ("ratio", "z", "z_tv")):
            raise ValueError(f"Failed to reproduce {key(row)}")
        for tag in archived["groups"].split(","):
            groups[tag].append(row)
    if baseline:
        raise ValueError("Missing baseline pairs")
    summary = []
    for r in read(LOCATION/"summary.tsv"):
        if r["study"] == name and r["variant"] == "plain_regional":
            tag = r["group"]
            new = summarize(name, tag, groups[tag], int(r["possible"]), int(r["scored"]),
                            int(r["flags"]), r["direct_joint"] != "NA")
            if any(str(new[k]) != r[k] for k in ("direct_joint", "screen_joint")):
                raise ValueError(f"Control denominator changed for {name} {tag}")
            summary.append(new)
    return batch, summary, panel.sources


def public(args):
    """Fit the combined model from public inputs with no reference or pair list."""
    p = load_panel(args.roster, args.archive, args.snp)
    sums = moments(p, args.cache)
    result = cross_fit(sums)
    apply_quality(result, p.rows)
    possible = len(p.rows)*(len(p.rows)-1)//2
    scored = int(np.triu(result.reason == 0, 1).sum())
    batch = []
    if scored:
        with tempfile.TemporaryDirectory() as tmp:
            data, _ = regional_fit(p, sums, result, compiler(tmp))
        selected = np.flatnonzero(data["trigger"]).tolist()
        batch = execute("panel", p, result, data, selected, args.pilot, args.workers, args.replay)
    rows = [r for r, _, _, _ in batch]
    flags = sum(r["original"] in ("segment", "genome") for r in rows)
    summary = summarize("panel", "all", rows, possible, scored, flags, False)
    return batch, [summary], p.sources


def export(folder, batch, summary, inputs):
    rows = [r for r, _, _, _ in batch]
    write(folder/"pairs.tsv", rows, PAIR_FIELDS)
    write(folder/"draws.tsv", (x for _, runs, _, _ in batch for x in runs), RUN_FIELDS)
    write(folder/"tracks.tsv", (x for _, _, tracks, _ in batch for x in tracks), TRACK_FIELDS)
    write(folder/"summary.tsv", summary)
    write(folder/"inputs.tsv", inputs)
    write(folder/"method.tsv", [dict(version=1, seed=hex(BASE_SEED), draws=DRAWS, majority=MAJORITY,
                                    width_cm=WIDTH/100, gap_cm=.035, pilot_sha256=PILOT_HASH,
                                    priority_sha256=digest(ROOT/"marker_priority.c"))])
    print(len(rows), "comparisons,", sum(r["joint"] for r in rows), "joint positives,",
          sum(r["evidence"] == "stable" for r in rows), "stable", flush=True)
    for r in summary:
        if r["group"] == "all":
            print(r["study"], "screened results,", r["flags"], "genome-wide flags,",
                  r["screen_joint"], "joint positives,", r[f"screen_priority_votes_{MAJORITY}"],
                  "with stable segment support", flush=True)


def run(args):
    if digest(args.pilot) != PILOT_HASH:
        raise ValueError("Wrong segment model")
    folder = args.out or DEST
    if not args.replay and folder.exists() and any(folder.iterdir()):
        raise ValueError("Use a fresh output directory or --replay to compare a previous run")
    batch, summary, inputs = [], [], []
    for name in (STUDIES if args.benchmark else ["panel"]):
        b, s, sources = benchmark(name, args) if args.benchmark else public(args)
        batch.extend(b)
        summary.extend(s)
        inputs.extend(dict(study=name, **r) for r in sources)
    if args.benchmark and len(batch) != 405:
        raise ValueError("Changed frozen cohort")
    if not args.replay:
        export(folder, batch, summary, inputs)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            export(Path(tmp), batch, summary, inputs)
            for path in sorted(Path(tmp).glob("*.tsv")):
                if digest(folder/path.name) != digest(path):
                    raise ValueError(f"Replay mismatch in {path.name}")
                print(path.name, "identical", digest(path), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--benchmark", action="store_true", help="use all five published fits and controls")
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--roster", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--cache", type=Path, help="optional moment cache for a new panel")
    cli.add_argument("--out", type=Path, help="fresh output folder, required for new panels")
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    cli.add_argument("--replay", action="store_true", help="reverse scheduling and check every file byte for byte")
    args = cli.parse_args()
    if args.benchmark and any((args.roster, args.archive, args.cache)):
        cli.error("The benchmark uses the registered panels only")
    if not args.benchmark and not all((args.roster, args.archive, args.out)):
        cli.error("A new panel requires --roster, --archive and --out")
    run(args)
