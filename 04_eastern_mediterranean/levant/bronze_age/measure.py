"""Run the public genotype calculations on the compute host."""
import argparse
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from roster import (ROOT, OUT, ANNO, SNP, GENO, IND, HVAR, groups, check, read, write,
                    select, families, digest, require)
import family

sys.path[:0] = [str(ROOT / path) for path in ("02_pacific", "03_adaptive_kinship", "08_joint_pedigrees")]
from prepare import stream_aadr
from observations import Archive
from adaptive import PILOT_FILE, PILOT_HASH, REASONS, apply_quality, cross_fit
from panels import load_panel, moments
from regional import compiler, regional_fit
from stability import RUN_FIELDS, execute

START = monotonic()
FIELDS = ("z z_tv ratio ratio_tv trigger original joint baseline priority_votes priority_window "
          "density_votes density_window").split()


def log(*args):
    print(f"{monotonic()-START:.1f} s", *args, flush=True)


def extract(folder, people):
    for r in read(OUT/"inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            check(folder/r["input_id"], r)
    chosen, omitted = select(folder/ANNO, folder/IND)
    families(chosen)
    require(list(chosen) == list(people) and all(people[k] == {f: str(v) for f, v in p.items()}
            for k, p in chosen.items()) and omitted == read(OUT/"excluded.tsv"), "Changed selection")
    with (folder/IND).open() as f:
        n = sum(1 for _ in f)
    with (folder/SNP).open() as f:
        m = sum(1 for _ in f)
    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()]
    return stream_aadr(folder/GENO, n, m, order)


def pack(tmp, people, raw, snp):
    names = [p["genetic_id"] for p in people.values()]
    path = tmp/"input.npz"
    np.savez(path, genetic_id=names, packed_mat=np.stack([raw[k] for k in names]), snp_sha256=digest(snp))
    return path


def decode(tmp, people, raw, snp):
    # Use only the Bronze Age representatives to estimate the family model frequencies.
    selected = {k: dict(p, representative=p["representative"] if p["region"] == "Bronze" else "0")
                for k, p in people.items()}
    result = Archive.__new__(Archive)
    aliases = {p["genetic_id"]: k for k, p in people.items()}
    result.decode(pack(tmp, people, raw, snp), snp, selected, {"study": list(people)}, aliases, 61)
    return result


def identity(p, people, out):
    """All chromosomes including 18. Use a different-family median for each."""
    n = len(people)
    i, j = np.triu_indices(n, 1)
    keys = np.array(list(people))
    fam = np.array([r["family"] for r in people.values()])
    different = fam[i] != fam[j]
    ratios, centers = [], []
    for c in range(1, 23):
        lo, hi = np.searchsorted(p.chrom, (c, c+1))
        d, ov = np.zeros((2, n, n), dtype=np.int64)
        for start in range(lo, hi, 16384):
            x = np.stack([p.data[k][start:min(start+16384, hi)] for k in people])
            called = (x < 2).astype(np.float32)
            ov += (called @ called.T).astype(np.int64)
            d += ((x == 0).astype(np.float32) @ (x == 1).astype(np.float32).T).astype(np.int64)
        rate = (d+d.T)[i, j]/np.where(ov[i, j], ov[i, j], np.nan)
        center = np.nanmedian(rate[different])
        centers.append(dict(chrom=c, markers=hi-lo, median=center))
        ratios.append(rate/center)
    x = np.stack(ratios)
    minimum, maximum = np.nanmin(x, axis=0), np.nanmax(x, axis=0)
    observed = np.isfinite(x).sum(axis=0)
    hold = (observed < 22) | (maximum <= .65)
    rows = [dict(a=a, b=b, autosomes=count, minimum=round(low, 7), maximum=round(high, 7),
                 status="hold" if flag else "usable")
            for a, b, count, low, high, flag in zip(keys[i], keys[j], observed, minimum, maximum, hold, strict=True)]
    write(out, "identity", rows)
    write(out, "centers", centers)
    # A missing chromosome withholds that pair. Background-only pairs are
    # never targets. Stop even for those pairs if mismatch suggests duplication.
    for r in rows:
        if r["status"] == "hold":
            require(r["maximum"] > .65 and not target(people[r["a"]], people[r["b"]]),
                    "Review target or duplicate identity hold " + str(r))
            log("Withheld background pair", r["a"], r["b"], r["autosomes"], "autosomes")


def contrasts(p, people, out):
    refs, sites, tests = groups(people)
    rows = []
    for c in sorted(set(range(1, 23)) - {18}):
        lo, hi = np.searchsorted(p.chrom, (c, c+1))
        def fraction(keys, cutoff):
            calls = np.stack([p.data[k][lo:hi] for k in keys])
            n = (calls < 2).sum(axis=0)
            return (calls == 1).sum(axis=0)/np.where(n >= cutoff, n, np.nan)
        baseline = fraction(refs, 14)
        changes = {s: fraction(keys, 1)-baseline for s, keys in sites.items()}
        for label, (focal, peers) in tests.items():
            difference = fraction(focal, 1)-fraction(peers, 3)
            for site, shift in changes.items():
                values = difference * shift
                for name, data in (("all", values), ("tv", values[p.tv[lo:hi]])):
                    good = data[np.isfinite(data)]
                    rows.append(dict(contrast=label, site=site, markers=name, chrom=c,
                                     observed=len(good), total=good.sum()))
    write(out, "contrasts", rows)


def drop(p, fit, data, k, window):
    """Keep the fitted expectations fixed outside the chromosome of the best window."""
    i, j = data["i"][k], data["j"][k]
    c, left, right = window.split(":")
    chrom = int(c)
    positions = p.bp[(p.chrom == chrom) & (p.cm >= float(left)) & (p.cm <= float(right))]
    require(len(positions) >= 2, "Missing physical interval")
    row = dict(a=p.rows[i]["master_id"], b=p.rows[j]["master_id"], window=window,
               start_bp=positions.min(), end_bp=positions.max())
    a, b = p.g[i], p.g[j]
    valid = (a != 3) & (b != 3) & (p.chrom != chrom)
    for mode, label in enumerate(("all", "tv")):
        if mode:
            valid &= p.tv
        x, y = a[valid]*.5, b[valid]*.5
        base = fit.predictions[(p.chrom[valid]-1)%3, mode, i, j]
        predicted = p.hs[valid]*base*data["factor"][mode, k, data["index"][valid]]
        row[label+"_observed"] = (x+y-2*x*y).sum()
        row[label+"_expected"] = predicted.sum()
    return row


def target(a, b):
    return (a["region"] == "Bronze" or b["region"] == "Bronze" or
            a["panel"] == b["panel"] == "1" or (a["master_id"], b["master_id"]) in HVAR)


def screen(name, people, raw, snp, tmp, out, workers, reverse):
    write(tmp, name, people.values())
    p = load_panel(tmp/(name+".tsv"), pack(tmp, people, raw, snp), snp)
    keep = p.chrom != 18
    p.g = np.ascontiguousarray(p.g[:, keep])
    for field in ("chrom", "cm", "tv", "freq", "hs", "bp"):
        setattr(p, field, getattr(p, field)[keep])
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, p.rows)
    log(name, len(people), "people", len(p.hs), "markers")
    write(out, name+"_fit", [dict(people=len(people), floor=p.floor, sites=len(p.hs),
                                 tv=int(p.tv.sum()), **row) for row in fit.quality])
    pairs = [(i, j) for i, j in combinations(range(len(p.rows)), 2) if target(p.rows[i], p.rows[j])]
    scored, draws, windows = {}, [], []
    if any(fit.reason[i, j] == 0 for i, j in pairs):
        data, _ = regional_fit(p, sums, fit, compiler(tmp))
        lookup = {(i, j): k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))}
        selected = [lookup[pair] for pair in pairs if pair in lookup]
        batch = execute(name, p, fit, data, selected, PILOT_FILE, workers, reverse=reverse)
        for k, (row, repeats, _, _) in zip(selected, batch, strict=True):
            i, j = data["i"][k], data["j"][k]
            require((row["id1"], row["id2"]) == (p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]),
                    "Changed measurement order")
            scored[i, j] = dict(z=data["z"][0, k], z_tv=data["z"][1, k],
                                ratio=data["ratio"][0, k], ratio_tv=data["ratio"][1, k],
                                **{f: row[f] for f in FIELDS[4:]})
            if row["joint"] and row["priority_votes"] >= 11:
                windows.append(drop(p, fit, data, k, row["priority_window"]))
            draws.extend(repeats)
    rows = []
    for i, j in pairs:
        status = REASONS[fit.reason[i, j]]
        require(((i, j) in scored) == (status == "scored"), "Missing pair")
        rows.append(dict(a=p.rows[i]["master_id"], b=p.rows[j]["master_id"], status=status,
                         overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                         **scored.get((i, j), dict.fromkeys(FIELDS, "NA"))))
    write(out, name, rows)
    write(out, name+"_draws", draws, RUN_FIELDS)
    write(out, name+"_windows", windows,
          "a b window start_bp end_bp all_observed all_expected tv_observed tv_expected".split())
    log(name, "complete", len(scored), "scored", len(windows), "recurrent")


def run(archive, out, builder, workers, reverse):
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Use normal mode and the pinned pilot")
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import experimental
    require(Path(experimental.__file__).resolve().is_relative_to(builder.resolve()), "Unexpected toolkit")
    people = {r["master_id"]: r for r in read(OUT/"people.tsv")}
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=out.parent) as folder:
        tmp = Path(folder)
        raw = extract(archive, people)
        snp = archive/SNP
        log("Verified inputs and extracted public assays")
        p = decode(tmp, people, raw, snp)
        identity(p, people, out)
        log("Checked identity on all autosomes")
        contrasts(p, people, out)
        family.fit(p, out)
        log("Completed the earlier-site contrasts and Baq'ah comparison")
        del p
        for name, take in (("local", lambda r: r == "Bronze"),
                           ("historical", lambda r: r not in ("Bronze", "peers")),
                           ("pooled", lambda r: r != "peers")):
            selected = {k: v for k, v in people.items() if take(v["region"])}
            screen(name, selected, raw, snp, tmp, out, workers, reverse)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("archive", "out", "builder"):
        cli.add_argument("--" + flag, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 13), default=10)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
