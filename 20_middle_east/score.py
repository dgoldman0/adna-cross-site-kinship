"""Study 20 compute-host replay. Only public genotype files named in the manifest are opened."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from cohort_east import (ROOT, OUT, ANNO, GENO, IND, SNP, CHAIN, check, digest, components,
                         read, write, select, require, pair)
from plan import comparison, references, FITS
from measure import FIELDS, pack, log, drop
from observations import Archive
from prepare import stream_aadr
from adaptive import REASONS, PILOT_FILE, PILOT_HASH, apply_quality, cross_fit
from panels import load_panel, moments
from regional import compiler, regional_fit
from stability import execute, RUN_FIELDS


def extract(folder, people):
    for r in read(OUT/"inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            check(folder/r["input_id"], r)
        elif r["input_id"].endswith(".tsv"):
            require(digest(ROOT/r["input_id"]) == r["sha256"], "Changed comparison roster")
    chosen, _, omitted = select(folder/ANNO, folder/IND)
    components(chosen, read(OUT/"relationships.tsv"))
    require(list(chosen) == list(people) and all(people[k] == {f:str(v) for f,v in p.items()}
            for k,p in chosen.items()) and omitted == read(OUT/"excluded.tsv"), "Changed sample")
    with (folder/IND).open() as f:
        n = sum(1 for _ in f)
    with (folder/SNP).open() as f:
        m = sum(1 for _ in f)
    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()]
    return stream_aadr(folder/GENO, n, m, order)


def identity(p, people, out, *, expected_alerts=frozenset({("BOE001","BOE002"), ("IRN23","IRN25")})):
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
    require({pair(r) for r in rows if r["maximum"] <= .65} == expected_alerts, "Review possible duplicates")
    return {pair(r) for r in rows if r["status"] == "hold"}


def path_control(archive, people, out):
    from genetic_kinship import fit_path
    from genetic_kinship.markers import eligible
    maps, summary, scores = [], [], []
    data = {key: getattr(archive, key) for key in ("bp", "cm", "chrom", "tv")}
    data["calls"] = np.column_stack([archive.data[k] for k in CHAIN])
    for name, refs in references(people).items():
        data["ones"], data["zeros"] = (sum((archive.data[k] == v).astype(np.int16) for k in refs)
                                       for v in (1, 0))
        ok = eligible(data["ones"], data["zeros"], data["calls"])
        sizes = dict(background=name, refs=len(refs), eligible=int(ok.sum()),
                     tv_eligible=int((ok & data["tv"]).sum()))
        if not ok.any():
            maps.append(sizes)
            continue
        for start in (0, 1):
            result = fit_path(data, start=start)
            if start == 0:
                maps.append(dict(**sizes, **result["path_markers"][0][0]))
            for key, table in (("path_assessment", summary), ("path_histories", scores)):
                table.extend(dict(background=name, start=start, **r) for r in result[key][0])
    fields = list(dict.fromkeys(k for r in maps for k in r))
    write(out, "maps", [dict.fromkeys(fields, "NA") | r for r in maps])
    require(summary and scores, "No usable reference group for path comparison")
    write(out, "path", summary)
    write(out, "histories", scores)


def screen(name, people, targets, held, raw, snp, tmp, out, workers, reverse, *, omit18=False):
    people = {k:p for k,p in people.items() if k != "BOE002"}
    write(tmp, name, people.values())
    p = load_panel(tmp/(name+".tsv"), pack(tmp, people, raw, snp), snp)
    if name == "neighbors" or omit18:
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
    offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
    pairs = {(offsets[a], offsets[b]): (a,b) for a,b in targets if "BOE002" not in (a,b)}
    for (i,j), key in pairs.items():
        if key in held:
            fit.reason[i,j] = fit.reason[j,i] = 6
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
        status = (REASONS + ("identity_hold",))[fit.reason[i, j]]
        require(((i, j) in scored) == (status == "scored"), "Missing pair")
        rows.append(dict(a=p.rows[i]["master_id"], b=p.rows[j]["master_id"], status=status,
                         overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                         **scored.get((i, j), dict.fromkeys(FIELDS, "NA"))))
    rows.extend(dict(a=a, b=b, status="identity_hold", overlap="NA", tv="NA", **dict.fromkeys(FIELDS, "NA"))
                for a,b in targets if "BOE002" in (a,b))
    write(out, name, sorted(rows, key=pair))
    write(out, name+"_draws", draws, RUN_FIELDS)
    write(out, name+"_windows", windows,
          "a b window start_bp end_bp all_observed all_expected tv_observed tv_expected".split())
    log(name, "complete", len(scored), "scored", len(windows), "recurrent")


def run(archive, builder, out, workers, reverse):
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Use normal mode and the pinned pilot")
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import diagnostic
    require(Path(diagnostic.__file__).resolve().is_relative_to(builder.resolve()), "Unexpected toolkit")
    people = {p["master_id"]:p for p in read(OUT/"people.tsv")}
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=out.parent) as directory:
        tmp = Path(directory)
        snp = archive/SNP
        raw = extract(archive, people)
        log("Verified the public sources and extracted the 298 assays")
        aliases = {r["genetic_id"]:k for k,r in people.items()}
        source = Archive.__new__(Archive)
        source.decode(pack(tmp, people, raw, snp), snp, people, {"study": list(people)}, aliases,
                      sum(int(p["representative"]) for p in people.values()))
        held = identity(source, people, out)
        log("Identity holds", len(held))
        relatives = set(CHAIN) | set(references(people)["with_Levant"])
        require(not any(set(key) <= relatives for key in held), "Review path identities")
        path_control(source, people, out)
        del source
        log("Completed the published four-person path")
        for name in FITS:
            selected, targets = comparison(people, name)
            screen(name, selected, targets, held, raw, snp, tmp, out, workers, reverse)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "builder", "out"):
        cli.add_argument("--" + name, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 13), default=12)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
