"""Recover the preselected intervals and check the two public burials."""
from concurrent.futures import ThreadPoolExecutor
import tempfile

import numpy as np

from toolkit import OUT, result_path
from adaptive import profile as chromosome_ratios
from epi_alignments import compile_counter, panel_targets, source, stream
from epi_reads import quality_records
from marianas_download import CACHE, FILES, IDS, LIBRARIES, PROJECT
from panels import digest, read
from pedigree_scan import ROSTER, FAMILIES, CONTROLS, archive_data
from regional_segments import frozen_context
from saipan import library_groups
from saipan_regions import STUDIES, decode, intersection
from saipan_selection import omitted
from saipan_stats import analyze, profile, target_sites

PAIR = tuple(k+".AG" for k in IDS)
RELATIVE = "I24507.AG"
CHROMS = (15, 22)


def focal(r):
    return (r["id1"], r["id2"]) == PAIR


def local(r):
    return r["period"] == "late" and (r["country"] == "Guam" or "Saipan" in r["locality"])


def groups(bam, person):
    return library_groups(bam, person, LIBRARIES[IDS.index(person)])


def specimens():
    roster = read(ROSTER)
    out = []
    for i, pid in enumerate(IDS):
        row, = [r for r in roster if r["master_id"] == pid and r["role"] == "PRIMARY"]
        if (row["genetic_id"] != PAIR[i] or ("P8348", "P8410")[i] not in row["skeletal_code"]
                or row["sex"] != "FM"[i] or ("Naton Beach", "Saipan")[i] not in row["locality"]
                or row["mt_haplo"] != ("E1a1b", "E2a")[i] or not local(row)
                or row["y_haplo"] != ("n/a (female)", "O-BY164485")[i]
                or row["aadr_family_rel"] != ("..", "2.5d:I24507:I24607")[i]
                or row["damage"] != "0" or row["udg"] != "ds.half" or row["assessment"] != "Pass"
                or row["full_date"] != ("1200-1650 CE", "1300-1650 CE")[i]):
            raise ValueError("Specimen, date, family or quality changed")
        out.append({f: row[f] for f in ("genetic_id", "master_id", "skeletal_code", "sex", "locality",
                                       "lat", "lon", "mt_haplo", "y_haplo", "full_date", "aadr_family_rel", "doi")})
    return out


def targets(saved):
    forward = {s: decode(saved[s]["baseline"]) for s in STUDIES}
    common = intersection(*forward.values())
    if common != [(15, 4766, 8865), (22, 4594, 6913)]:
        raise ValueError("Changed regional overlap")
    spans = {f"chr{c}": (c, x, y) for c, x, y in common}
    for s, votes in zip(STUDIES, (3, 5), strict=True):
        row = saved[s]
        if (row["trigger"] != "0" or row["joint"] != "1" or row["evidence"] != "unstable"
                or int(row["priority_votes"]) != votes):
            raise ValueError("Original screen changed")
        spans.update({f"{s}{c}": (c, x, y) for c, x, y in forward[s]})
        spans["window_"+s], = decode(row["priority_window"])
    return forward, spans


def screen(s, p, snp, row):
    prior, = [r for r in read(OUT/f"regional/{s}/checks.tsv") if focal(r)]
    use = p.retained if s == "pooled" else p.retained_late
    n, tv = int(use.sum()), int((use & p.tv).sum())
    if (n, tv) != (int(prior["overlap"]), int(prior["tv"])):
        raise ValueError("Original mask changed")
    panel, result, _ = frozen_context(s, snp)
    names = [r["genetic_id"] for r in panel.rows]
    ratios = chromosome_ratios(panel, result, *(names.index(k) for k in PAIR))
    if len(ratios) != 22 or None in ratios or max(abs(v-.5) for v in ratios) < .12:
        raise ValueError("Incomplete profile or possible duplicate")
    return dict(study=s, overlap=n, tv=tv, ratio=row["ratio"], trigger=row["trigger"],
                votes=row["priority_votes"], density_votes=row["density_votes"],
                **{f"chr{i}": v for i, v in enumerate(ratios, 1)})


def identities(p, samples, data, quality):
    """Retain the initial decision and independently check each chromosome's best label."""
    comparisons = []
    for name, sample, row in zip(PAIR, samples, quality, strict=True):
        n, agree = row["archive_homo_sites"], row["concordant"]
        row.update(required=100000, passes=int(n >= 100000 and agree >= .95*n))
        homo = np.isin(sample.g, [0, 2])
        total = same = 0
        for c in range(1, 23):
            sites = np.flatnonzero(homo & (p.chrom == c))
            genotypes = sample.g[sites]//2
            values = []
            for k, v in data.items():
                calls = v[sites]
                observed = int((calls < 2).sum())
                matches = int((calls == genotypes).sum())
                if observed == 0:
                    raise ValueError("Missing chromosome in identity control")
                values.append((matches/observed, k, matches, observed))
            values.sort(reverse=True)
            (rate, best, a, b), (alt, runner, x, y) = values[:2]
            if best != name or rate < .95 or rate <= alt or len(values) != 120:
                raise ValueError(f"Identity control failed for {name} on chromosome {c}")
            total += b
            same += a
            comparisons.append(dict(person=name, chrom=c, comparisons=len(values), matched=a,
                                    observed=b, agreement=round(rate, 8), runner=runner, next_matched=x,
                                    next_observed=y, next_agreement=round(alt, 8)))
        if (total, same) != (n, agree):
            raise ValueError("Chromosome and genome identity checks disagree")
    if [r["passes"] for r in quality] != [0, 1]:
        raise ValueError("Original identity outcome changed")
    return comparisons


def measure(snp, workers, pilot):
    tables = dict(specimens=specimens(), sources=read(OUT/"pacific/sources.tsv"))
    for name, path in [("controls", CONTROLS), ("background/families", FAMILIES),
                       *((n, result_path(n+".tsv")) for n in ("stability/pairs", "stability/draws",
                          "regional/pooled/checks", "regional/late/checks"))]:
        tables["sources"].append(dict(input_id=name+".tsv", size_bytes=path.stat().st_size,
                                      sha256=digest(path)))
    pairs, draws = (read(result_path(f"stability/{s}.tsv")) for s in ("pairs", "draws"))
    saved = {r["study"]: r for r in pairs if focal(r)}
    forward, spans = targets(saved)
    p = panel_targets(snp, IDS, local, 118)
    tables["screening"] = [screen(s, p, snp, saved[s]) for s in STUDIES]
    tables["intervals"], inside, outside, ticks = target_sites(p, forward, spans, {"both": set()})
    tables["selections"], selection = omitted(p, pairs, draws, pilot, focal)
    windows = tuple((c, int(np.median(p.bp[inside[f"chr{c}"]]))-125000) for c in CHROMS)
    with ThreadPoolExecutor(workers) as pool, tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        files = list(pool.map(lambda item: source(item, CACHE, PROJECT), FILES))
        tables["inputs"] = files
        counter = compile_counter(tmp)
        jobs = [pool.submit(stream, person, CACHE/row["input_id"], counter, p,
                            read_groups=groups, extra_windows=windows)
                for person, row in zip(IDS, files[::2], strict=True)]
        people = [j.result() for j in jobs]
    tables["recounts"] = [dict(person=s.person, **r) for s in people for r in s.checks]
    samples = [profile(s.counts, p.minor_first) for s in people]
    archive = archive_data(p, local, PAIR, 120)
    tables["quality"] = quality_records(p, people, samples)
    tables["identity"] = identities(p, samples, archive[1], tables["quality"])
    print("Original QC", [r["passes"] for r in tables["quality"]],
          "chromosome identity checks passed, exploratory reads only", flush=True)
    for row, s, v, lib in zip(tables["quality"], people, samples, LIBRARIES, strict=True):
        row.update(library=lib, groups=len(s.groups),
                   first=int(v.a.sum()), second=int(v.b.sum()), other=int(v.other.sum()))
    analyze(p, people, *samples, inside, outside, ticks, tables, selection)
    print("Checked read inputs and measured fixed intervals", flush=True)
    return tables, p, samples, inside, archive
