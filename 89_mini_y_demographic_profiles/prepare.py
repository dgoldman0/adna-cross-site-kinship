"""Prepare masked chromosomes, exact Atlas states and independent history tables."""
import argparse
from collections import defaultdict
import gzip
import json
import platform
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from audits import mini_y_prepare as atlas
from genetic_network.chronology import calendar, read_dates
from genetic_network.model import Panel
from pattern_atlas import __version__ as atlas_version
from pattern_atlas.adapters.discovery import toolkit_versions, unpack_dosage
from pattern_atlas.builders.partition import _normalize_site
from pattern_atlas.models.baselines import fit_loco_pca, project_pca_ridge
from pattern_atlas.models.recognition import (
    em_frequency_subset, extract_rare_clusters, fit_rare_cluster,
    masked_carrier_posterior, polarize_minor_draws,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.inputs import catalog_pins, load_catalog

from profiles import CENSUS, DESIGN, ROOT, SCALES, assign_roles, groups, regularize, require, sha

sys.path.insert(0, str(ROOT.parent / "86_mini_y_lineage_benchmark"))
from run_study86 import REGIONS_12, _classify_region_12, _classify_udg, _site_bucket  # noqa: E402

START = monotonic()


def log(message):
    print(f"{monotonic()-START:.1f}s {message}", flush=True)


def inputs(args):
    versions = toolkit_versions()
    log(f"Discovery packages {versions}, pattern_atlas {atlas_version}")
    require(versions == atlas.VERSIONS and atlas_version == "0.1.0", "Toolkit mismatch")
    require(sha(ROOT/"DESIGN.md") == DESIGN, "Study design changed")
    pins = catalog_pins()
    paths = dict(mini_y_summary=args.census/"summary.json", mini_y_evidence=args.census/"evidence.json.gz",
                 atlas_preparation=Path(atlas.__file__), network=args.release/"merged.jsonl",
                 pedigrees=args.release/"context/merged/pedigrees.jsonl",
                 relationships=args.release/"context/merged/relationships.tsv",
                 calendar=args.release/"context/merged/date_overrides.tsv",
                 study86=ROOT.parent/"86_mini_y_lineage_benchmark/run_study86.py",
                 classifier=ROOT.parent/"73_regional_lineage_markers/classify_lineage_markers.py")
    pins.update({key: sha(path) for key, path in paths.items()})
    require(pins["mini_y_summary"] == CENSUS, "Unexpected census summary")
    prior = json.loads(paths["mini_y_summary"].read_bytes())
    require(pins["mini_y_evidence"] == prior["evidence_sha256"], "Changed evidence")
    require(pins["atlas_preparation"] == "273a8e66f9b87066daa314cf4777ecbc2d5562694a1ad1649271d697dbb6c7c1"
            and pins["classifier"] == atlas.CLASSIFIER
            and pins["study86"] == "e93a7dfc098ed9e62ec296953dc24e185883239b5f639cf62f00fb6b285b95b2",
            "Unexpected source code")
    census = json.loads(gzip.decompress(paths["mini_y_evidence"].read_bytes()))["panels"]["clean"]
    cat = load_catalog(args.store, args.panel, args.release)
    require(cat.versions == versions and len(cat.cohort.members) == 13152, "Catalog identity")
    a, b, _ = atlas.representatives(cat.cohort, args.release)
    require((len(a), len(b), len(census["keys"])) == (7999, 587, 93), "Sample changed")
    runtime = dict(**versions, pattern_atlas=atlas_version, numpy=np.__version__,
                   python=platform.python_version())
    return cat, np.r_[a, b], census, dict(pins=pins, runtime=runtime)


def roster(cat, rows, release):
    panel = Panel.read(release/"merged.jsonl")
    people = [cat.cohort.members[k] for k in rows]
    births = {}
    for row in map(json.loads, (release/"context/merged/pedigrees.jsonl").read_text().splitlines()):
        require(row["release"] == panel.digest, "Pedigree release")
        if row["kind"] == "birth":
            require(row["person"] not in births, "Duplicate birth record")
            births[row["person"]] = row
    dates, audit = calendar(panel.people, births,
                            read_dates(release/"context/merged/date_overrides.tsv"), panel.digest)
    times = [dates[p.genetic_id] for p in people]
    def site(p):
        x = _site_bucket(str(p.registry.get("site") or ""))
        return "" if x.casefold() in ("unknown", "na", "..") else _normalize_site(x)
    # Apply the same alias to every spelling in the same original site partition.
    aliases = defaultdict(set)
    for p in cat.cohort.members:
        aliases[p.site_id].add(site(p))
    labels = np.array([min(aliases[p.site_id], key=lambda s: (len(s), s)) for p in people])
    country = np.array([p.country(prefer_registry=False) or "Unknown" for p in people])
    region = np.array([REGIONS_12[_classify_region_12(p.owning_panel, c)]
                       for p, c in zip(people, country)])
    data = dict(master=np.array([p.master_id for p in people]), assay=np.array([p.assay for p in people]),
                genetic=np.array([p.genetic_id for p in people]), site=labels,
                atlas_site=np.array([p.site_id for p in people]), region=region, country=country,
                treatment=np.array([_classify_udg(p) for p in people]),
                first=np.array([t.first if t else np.nan for t in times], dtype=float),
                last=np.array([t.last if t else np.nan for t in times], dtype=float),
                mean=np.array([p.mean_ce for p in people]),
                date_source=np.array([audit[p.genetic_id][0] for p in people]),
                period=np.array([horizon_index(p.mean_ce) for p in people]),
                role=assign_roles(labels, np.arange(len(rows)) < 7999))
    for name in ("master", "genetic"):
        require(len(set(data[name])) == len(rows), "Repeated " + name)
    require(not np.any(data["first"] > data["last"]), "Inverted dates")
    return data


def local_models(cat, rows, panel, data):
    clusters = {cl.cluster_id: cl for cl in extract_rare_clusters(cat.store)}
    selected = []
    models = []
    variants = {}
    log("Rebuilding strict mini-Y calls")
    for key in panel["keys"]:
        cid, suffix = key.split(":h")
        cl, state = clusters[cid], int(suffix)
        raw = unpack_dosage(cat.packed, cat.cohort.panel_rows, cl.cols)
        draws = polarize_minor_draws(single_draws(raw), cl.minor_draws)
        model = fit_rare_cluster(draws[cat.cohort.catalog], cl.p_ref_minor, max_k=2)
        spec = dict(kind="rare_pair", draws=draws, model=model, state_idx=state)
        post, frac, _ = masked_carrier_posterior(spec, rows)
        minors = (draws[rows] == 1).sum(axis=1)
        selected.append(((post >= .80) & (frac >= .5) & (minors >= 2),
                         (post <= .05) & (frac >= .5) & (minors == 0)))
        models.append((cl, draws[rows], model, state))
        for k, col in enumerate(cl.cols):
            variants[col] = (cl.chrom, draws[rows, k])
    cols = sorted(variants)
    chrom = np.array([cl.chrom for cl, *_ in models])
    require(chrom.tolist() == panel["chrom"], "Wrong state order")
    require(set(cols) <= set(int(k) for _, ids in cat.tv.values() for k in ids), "Non-TV marker")
    hits, negative = np.stack(selected, axis=-1)
    observed = [[int(i < 7999), int(data["atlas_site"][i]), int(data["period"][i]),
                 np.flatnonzero(h).tolist()] for i, h in enumerate(hits) if h.any()]
    require(observed == panel["observations"], "Strict census mismatch")
    data.update(hit=hits, negative=negative, chrom=chrom, keys=np.array(panel["keys"]),
                peak=np.array(panel["peaks"]), snp_col=np.array(cols),
                snp_chr=np.array([variants[k][0] for k in cols]),
                variant=np.column_stack([variants[k][1] for k in cols]),
                breadth=np.array([len(set(chrom[h])) for h in hits]),
                width=np.array([cl.n_markers for cl, *_ in models]))
    log(f"Matched all {len(observed)} nonempty rows and {len(rows)-len(observed)} empty rows")
    return models


def histories(data, models):
    def frequency(ix):
        states, counts = [], []
        for _, draws, model, k in models:
            x = draws[ix]
            counts.append((x >= 0).any(axis=1).sum())
            states.append(em_frequency_subset(x, model)[k-1])
        raw = data["variant"][ix]
        n = (raw >= 0).sum(axis=0)
        return np.r_[states, (raw == 1).sum(axis=0)/np.maximum(1, n)], np.r_[counts, n]

    pooled, total = frequency(np.flatnonzero(data["role"] == "history"))
    data.update(pooled=pooled, total=total)
    for scale in SCALES:
        cells = groups(data, scale)
        log(f"{scale} cells {len(cells)}")
        freq, obs = (np.stack(a, axis=1) for a in zip(*(frequency(ix) for ix in cells.values())))
        sizes = np.array(list(map(len, cells.values())))
        data[scale+"_freq"] = freq
        data[scale+"_n"] = obs
        data[scale+"_mass"] = regularize(freq, obs, pooled, sizes)


def background(cat, rows, models, data):
    # Store small pair matrices only for people with qualifying states.
    pool = np.flatnonzero(np.isin(data["role"], ("calibration", "evaluation")) & data["hit"].any(axis=1))
    indices = np.full(len(rows), -1, dtype=int)
    indices[pool] = np.arange(len(pool))
    data["local"] = indices
    rr = cat.cohort.panel_rows[cat.cohort.reference]
    scored = cat.cohort.panel_rows[rows[pool]]
    fields = defaultdict(list)
    for fold in (1, 0):
        tv = {}
        for c, (cm, cols) in sorted(cat.tv.items()):
            if c % 2 != fold:
                continue
            keep = np.ones(len(cols), dtype=bool)
            for cl, *_ in models:
                if cl.chrom == c:
                    keep &= (cm < cl.start_cm-2) | (cm > cl.end_cm+2)
            tv[c] = cm[keep], cols[keep]
        cols = np.concatenate([x[1] for x in tv.values()])
        require(not np.intersect1d(cols, data["snp_col"]).size, "Unmasked locus")
        log(f"Projecting {len(scored)} carriers using chromosome parity {fold}")
        axes = fit_loco_pca(cat.packed, tv, rr, n_components=20)
        pc, coverage = project_pca_ridge(cat.packed, scored, axes)
        active = data["role"][pool] == "calibration"
        pc = (pc - pc[active].mean(axis=0)) / pc[active].std(axis=0)
        require(np.isfinite(pc).all(), "Nonfinite axis")
        numer = np.zeros((len(pool), len(pool)))
        overlap = np.zeros_like(numer)
        used = []
        for start in range(0, len(cols), 4096):
            block = cols[start:start+4096]
            ref = single_draws(unpack_dosage(cat.packed, rr, block))
            n = (ref >= 0).sum(axis=0)
            p = (ref == 1).sum(axis=0)/np.maximum(n, 1)
            keep = (n >= .40*len(rr)) & (np.minimum(p, 1-p) >= .05)
            p = p[keep]
            calls = single_draws(unpack_dosage(cat.packed, scored, block[keep]))
            ok = (calls >= 0).astype(float)
            standardized = ok*(calls-p)/np.sqrt(p*(1-p))
            numer += standardized @ standardized.T
            overlap += ok @ ok.T
            used.extend(block[keep].tolist())
        require(np.max(overlap) <= len(used), "Invalid observation count")
        label = "odd" if fold else "even"
        data[label+"_cols"] = np.asarray(used, dtype=np.int64)
        data[label+"_axes"] = axes.cols
        fields["pc"].append(pc)
        fields["coverage"].append(coverage)
        fields["genetic_score"].append(numer/np.maximum(1, overlap))
        fields["overlap"].append(overlap.astype(int))
        log(f"{label}: {len(used)} affinity and {len(axes.cols)} ancestry markers")
    data.update({k: np.stack(v) for k, v in fields.items()})
    require(not np.intersect1d(np.r_[data["odd_cols"], data["odd_axes"]],
                               np.r_[data["even_cols"], data["even_axes"]]).size, "Fold leak")


def main():
    parser = argparse.ArgumentParser()
    for arg in ("release", "store", "panel", "census", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    args = parser.parse_args()
    cat, rows, panel, meta = inputs(args)
    data = roster(cat, rows, args.release)
    log(str(dict(zip(*np.unique(data["role"], return_counts=True)))))
    models = local_models(cat, rows, panel, data)
    histories(data, models)
    background(cat, rows, models, data)
    args.out.mkdir(parents=True, exist_ok=False)
    np.savez(args.out/"study.npz", **data)
    meta["pins"]["prepared"] = sha(args.out/"study.npz")
    meta["pins"]["prepare.py"] = sha(Path(__file__))
    meta["pins"]["profiles.py"] = sha(ROOT/"profiles.py")
    (args.out/"input.json").write_text(json.dumps(meta, sort_keys=True, indent=2)+"\n")
    log("Prepared study inputs")


if __name__ == "__main__":
    main()
