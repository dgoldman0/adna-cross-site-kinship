"""Prepare two source contrasts and ancient observation masks for Study 76."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from pattern_atlas.adapters import phase3
from pattern_atlas.models.sampling import deterministic_seed

ATLAS = "e39ac325900de912300afa1157b3caa0007f0d69"
GROUPS = "e365314593a7c16ebb6ec2c1a710c2c8f854a8fe919356d47b9d559ca304c065"
CONTRASTS = {
    "wide": (("CEU", "FIN", "GBR", "IBS", "TSI"), ("CDX", "CHB", "CHS", "JPT", "KHV")),
    "europe": (("FIN", "GBR"), ("TSI", "IBS")),
}
SITES = {"Kunszállás": 52, "Leobersdorf": 102, "Mödling": 318, "Rákóczifalva": 304}
VERSIONS = dict(adaptive_kinship="0.5.0", genetic_kinship="0.2.6", genetic_network="0.9.0")


def check(value, message):
    if not value:
        raise ValueError(message)


def table(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def partition(names, pops, expected):
    # Reproduce the already frozen Atlas modern split, including the rank tie-break.
    ranks = np.empty(len(names), int)
    for pop in sorted(set(pops)):
        ix = sorted(np.flatnonzero(pops == pop), key=lambda j: deterministic_seed("modern|" + names[j]))
        ranks[ix] = np.arange(len(ix)) % 5
    role = np.array(["fit", "select", "select", "validate", "validate"])[ranks]
    for r, counts in expected.items():
        for pop, n in counts.items():
            check(((role == r) & (pops == pop)).sum() == n, "Modern split changed")
    return role


def modern(args):
    """The only stage requiring the HDF5 reader."""
    import h5py
    print(sys.version, np.__version__, h5py.__version__, flush=True)
    manifest = args.atlas / "studies/calibration/inputs.tsv"
    frozen = args.atlas / "audits/modern_patterns.json"
    check(phase3.digest(frozen) == GROUPS, "Different modern definitions")
    desc = json.loads(frozen.read_text())
    pop, names = phase3.donors(args.public, manifest)
    check(len(set(names)) == 1399, "Duplicate donor")
    labels = np.array([pop[n] for n in names])
    roles = partition(names, labels, desc["sample"])
    grid = phase3.marker_grid(args.panel / "markers.snp", desc["pins"]["grid"])
    wins = [desc["windows"][i] for g in desc["groups"] for i in g["windows"]]
    loci = np.array([w["cols"] for w in wins])
    check(loci.shape == (12, 8) and len(np.unique(loci)) == 96, "Overlapping marker definitions")
    blocks = []
    for c in range(1, 23):
        pos, cm, cols, gt = phase3.chromosome(args.public, c, grid[c], pop, names)
        check(len(cols) == desc["aligned"][c-1], "Different marker map")
        for w in wins:
            if w["chrom"] == c:
                check(np.array_equal(cols[np.searchsorted(pos, w["positions"])], w["cols"]), "Map mismatch")
        blocks.append((np.full(len(pos), c), cm, cols, gt))
    chrom, cm, cols, gt = (np.concatenate(parts) for parts in zip(*blocks))
    check(len(cols) == len(set(cols)) == 125036, "Unexpected autosomal overlap")
    # Exact unordered diploid identity on all aligned sites, independent of strand phasing.
    dip = gt.sum(axis=2, dtype=np.uint8).T.copy()
    check(len({hashlib.sha256(row).digest() for row in dip}) == len(names), "Duplicate genotypes")
    np.savez(args.out / "modern.npz", names=names, labels=labels, roles=roles, chrom=chrom, cm=cm,
             cols=cols, gt=gt, loci=loci, target=np.array([w["first_allele"] for w in wins]))
    table(args.out / "patterns.tsv", "group member chrom start_cm sequence positions", [
        (i//4+1, i%4+1, w["chrom"], w["start_cm"], w["sequence"], ",".join(map(str, w["positions"])))
        for i, w in enumerate(wins)])
    print("Verified", len(names), "donors and", len(cols), "markers", flush=True)


def pack(dosage):
    padded = np.pad(dosage, ((0, 0), (0, -dosage.shape[1] % 4)), constant_values=3)
    return np.sum(padded.reshape(len(padded), -1, 4) << np.array([6, 4, 2, 0], np.uint8),
                  axis=2, dtype=np.uint8)


def posterior_lookup(gt, target):
    """Marginalize over pairs of phased eight-marker sequences at each window."""
    from pattern_atlas.models.recognition import TwoCopyModel, two_copy_carrier_posterior
    obs = (np.arange(3**8)[:, None] // 3**np.arange(8)) % 3 - 1
    lookups = []
    for window, state in zip(gt, target, strict=True):
        seq, counts = np.unique(window.reshape(8, -1).T, axis=0, return_counts=True)
        k, = np.flatnonzero((seq == state).all(axis=1))
        check(len(seq) >= 2, "Monomorphic window")
        seq[[1, k]], counts[[1, k]] = seq[[k, 1]], counts[[k, 1]]
        model = TwoCopyModel(seq.astype(float), counts/counts.sum(), error=0.005)
        result = np.concatenate([two_copy_carrier_posterior(o, model)[:, 0]
                                 for o in np.array_split(obs, 32)])
        result[(obs >= 0).sum(axis=1) < 2] = np.nan
        lookups.append(result)
    return np.array(lookups)


def observation_templates(data, release):
    from pattern_atlas.models.dating import parse_dating_distribution
    sex = {}
    with (release / "regional_annotations.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["sex"] in ("M", "F"):
                sex.setdefault(row["master_id"], row["sex"])
    selected, site, spans, bounds, inverted = [], [], [], [], []
    conflicts = []
    for m in data.cohort.members:
        if m.primary_panel != "carpathian_migration":
            continue
        name = (m.registry.get("site") or m.roster.get("site") or "").strip()
        if (m.roster.get("sex") or "").strip() not in ("M", "F") and m.master_id not in sex:
            continue
        for i, prefix in enumerate(SITES):
            if name.startswith(prefix):
                e, l = m.roster.get("early"), m.roster.get("late")
                dist = parse_dating_distribution(m.mean_ce, e, l, m.registry.get("date"))
                check(np.isfinite([dist.lo_ce, dist.hi_ce, dist.mean_ce]).all(), "Invalid date")
                inverted.append(int(dist.source == "panel_early_late" and float(e) > float(l)))
                selected.append(m.panel_row)
                site.append(i)
                spans.append(dist.span_yr)
                check(dist.source != "mean_ce_fallback", "No usable dating interval")
                conflict = not (dist.lo_ce <= m.mean_ce <= dist.hi_ce)
                center = (dist.lo_ce + dist.hi_ce)/2 if conflict else m.mean_ce
                if conflict:
                    conflicts.append((prefix, m.genetic_id, dist.lo_ce, dist.hi_ce, m.mean_ce,
                                      "retain_width_only"))
                bounds.append([(a-center, b-center) for a, b in dist.segments])
    site = np.array(site, int)
    observed = np.bincount(site, minlength=4).tolist()
    print("Selected site templates", observed, flush=True)
    check(observed == list(SITES.values()), "Site counts differ from Study 75")
    check(len(set(selected)) == len(selected), "Repeated observation template")
    intervals = np.zeros((len(site), max(map(len, bounds)), 2))
    for i, segs in enumerate(bounds):
        intervals[i, :len(segs)] = segs
    return np.array(selected), site, np.array(spans), intervals, np.array(inverted), conflicts


def masks(args):
    from pattern_atlas.research.inputs import load_catalog, catalog_pins, toolkit_versions
    from adaptive_kinship.baselines import fit_loco_pca
    from adaptive_kinship.packed import unpack_dosage
    versions = toolkit_versions()
    print(sys.version, np.__version__, versions, flush=True)
    check(versions == VERSIONS, "Check Discovery versions")
    data = load_catalog(args.store, args.panel, args.release)
    z = dict(np.load(args.out / "modern.npz", allow_pickle=False))
    cohort = data.cohort.members
    check(len(cohort) == len({x.master_id for x in cohort}) == len({x.genetic_id for x in cohort}) == 13152,
          "Roster mismatch")
    check(not ({s for x in cohort for s in (x.master_id, x.genetic_id)} & set(z["names"])), "ID overlap")
    rows, site, spans, intervals, inverted, conflicts = observation_templates(data, args.release)
    table(args.out / "date_exceptions.tsv", "site assay_id early_ce late_ce mean_ce action", conflicts)
    check(phase3.digest(args.atlas / "audits/modern_patterns.json") == GROUPS, "Stale definitions")
    inputs = dict(catalog_pins(), phase3_manifest=phase3.MANIFEST, modern_patterns=GROUPS, atlas_commit=ATLAS)
    inputs["regional_annotations"] = phase3.digest(args.release / "regional_annotations.tsv")
    with (args.atlas / "studies/calibration/inputs.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["file"].startswith("ref/chr") or row["file"] in ("population.tsv", "pedigree.txt"):
                inputs[row["file"]] = row["sha256"]
    table(args.out / "inputs.tsv", "input digest", sorted(inputs.items()))
    ix = {col: i for i, col in enumerate(z["cols"])}
    focal = np.array([[ix[col] for col in win] for win in z["loci"]])
    c, cm = z["chrom"], z["cm"]
    include = np.ones(len(c), bool)
    for win in focal:
        include &= ~((c == c[win[0]]) & (cm >= cm[win[0]]-.5) & (cm <= cm[win[-1]]+.5))
    grid = {}
    for k in range(1, 23):
        a = np.flatnonzero(include & (c == k))
        grid[k] = cm[a], a
    packed = pack(z["gt"].sum(axis=2, dtype=np.uint8).T)
    inventory, sources = [], []
    for name, pops in CONTRASTS.items():
        sources_ix = []
        for j, labels in enumerate(pops):
            sets = []
            for r, minimum in [("validate", 40), ("fit", 20), ("select", 20)]:
                ids = np.flatnonzero((z["roles"] == r) & np.isin(z["labels"], labels))
                check(len(ids) >= minimum, f"Too few {name} {r} donors")
                sources.append((name, j, ",".join(labels), r, len(ids)))
                sets.append(ids)
            sources_ix.append(sets)
        training = np.concatenate([a[2] for a in sources_ix])
        pc = fit_loco_pca(packed, grid, training, n_components=1, bin_cm=2.0)
        keep = np.sort(np.r_[focal.ravel(), pc.cols])
        check(len(np.unique(keep)) == len(keep), "Focal overlap")
        check(len(np.unique(c[pc.cols])) == 22, "Missing chromosome")
        # Only a binary observation mask leaves the registry reader.
        mask = unpack_dosage(data.packed, rows, z["cols"][keep]) != 3
        bg = np.searchsorted(keep, pc.cols)
        for i, label in enumerate(SITES):
            s = site == i
            inventory.append((name, label, s.sum(), len(bg), f"{mask[s][:,bg].mean():.6f}",
                              f"{np.median(spans[s]):.2f}", (spans[s] == 0).sum(), inverted[s].sum()))
        lookup = posterior_lookup(z["gt"][focal][:, :, training], z["target"])
        np.savez(args.out / (name+".npz"), chrom=c[keep], cm=cm[keep], bg=bg,
                 focal=np.searchsorted(keep, focal), target=z["target"], lookup=lookup,
                 gt=z["gt"][keep].transpose(1, 2, 0).copy(), site=site, intervals=intervals,
                 mask=mask, mu=pc.mu, sd=pc.sd, v=pc.V[:, 0],
                 founders0=sources_ix[0][0], founders1=sources_ix[1][0],
                 migrants0=sources_ix[0][1], migrants1=sources_ix[1][1])
        print(name, len(bg), "ancestry markers", flush=True)
    table(args.out / "observation_templates.tsv",
          "contrast site n background_snps mean_coverage median_span_years point_dates inverted", inventory)
    table(args.out / "sources.tsv", "contrast source labels role n", sources)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("modern", "masks"))
    for arg in ("panel", "atlas", "out", "public", "release", "store"):
        parser.add_argument("--"+arg, type=Path, required=arg in ("panel", "atlas", "out"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    (modern if args.stage == "modern" else masks)(args)
