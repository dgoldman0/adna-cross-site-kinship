"""Study 82 public panel. Select linked sites without access to network labels."""

import itertools
import json
import sys
from pathlib import Path

import adaptive_kinship
import numpy as np
import pattern_atlas
from generate import array_digest, source_digest
from pattern_atlas.models.recognition import extract_rare_clusters
from sources import community, digest, read, save, study, versions

SEED = 82001
HERE = Path(__file__).resolve().parent
SITES = 1536
BINS = ("short", "middle", "long")
PRIOR = study(81)
ARCHIVE = study(78) / "outputs"


def validate(prep, modern, store, out):
    versions()
    ledger = PRIOR / "outputs/inputs.tsv"
    assert digest(ledger) == "5a9c1122f0531b954586a59d9c50e998fb5f1812940fd2800936bbbf5ae8fcd9"
    rows = read(ledger)
    pins = {r["input"]: r["sha256"] for r in rows}
    assert digest(ARCHIVE / "inputs.tsv") == pins["inputs.tsv"]
    assert digest(modern) == pins["modern.npz"]
    assert digest(store / "manifest.json") == pins["manifest.json"]
    assert source_digest(Path(pattern_atlas.__file__).parent, ["."]) == pins["pattern_atlas"]
    assert source_digest(Path(adaptive_kinship.__file__).resolve().parents[1],
                         ["adaptive_kinship", "genetic_network", "genetic_kinship"]) == pins["Discovery"]
    assert array_digest(prep / "europe.npz") == pins["europe.npz"]
    for r in read(ARCHIVE / "inputs.tsv"):
        name = r["input"]
        if name in ("masks.npz", "grid.npz", "roster.json"):
            check = digest if name.endswith("json") else array_digest
            assert check(prep / name) == r["sha256"]
            rows.append(r)
    assert digest(PRIOR / "regions.cpp") == "307fd74c856ca0fc6971b3d5803a55b69d30b31e4b785184080e2cc0d0c646d5"
    assert digest(PRIOR / "outputs/donors.tsv") == "b7c953a12270475c398365b221c06dbc9c783a83c9771302a3e4ca9a6ddaa86c"
    files = [ledger, PRIOR / "outputs/donors.tsv", PRIOR / "regions.cpp", PRIOR / "evidence.py",
             PRIOR / "generate.py", study(73) / "outputs/all_rare_haplotypes.tsv", HERE / "DESIGN.md",
             HERE / "PHASE_DESIGN.md"]
    own = [(str(p.relative_to(HERE.parent)), "Repository", digest(p)) for p in files]
    save(out / "inputs.tsv", "input source sha256",
         [(r["input"], r["source"], r["sha256"]) for r in rows] + own)


def templates(prep, d, cols, out):
    """Look up masks, using only site and binary coverage at the earlier 2,801 markers."""
    roster = json.loads((prep / "roster.json").read_text())
    assert len(roster) == len({r["mid"] for r in roster}) == 13152
    sites = [s.casefold() for s in community.SITES]
    candidates = [(r["i"], j) for r in roster if r["panel"] == "carpathian_migration"
                  for j, s in enumerate(sites) if r["site"].split("|")[-1].startswith(s)]
    indices, lib = map(np.array, zip(*candidates))
    with np.load(prep / "masks.npz") as masks, np.load(prep / "grid.npz") as grid:
        columns = np.concatenate([grid[str(c)][1] for c in range(1, 23)]).astype(int)
        assert (np.diff(columns) > 0).all()
        full = np.hstack([np.unpackbits(masks[str(c)][indices], axis=1,
                                       count=grid[str(c)].shape[1]) for c in range(1, 23)])
    old = np.searchsorted(columns, d["cols"])
    new = np.searchsorted(columns, cols)
    assert np.array_equal(columns[old], d["cols"]) and np.array_equal(columns[new], cols)
    index = {(j, v.tobytes()): i for i, (j, v) in enumerate(zip(lib, full[:, old]))}
    assert len(index) == len(indices)
    chosen = np.array([index[j, x.tobytes()] for j, x in zip(d["site"], d["mask"].astype("u1"))])
    assert len(np.unique(chosen)) == 776
    selected = indices[chosen]
    keep = np.array([not roster[i]["hold"] for i in selected])
    assert keep.sum() == 772 and all(roster[i]["i"] == i for i in selected)
    mask = full[chosen[keep]][:, new].astype(bool)
    save(out / "masks.tsv", "template site roster_index held",
         [(i, j, row, int(not ok)) for i, (j, row, ok) in enumerate(zip(d["site"], selected, keep))])
    return mask, d["site"][keep]


def inventory(store, z, freq, out):
    clusters = {c.cluster_id: c for c in extract_rare_clusters(
        pattern_atlas.AtlasStore.load(store, load_profiles=False, load_incidences=False))}
    regions = {}
    for r in read(study(73) / "outputs/all_rare_haplotypes.tsv"):
        if r["primary_class"] == "regional_lineage_marker":
            regions.setdefault(r["cluster_id"], []).append(r["hap_id"])
    index = {v: i for i, v in enumerate(z["cols"])}
    rows, selected = [], []
    for key, haps in sorted(regions.items()):
        c = clusters[key]
        aligned = [index[v] for v in c.cols if v in index]
        good = [i for i in aligned if 0 < freq[i] < 1]
        pairs = list(itertools.combinations(good, 2))
        selected.extend(pairs)
        rows.append((key, ",".join(haps), c.chrom, c.n_markers, len(aligned), len(good),
                     len(pairs), ",".join(str(z["cols"][i]) for i in good) or "NA"))
    assert len(rows) == 449 and sum(len(v) for v in regions.values()) == 452
    assert sum(r[6] > 0 for r in rows) == 54
    save(out / "atlas.tsv", "cluster haplotypes chr total aligned variable pairs variable_columns", rows)
    return np.array(selected)


def stretches(z, d, ref, freq):
    # A cube of three offsets gives three perfect matchings on the same eight triplets.
    offsets = ((np.arange(8)[:, None] >> np.arange(3)) & 1) @ np.array([.25, .76, 1.96])
    rng = np.random.default_rng(SEED)
    allowed = ~np.isin(z["cols"], d["cols"]) & (np.minimum(freq, 1 - freq) >= .05)
    first, other = [], []
    for c in range(1, 23):
        ix = np.flatnonzero((z["chrom"] == c) & allowed)
        pos = z["cm"][ix]
        origin = np.arange(pos[0], pos[-1], .025)
        t = origin[:, None] + offsets
        n = np.searchsorted(pos, t + .095) - np.searchsorted(pos, t - .095)
        choices = origin[n.min(1) >= 3]
        possible = []
        while len(choices):
            triplets = []
            for target in choices[0] + offsets:
                ranks = np.argsort(abs(pos - target), kind="stable")[:3]
                assert np.all(abs(pos[ranks] - target) <= .095 + 1e-9)
                three = np.sort(ix[ranks])
                corr = np.corrcoef(ref[three].reshape(3, -1))
                a, b = max(itertools.combinations(range(3), 2), key=lambda p: abs(corr[p]))
                triplets.append((*three[[3-a-b, a, b]], int(corr[a, b] < 0), abs(corr[a, b])))
            possible.append(triplets)
            choices = choices[choices >= choices[0] + 3.5]
        first.append(possible.pop(rng.integers(len(possible))))
        other.extend(possible)
    chosen = first + [other[i] for i in rng.choice(len(other), 64 - len(first), replace=False)]
    blocks = np.array(sorted(chosen, key=lambda stretch: min(stretch[0][:3]))).reshape(512, 5)
    assert np.unique(blocks[:, :3]).size == SITES
    return blocks


def build(prep, modern, store, root):
    out = root / "out"
    out.mkdir(exist_ok=True, parents=True)
    validate(prep, modern, store, out)
    z, d = [dict(np.load(f)) for f in (modern, prep / "europe.npz")]
    donors = read(PRIOR / "outputs/donors.tsv")
    ref_ids, ts, es, tn, en = [np.fromstring(v["donor_indices_in_preparation"], sep=",", dtype=int)
                               for v in donors]
    all_ids = np.r_[ref_ids, ts, tn, es, en]
    assert len(np.unique(all_ids)) == len(all_ids) == 304
    assert np.array_equal(np.sort(ref_ids), np.sort(d["training"]))
    assert len(np.unique(z["names"])) == len(z["names"]) == 1399
    assert np.array_equal(z["gt"][np.searchsorted(z["cols"], d["cols"])].transpose(1, 2, 0), d["gt"])
    ref = z["gt"][:, ref_ids]
    freq = ref.mean((1, 2))
    atlas = inventory(store, z, freq, out)
    blocks = stretches(z, d, ref, freq)
    tri = blocks[:, :3].astype(int)
    back = np.searchsorted(z["cols"], d["cols"][d["bg"]])
    keep = np.unique(np.r_[back, tri.ravel(), atlas.ravel()])
    assert np.intersect1d(back, tri).size == 0 and len(back) == 1710
    cols = z["cols"][keep]
    chrom, cm = z["chrom"][keep], z["cm"][keep].astype(float)
    gt = z["gt"][keep].transpose(1, 2, 0).copy()
    assert (gt >= 0).all() and (gt <= 1).all()
    assert len(np.unique(gt[all_ids].sum(1), axis=0)) == 304
    mask, site = templates(prep, d, cols, out)
    bg = np.searchsorted(keep, back)
    pairs = np.searchsorted(keep, atlas).astype("i")
    ix = np.searchsorted(keep, tri)
    save(out / "sites.tsv", "index column chr cm reference_frequency callability background focal regional",
         [(j, v, chrom[j], "%.12f" % cm[j], round(float(freq[keep[j]]), 8),
           round(float(mask[:, j].mean()), 8), int(j in bg), int(j in ix), int(j in pairs))
          for j, v in enumerate(cols)])
    save(out / "blocks.tsv", "block stretch chr anchor b c flip_c abs_correlation",
         [(i, i // 8, chrom[a], a, b, c, int(f), round(r, 8))
          for i, ((a, b, c), (_, _, _, f, r)) in enumerate(zip(ix, blocks))])
    windows = []
    for k, name in enumerate(BINS):
        for i in range(512):
            j = i ^ (1 << k)
            if j < i:
                continue
            dist = cm[ix[j]][:, None] - cm[ix[i]]
            assert chrom[ix[j, 0]] == chrom[ix[i, 0]] and dist.min() > 0
            windows.append([name, i, j, round(dist.min(), 9), round(dist.mean(), 9), round(dist.max(), 9)])
    save(out / "windows.tsv", "distance first second min_cm mean_cm max_cm", windows)
    pos, ends = np.empty(len(keep)), np.empty(22)
    start = 0.
    for c in range(1, 23):
        part = chrom == c
        track = cm[part]
        end = start + (track[-1] - track[0]) / 100
        pos[part] = np.minimum(np.nextafter(end, 0), start + (track - track[0]) / 100)
        ends[c-1] = start = end
    assert (np.diff(pos) >= 0).all()
    size = len(keep)
    source = (PRIOR / "regions.cpp").read_text()
    constants = "words = 44, sites = 2801"
    assert source.count(constants) == 1
    (root / "regions82.cpp").write_text(source.replace(constants, f"words = {(size+63)//64}, sites = {size}"))
    np.savez(root / "panel.npz", gt=gt, freq=freq[keep], ref=ref_ids, south=[ts, es], north=[tn, en],
             chrom=chrom, pos=pos, ends=ends, mask=mask, site=site, bg=bg, pairs=pairs,
             tri=ix, flip=blocks[:, 3].astype("i1"), mu=d["mu"], sd=d["sd"], v=d["v"])
    print("Prepared", size, "sites,", len(atlas), "Atlas pairs,", len(site), "masks", flush=True)


if __name__ == "__main__":
    build(*map(Path, sys.argv[1:]))
