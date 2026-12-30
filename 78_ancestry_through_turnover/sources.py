"""Public inputs for the four population tests. No route or affinity scoring."""

import csv
import importlib.util
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_loco_pca
from genetic_network.pedigrees.groups import connected_components
from pattern_atlas.adapters.discovery import (
    read_intervals,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.adapters.phase3 import digest
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import load_catalog
from pattern_atlas.research.patterns import index_patterns

ROOT = Path(__file__).resolve().parents[1]


def study(n):
    return next(ROOT.glob(f"{n}_*"))


def script(n, name):
    spec = importlib.util.spec_from_file_location("study" + str(n), study(n) / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


four = script(80, "verify_design")
ancient = script(72, "prepare")
region = script(73, "classify_lineage_markers")
community = script(76, "prepare")
WE = "hpat_685c92bd9ef3"


def versions():
    import scipy

    v = toolkit_versions()
    print(sys.version, np.__version__, scipy.__version__, v, flush=True)
    assert v == community.VERSIONS


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, header, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    community.table(path, header, rows)


def definitions(store, graph, modern, out, pos):
    pat = json.loads(four.checked(graph, four.GRAPH))["patterns"]
    rows = read(study(80) / "definition_triples.tsv")
    ids = {r[k] for r in rows if r["common_endpoint_chromosomes"] == "0" for k in "abc"}
    needed = sorted({v for k in ids | {four.PARENT, WE} for v in pat[k]})
    idx = index_patterns(store)
    wins = {v: (w, i + 1) for ww in idx.windows.values() for w in ww for i, v in enumerate(w["vids"])}
    comb = {w["vid"]: w["parts"] for ww in idx.combinations.values() for w in ww}
    rare = {w.cluster_id: w for ww in idx.clusters.values() for w in ww}
    bad = [
        (int(r["chrom"]), int(r["bp_start"]), int(r["bp_end"]))
        for r in read(study(73) / "outputs/all_rare_haplotypes.tsv")
        if r["primary_class"] in ("structural_or_pericentromeric", "deep_ooa_or_pre_lgm")
    ]
    terms, info = {}, []
    aligned = set(modern["cols"].tolist())
    for key in needed:
        tok = key.split(":")
        blocks = []
        if tok[0] == "lc":
            parts = [wins[x] for x in comb[tok[1]]]
        elif tok[0] == "sld":
            w, first = wins[tok[1]]
            assert first == 1
            parts = [(w, int(tok[2][1:]))]
        else:
            cl = rare[tok[0]]
            chrom = cl.chrom
            blocks = [dict(cols=cl.cols.tolist(), start=cl.start_cm, end=cl.end_cm)]
            parts = []
        for w, target in parts:
            chrom = store.vertices[w["vids"][0]].chrom
            blocks.append(
                dict(
                    cols=w["cols"].tolist(),
                    start=w["start_cm"],
                    end=w["end_cm"],
                    theta=w["seq"].tolist(),
                    p=w["p_ref"].tolist(),
                    target=int(target),
                )
            )
        cols = [x for w in blocks for x in w["cols"]]
        assert len(set(cols)) == len(cols)
        bp = [pos[x] for x in cols]
        flag = any(c == chrom and a <= max(bp) and b >= min(bp) for c, a, b in bad)
        terms[key] = dict(chrom=int(chrom), blocks=blocks, flag=flag)
        info.append(
            (
                key,
                chrom,
                min(bp),
                max(bp),
                len(blocks),
                len(cols),
                len(set(cols) & aligned),
                sum(set(w["cols"]) <= aligned for w in blocks),
                int(flag),
                int(key in pat[four.PARENT]),
                int(key in pat[four.GROUP]),
                int(key in pat[WE]),
                int(any(key in pat[x] for x in ids)),
            )
        )
    save(
        out / "markers.tsv",
        "state chr start_bp end_bp blocks markers aligned full_blocks flagged parent quartet west routes",
        info,
    )
    obj = dict(
        terms=terms,
        patterns={x: pat[x] for x in sorted(ids | {four.PARENT, four.GROUP, WE})},
        triples=[[r[k] for k in "abc"] for r in rows if r["common_endpoint_chromosomes"] == "0"],
    )
    (out / "terms.json").write_text(json.dumps(obj, sort_keys=True))
    return terms


def genetic_inputs(d, z, terms, release, out):
    templates, site, _, intervals, _, conflicts = community.observation_templates(d, release)
    assert len(conflicts) == 9
    c, cm, col = z["chrom"], z["cm"], z["cols"]
    use = [r["state"] for r in read(out / "markers.tsv") if "1" in (r["parent"], r["routes"])]
    fc = np.unique([v for k in use for w in terms[k]["blocks"] for v in w["cols"]])
    ok = np.isin(col, fc)
    background = ~ok
    for k in use:
        t = terms[k]
        background &= ~(
            (c == t["chrom"]) & (cm >= t["blocks"][0]["start"] - 2) & (cm <= t["blocks"][-1]["end"] + 2)
        )
    grid = {}
    for i in range(1, 23):
        a = np.flatnonzero(background & (c == i))
        grid[i] = cm[a], a
    packed = community.pack(z["gt"].sum(axis=2, dtype=np.uint8).T)
    for name, (left, right) in community.CONTRASTS.items():
        if name == "europe":
            left, right = right, left
        groups = [np.isin(z["labels"], p) for p in [left, right]]
        training = np.flatnonzero((groups[0] | groups[1]) & (z["roles"] == "select"))
        pools = [np.flatnonzero(g & (z["roles"] != "select")) for g in groups]
        assert (
            len(pools[0]) >= 60
            and len(pools[1]) >= 90
            and len(set(np.r_[training, *pools])) == sum(map(len, pools)) + len(training)
        )
        pc = fit_loco_pca(packed, grid, training, n_components=10, bin_cm=2.0)
        keep = np.sort(np.r_[np.flatnonzero(ok), pc.cols])
        mask = single_draws(unpack_dosage(d.packed, templates, col[keep])) >= 0
        assert np.all(np.diff(keep) > 0) and len(np.unique(c[keep])) == 22
        np.savez(
            out / (name + ".npz"),
            chrom=c[keep],
            cm=cm[keep],
            cols=col[keep],
            mask=mask,
            intervals=intervals,
            site=site,
            gt=z["gt"][keep].transpose(1, 2, 0).copy(),
            training=training,
            pool0=pools[0],
            pool1=pools[1],
            bg=np.searchsorted(keep, pc.cols),
            mu=pc.mu,
            sd=pc.sd,
            v=pc.V,
        )
        print(name, len(keep), len(pc.cols), len(fc), ok.sum(), flush=True)


def identities(d, out, next_chr):
    # A symmetric test of all pairs on the same 22-autosome stride used in Study 72.
    from pattern_atlas.models.markers import in_masked_region

    cols = np.concatenate([a for _, a in d.tv.values()])
    cols = np.array([i for i in cols if not in_masked_region(next_chr[i], d.positions[i], d.positions[i])])
    cols = cols[:: max(1, len(cols) // 20000)]
    x = single_draws(unpack_dosage(d.packed, d.cohort.panel_rows, cols))
    ob = x >= 0
    af = (x == 1).sum(0) / np.maximum(1, ob.sum(0))
    ix = (ob.mean(0) >= 0.3) & (np.minimum(af, 1 - af) >= 0.05)
    assert len({next_chr[i] for i in cols[ix]}) == 22
    y = (2 * x[:, ix].astype("f") - 1) * ob[:, ix]
    mask = ob[:, ix].astype("f")
    overlap = mask @ mask.T
    assert np.all(overlap == overlap.T)
    agree = y @ y.T
    assert np.all(agree == agree.T)
    i, j = np.triu_indices(len(x), 1)
    valid = overlap[i, j] >= 1500
    i, j = i[valid], j[valid]
    rate = 0.5 * (1 - agree[i, j] / overlap[i, j])
    base = float(np.median(rate))
    hits = np.flatnonzero(rate <= 0.65 * base)
    save(
        out / "identity.tsv",
        "people markers pairs sufficient baseline held_pairs",
        [[len(y), ix.sum(), len(valid), len(rate), f"{base:.8f}", len(hits)]],
    )
    save(
        out / "quarantine.tsv",
        "i j shared ratio",
        [(i[t], j[t], int(overlap[i[t], j[t]]), f"{rate[t] / base:.7f}") for t in hits],
    )
    return set(i[hits]) | set(j[hits])


def roster(d, release, profiles, births, out, holds):
    src = read_intervals(release, ancient.COLLECTION)
    gid = {r["genetic_id"]: r["master_id"] for r in profiles}
    by = {r["master_id"]: r for r in profiles}
    members = d.cohort.members
    assert (
        len({m.master_id for m in members}) == len({m.genetic_id for m in members}) == len(members) == 13152
    )
    arms = [
        r
        for r in map(json.loads, (release / "context/merged/pedigrees.jsonl").read_text().splitlines())
        if r["kind"] == "arm"
    ]
    fam = {}

    def pair(a, b):
        return gid.get(a, a), gid.get(b, b)

    edges = [(m.master_id, fam.setdefault(m.family, m.master_id)) for m in members]
    edges += [pair(e.a, e.b) for e in src.panel.links]
    # Include directed parentage in every split, even where an arm is absent from the measured graph.
    edges += [pair(r["a"], r["b"]) for r in arms if r["evidence"] == "parent_child"]
    comps = {}
    for mode in ["primary", "resolved", "all_arms"]:
        links = edges + [
            pair(r["a"], r["b"])
            for r in src.relationships
            if mode != "resolved" or r.get("relationship") != "unresolved"
        ]
        if mode == "all_arms":
            links += [pair(r["a"], r["b"]) for r in arms]
        comps[mode] = connected_components(links)
    records, skel = [], defaultdict(list)
    for i, m in enumerate(members):
        r = by[m.master_id]
        assert gid[m.genetic_id] == m.master_id
        b = births[m.genetic_id]
        site = tuple(ancient.normalize(r[k]) for k in ("country", "site"))
        pt = [ancient.coordinate(r[k], lim) for k, lim in [("lat", 90), ("lon", 180)]]
        code = ancient.normalize(r["skeletal_code"])
        if code not in ("", "..", "unknown", "na", "n/a", "-"):
            skel[site, code].append(i)
        reg = region._classify_region_12(m.primary_panel, r["country"])
        if (
            reg == 0
            and m.primary_panel not in region._WEST_EURASIA_PANELS
            and r["country"] not in region._WEST_EUR_COUNTRIES
            and m.primary_panel != "slavic_period"
        ):
            reg = -1
        records.append(
            dict(
                i=i,
                mid=m.master_id,
                role=m.role,
                site="|".join(site),
                pt=pt,
                located=None not in pt and not set(site) & {"", "..", "unknown"},
                lo=b["early"],
                hi=b["late"],
                reg=reg,
                assay=m.assay,
                damage=m.roster.get("udg") or "unknown",
                panel=m.primary_panel,
                **{k: v[m.master_id] for k, v in comps.items()},
            )
        )
    groups = [z for z in skel.values() if len(z) > 1]
    save(out / "skeletal.tsv", "row_indices", [[",".join(map(str, q))] for q in groups])
    for r in records:
        r["hold"] = r["i"] in holds
    (out / "roster.json").write_text(json.dumps(records, sort_keys=True))
    ped = script(74, "run_pedigree_transmission").extract_pedigrees(release, None, d.cohort)
    assert len(ped["chains3"]) == 153 and len(ped["chains4"]) == 38
    evidence = {}
    for a in arms:
        if a["evidence"] == "parent_child" and a.get("parent") in (a["a"], a["b"]):
            p, q = pair(a["parent"], a["b"] if a["a"] == a["parent"] else a["a"])
            evidence[p + "|" + q] = a["source"]
    (out / "ped.json").write_text(
        json.dumps(
            dict(
                edges=ped["pc_edges"],
                chains=ped["chains3"],
                long=ped["chains4"],
                source=evidence,
                linked=sorted(ped["linked_pairs"]),
            ),
            sort_keys=True,
        )
    )
    return records


if __name__ == "__main__":
    versions()
    start = time.monotonic()
    store, panel, registry, graph, prior, out = map(Path, sys.argv[1:])
    out.mkdir(parents=True, exist_ok=True)
    release = registry / "releases" / ancient.COLLECTION
    profiles, births, people, pins = ancient.inputs(registry, store)
    assert (
        digest(study(73) / "outputs/all_rare_haplotypes.tsv")
        == "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"
    )
    assert digest(prior / "modern.npz") == "55e8f0e79f2e2bb10ea48198a734ae40381d64ac862aa223179a23af26b4de76"
    assert (
        digest(prior / "inputs.tsv")
        == digest(study(76) / "outputs/inputs.tsv")
        == "7026675cab9766c2bc19d27246dd1aa7bc41b21a12e1ef32b18e1dd08ce27ef9"
    )
    four.inventory(graph, store)
    z = dict(np.load(prior / "modern.npz"))
    d = load_catalog(store, panel, release)
    print("Loaded verified catalog", time.monotonic() - start, flush=True)
    terms = definitions(d.store, graph, z, out, d.positions)
    genetic_inputs(d, z, terms, release, out)
    next_chr = {i: c for c, (_, cols) in d.tv.items() for i in cols}
    holds = identities(d, out, next_chr)
    rec = roster(d, release, profiles, births, out, holds)
    print("Inventory", time.monotonic() - start, flush=True)
    np.savez(
        out / "masks.npz",
        **{
            str(c): np.packbits(single_draws(unpack_dosage(d.packed, d.cohort.panel_rows, cols)) >= 0, axis=1)
            for c, (_, cols) in d.tv.items()
        },
    )
    np.savez(out / "grid.npz", **{str(c): np.stack([cm, cols]) for c, (cm, cols) in d.tv.items()})
    print("Finished preparation", time.monotonic() - start, flush=True)
