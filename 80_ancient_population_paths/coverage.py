"""Count independent sampling opportunities. No historical candidate scoring."""

import itertools as it
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from sources import (
    ancient,
    connected_components,
    four,
    save,
    single_draws,
    unpack_dosage,
    versions,
)


def representatives(records, mode):
    by = defaultdict(list)
    for r in records:
        by[r[mode]].append(r)
    return [
        min(g, key=lambda r: r["mid"])
        for g in by.values()
        if len({x["role"] for x in g}) == 1 and not any(x["hold"] for x in g)
    ]


def geography(rows):
    by = defaultdict(list)
    for r in rows:
        if r["located"]:
            by[r["site"]].append(r["pt"])
    return {k: tuple(np.median(v, axis=0)) for k, v in by.items()}


def cluster(pts, km):
    names = sorted(pts)
    lat, lon = np.deg2rad([pts[k] for k in names]).T
    xyz = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], 1)
    adj = cKDTree(xyz).query_pairs(2 * np.sin(km / 12742))
    return connected_components([(names[i], names[j]) for i, j in adj], names)


def targets(data, path, records, panel):
    # Only reference allele values enter the common-marker filter.
    reserved = {a["site"] for a in records if a["role"] == "fit"}
    ref = [
        r["i"]
        for r in representatives(records, "primary")
        if r["role"] == "reference" and r["site"] not in reserved
    ]
    from pattern_atlas.adapters.discovery import load_packed_panel

    packed, roster, _ = load_packed_panel(panel)
    lookup = {r["master_id"]: i for i, r in enumerate(roster)}
    row = np.array([lookup[r["mid"]] for r in records])
    for r, j in zip(records, row):
        assert roster[j]["master_id"] == r["mid"]
    grid = np.load(path / "grid.npz")
    masks = np.load(path / "masks.npz")
    all_terms = data["terms"]
    called = np.zeros((len(records), len(all_terms)), bool)
    ref_markers, meas = [], []
    keep = set([8, 13, 17, 19, 20, 21])
    west = {all_terms[k]["chrom"] for k in data["patterns"]["hpat_685c92bd9ef3"]}
    nonfocal = np.zeros((len(records), 2), int)
    nbin = nonfocal.copy()
    allele = {
        i
        for i, line in enumerate((panel / "markers.snp").open())
        if "".join(sorted(line.split()[4:6])) in ("AC", "GT")
    }
    for c in range(1, 23):
        cm, cols = grid[str(c)]
        cols = cols.astype(int)
        inv = {col: i for i, col in enumerate(cols)}
        use = np.isin(cols, list(allele))
        m = np.unpackbits(masks[str(c)], axis=1, count=len(cols))
        free = use.copy()
        for j, (k, t) in enumerate(all_terms.items()):
            if t["chrom"] != c:
                continue
            b = t["blocks"]
            parts = [np.array([inv[x] for x in a["cols"] if x in allele]) for a in b]
            assert all(len(x) > 0 for x in parts)
            called[:, j] = (
                sum((m[:, ix].sum(1) > 0).astype(int) for ix in parts) >= 2
                if len(parts) > 1
                else m[:, parts[0]].sum(1) >= 2
            )
            free &= ~((cm >= b[0]["start"] - 2) & (cm <= b[-1]["end"] + 2))
        v = single_draws(unpack_dosage(packed, row[ref], cols))
        n = (v >= 0).sum(0)
        a = (v == 1).sum(0)
        bins = (cm // 2).astype(int)
        ix = np.flatnonzero(free & (a > 0) & (a < n) & (bins % 2 == 1))
        nonfocal[:, c % 2] += m[:, ix].sum(1).astype(int)
        for g in np.unique(bins[ix]):
            nbin[:, c % 2] += m[:, ix[bins[ix] == g]].any(1)
        if c in keep or c not in west:
            best = {}
            for i in np.flatnonzero(use & (n > 0) & (np.minimum(a, n - a) >= 0.05 * n)):
                if bins[i] not in best or n[i] > n[best[bins[i]]]:
                    best[bins[i]] = i
            for b, i in sorted(best.items()):
                ref_markers.append((c, b, cols[i], n[i], int(c in keep), int(c not in west)))
                meas.append(m[:, i].copy())
    save(path / "reserved.tsv", "chr bin column n_reference main west", ref_markers)
    np.savez(
        path / "coverage.npz",
        called=called,
        meas=np.array(meas).T,
        markers=np.array(ref_markers),
        nonfocal=nonfocal,
        nbin=nbin,
        rows=row,
    )
    return dict(np.load(path / "coverage.npz"))


def questions(data, records, z, dest):
    called = z["called"]
    states = list(data["terms"])

    def req(keys, n):
        return called[:, [states.index(k) for k in keys]].sum(1) >= n

    pat = data["patterns"]
    q = set(pat[four.GROUP])
    we = set(pat["hpat_685c92bd9ef3"])
    trio = {k for k in we if data["terms"][k]["chrom"] in [8, 13, 22]}
    assert len(trio) == 3
    rows = []
    for mode in ["primary", "resolved", "all_arms"]:
        reps = representatives(records, mode)
        sites = geography(reps)
        area = cluster(sites, 25)
        reps = [r for r in reps if r["located"] and r["lo"] // 500 == r["hi"] // 500 and 0 <= r["lo"] < 1000]
        for trial, core, rest, mask in [
            ("global", q, set(pat[four.PARENT]) - q, 4),
            ("west", trio, we - trio, 5),
        ]:
            good = req(core, 3) & req(rest, 6)
            mm = z["markers"][:, mask] == 1
            ch = z["markers"][mm, 0]
            prep = z["meas"][:, mm].astype(bool)
            for year in [0, 500]:
                here = [r for r in reps if r["lo"] // 500 == year // 500]
                reserve = {area[r["site"]] for r in here if r["role"] == "fit"}
                for contrast in ["fine", "broad"]:
                    test = [
                        r
                        for r in here
                        if r["role"] == "fit" and r["reg"] in ([0] if contrast == "fine" else [0, 3])
                    ]
                    src = [r for r in here if r["role"] == "catalog" and area[r["site"]] not in reserve]

                    def source(r, j):
                        if contrast == "broad":
                            return r["reg"] == [0, 3][j]
                        return r["reg"] == 0 and ancient.distance(r["pt"], [(56, 12.5), (47.5, 19)][j]) <= 250

                    sets = [[r for r in src if source(r, j)] for j in [0, 1]]
                    counts = [v for a in sets for v in [len(a), len({area[r["site"]] for r in a})]]
                    ok = np.logical_and.reduce([prep[[r["i"] for r in a]].sum(0) >= 10 for a in sets])
                    itest = [r for r in test if good[r["i"]]]
                    eligible = [
                        r
                        for r in itest
                        if prep[r["i"], ok].sum() >= 200 and len(set(ch[ok & prep[r["i"]]])) >= 4
                    ]
                    nsite = len({area[r["site"]] for r in eligible})
                    gate = (
                        all(v >= threshold for v, threshold in zip(counts, [20, 3, 20, 3]))
                        and len(eligible) >= 40
                        and nsite >= 10
                    )
                    rows.append(
                        [
                            mode,
                            trial,
                            year,
                            contrast,
                            *counts,
                            len(test),
                            len(itest),
                            mm.sum(),
                            ok.sum(),
                            len(eligible),
                            nsite,
                            int(gate),
                        ]
                    )
    save(
        dest / "eligibility.tsv",
        "components pattern start contrast source1 sites1 source2 sites2 test callable markers supported eligible sites pass",
        rows,
    )


def families(data, records, z, path, dest):
    counts = []
    ped = json.loads((path / "ped.json").read_text())
    pp = defaultdict(set)
    for p, c in ped["edges"]:
        pp[c].add(p)

    def ancestors(p):
        return pp[p] | {x for f in pp[p] for x in ancestors(f)}

    linked = {tuple(x) for x in ped["linked"]}
    pat = data["patterns"]
    idx = list(data["terms"])
    sides = [
        ([idx.index(x) for x in set(pat[a]) & set(pat[b])], [idx.index(x) for x in set(pat[b]) & set(pat[c])])
        for a, b, c in data["triples"]
    ]
    lookup = {r["mid"]: r for r in records}
    cover = z["called"]
    audit = []
    pairs = []
    ledger = []
    src = []
    for mode in ["primary", "resolved", "all_arms"]:
        reps = representatives(records, mode)
        valid = {r[mode] for r in reps if r["role"] == "fit"}
        cases = []
        for k, (g, p, c) in enumerate(ped["chains"]):
            other = pp[c] - {p}
            why = "one_parent"
            if len(other) == 1:
                (q,) = other
                grp, par, alt, kid = (lookup[i] for i in (g, p, q, c))
                t = max(grp["lo"] + 1, par["lo"])
                if g in ancestors(q):
                    why = "two_routes"
                elif t > par["hi"] or max(t, alt["lo"]) >= kid["hi"]:
                    why = "dates"
                elif len({a[mode] for a in (grp, par, alt, kid)}) != 1 or par[mode] not in valid:
                    why = "role_or_hold"
                else:
                    why = "eligible"
                    ii = [x["i"] for x in (grp, par, alt, kid)]
                    a, b, d, e = cover[ii]
                    left = a & b & d
                    right = e & b & d
                    calls = sum(
                        int(left[x].sum() >= 2 and right[y].sum() >= 2)
                        for u, v in sides
                        for x, y in [(u, v), (v, u)]
                    )
                    related = tuple(sorted((p, q))) in linked or bool(ancestors(p) & ancestors(q))
                    cases.append(
                        (par[mode], tuple(sorted((p, q))), kid["site"], kid["panel"], calls, related)
                    )
                    if mode == "primary":
                        swap = int(np.random.default_rng([79001, k]).integers(2))
                        if swap:
                            ii[1:3] = ii[1:3][::-1]
                        pairs.append([k, *ii])
                        ledger.append([k, swap, par[mode], kid["site"], kid["panel"], calls, int(related)])
                        for x, y in [(g, p), (p, c), (q, c)]:
                            src.append((k, ped["source"].get(x + "|" + y, "source_panel_only")))
            audit.append((mode, k, why))
        for subset, xx in [
            ("eligible", cases),
            ("callable", [x for x in cases if x[4] > 0]),
            ("strict", [x for x in cases if x[4] > 0 and not x[5]]),
        ]:
            print(mode, subset, len(xx), len({x[0] for x in xx}), flush=True)
            counts.append(
                [
                    mode,
                    subset,
                    len(xx),
                    len({x[1] for x in xx}),
                    len({x[0] for x in xx}),
                    len({x[2] for x in xx}),
                    sum(x[3] != "carpathian_migration" for x in xx),
                ]
            )
    save(path / "candidates.tsv", "chain g first second child", pairs)
    save(path / "key.tsv", "chain answer component site panel assignments related", ledger)
    save(dest / "evidence.tsv", "chain source", src)
    save(dest / "selection.tsv", "components chain status", audit)
    save(
        dest / "family_counts.tsv",
        "components subset chains couples pedigrees sites outside_carpathian",
        counts,
    )
    both = [(a, b, c, d) for a, b, c, d in ped["long"] if len(pp[c]) == len(pp[d]) == 2]
    save(dest / "long.tsv", "enumerated both_choices", [[len(ped["long"]), len(both)]])


def routes(data, records, z, dest):
    pat = data["patterns"]
    idx = list(data["terms"])
    sides = []
    for a, b, c in data["triples"]:
        u, v, w = map(lambda k: set(pat[k]), (a, b, c))
        sides.append([(u - v, u & v), (u & v, v & w), (v & w, w - v)])
    called = z["called"]
    enough = ((z["nonfocal"] >= 500) & (z["nbin"] >= 40)).all(1)

    def ok(part):
        return called[:, [idx.index(s) for s in part]].sum(1) >= min(2, len(part))

    available = np.array([[ok(a) & ok(b) for a, b in chain] for chain in sides]).transpose(2, 1, 0)
    totals, anchors, detail, passing = [], [], [], []
    for mode in ["primary", "resolved", "all_arms"]:
        reps = representatives(records, mode)
        family_sites = defaultdict(set)
        for r in records:
            if r["located"]:
                family_sites[r[mode]].add(r["site"])
        for offset in [0, 250]:
            located = [r for r in reps if r["located"] and r["role"] != "reference"]
            dated = [r for r in located if (r["lo"] - offset) // 500 == (r["hi"] - offset) // 500]
            reserved = {r["site"] for r in dated if r["role"] == "fit"}
            groups = defaultdict(list)
            for r in dated:
                if r["role"] == "fit" or r["site"] not in reserved:
                    groups[(r["lo"] - offset) // 500].append(r)
            passed = defaultdict(list)
            n, unique = 0, 0
            for t, group in sorted(groups.items()):
                points = geography(group)
                src = {r["site"] for r in group if r["role"] == "catalog"}
                cand = {}
                for name in sorted(src):
                    site = points[name]
                    key = frozenset(k for k, v in points.items() if ancient.distance(site, v) <= 250)
                    cand.setdefault(key, (name, site))
                n += len(src)
                unique += len(cand)
                for places, (name, pt) in cand.items():
                    sel = [r for r in group if r["site"] in places]
                    dis = [r["i"] for r in sel if r["role"] == "catalog"]
                    test = [r["i"] for r in sel if r["role"] == "fit" and enough[r["i"]]]
                    sites = {records[i]["site"] for i in test}
                    if len(dis) < 8 or len(test) < 5 or len(sites) < 2:
                        continue
                    valid = (available[dis].sum(0) >= 8) & (available[test].sum(0) >= 5)
                    valid &= (
                        sum(
                            available[[i for i in test if records[i]["site"] == s]].any(0).astype(int)
                            for s in sites
                        )
                        >= 2
                    )
                    passed[t].append((name, pt, places, valid, dis, test))
                    anchors.append(
                        (mode, offset, t * 500 + offset, name, len(dis), len(test), len(sites), *valid.sum(1))
                    )
                    if mode == "primary":
                        for r in sel:
                            detail.append(
                                (
                                    offset,
                                    t * 500 + offset,
                                    name,
                                    r["i"],
                                    r["site"],
                                    r["role"],
                                    r["assay"],
                                    r["damage"],
                                    int(enough[r["i"]]),
                                    called[r["i"]].sum(),
                                )
                            )
            ends = geo = multi = without = 0
            for t in sorted(passed):
                for a, c in it.product(passed[t], passed.get(t + 2, [])):
                    if ancient.distance(a[1], c[1]) < 500:
                        continue
                    ends += 1
                    mid = [
                        b
                        for b in passed.get(t + 1, [])
                        if max(ancient.distance(x[1], b[1]) for x in [a, c]) <= 1500
                    ]
                    geo += len(mid)
                    mid.sort(key=lambda b: sum(ancient.distance(x[1], b[1]) for x in [a, c]))

                    # Remove overlapping sites before testing the support of each rival
                    # pair. Exclude a whole family if members cross any of the four groups.
                    def valid_after(window, others):
                        sites = window[2] - others
                        if sites == window[2] and not any(
                            family_sites[records[i][mode]] & others for i in window[4] + window[5]
                        ):
                            return window[3]

                        def keep(ids):
                            return [
                                i
                                for i in ids
                                if records[i]["site"] in sites and not family_sites[records[i][mode]] & others
                            ]

                        dis = keep(window[4])
                        test = keep(window[5])
                        s = {records[i]["site"] for i in test}
                        if len(dis) < 8 or len(test) < 5 or len(s) < 2:
                            return np.zeros_like(window[3])
                        return (
                            (available[dis].sum(0) >= 8)
                            & (available[test].sum(0) >= 5)
                            & (
                                sum(
                                    available[[i for i in test if records[i]["site"] == site]]
                                    .any(0)
                                    .astype(int)
                                    for site in s
                                )
                                >= 2
                            )
                        )

                    def works(pool):
                        for u, v in it.combinations(pool, 2):
                            if u[2] & v[2]:
                                continue
                            if not (u[3][1] & v[3][1]).any():
                                continue
                            left = valid_after(a, c[2] | u[2] | v[2])
                            right = valid_after(c, a[2] | u[2] | v[2])
                            common = (
                                valid_after(u, a[2] | v[2] | c[2])[1] & valid_after(v, a[2] | u[2] | c[2])[1]
                            )
                            if (common & ((left[0] & right[2]) | (right[0] & left[2]))).any():
                                return u[0], v[0]
                        return None

                    pair = works(mid)
                    if pair is not None:
                        multi += 1
                        omit = works(mid[1:]) is not None
                        without += omit
                        passing.append((mode, offset, t * 500 + offset, a[0], c[0], *pair, int(omit)))
            totals.append(
                [
                    mode,
                    offset,
                    len(reps),
                    len(located),
                    len(dated),
                    sum(map(len, groups.values())),
                    n,
                    unique,
                    sum(map(len, passed.values())),
                    ends,
                    geo,
                    multi,
                    without,
                ]
            )
    save(dest / "rivals.tsv", "components shift start early late example1 example2 omit_nearest", passing)
    save(
        dest / "layouts.tsv",
        "components shift reps located dated reserved_retained anchors distinct floors endpoints middles rivals omit_nearest",
        totals,
    )
    save(
        dest / "windows.tsv",
        "components shift start anchor discovery replication sites callable_a callable_b callable_c",
        anchors,
    )
    save(dest / "sampling.tsv", "shift start anchor row site role assay damage nonfocal n_states", detail)


if __name__ == "__main__":
    versions()
    path, out, panel = map(Path, sys.argv[1:4])
    data = json.loads((path / "terms.json").read_text())
    records = json.loads((path / "roster.json").read_text())
    z = targets(data, path, records, panel) if len(sys.argv) == 4 else dict(np.load(path / "coverage.npz"))
    questions(data, records, z, out / "77")
    families(data, records, z, path, out / "79")
    routes(data, records, z, out / "80")
