"""Bind ancient observations to primary identities. Lock the holdouts before phasing."""

import hashlib
import json
import os
import zipfile
from collections import defaultdict
from pathlib import Path

import adaptive_kinship
import genetic_kinship
import genetic_network
import numpy as np
import pattern_atlas
from common import (
    BASE,
    BCF,
    CHROMS,
    GL,
    HAP,
    HERE,
    MAP,
    MODERN,
    REGIONS,
    SIZE,
    W,
    donors,
    read,
    save,
    sha,
)
from impute import prepare
from pattern_atlas.adapters.discovery import unpack_dosage
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import load_catalog


def tree(root, packages):
    h = hashlib.sha256()
    for part in sorted(packages):
        for file in sorted((root / part).rglob("*.py")):
            h.update(str(file.relative_to(root)).encode())
            h.update(file.read_bytes())
    return h.hexdigest()


def masks(path):
    h = hashlib.sha256()
    with np.load(path) as z:
        for k in sorted(z.files):
            v = z[k]
            h.update(k.encode())
            h.update(str((v.dtype, v.shape)).encode())
            h.update(v.tobytes())
        n = np.unpackbits(z["1"], axis=1).mean(1)
    return h.hexdigest(), n


def select(roster, n):
    pools = defaultdict(lambda: defaultdict(list))
    for r in roster:
        t = (r["hi"] + r["lo"]) / 2
        region = r["site"].split("|")[0].replace(" ", "_")
        if (
            region not in REGIONS
            or r["hold"]
            or not r["located"]
            or r["hi"] - r["lo"] > 700
            or r["assay"] > 1
            or n[r["i"]] < 0.25
            or not (-2500 <= t <= -500 or 250 <= t <= 1750)
        ):
            continue
        pools[int(t >= 250), region][r["site"]].append(r)
    used = set()
    prior = set()
    people = []
    records = []
    for period in (0, 1):
        for area in REGIONS:
            pool = pools[period, area]

            def key(r):
                return (-n[r["i"]], r["i"])

            ordered = sorted(
                (j, key(r), s, r)
                for s, v in pool.items()
                for j, r in enumerate(sorted(v, key=key))
            )
            chosen = set()
            for _, _, s, r in ordered:
                k = r["i"]
                reason = (
                    "other_period"
                    if period and s in prior
                    else "component"
                    if r["all_arms"] in used
                    else "quota"
                    if len(chosen) == SIZE
                    else "selected"
                )
                records.append(
                    (
                        period,
                        area,
                        k,
                        s,
                        r["all_arms"],
                        r["lo"],
                        r["hi"],
                        r["assay"],
                        f"{n[k]:.6f}",
                        reason,
                    )
                )
                if reason == "selected":
                    used.add(r["all_arms"])
                    chosen.add(k)
                    people.append(k)
                    if period == 0:
                        prior.add(s)
            sites = {roster[k]["site"] for k in chosen}
            print(period, area, len(chosen), len(sites), flush=True)
            assert len(chosen) == SIZE and len(sites) >= 2
    save(
        "selection",
        "period area roster_index site component early late assay chr1_coverage status",
        records,
    )
    assert len(people) == len(used) == len(set(people)) == 2 * len(REGIONS) * SIZE
    return np.array(people)


def targets():
    out = defaultdict(list)
    with (
        zipfile.ZipFile(W / "data1.zip") as z,
        z.open("Supplemental_Data_1_twistSNP_1352529bp.txt") as f,
    ):
        for line in f:
            row = line.split(b"\t", 12)
            if (
                row[0].isdigit()
                and int(row[0]) in range(1, 23)
                and b"1240k" in row[11].split(b",")
            ):
                out[int(row[0])].append(int(row[1]))
    return {c: np.unique(v) for c, v in out.items()}


def distance(bp, t):
    i = t.searchsorted(bp)
    return np.minimum(
        abs(bp - t[np.maximum(i - 1, 0)]), abs(bp - t[np.minimum(i, len(t) - 1)])
    )


def markers(path):
    columns = defaultdict(list)
    with path.open() as f:
        for k, line in enumerate(f):
            _name, c, _cm, p, a, b = line.split()
            if c.isdigit() and 1 <= int(c) <= 22:
                columns[int(c)].append((int(p), k, a, b))
    return columns


def grid(c, calls, cols, sites, blocks):
    x = np.array(cols, dtype=[("bp", "i8"), ("col", "i8"), ("a", "U2"), ("b", "U2")])
    p, count = np.unique(x["bp"], return_counts=True)
    a, b = x["a"], x["b"]
    keep = np.isin(x["bp"], p[count == 1]) & np.isin(
        np.char.add(a, b), ["AC", "CA", "GT", "TG", "AG", "GA", "CT", "TC"]
    )
    for r in blocks:
        if int(r["chrom"]) == c and r["primary_class"] in (
            "deep_ooa_or_pre_lgm",
            "structural_or_pericentromeric",
        ):
            keep &= (x["bp"] < int(r["bp_start"])) | (x["bp"] > int(r["bp_end"]))
    tv = np.isin(np.char.add(a, b), ["AC", "CA", "GT", "TG"])
    if c not in CHROMS:
        keep &= tv
    x, tv = x[keep], tv[keep]
    d = distance(x["bp"], sites)
    raw = single_draws(unpack_dosage(calls[0], calls[1], x["col"].astype(int)))
    np.savez(W / f"raw{c}.npz", x=raw, d=d, tv=tv, p=x["bp"], cols=x["col"])
    if c not in CHROMS:
        return
    folder = W / str(c)
    prepare(c, folder)
    with np.load(folder / "grid.npz") as z:
        p, r, a = z["p"], z["r"], z["a"]
    _j, l, m = np.intersect1d(p, x["bp"], return_indices=True)
    direct = (x["a"][m] == a[l]) & (x["b"][m] == r[l])
    flip = (x["a"][m] == r[l]) & (x["b"][m] == a[l])
    ok = direct | flip
    assert ok.sum() > 1000
    v = np.full((len(raw), len(p)), -1, dtype="i1")
    v[:, l[ok]] = raw[:, m[ok]]
    u = v[:, l[flip]]
    v[:, l[flip]] = np.where(u >= 0, 1 - u, -1)
    tvmask = np.isin(np.char.add(r, a), ["AC", "CA", "GT", "TG"])
    rng = np.random.default_rng(8300 + c)
    hidden = rng.random(len(p)) < 0.2
    active = np.zeros(len(p), bool)
    active[l[ok]] = True
    np.savez(
        folder / "truth.npz",
        x=v,
        tv=tvmask,
        held=hidden,
        active=active,
        d=distance(p, sites),
    )
    v[:, hidden] = -1
    np.save(folder / "observed.npy", v)
    np.save(folder / "tv.npy", np.where(tvmask[None, :], v, -1).astype("i1"))
    perm = v.copy()
    for y in perm.reshape(-1, SIZE, len(p)):
        idx = np.argsort(np.where(y >= 0, rng.random(y.shape), 2.0), axis=0)
        original = y.copy()
        ordered = np.take_along_axis(y, idx, axis=0)
        mask = y >= 0
        y[mask] = ordered[
            np.maximum(0, np.cumsum(mask, axis=0) - 1), np.arange(len(p))
        ][mask]
        assert np.array_equal(original.sum(0), y.sum(0)) and np.array_equal(
            original < 0, y < 0
        )
    np.save(folder / "perm.npy", perm)
    print(
        c,
        "matched",
        ok.sum(),
        "transversions",
        tvmask[active].sum(),
        "provided",
        (v >= 0).sum(),
        flush=True,
    )


def main():
    versions = (
        adaptive_kinship.__version__,
        genetic_kinship.__version__,
        genetic_network.__version__,
    )
    print("adaptive_kinship, genetic_kinship, genetic_network", versions, flush=True)
    assert versions == ("0.5.0", "0.2.6", "0.9.0")
    panel = Path(os.environ["PANEL"])
    prep = Path(os.environ["PREP"])
    ledger = next(BASE.glob("82_*/outputs/inputs.tsv"))
    pins = {r["input"]: r for r in read(ledger)}
    proofs = []

    def bind(key, value):
        row = pins[key]
        assert row["sha256"] == value, key
        proofs.append((key, row["source"], value))

    bind(
        "Discovery",
        tree(
            Path(adaptive_kinship.__file__).resolve().parents[1],
            ["adaptive_kinship", "genetic_kinship", "genetic_network"],
        ),
    )
    bind("pattern_atlas", tree(Path(pattern_atlas.__file__).parent, ["."]))
    bind("modern.npz", sha(MODERN))
    bind("roster.json", sha(prep / "roster.json"))
    check, cov = masks(prep / "masks.npz")
    bind("masks.npz", check)
    for c in range(1, 23):
        bind(f"ref/chr{c}.hdf5", sha(HAP / f"chr{c}.hdf5"))
    for c in CHROMS:
        path = MAP / f"chr{c}.b37.gmap.gz"
        proofs.append((path.name, "1000 Genomes Phase 3 GRCh37", sha(path)))
    for f in [GL, GL.with_name("GLIMPSE2_phase_native"), BCF]:
        proofs.append((f.name, "Executable", sha(f)))
    assert (
        sha(W / "data1.zip")
        == "90c43ed49acc8a2286d1e717732af7e683ce3d7c124c20d5abac8a940017e7f7"
    )
    proofs.append(
        (
            "data1.zip",
            "Rohland et al. Supplemental Data 1 doi:10.1101/gr.276728.122",
            sha(W / "data1.zip"),
        )
    )
    blocks = next(BASE.glob("73_*/outputs/all_rare_haplotypes.tsv"))
    focal = BASE / "paper2/epas1/analysis/outputs/markers.tsv"
    for path in [blocks, ledger, HERE / "DESIGN.md", focal]:
        proofs.append((str(path.relative_to(BASE)), "Repository", sha(path)))
    store = Path(os.environ["STORE"])
    release = Path(os.environ["REGISTRY"]) / "releases" / os.environ["COLLECTION"]
    data = load_catalog(store, panel, release)
    for name in [
        "checksums.tsv",
        "manifest.json",
        "markers.snp",
        "merge_manifest.tsv",
        "panel.npz",
        "panel.tsv",
    ]:
        row = pins.get(name) or next(
            r
            for r in read(next(BASE.glob("78_*/outputs/inputs.tsv")))
            if r["input"] == name
        )
        proofs.append((name, row["source"], row["sha256"]))
    save("inputs", "input source sha256", proofs)
    roster = json.loads((prep / "roster.json").read_text())
    assert len(roster) == len(data.cohort.members) == 13152
    assert all(
        i == r["i"] and r["mid"] == data.cohort.members[i].master_id
        for i, r in enumerate(roster)
    )
    people = select(roster, cov)
    names, labels, take, swap = donors()
    save(
        "donors",
        "name label include omit",
        [
            (v, l, int(k in take), int(k in swap))
            for k, (v, l) in enumerate(zip(names, labels))
        ],
    )
    sites = targets()
    save(
        "capture",
        "position marker interval nearest_target_bp",
        [
            (
                r["position"],
                r["marker"],
                r["interval"],
                distance(np.array([int(r["position"])]), sites[2])[0],
            )
            for r in read(focal)
            if int(r["C4783_C202"]) > 0 and int(r["CSP147"]) > 0
        ],
    )
    cols = markers(panel / "markers.snp")
    for c in [*CHROMS, *range(1, 19)]:
        grid(
            c,
            (data.packed, np.asarray(data.cohort.panel_rows)[people]),
            cols[c],
            sites[c],
            read(blocks),
        )
    print("ready", flush=True)


if __name__ == "__main__":
    main()
