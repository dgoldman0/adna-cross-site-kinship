"""Check the source locks and project only observed calls onto the modern placement map."""

import hashlib
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

from records_io import (
    CAP,
    MODERN,
    MP,
    PROTOCOL,
    PUBLIC,
    RESULT,
    SRC,
    W,
    digest,
    protected,
    read,
    save,
    versions,
)


def check():
    manifest = []

    def inspect(p, key, source, pin=None):
        h = digest(p)
        assert pin is None or h == pin, (key, h, pin)
        manifest.append(dict(name=key, source=source, bytes=p.stat().st_size, sha256=h))

    ak = Path(os.environ["AKBARI"]) / "work/full/capture_panel"
    for r in read(CAP / "outputs/bundle.tsv"):
        inspect(
            ak / r["name"],
            "observed/" + r["name"],
            "10.7910/DVN/7RVV9N v4.0 via Akbari intake",
            r["sha256"],
        )
    for p in sorted(CAP.rglob("*.tsv")):
        inspect(p, str(p.relative_to(CAP)), "adna-cross-site-kinship 89bf313")
    for p in sorted(SRC.rglob("*")):
        if p.suffix in (".cpp", ".py", ".tsv"):
            inspect(p, str(p.relative_to(SRC)), "jewish-genetics b93c56a")
    for filename in ["modern_lock", "historical_lock"]:
        for row in read(MP / f"08_single_seed/outputs/{filename}.tsv"):
            if row["file"] not in ("previous.tsv", "quality.tsv"):
                inspect(
                    MODERN / row["file"],
                    "prepared/" + row["file"],
                    "Modern placement 08",
                    row["sha256"],
                )
    files = {}
    for r in read(MP / "04_backward/outputs/inputs.tsv"):
        key = r["key"]
        if key in [
            "people",
            "labels",
            "matrix",
            "retained",
            "bed",
            "bim",
            "fam",
            "tsv",
            "snp",
            "br_bed",
            "br_bim",
            "br_fam",
        ]:
            p = (SRC if r["location"] == "repo" else PUBLIC) / r["source"]
            files[key] = p
            inspect(p, "source/" + key, r["accession"], r["sha256"])
    for name in [
        "profile_scores.py",
        "experimental/snowball.py",
        "experimental/backward-snowball-v1.json",
    ]:
        inspect(PROTOCOL.parents[1] / name, "tools/" + name, "genetic-network-discovery c8ce6a2")
    pins = {
        r["input"]: r["sha256"] for r in read(SRC / "se_2075bp_cohort/i34375/outputs/inputs.tsv")
    }
    with np.load(PUBLIC / "shared_public/aadr_cache/tier2_matched.npz", allow_pickle=False) as z:
        gh = {}
        for key in ("t1_idx", "chrom", "bp37", "gh_geno"):
            gh[key] = a = z[key]
            h = hashlib.sha256(a.tobytes()).hexdigest()
            assert h == pins["Gladstein-Hammer/" + key]
            manifest.append(
                dict(
                    name="GH/" + key,
                    source="Gladstein and Hammer 2019 public fields",
                    bytes=a.nbytes,
                    sha256=h,
                )
            )
    save(RESULT / "inputs.tsv", manifest)
    save(W / "sources.tsv", [dict(key=k, path=str(v)) for k, v in files.items()])
    print("Input locks checked", len(manifest), flush=True)
    return ak, files, gh


def positions(p, coord, tv):
    idx = np.empty(1243531, "i8")
    aa = np.empty(len(idx), "U2")
    with p.open() as f:
        for i, line in enumerate(f):
            _, c, _, bp, a, b = line.split()
            idx[i] = int(c) * 10**9 + int(bp)
            aa[i] = a + b
    assert i + 1 == len(idx) and np.all(np.diff(idx) >= 0) and np.all(np.diff(coord) > 0)
    ix = np.searchsorted(idx, coord)
    assert (idx[ix] == coord).all() and (np.searchsorted(idx, coord, "right") == ix + 1).all()
    bases = aa[ix]
    assert set(bases) <= set("AC CA GT TG AG GA TC CT".split())
    assert (np.isin(bases, ["AC", "CA", "TG", "GT"]) == tv).all()
    return ix, bases


def roster(ak):
    info = read(ak / "panel.tsv")
    holds = {r["capture"] for r in read(CAP / "outputs/identity_review.tsv")}
    cover = read(CAP / "outputs/coverage.tsv")
    assert len(holds) == 55 and len(info) == len(cover) == 9426
    assert len({r["source_master_id"] for r in info}) == len(info)
    keep = []
    group = {}
    for row in read(CAP / "screen/outputs/components.tsv"):
        if row["fit"] == "joint":
            for x in row["members"].split(","):
                if x.startswith("akbari4:"):
                    assert x not in group
                    group[x] = row["component"]
    review = {r[k] for r in read(CAP / "screen/outputs/identity_review.tsv") for k in ("a", "b")}
    members = []
    pool = defaultdict(list)
    for i, (r, o) in enumerate(zip(info, cover)):
        assert r["source_genetic_id"] == o["genetic_id"]
        gid = r["genetic_id"]
        if gid in holds:
            continue
        bp = float(r["mean_bp"])
        size = int(o["observed"])
        band = int((1950 - bp) // 250)
        coverage = int(size >= 400000) + int(size >= 600000)
        key = (r["region"], band, r["assay"], coverage)
        pool[key].append(len(keep))
        keep.append(i)
        members.append(
            dict(
                id=r["source_genetic_id"],
                master=r["source_master_id"],
                region=r["region"],
                bp=bp,
                band=band,
                assay=r["assay"],
                calls=size,
                coverage=coverage,
                guard=int(r["tv_only_guard"]),
                unrelated=int(r["unrelated_set"]),
                review=int(gid in review),
                component=group.get(gid, gid).removeprefix("akbari4:"),
            )
        )
    assert len(keep) == 9371
    save(RESULT / "roster.tsv", members)
    swaps = np.full((len(keep), 40), -1, "i4")
    limit = np.zeros(len(keep))
    rng = np.random.default_rng(1347)
    for key, items in sorted(pool.items()):
        if len(items) < 5:
            continue
        swaps[items, 0] = items
        for j in range(1, 40):
            swaps[items, j] = rng.permutation(items)
        limit[items] = max(members[i]["bp"] for i in items)
    np.savez(W / "exchange.npz", swaps=swaps, limit=limit)
    return info, np.array(keep), members


def prepare():
    versions()
    ak, files, gh = check()
    with np.load(files["matrix"], allow_pickle=False) as z:
        chrom, bp, cm, tv = [z[k] for k in ("chrom", "bp37", "cm", "is_tv")]
    with np.load(MODERN / "map.npz") as z:
        assert np.array_equal(cm, z["cm"]) and np.array_equal(tv, z["tv"])
    coord = chrom.astype("i8") * 10**9 + bp
    ix, bases = positions(ak / "markers.snp", coord, tv)
    assert (chrom[gh["t1_idx"]] == gh["chrom"]).all() and (bp[gh["t1_idx"]] == gh["bp37"]).all()
    np.savez(
        W / "axis.npz",
        chrom=chrom,
        bp=bp,
        cm=cm.astype("f8"),
        tv=tv,
        bases=bases,
        coord=coord,
        ix=ix,
    )
    print("Verified marker alignment", len(coord), flush=True)
    info, keep, rows = roster(ak)
    with np.load(ak / "panel.npz") as z:
        assert list(z["genetic_id"]) == [r["genetic_id"] for r in info]
        data = z["packed_mat"]
    n = len(rows)
    region = np.array([r["region"] for r in rows])
    unrel = np.array([r["unrelated"] and not r["review"] for r in rows], bool)
    regions = ["all"] + sorted(set(region))
    q = np.zeros((len(regions), len(coord)), "f8")
    totals = np.zeros(n, "i4")
    observed = np.zeros(len(ix), bool)
    # Big-endian two-bit alleles. Do not treat the 2M grid padding as calls.
    raw = np.lib.format.open_memmap(W / "raw.npy", mode="w+", dtype="u1", shape=(len(ix), n))
    for l in range(0, len(ix), 4096):
        sl = slice(l, l + 4096)
        pos = ix[sl]
        x = (data[keep[:, None], pos // 4] >> (6 - 2 * (pos % 4)).astype("u1")) & 3
        assert not (x == 1).any()
        raw[sl] = x.T
        totals += (x < 3).sum(1).astype("i4")
        observed[sl] = (x < 3).any(0)
        for j, r in enumerate(regions):
            a = x[unrel if j == 0 else unrel & (region == r)]
            den = (a < 3).sum(0)
            num = (a == 2).sum(0)
            if j == 0:
                q[j, sl] = np.where(den >= 20, num / np.maximum(den, 1), -1)
            else:
                q[j, sl] = (num + 50 * q[0, sl]) / (den + 50)
    raw.flush()
    assert (totals <= np.array([r["calls"] for r in rows])).all()
    assert (totals > 0).all()
    allowed = ~protected(chrom, bp)
    q[:, ~allowed] = -1
    valid = (q[0] >= 0.05) & (q[0] <= 0.95)
    union = np.zeros(len(ix), bool)
    union[np.load(MODERN / "both_arrays.npy")] = True
    three = union.copy()
    three[gh["t1_idx"]] = True
    np.savez(W / "freq.npz", q=q, regions=regions, valid=valid, union=union, three=three)
    save(
        RESULT / "projection.tsv",
        [
            dict(
                people=n,
                reference=int(unrel.sum()),
                axis=len(ix),
                observed=observed.sum(),
                usable=valid.sum(),
                transversions=(valid & tv).sum(),
                outside_two=(valid & ~union).sum(),
                outside_three=(valid & ~three).sum(),
                min_calls=totals.min(),
                max_calls=totals.max(),
            )
        ],
    )
    print(read(RESULT / "projection.tsv"), flush=True)


if __name__ == "__main__":
    prepare()
