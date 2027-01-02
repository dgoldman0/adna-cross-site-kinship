"""Compact public survey records. Keep modern alleles and all bulk arrays in work storage."""

import csv
import gzip
import io
import shutil
from contextlib import contextmanager

import numpy as np

from neighbors import Eligibility
from records_io import RESULT, W, read, save


@contextmanager
def writer(name, fields):
    with (RESULT / f"{name}.tsv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=5, mtime=0) as z:
            with io.TextIOWrapper(z, encoding="utf8", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(fields.split())
                yield w.writerow


def main():
    direct = W / "direct"
    ext = W / "extension"
    for src, name in [
        (direct / "power.tsv", "direct_power"),
        (ext / "power.tsv", "historical_power"),
        (ext / "exchange.tsv", "exchange"),
        (ext / "opportunities.tsv", "opportunities"),
    ]:
        shutil.copyfile(src, RESULT / f"{name}.tsv")
    seeds = read(W / "starts.tsv")
    counts = read(direct / "counts.tsv")
    roster = read(RESULT / "roster.tsv")
    el = Eligibility(roster, [int(r["block"]) for r in read(RESULT / "blocks.tsv")])
    assert len(seeds) == len(counts) == 84515
    seedlist = [s["seed"] for s in seeds]
    with writer(
        "starts",
        "seed window grid a b left_lr right_lr left_sites right_sites eligible weak both entries regional",
    ) as append:
        for i, (s, r) in enumerate(zip(seeds, counts)):
            assert int(r["index"]) == i
            append(
                [s[k] for k in "seed window grid a b left_lr right_lr".split()]
                + list(r.values())[1:]
            )
    with (
        writer(
            "direct", "seed person n tv left right left_tv right_tv gain tv_gain peak regional"
        ) as append,
        writer(
            "paths",
            "seed intermediate target already regional direct_regional exchange fine n tv z z_tv left right gain tv_gain",
        ) as link,
    ):
        for path in sorted(direct.glob("W*.tsv")):
            key = path.stem
            for r in read(path):
                i = int(r["seed"])
                assert seeds[i]["window"] == key
                append([seedlist[i], roster[int(r["row"])]["id"], *list(r.values())[2:]])
            with np.load(ext / (key + ".npz")) as z:
                p = z["paths"]
            flag = ((p[:, 3] == 0) & el.include(p[:, 1].astype(int), p[:, 2].astype(int))).astype(
                int
            )
            for r, strict in zip(p, flag):
                i, a, b, already, loc, entry, exchange, n, tv = map(int, r[:9])
                link(
                    [
                        seedlist[i],
                        roster[a]["id"],
                        roster[b]["id"],
                        already,
                        loc,
                        entry,
                        exchange,
                        strict,
                        n,
                        tv,
                        *[f"{v:.7f}" for v in r[9:]],
                    ]
                )
    # Identical seeds run in the distributed pilot must recover identical rows.
    checked = 0
    for path in sorted((W / "pilot").glob("W*.npz")):
        with np.load(path) as a, np.load(direct / path.name) as b:
            find = np.searchsorted(b["indices"], a["indices"])
            assert np.array_equal(a["indices"], b["indices"][find])
            assert np.array_equal(a["masks"], b["masks"][find])
            ids = set(map(int, a["indices"]))
        name = path.with_suffix(".tsv").name
        assert read(W / "pilot" / name) == [r for r in read(direct / name) if int(r["seed"]) in ids]
        with np.load(W / "test_extension" / path.name) as a, np.load(ext / path.name) as b:
            y = b["paths"]
            assert np.array_equal(a["paths"], y[np.isin(y[:, 0], list(ids))])
        checked += len(ids)
    assert checked == 872
    save(
        RESULT / "pilot.tsv",
        [dict(stride=97, starts=checked, masks_equal=1, entries_equal=1, paths_equal=1)],
    )


if __name__ == "__main__":
    main()
