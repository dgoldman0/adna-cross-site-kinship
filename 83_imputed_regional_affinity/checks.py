"""Independent numerical checks of phase, score signs, masking and output coverage."""

import hashlib
import sys

import h5py
import numpy as np
import pysam
import scipy
from common import ARMS, CHROMS, HERE, OUT, REGIONS, SIZE, W, read, save, sha
from estimate import fit, ranking
from features import moments, similarity


def update(h, a):
    h.update(str((a.dtype, a.shape)).encode())
    h.update(a.tobytes())


def examples():
    rng = np.random.default_rng(83004)
    hap = rng.integers(0, 2, size=(18, 16, 5, 2)).astype(float)
    dose = hap.mean(-1)
    sign = hap[:, :, :, 0] - hap[:, :, :, 1]
    l, r = np.array([0, 1, 2]), np.array([3, 4, 3])
    un, ph = moments(dose, sign, l, r)
    for j, (a, b) in enumerate(zip(l, r)):
        same = (hap[:, :, a] * hap[:, :, b]).mean((1, 2))
        other = np.mean(
            [
                dose[:, i, a] * dose[:, k, b]
                for i in range(16)
                for k in range(16)
                if i != k
            ],
            axis=0,
        )
        assert np.allclose(ph[:, j], same - other)
        assert np.allclose(un[:, j], (dose[:, :, a] * dose[:, :, b]).mean(1) - other)
    assert np.allclose(ph, moments(dose, -sign, l, r)[1])
    half = np.full_like(dose, 0.5)
    positive = np.ones_like(sign)
    assert np.allclose(moments(half, positive, l, r)[1], 0.25)
    positive[:, :, 3:] = -1
    assert np.allclose(moments(half, positive, l, r)[1], -0.25)
    assert np.allclose(moments(half, positive, l, r)[0], 0)
    e = rng.random((2, 9, 77))
    f = e + rng.random((2, 1, 77))
    assert np.allclose(similarity(e, 7), similarity(f, 7))
    x = similarity(e, 7)
    assert (ranking(x, x) == 1).all() and (ranking(x, -x) == 0).all()
    assert (ranking(x, x * 0) == 0.5).all()
    assert (ranking(x, fit(x, x)) == 1).all()
    for i in range(7):
        y = x.copy()
        y[i] *= -15
        assert np.allclose(fit(y, x)[i], fit(x, x)[i])
    print("Phased products, sign reversal, centering, rank and fold checks passed.")


def audit():
    log = []
    concordance = []
    n = 2 * len(REGIONS) * SIZE
    pysam.set_verbosity(0)
    for c in CHROMS:
        folder = W / str(c)
        with np.load(folder / "truth.npz") as h, np.load(folder / "grid.npz") as g:
            v = h["x"]
            p = g["p"]
            hidden = h["held"]
            active = h["active"]
            tv_sites = h["tv"] & active
            assert (h["d"][active] == 0).all()
            assert not np.any(v[:, ~active] >= 0)
            obs = np.load(folder / "observed.npy")
            tv = np.load(folder / "tv.npy")
            assert (
                np.array_equal(v[:, ~hidden], obs[:, ~hidden])
                and (obs[:, hidden] == -1).all()
            )
            assert np.array_equal(tv, np.where(h["tv"], obs, -1))
            perm = np.load(folder / "perm.npy")
            assert np.array_equal(perm < 0, obs < 0)
            assert np.array_equal(
                perm.reshape(-1, SIZE, len(p)).sum(1),
                obs.reshape(-1, SIZE, len(p)).sum(1),
            )
            assert (perm != obs).sum() > 0
            prep = hashlib.sha256()
            for a in [
                p,
                g["r"],
                g["a"],
                g["idx"],
                g["cm"],
                g["freq"],
                g["inc"],
                g["om"],
                active,
                hidden,
                v,
                obs,
                tv,
                perm,
            ]:
                update(prep, a)
            alleles = list(zip(g["r"], g["a"]))
        for arm in ARMS:
            digest = hashlib.sha256()
            agree = np.zeros((2, 2), dtype=np.int64)
            source = perm if arm.endswith("shuffle") else tv if arm == "tv" else obs
            nonmissing = 0
            for i in range(n):
                with np.load(folder / f"{arm}_{i}.npz") as z:
                    gt, gp = z["gt"], z["gp"]
                assert gt.shape == (len(p), 2) and gp.shape == (len(p), 3)
                assert (
                    ((gt == 0) | (gt == 1)).all()
                    and (gp >= 0).all()
                    and np.allclose(gp.sum(1), 1, atol=0.003)
                )
                update(digest, gt)
                update(digest, gp)
                nonmissing += int((source[i] >= 0).sum())
                if not arm.endswith("shuffle"):
                    confident = (
                        ((gp[:, 0] >= 0.99) | (gp[:, 2] >= 0.99))
                        & tv_sites
                        & (v[i] >= 0)
                    )
                    for part, mask in enumerate(
                        (confident & ~hidden, confident & hidden)
                    ):
                        agree[part, 0] += mask.sum()
                        agree[part, 1] += ((gp[mask, 2] >= 0.99) != v[i, mask]).sum()
                if i in (0, n // 2, n - 1):
                    with pysam.VariantFile(str(folder / f"{arm}_{i}.bcf")) as bcf:
                        for j, rec in enumerate(bcf):
                            assert rec.pos == p[j] and rec.alleles == alleles[j]
                            assert rec.samples[0].phased and np.array_equal(
                                rec.samples[0]["GT"], gt[j]
                            )
                        assert j + 1 == len(p)
            if not arm.endswith("shuffle"):
                for which, (tested, mismatch) in zip(("input", "hidden"), agree):
                    concordance.append(
                        (c, arm, which, tested, mismatch, 1 - mismatch / tested)
                    )
            log.append(
                (
                    c,
                    arm,
                    n,
                    len(p),
                    int(active.sum()),
                    int((active & hidden).sum()),
                    nonmissing,
                    prep.hexdigest(),
                    digest.hexdigest(),
                )
            )
        print("checked", c, flush=True)
    save(
        "concordance",
        "chr arm observation homozygotes discordant agreement",
        concordance,
    )
    save(
        "jobs",
        "chr arm people grid matched hidden entered input_sha256 output_sha256",
        log,
    )


def provenance():
    data = read(OUT / "inputs.tsv")
    known = {r["input"] for r in data}
    for name in ("ARCHIVE_DESIGN.md", "ADJUSTMENT.md", "SCORING.md"):
        path = HERE / name
        key = str(path.relative_to(HERE.parent))
        if key not in known:
            data.append({"input": key, "source": "Repository", "sha256": sha(path)})
    save("inputs", "input source sha256", [r.values() for r in data])
    save(
        "packages",
        "package version",
        [
            ("Python", sys.version.split()[0]),
            ("numpy", np.__version__),
            ("scipy", scipy.__version__),
            ("h5py", h5py.__version__),
            ("pysam", pysam.__version__),
        ],
    )


if __name__ == "__main__":
    examples()
    if "examples" not in sys.argv:
        audit()
        provenance()
