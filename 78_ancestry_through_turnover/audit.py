"""Public source ledger, Atlas controls, paired diagnostics and replication digests."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from observations import Bank
from simulate import CASES, VIEWS
from sources import ancient, digest, four, read, save, study, versions


def technical(atlas, out):
    source = atlas / "audits/identity_horizon.json"
    assert digest(source) == "da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8"
    assert (
        digest(atlas / "audits/modularity_fate.json")
        == "34215e37f6ab94adb2db577d7ac34b397a5d29658ba500c9859cf095702ab3cd"
    )
    ref = json.loads(source.read_text())["module_i2_simulation"]["cases"]
    entries = []
    for key in ["turn_k3", "bridge_3"]:
        for view in ["carriers", "sparse"]:
            trial = ref[key]["regimes"][view]["by_tau"]["0.50"]
            entries.append([key, view, trial["bridged_1_to_2"], trial["full_chain"]])
    assert entries[0][-1] == "120/128" and entries[2][-2:] == ["125/128", "114/128"]
    save(out / "atlas.tsv", "experiment view middle full", entries)
    # Match every marginal count exactly by sorting uniforms within each period.
    # Success requires positive association between both halves at every period.
    generated = []
    for level, shared, paired in [("strong", 0.48, 0.36), ("moderate", 0.22, 0.12)]:
        rng = np.random.default_rng([78001, 11, int(100 * shared)])
        for n in [8, 64]:
            u = rng.random((512, 5, n, 16))
            raw = rng.random((512, 5, n, 8))
            latent = raw.copy()
            for period in range(5):
                for j in range(4):
                    latent[:, period, :, period + j] = np.where(
                        u[:, period, :, 0] < shared,
                        u[:, period, :, 1],
                        np.where(
                            u[:, period, :, 0] < shared + paired,
                            u[:, period, :, 2 + j // 2],
                            raw[:, period, :, period + j],
                        ),
                    )

            def status(z):
                return (np.argsort(np.argsort(z, axis=2), axis=2) < n // 4).astype(float)

            positive = status(latent)
            broken = positive.copy()
            # At the middle break the linkage between the first and last pair.
            broken[:, 2, :, 4:6] = rng.permuted(positive[:, 2, :, 4:6].transpose(0, 2, 1), axis=2).transpose(
                0, 2, 1
            )
            assert np.array_equal(positive.sum(2), broken.sum(2))

            def detect(x):
                active = np.stack([x[:, i, :, i : i + 4] for i in range(5)], 1)
                centered = active.reshape(512, 5, n, 2, 2).mean(4) - 0.25
                return (centered.prod(3).mean(2) > 0).all(1)

            genuine = detect(positive)
            disrupted = detect(broken)
            # Relabel each visible record positive and negative. Exactly one of each pair is correct.
            assert np.count_nonzero(genuine) + np.count_nonzero(~detect(positive)) == 512
            generated.append([level, n, 512, genuine.sum(), disrupted.sum(), 512, 1024])
    save(
        out / "imposed.tsv",
        "association people draws ordered interrupted identical_correct identical_n",
        generated,
    )


def paired(bank, prep, out):
    ledger = []
    sizes = []
    norms = []
    hashes = []
    for name in ["europe", "wide"]:
        b = Bank(prep, name)
        for view in [False, True]:
            mu, sd, _ = b.norm[view]
            for k, v, w in zip(b.keys, mu, sd):
                norms.append(
                    [name, "single" if view else "phased", k, f"{v:.9g}", f"{w:.9g}", int(w <= 1e-5)]
                )
        save(
            out / (name + "_grid.tsv"),
            "chr cm column background",
            [
                (c, f"{cm:.12g}", i, int(j in set(b.bg)))
                for j, (c, cm, i) in enumerate(zip(b.d["chrom"], b.d["cm"], b.d["cols"]))
            ],
        )
        for gap in [20, 10, 5]:
            key = f"{name}{gap}"
            pred = np.load(bank / (key + "_scores.npz"))
            arrays = [np.load(bank / f"{key}_{i}.npz") for i in range(544, 1056, 32)]
            flip = np.concatenate([d["flip"] for d in arrays])
            size = np.concatenate([d["sizes"] for d in arrays])
            for j, view in enumerate(VIEWS[: size.shape[1]]):
                for method in [
                    "conventional",
                    "inclusive",
                    "linked",
                    "grouped",
                    "adjusted",
                    "joint_only",
                    "fixed",
                ]:
                    p = pred[view + "_" + method]
                    left = p[:, :, 0] > p[:, :, 1]
                    right = p[:, :, 0] < p[:, :, 1]
                    picked = np.where(flip[:, None] == 0, left, right)
                    valid = left | right
                    same = (picked[:, 0] == picked[:, 1]) & valid[:, 0] & valid[:, 1]
                    ledger.append(
                        [
                            name,
                            gap,
                            view,
                            method,
                            512,
                            *picked.sum(0),
                            same.sum(),
                            (valid[:, 0] & valid[:, 1]).sum(),
                        ]
                    )
                for k, label in enumerate(["A", "B", "D", "C"]):
                    n = size[:, j, k]
                    sizes.append(
                        [name, gap, view, label, n.min(), round(n.mean(), 5), n.max(), (n >= 2).sum()]
                    )
            for f in arrays:
                f.close()
            pred.close()
            md = hashlib.sha256()
            for i in range(32, 1056, 32):
                with np.load(bank / f"{key}_{i}.npz") as f:
                    for k in f.files:
                        md.update(f[k].tobytes())
            hashes.append((name, gap, md.hexdigest(), digest(bank / (key + ".json"))))
    save(out / "forced.tsv", "contrast gap view method pairs " + " ".join(CASES) + " same comparable", ledger)
    save(out / "sample_sizes.tsv", "contrast gap view group minimum mean maximum at_least_two", sizes)
    save(out / "discovery_states.tsv", "contrast view state mean scale floor", norms)
    save(out / "bank_hashes.tsv", "contrast gap numerical_sha256 fit_sha256", hashes)


def inputs(root, prep, registry, store, atlas, bank):
    _, _, _, pins = ancient.inputs(registry, store)
    lines = pins.decode().splitlines() if isinstance(pins, bytes) else pins.splitlines()
    rows = [[r[0], r[1], r[3]] for r in (line.split("\t") for line in lines[1:])]
    rows.extend(
        [
            [r["input"], "Study 76 public donor ledger, Phase 3 GRCh37", r["digest"]]
            for r in read(study(76) / "outputs/inputs.tsv")
            if r["input"].startswith(("ref/", "population", "pedigree", "phase3"))
        ]
    )
    rows.append(
        [
            "modern.npz",
            "Study 76 verified phased donors",
            "55e8f0e79f2e2bb10ea48198a734ae40381d64ac862aa223179a23af26b4de76",
        ]
    )
    rows.append(["graph.json", "Genetic Pattern Atlas", four.GRAPH])
    for k in ["identity_horizon.json", "modularity_fate.json"]:
        rows.append([k, "Genetic Pattern Atlas", digest(atlas / "audits" / k)])
    for f in json.loads((store / "manifest.json").read_text())["files"]:
        if f["file"] == "person_registry.jsonl.gz":
            continue
        rows.append([f["file"], "Atlas catalog manifest", f["sha256"]])
    for f in [
        study(72) / "prepare.py",
        study(73) / "outputs/all_rare_haplotypes.tsv",
        study(73) / "classify_lineage_markers.py",
        study(74) / "run_pedigree_transmission.py",
        study(76) / "prepare.py",
        study(76) / "communities.py",
        study(80) / "definition_triples.tsv",
    ]:
        rows.append([f.name, f"{f.relative_to(study(78).parent)}", digest(f)])
    for f in sorted(prep.iterdir()):
        if f.suffix == ".npz":
            h = hashlib.sha256()
            with np.load(f) as z:
                for k in sorted(z.files):
                    v = z[k]
                    h.update(k.encode())
                    h.update(str((v.dtype, v.shape)).encode())
                    h.update(v.tobytes())
            rows.append(
                [f.name, "Study preparation, sorted array names, dtype shape and bytes", h.hexdigest()]
            )
        elif f.suffix in [".json", ".tsv"]:
            rows.append([f.name, "Study preparation", digest(f)])
    for n in range(77, 81):
        save(root / str(n) / "inputs.tsv", "input source sha256", rows)


if __name__ == "__main__":
    versions()
    root, prep, registry, store, atlas, bank = map(Path, sys.argv[1:])
    technical(atlas, root / "78")
    paired(bank, prep, root / "78")
    inputs(root, prep, registry, store, atlas, bank)
