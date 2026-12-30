"""Known-direction calibration for the sample sizes that survived the census."""

import sys
from pathlib import Path

import numpy as np
from scipy.stats import binom, norm
from sources import read, save, versions


def run(root):
    n = int(
        next(
            x["eligible"]
            for x in read(root / "77/eligibility.tsv")
            if (x["components"], x["pattern"], x["start"], x["contrast"])
            == ("primary", "global", "500", "fine")
        )
    )
    rows = []
    for setting in ["inheritance", "frequency", "association", "assay"]:
        rng = np.random.default_rng([77001, 101, len(rows)])
        # Two random parental chromosomes per locus, family ancestry drawn once.
        p = rng.uniform(0.12, 0.88, (512, n, 1, 1))
        f = rng.uniform(0.1, 0.9, (512, 1, 16, 2))
        m = rng.random((512, n, 16, 2)) < p
        dosage = (rng.random(m.shape) < np.where(m, f, 1 - f)).sum(-1)
        if setting == "association":
            copy = rng.random((512, n, 3)) < 0.5
            dosage[:, :, 1:4] = np.where(copy, dosage[:, :, :1], dosage[:, :, 1:4])
        if setting == "assay":
            mask = rng.random(dosage.shape) < p[..., 0]
            dosage = np.where(mask, 1, dosage)
        mu = dosage.mean(1, keepdims=True)
        z = dosage - mu
        i, j = np.triu_indices(4, 1)
        effect = (z[:, :, i] * z[:, :, j]).mean(-1)
        effect = (effect - effect.mean(1, keepdims=True)) / effect.std(1, keepdims=True)
        assert np.isfinite(effect).all()
        # Known nuisance response is removed before the oracle sees the target.
        noise = rng.normal(size=(512, n))
        nuisance = p[:, :, 0, 0] if setting != "frequency" else dosage.mean(-1)
        for r in [0, 0.01, 0.02, 0.05]:
            y = nuisance + effect * np.sqrt(r / (1 - r)) + noise
            stat = ((y - nuisance) * effect).sum(1) / np.sqrt(n)
            power = norm.cdf(np.sqrt(n * r / (1 - r)) - norm.ppf(0.95))
            need = int(np.ceil((norm.ppf(0.95) + norm.ppf(0.8)) ** 2 * (1 - r) / r)) if r else "NA"
            rows.append([setting, n, r, 512, int((stat > norm.ppf(0.95)).sum()), round(power, 6), need])
    save(root / "77/power.tsv", "scenario people gain draws oracle_detections exact_power minimum_n", rows)
    n = int(next(x["pedigrees"] for x in read(root / "79/family_counts.tsv") if x["subset"] == "eligible"))
    save(
        root / "79/power.tsv",
        "pedigrees gain min_favorable power minimum_pedigrees",
        [
            [n, p, 5, binom.sf(4, n, p), next(k for k in range(5, 500) if binom.sf(4, k, p) >= 0.8)]
            for p in [0.05, 0.1]
        ],
    )


if __name__ == "__main__":
    versions()
    run(Path(sys.argv[1]))
