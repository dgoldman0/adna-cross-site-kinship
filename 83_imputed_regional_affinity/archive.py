"""Check existing full-sequence products against their own aligned read counts."""

import json
import os
from pathlib import Path

import h5py
import numpy as np
from common import HAP, save, sha


def main():
    root = Path(os.environ["ROOT"])
    prep = Path(os.environ["PREP"])
    roster = json.loads((prep / "roster.json").read_text())
    by = {}
    for r in roster:
        by.setdefault(r["mid"].casefold(), []).append(r)
    locations = sorted(
        d
        for pattern in ("*/work*/checkpoints", "*/work*/*/checkpoints")
        for d in root.glob(pattern)
        if d.parts[-1] == "checkpoints"
        and d.relative_to(root).parts[0][:2]
        in ["37", "42", "43", "47", "48", "51", "52", "62", "65"]
        and (d.parent / "pileups").is_dir()
    )
    assert len(locations) == 10
    tests = []
    for folder in locations:
        for path in sorted(folder.glob("*.npz")):
            sid = path.stem
            pile = folder.parent / "pileups" / path.name
            qc = path.with_suffix(".imp_qc.json")
            gp = float(json.loads(qc.read_text())["aut_gp99_frac"])
            who = by.get(sid.casefold(), [])
            r = who[0] if len(who) == 1 else None
            label = (
                "unresolved"
                if r is None
                else "held"
                if r["hold"]
                else "low_GP"
                if gp < 0.65
                else "eligible"
            )
            tests.append([path, pile, qc, sid, gp, r, label])
    assert len(tests) == len({t[3] for t in tests}) == 76
    used = set()
    for item in sorted(tests, key=lambda t: (-t[4], t[3])):
        if item[-1] == "eligible":
            arm = item[5]["all_arms"]
            item[-1] = "same_component" if arm in used else "retained"
            used.add(arm)
    masks = {}
    for c in range(1, 23):
        with h5py.File(HAP / f"chr{c}.hdf5") as h:
            v = np.char.add(
                h["variants/REF"][:].astype(str).ravel(),
                h["variants/ALT"][:, 0].astype(str),
            )
            masks[c] = np.isin(v, ["AC", "CA", "TG", "GT", "AT", "TA", "CG", "GC"])
    rows = []
    for path, pile, qc, sid, gp, r, label in tests:
        n = discord = valid = conf = 0
        with np.load(path) as g, np.load(pile) as reads:
            for c, m in masks.items():
                p = g[f"gp_{c}"]
                a, b = reads[f"rc_{c}"], reads[f"ac_{c}"]
                assert p.shape == (len(m), 3) and a.shape == b.shape == m.shape
                valid += int(np.isfinite(p[:, 0]).sum())
                conf += int((p.max(1) >= 0.99).sum())
                ref, alt = m & (p[:, 0] >= 0.99), m & (p[:, 2] >= 0.99)
                n += int(a[ref | alt].sum() + b[ref | alt].sum())
                discord += int(b[ref].sum() + a[alt].sum())
        frac = conf / valid
        assert abs(frac - gp) < 0.001, (sid, gp, frac)
        rows.append(
            (
                str(path.parent.parent.relative_to(root)),
                sid,
                r["i"] if r else "NA",
                r["all_arms"] if r else "NA",
                label,
                gp,
                valid,
                conf,
                n,
                discord,
                "%.7f" % (1 - discord / n) if n else "NA",
                sha(path),
                sha(pile),
                sha(qc),
            )
        )
    save(
        "archive",
        "source sample roster_index component status reported_gp99 valid gp99 tv_reads discordant concordance phase_sha256 pileup_sha256 qc_sha256",
        rows,
    )
    print("paired", len(rows), "kept", len(used), flush=True)


if __name__ == "__main__":
    main()
