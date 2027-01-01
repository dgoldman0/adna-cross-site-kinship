"""Post-screen comparison of the internal leads and completion of the cross-panel shortlist.

After inspecting the counts, extend the original top-ranked checks to every
additional internal nomination among the common people, and every remaining
conservative cross-panel nomination. Use the full capture map for internal
pairs, retaining the earlier shared-map checks as a separate sensitivity test.
"""
import argparse
from pathlib import Path
from nominate import INTAKE, describe, pg, read, require, saved, versions, write


def pairs(rows, flag):
    return {(r["a"], r["b"]) for r in rows if r[flag] == "1"}


def main(root):
    versions()
    modes = ["first", "common", "native"]
    out = root / "additional"
    out.mkdir()
    leads = {m: read(root / m / "outputs/leads.tsv") for m in modes}
    hold = {r["capture"] for r in read(INTAKE / "outputs/identity_review.tsv")}
    comparable = {m: [r for r in leads[m] if r["pool"] == "internal" and
                       not hold.intersection((r["a"], r["b"]))] for m in modes}
    candidates = {}
    for criterion in ("primary", "conservative"):
        joint, common, native = [pairs(comparable[m], criterion) for m in modes]
        for key in sorted((common | native) - joint):
            candidates.setdefault(key, criterion)
    # Scores below a filter can be essential to understanding why a pair was added.
    rows = []
    for mode in modes:
        _, ids, arrays, q = saved(root / mode)
        index = {g: i for i, g in enumerate(ids)}
        for (a, b), reason in sorted(candidates.items()):
            r = describe(ids, arrays, index[a], index[b], reason)
            rows.append(dict(fit=mode, **r))
        del arrays
    write(out / "changes.tsv", rows)
    for mode in ("first", "native"):
        prior = {tuple(sorted((r["a"], r["b"]))) for r in read(root / mode / "outputs/targets.tsv")}
        wanted = candidates if mode == "native" else {
            (r["a"], r["b"]): "historical" for r in leads[mode] if r["pool"] == "historical"
            and r["conservative"] == "1" and r["review"] == "0"}
        additional = [dict(a=a, b=b, reason=reason) for (a, b), reason in sorted(wanted.items())
                      if (a, b) not in prior]
        pg.write_tsv(out / (mode + ".tsv"), additional, ["a", "b", "reason"])
        print(mode, "additional", len(additional), flush=True)
    require(len(candidates) == 46, "Revisit the post-screen case selection")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    main(parser.parse_args().root)
