"""Replay five frozen public genotype fits with an independently installed toolkit."""
import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np

from adaptive_kinship import IMPLEMENTATION, adaptive, panels, regional, stability
from adaptive_kinship.__main__ import main as command

# The table inventory below comes from 4a68a9e15f4f22676a75760375e699677a86081b.
REFERENCE = "50a4d1a6fd5e598164fd876229db3f90bf690ac50dc9505bbb7f5652b7a96d9e"
SCREEN = ("agreement chromosomes consensus consensus_memberships iterations memberships "
          "nodes screen sources summary tracts validation").split()
STABILITY = "draws inputs method pairs summary tracks".split()
BACKGROUND = {
    "reference": "f9e8ff5759e71f60f55bd238df00c79b588c2bd459b7cfc339adcd3b926bcaa7",
    "audit": "9ef567e9f4caa3bae56b1ac94fe900d3d1aca07ab21183c00c196040ef042096",
    "pairs": "b7b5866de904266dc0f0bb9668b556a8af6db17e73d632cc190f978c4f5cfb05",
}


def layout(root):
    viking = root / "01_viking_age_pilot/outputs"
    pacific = root / "02_pacific"
    study = root / "03_adaptive_kinship"
    out = study / "outputs"
    p_out = pacific / "adaptive/outputs"
    work = study / "work"
    periods = pacific / "adaptive/work/periods"
    yield ("pooled", pacific / "outputs/pooled/roster.tsv", work / "pacific.npz",
           p_out / "pacific", p_out / "regional/pooled")
    for name in ("early", "late"):
        yield (name, periods / f"{name}.tsv", periods / f"{name}.npz",
               p_out / "periods" / name, p_out / "regional" / name)
    for name, folder in (("medieval", out), ("viking", viking)):
        yield (name, folder / f"{name}_roster.tsv", work / f"{name}.npz",
               out / name, out / "regional" / name)


def reference(root):
    """Check the study tables even on a compute host without Git."""
    out = root / "03_adaptive_kinship/outputs"
    files = [out / "stability" / f"{k}.tsv" for k in STABILITY]
    files += [out / "location" / f"{k}.tsv" for k in ("positives", "summary")]
    for _, _, _, screen, region in layout(root):
        files += [screen / f"{k}.tsv" for k in SCREEN]
        files += [region / f"{k}.tsv" for k in ("windows", "checks")]
    return sha256("".join(f"{panels.digest(p)}  {p.relative_to(root).as_posix()}\n"
                          for p in sorted(files)).encode()).hexdigest()


def compare(folder, original, names):
    for name in names:
        file = name + ".tsv"
        if panels.digest(folder / file) != panels.digest(original / file):
            raise ValueError(f"Different results in {folder / file}")


def pair(row):
    return row["id1"], row["id2"]


def check_inputs(name, roster, archive, snp, expected):
    sources = [dict(study=name, input_id=p.name, size_bytes=p.stat().st_size,
                    sha256=panels.digest(p)) for p in (roster, archive, snp)]
    original = [r for r in panels.read(expected / "stability/inputs.tsv") if r["study"] == name]
    if [dict(r, size_bytes=int(r["size_bytes"])) for r in original] != sources:
        raise ValueError(f"{name} input identity")
    return sources


def background(args, name, roster, archive, screen, region):
    """Apply only the registered pair exclusions, withholding labels and forced tests."""
    expected = args.root / "03_adaptive_kinship/outputs"
    check_inputs(name, roster, archive, args.snp, expected)
    work = args.out / name
    folder = work / "out"
    rows = panels.read(roster)
    fields = [k for k in ("genetic_id", "master_id", "role", "damage") if k in rows[0]]
    panels.write(work / "roster.tsv", [{k: r[k] for k in fields} for r in rows])
    blocked = {"known", "prior_segment", "prior_genome"}
    exclusions = [dict(id1=r["id1"], id2=r["id2"]) for r in panels.read(region / "checks.tsv")
                  if blocked.intersection(r["groups"].split(","))]
    panels.write(work / "exclude.tsv", exclusions)
    command(list(map(str, ["background", "--roster", work / "roster.tsv", "--archive", archive,
                           "--snp", args.snp, "--out", folder, "--cache", work / "cache",
                           "--exclude", work / "exclude.tsv", "--workers", args.workers])))

    def prior(table):
        return [r for r in panels.read(expected / "background" / (table + ".tsv"))
                if r["study"] == name]

    # The benchmark also included forced diagnostic pairs, so the hashes of whole
    # donor matrices need not agree. Check ordered donor indices on shared targets.
    ref, = prior("reference")
    observed, = panels.read(folder / "reference.tsv")
    for key, value in ref.items():
        if key != "study" and not key.endswith("_sha256") and observed[key] != value:
            raise ValueError(f"{name} different background pool {key}")
    targets = [r for r in prior("pairs") if r["route"] == "1"]
    keys = set(map(pair, targets))
    audits = [r for r in prior("audit") if pair(r) in keys]
    for table, expected_rows in (("pairs", targets), ("audit", audits)):
        observed = panels.read(folder / (table + ".tsv"))
        for old, new in zip(expected_rows, observed, strict=True):
            if old.keys() != new.keys():
                raise ValueError(f"{name} changed {table} columns")
            for key in old.keys() - {"study", "groups", "read_sites"}:
                if old[key] != new[key]:
                    raise ValueError(f"{name} {table} differs at {pair(old)} {key}")
    print(name, len(exclusions), "exclusions,", len(targets), "routed pairs and", len(audits),
          "ordered reference lists matched", flush=True)


def fit(args, name, roster, archive, screen, region):
    expected = args.root / "03_adaptive_kinship/outputs"
    folder = args.out / name
    cache = folder / "moments.npz"
    sources = check_inputs(name, roster, archive, args.snp, expected)
    panel = panels.load_panel(roster, archive, args.snp)
    if sources != [dict(study=name, **r) for r in panel.sources]:
        raise ValueError(f"{name} loaded input identity")
    result, _ = adaptive.run(panel, folder, cache)
    compare(folder, screen, SCREEN)
    with TemporaryDirectory() as tmp:
        data, windows = regional.regional_fit(panel, panels.moments(panel, cache), result,
                                              regional.compiler(tmp))
    panels.write(folder / "windows.tsv", windows)
    compare(folder, region, ("windows",))
    # Compare every recomputed score before selecting the original positive controls.
    old = args.root / "03_adaptive_kinship/work/regional" / f"{name}.npz"
    with np.load(old, allow_pickle=False) as saved:
        if (str(saved["fingerprint"]) != panel.fingerprint()
                or str(saved["membership"]) != panels.digest(screen / "memberships.tsv")):
            raise ValueError(f"{name} regional reference identity")
        for field in ("i", "j", "original", "trigger", "index", "factor", "ratio", "z", "expected_ratio"):
            if not np.array_equal(data[field], saved[field]):
                raise ValueError(f"{name} regional {field}")
    print(name, len(data["i"]), "regional comparisons identical", flush=True)

    controls = {pair(r): r for r in panels.read(expected / "location/positives.tsv")
                if r["study"] == name and r["variant"] == "plain_regional" and r["joint"] == "1"}
    checks = {pair(r): r for r in panels.read(region / "checks.tsv")}
    ids = [r["genetic_id"] for r in panel.rows]
    selected = [k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))
                if (ids[i], ids[j]) in controls]
    if len(selected) != len(controls):
        raise ValueError(f"{name} missing controls")
    batch = stability.execute(name, panel, result, data, selected, args.workers, reverse=True)
    groups = defaultdict(list)
    for row, _, _, audit in batch:
        record = controls.pop(pair(row))
        if not row["joint"] or any(str(v) != record[k] for k, v in audit.items()):
            raise ValueError(f"{name} original segment mismatch for {pair(row)}")
        for group in checks[pair(row)]["groups"].split(","):
            groups[group].append(row)
    if controls:
        raise ValueError(f"{name} missing results")
    summary = []
    for r in panels.read(expected / "location/summary.tsv"):
        if r["study"] == name and r["variant"] == "plain_regional":
            tag = r["group"]
            summary.append(stability.summarize(name, tag, groups[tag], int(r["possible"]),
                                               int(r["scored"]), int(r["flags"]),
                                               r["direct_joint"] != "NA"))
    return batch, summary, sources


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True, help="Public study checkout with prepared inputs")
    p.add_argument("--snp", type=Path, required=True, help="Original public marker map")
    p.add_argument("--out", type=Path, required=True, help="New scratch directory")
    p.add_argument("--workers", type=int, choices=range(1, 17), default=4)
    p.add_argument("--background", action="store_true",
                   help="Run the separate pooled Pacific and medieval background comparison")
    args = p.parse_args()
    started = time.monotonic()
    identity = reference(args.root)
    if identity != REFERENCE:
        raise ValueError(f"Unexpected study tables {identity}")
    print("Implementation", IMPLEMENTATION, flush=True)
    args.out.mkdir(parents=True)
    if args.background:
        for name, digest in BACKGROUND.items():
            path = args.root / "03_adaptive_kinship/outputs/background" / (name + ".tsv")
            if panels.digest(path) != digest:
                raise ValueError(f"Unexpected background table {name}")
        for inputs in layout(args.root):
            if inputs[0] in ("pooled", "medieval"):
                background(args, *inputs)
        print("Both background checks matched in", round(time.monotonic() - started), "seconds.")
        return
    batch, summary, sources = [], [], []
    for inputs in layout(args.root):
        b, s, rows = fit(args, *inputs)
        batch.extend(b)
        summary.extend(s)
        sources.extend(rows)
    stability.export(args.out / "stability", batch, summary, sources)
    compare(args.out / "stability", args.root / "03_adaptive_kinship/outputs/stability", STABILITY)
    print("All five screens, regional fits and stability tables matched in",
          round(time.monotonic() - started), "seconds.")


if __name__ == "__main__":
    main()
