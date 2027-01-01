#!/usr/bin/env python3
"""Check the public records offline. This does not reopen the genotype matrix."""
import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pins(path):
    rows = read(path)
    check(len(rows) == len({r["name"] for r in rows}), "Repeated input")
    check(all(re.fullmatch("[a-f0-9]{64}", r["sha256"]) and int(r["bytes"]) > 0 for r in rows),
          "Bad file pin")
    return {r["name"]: r["sha256"] for r in rows}


def check_review(out, review, hits, checks, stats):
    """Reconcile the chromosome counts, the exclusion list and the reason for each review."""
    observed = defaultdict(list)
    for r in checks:
        key = r["a"], r["b"]
        observed[key].append((int(r["chromosome"]), int(r["joint"]), int(r["mismatches"])))
    flags = {(r["a"], r["b"]): r for r in hits}
    check(set(observed) == review and len(flags) == len(hits), "Duplicate review coverage")
    summaries = read(out / "identity_review.tsv")
    by_pair = {tuple(sorted((r["capture"], r["other"]))): r for r in summaries}
    check(len(summaries) == len(by_pair) and set(by_pair) == review, "Review summary coverage")
    for pair, data in observed.items():
        row = by_pair[pair]
        check([c for c, _, _ in data] == list(range(1, 23)) and
              all(0 <= d <= n for _, n, d in data), "Invalid per-chromosome counts")
        check(sum(n for _, n, _ in data) == int(row["joint"]) and
              sum(d for _, _, d in data) == int(row["mismatches"]), "Review totals")
        flag = flags.get(pair)
        if flag:
            n = sum(joint >= 30 for _, joint, _ in data)
            check(12 <= n == int(flag["observed_chroms"]) and 0.75 * n <= int(flag["n_le65"]) <= n
                  and float(flag["median_ratio"]) <= 0.65 and row["status"] == flag["status"],
                  "Identity flag inconsistent with evidence")
        else:
            check(row["identifier_match"] and row["status"] == "unflagged", "Unexplained review")
    for entry in stats:
        internal = entry["pool"] == "capture_capture"
        check(sum(all(x.startswith("akbari4:") for x in p) == internal for p in flags)
              == int(entry["flagged"]), "Flag pool")


def verify(out):
    if out == HERE / "outputs":
        checked = {row["file"]: row["sha256"] for row in read(HERE / "checksums.tsv")}
        check(checked == {p.name: sha(p) for p in out.glob("*.tsv")}, "Tracked outputs changed")
    for path in out.glob("*.tsv"):
        text = path.read_text()
        check(not re.search(r"/(?:home|media|tmp|Users)/|[A-Za-z]:\\", text), "Local path")
    inputs = pins(out / "inputs.tsv")
    check(inputs["TGENO.snp"] == inputs["1240K.snp"] ==
          "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf", "Wrong source map")
    check(inputs["checksums.tsv"] == "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
          and inputs["merge_manifest.tsv"] == "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
          "Wrong registry release or bundle")
    check(inputs["ranges.tsv"] == sha(HERE / "ranges.tsv"), "Range pins changed")
    check(pins(out / "bundle.tsv")["markers.snp"] == inputs["markers.snp"] ==
          "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0", "Wrong target")
    identity_inputs = pins(out / "identity_inputs.tsv")
    check(identity_inputs["historical_profiles.tsv"] ==
          "a7b1c5de1bff27390e68eb55c69acc557569811e2158fe3a9c3defc177e633f6", "Wrong profiles")
    for name in ("inputs.tsv", "bundle.tsv"):
        check(identity_inputs[name] == sha(out / name), "Audit belongs to another import")
    categories = read(out / "source_counts.tsv")
    check(sum(int(r["source_rows"]) for r in categories) == 16339
          and [int(r["selected"]) for r in categories if r["selected"] != "0"] == [9426],
          "Cohort counts")
    rows = read(out / "capture.tsv")
    for field in ("genetic_id", "master_id", "sample_accession", "run_accession", "source_row"):
        check(len(rows) == len({r[field] for r in rows if r[field]}) == 9426, field)
    check(sum(int(r["libraries"]) for r in rows) == 17880, "Libraries")
    check(Counter(r["registry_match"] for r in rows) == {"exact": 35, "master_only": 7, "": 9384},
          "Registry overlaps")
    check(Counter(r["unrelated_set"] for r in rows) == {"0": 1361, "1": 8065}, "Selection")
    check(all(("minus" in r["udg"]) == (r["tv_only_guard"] == "1") for r in rows)
          and sum(int(r["tv_only_guard"]) for r in rows) == 56, "Damage flags")
    check(sum(r["region"] == "SE" and r["mean_bp"] in {"2075", "2026"} for r in rows) == 27,
          "SE date subset")
    markers = read(out / "markers.tsv")
    check([int(r["chromosome"]) for r in markers] == list(range(1, 23)), "Missing chromosomes")
    check(sum(int(r["source"]) for r in markers) == 1150639 and
          sum(int(r["shared"]) for r in markers) == 711580, "Map totals")
    check(all(sum(int(r[k]) for k in ("AC", "AG", "AT", "CG", "CT", "GT")) == int(r["shared"])
              for r in markers), "Allele classes")
    control = read(out / "control.tsv")
    check([int(r["chromosome"]) for r in control] == list(range(1, 23))
          and all(r["assay"] == "R42.SG" and int(r["joint"]) > 0 and r["mismatches"] == "0"
                  for r in control) and sum(int(r["joint"]) for r in control) == 699433,
          "Control concordance")
    ranges = read(HERE / "ranges.tsv")
    check(len(ranges) == 26, "Missing range")
    for r in ranges:
        start = 48 + 308254 * (int(r["source_row"]) - 1)
        check((int(r["first_byte"]), int(r["last_byte"])) == (start, start + 308253), "Bad range")
    full = "TGENO.geno" in inputs
    check(full != ("TGENO header" in inputs), "Unclear source coverage")
    check(full or out != HERE / "outputs", "The published import needs the complete source")
    if full:
        check(inputs["TGENO.geno"] ==
              "d550e26d29b0dc5bcad7241d5bf9e6c6bfd46f7a987c2ed75b2ab7651d9ace13", "Wrong TGENO")
    label = "capture_panel" if full else "range_replay"
    check(all(r["source"] == label for r in read(out / "bundle.tsv")), "Wrong panel label")
    expected = [r["genetic_id"] for r in rows] if full else [
        r["genetic_id"] for r in ranges if r["genetic_id"] != "R42.SG"]
    calls = read(out / "coverage.tsv")
    n = len(calls)
    check(n == (9426 if full else 25) and [r["genetic_id"] for r in calls] == expected,
          "Incomplete or reordered genotypes")
    check(all(0 < int(r["transversions"]) <= min(139195, int(r["observed"])) and
              int(r["observed"]) <= 711580 and int(r["autosomes"]) == 22 for r in calls),
          "Impossible coverage")
    centers = read(out / "identity_centers.tsv")
    check([int(r["chrom"]) for r in centers] == list(range(1, 23))
          and all(0 < float(r["median"]) < 1 for r in centers), "Missing baselines")
    stats = read(out / "identity_counts.tsv")
    check([r["pool"] for r in stats] == ["capture_capture", "capture_reference"], "Audit pools")
    check([int(r["tested"]) for r in stats] == [n * (n - 1) // 2, n * 14399], "Audit denominators")
    check(all(int(r["sparse"]) + int(r["assessable"]) == int(r["tested"]) for r in stats),
          "Unaccounted comparisons")
    sparse = read(out / "identity_sparse.tsv")
    hits = read(out / "identity_audit.tsv")
    check(len(sparse) == len({(r["a"], r["b"]) for r in sparse}) == sum(int(r["sparse"]) for r in stats)
          and all(int(r["observed_chroms"]) < 12 for r in sparse), "Sparse comparisons")
    checks = read(out / "identity_chromosomes.tsv")
    imported = set(expected)
    review = {tuple(sorted(("akbari4:" + r["genetic_id"], other)))
              for r in rows if r["genetic_id"] in imported and r["registry_held"] == "0"
              for other in r["registry_assays"].split(",") if other}
    review.update((r["a"], r["b"]) for r in hits)
    check_review(out, review, hits, checks, stats)
    check({(r["a"], r["b"], r["observed_chroms"]) for r in sparse} ==
          {("akbari4:" + name, "Ash133.SG", "1") for name in imported}, "Sparse exceptions")
    if full:
        nominations = read(out / "identity_review.tsv")
        check(sum(int(r["markers"]) for r in centers) == 704968, "Identity mask")
        check(len({r["capture"] for r in nominations}) == len({r["other"] for r in nominations})
              == len(hits) == 55 and all(r["status"] == "hold" and r["n_le65"] == "22" for r in hits),
              "Unexpected identity holds")
        check(Counter((r["identifier_match"], r["mismatches"] == "0") for r in nominations) ==
              {("exact", True): 35, ("master_only", True): 2, ("master_only", False): 5,
               ("", False): 13}, "Reconcile identifier and genotype evidence")
        held = {r["capture"] for r in nominations}
        subset = {"akbari4:" + r["genetic_id"] for r in rows
                  if r["region"] == "SE" and r["mean_bp"] in {"2075", "2026"}}
        check(held.isdisjoint(subset), "Review the SE date subset")
    print(f"Verified records for {n:,} of {len(rows):,} assays, 711,580 shared positions, "
          f"{len(hits)} identity flags and {len(sparse)} sparse comparisons.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE / "outputs")
