"""Audit the selected tests and compare local intervals on the same GRCh37 map."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "screen"))
from collect import check, pair, read, write, sha
from validation import interval_ok, stable_tv, intersections

RUNS = ("punic", "southeast", "southwest", "internal")


def summarize(root):
    out = root / "results"
    persons = {r["id"]: r for r in read(out / "people.tsv")}
    targets = {(r["run"], pair(r)): r for r in read(out / "targets.tsv")}
    pools = defaultdict(set)
    for r in read(out / "groups.tsv"):
        pools[r["group"]].add(r["id"])
    blocks = defaultdict(list)
    tested = {pair(r) for r in read(HERE.parent / "screen/outputs/validation.tsv")
              if r["screen"] == "joint"}
    for r in read(HERE.parent / "screen/outputs/tracts.tsv"):
        if r["screen"] == "joint" and r["interval_pass"] == "1":
            blocks["original", pair(r)].append(r)
    results = defaultdict(list)
    passes = {}
    for run in RUNS:
        folder = root / run
        tests = folder / "tests"
        check({pair(r) for r in read(folder / "pairs.tsv")} ==
              {k for label, k in targets if label == run}, "Pair list changed")
        logged = {r["key"]: r["value"] for r in read(tests / "stage2_manifest.tsv")
                  if r["key"] != "elapsed_seconds"}
        for name in ("panel.npz", "panel.tsv", "markers.snp", "embedding.npz"):
            key = "embedding" if name == "embedding.npz" else name
            check(logged[key + "_sha256"] == sha(folder / name), "Stage 2 input changed " + name)
        results["manifests"].append(dict(run=run, **logged))
        peers = defaultdict(list)
        for r in read(tests / "peers.tsv"):
            g = r["peer_id"]
            check(g in pools["peers_" + run], "Foreign peer")
            peers[pair(r)].append(g)
            results["peers"].append(dict(run=run, **r))
        for r in read(tests / "substitutions.tsv"):
            results["substitutions"].append(dict(run=run, **r))
        for r in read(tests / "tracts.tsv"):
            passed = interval_ok(r)
            if passed:
                blocks[run, pair(r)].append(r)
            results["tracts"].append(dict(run=run, **r, interval_pass=int(passed)))
        for r in read(tests / "validation_summary.tsv"):
            key = pair(r)
            g = [persons[i] for i in key]
            t = targets[run, key]
            check(all(float(t[f]) == int(r[f]) for f in ("ov_all", "ov_tv")), "Overlap changed")
            strict = blocks[run, key]
            n = int(r["peers_selected"])
            passed = n >= 15 and len(strict) > 0 and stable_tv(r)
            passes[run, key] = passed
            origins = Counter(persons[i]["site"].split(" (")[0] or persons[i]["region"] for i in peers[key])
            r.pop("tracts_4way")
            results["tests"].append(dict(run=run, role=t["role"], **r,
                n_strict=len(strict), n_chrom=len({s["chrom"] for s in strict}),
                tv_stable=int(stable_tv(r)), numerical_pass=int(passed),
                mean_gap_years=abs(float(g[0]["mean_bp"])-float(g[1]["mean_bp"])),
                damage_flag=max(i["tv_guard"] for i in g),
                peer_sources="|".join(k+"="+str(v) for k, v in sorted(origins.items()))))
    check(len(results["tests"]) == len(passes) == len(targets) == 128, "Incomplete runs")
    for run, key in sorted(targets):
        if run != "punic" or targets[run, key]["role"] != "lead":
            continue
        a, b = key
        local = [blocks[k, key] for k in ("punic", "southeast")]
        original = blocks["original", key]
        spans = list(intersections(local))
        shared = list(intersections(local + [original]))
        for span in spans:
            results["overlap"].append(dict(a=a, b=b, **span))
        control = all(passes[k, ("I24494.AG", "R11780.SG")] for k in RUNS[:2])
        criteria = control and all(passes[k, key] for k in RUNS[:2])
        n = len({s["chrom"] for s in spans})
        results["carthage"].append(dict(historical=a, capture=b,
             historical_mt=persons[a]["mt"], capture_mt=persons[b]["mt"],
             punic_pass=int(passes["punic", key]), southeast_pass=int(passes["southeast", key]),
             punic_intervals=len(local[0]), southeast_intervals=len(local[1]),
             common_chromosomes=n, original_intervals=len(original) if key in tested else "untested",
             all_three_chromosomes=len({s["chrom"] for s in shared}) if key in tested else "untested",
             local_support=int(criteria and n > 0)))
    for name, rows in results.items():
        write(out / (name + ".tsv"), rows)
    for row in results["carthage"]:
        print(row)
    print(Counter((r["run"], r["role"], r["numerical_pass"]) for r in results["tests"]))
    write(out / "checksums.tsv", [dict(file=f.name, sha256=sha(f)) for f in sorted(out.glob("*.tsv"))
                                  if f.name != "checksums.tsv"])


if __name__ == "__main__":
    summarize(Path(sys.argv[1]))
