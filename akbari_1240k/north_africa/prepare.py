"""Verify the joint survey, define both cohorts, and take exact row slices for Stage 2."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import argparse
import hashlib
import subprocess
import sys

import numpy as np
import adaptive_kinship
import genetic_kinship
import genetic_network
from tools import stage2_validate

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from roster import BUNDLE, COLLECTION, GRAPH, read, write, require, index, reference

SCREEN = "5857970bc07fc81984be97e34ccf11b2c338c2ae336a3b4c6904ecac849192ec"
S = HERE.parent / "screen" / "outputs"
NORTH = {"Tunisia", "Morocco", "Algeria", "Libya"}
CONTROLS = {("I24494.AG", "R11780.SG"): "parent_child",
            ("I24193.AG", "I24494.AG"): "second_degree"}
LUCENA = {("I35804.TW", "I37209.TW"): "parent_child"}


def versions():
    v = adaptive_kinship.__version__, genetic_kinship.__version__, genetic_network.__version__
    print("Adaptive Kinship, Genetic Kinship, Discovery, NumPy:", *v, np.__version__, flush=True)
    require(v == ("0.6.0", "0.2.7", "0.10.0"), "Different toolkit")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_sources(registry, base):
    pins = []

    def pin(path, label, expected):
        value = sha(path)
        require(value == expected, f"Unexpected {label}: {value}")
        pins.append(dict(input=label, bytes=path.stat().st_size, sha256=value))

    pin(S.parent / "checksums.tsv", "screen/checksums.tsv", SCREEN)
    for r in read(S.parent / "checksums.tsv"):
        pin(S / r["file"], "screen/" + r["file"], r["sha256"])
    inputs = index(read(S / "inputs.tsv"), "name")
    for name in ("capture.tsv", "identity_review.tsv"):
        pin(HERE.parent / "outputs" / name, "intake/" + name, inputs[name]["sha256"])
    pin(HERE.parent.parent / "36_punic_greek_med/outputs/people.tsv", "study36/people.tsv",
        "717912f532c5f00602ed6b05a4b64ccd0bd746a16718d6277aca3ccf02348f28")
    pin(HERE.parent.parent / "36_punic_greek_med/outputs/clusters.tsv", "study36/clusters.tsv",
        "6374dd7b7c6cfb16f372c55a8110440aec4c80e1338826b101101fab7e3ef4f9")
    src = Path(stage2_validate.__file__).resolve().parents[1]
    for name, r in inputs.items():
        if "/" in name and name.endswith(".py"):
            pin(src / name, name, r["sha256"])
    release = registry / "releases" / COLLECTION
    pin(release / "checksums.tsv", "collection", COLLECTION)
    manifest = index(read(release / "checksums.tsv"), "file")
    for name in ("merged.jsonl", "membership.tsv", "context/merged/historical_profiles.tsv",
                 "context/merged/date_overrides.tsv", "context/merged/relationships.tsv",
                 "context/merged/pedigrees.jsonl", "context/merged/validation.jsonl"):
        pin(release / name, name, manifest[name]["sha256"])
    require(manifest["merged.jsonl"]["sha256"] == GRAPH, "Wrong graph")
    bundle = Path(subprocess.check_output([sys.executable, "-B", str(registry / "genotype_bundle.py"),
                                          str(release), "--bundle-id", BUNDLE], text=True).strip())
    require(bundle.name == BUNDLE, "Wrong historical panel")
    pin(bundle / "merge_manifest.tsv", "bundle", BUNDLE)
    reg, selected = reference(release, bundle)
    for name, root in (("screen_panel.tsv", base / "panel"), ("fit_files.tsv", base)):
        for row in read(S / name):
            if row["screen"] == "joint":
                pin(root / row["name"], "joint/" + row["name"], row["sha256"])
    roster = index(read(base / "panel/panel.tsv"), "genetic_id")
    history = index(read(release / "context/merged/historical_profiles.tsv"), "genetic_id")
    captures = {"akbari4:" + r["genetic_id"]: r for r in read(HERE.parent / "outputs/capture.tsv")}
    omit = {r["capture"] for r in read(HERE.parent / "outputs/identity_review.tsv")}
    actual = set(roster) - set(history)
    require(actual == set(captures) - omit and len(actual) == 9371, "Capture identity filter changed")
    members = set(roster) & set(history)
    past = read(bundle / "panel.tsv")
    require(len(members) == 14399 and members.isdisjoint(reg.held)
            and [past[i]["genetic_id"] for i in selected.indices] == list(roster)[9371:],
            "Reference identity filter changed")
    print("Verified inputs and roster", len(roster), flush=True)
    return pins, roster, history, captures


def define(m, p, cap):
    holds = {r[k] for r in read(S / "identity_review.tsv") for k in ("a", "b")}
    def cohort(region, bp):
        return {g for g in m if g in cap and m[g]["region"] == region and m[g]["mean_bp"] == str(bp)}
    se, sw = cohort("SE", 2500), cohort("SW", 1200)
    punic = {g for g in m if g in p and p[g]["aadr_group"].startswith("Tunisia_Punic")}
    car = {g for g in punic if p[g]["site"] == "Carthage (Tunis)"}
    islands = {g for g in m if g in p and p[g]["primary_panel"] == "maghreb_canaries"
               and g.startswith(("gun", "CAN."))}
    mainland = {g for g in m if g in p and p[g]["country"] in NORTH}
    require((len(car), len(se), len(sw)) == (14, 34, 161), "Changed cohort")
    nominations = {(r["a"], r["b"]) if r["a"] in p else (r["b"], r["a"])
                   for r in read(S / "joint_leads.tsv") if r["pool"] == "historical"}
    c = {(a, b) for a, b in nominations if a in car}
    s = {(a, b) for a, b in nominations if b in sw}
    ch, cq = map(set, zip(*c))
    sh, sq = map(set, zip(*s))
    require((len(c), len(ch), len(cq), len(s), len(sh), len(sq)) == (5, 5, 5, 85, 15, 19)
            and sh <= mainland and cq - se == {"akbari4:I35168.TW"}, "Different nominations")
    require(not (holds & (se | sw | cq)), "Review needed")
    pools = {"carthage": (car, se | cq), "maghreb": (mainland | islands, sw)}
    endpoints = {"punic": {(a, b): "lead" if (a, b) in c else "reassigned"
                            for a, b in product(ch, cq)} | CONTROLS,
                 "southeast": {k: "lead" for k in c} | CONTROLS,
                 "southwest": {k: "lead" for k in s} | LUCENA}
    clean = {g for g, r in m.items() if r["tv_only_guard"] == r["review_counterpart"] == "0"
             and int(r["called"]) >= 200000} - holds
    basis = {g for g in m if m[g]["basis"] == "1"}
    unrelated = {g for g in sw | se if m[g]["unrelated"] == "1"}
    # Study 36 PG_C13, PG_C15 and PG_C17 include provisional links outside the registry.
    prior = {"I24215.AG.TW", "I24205.AG", "I24206.AG", "I28502.AG"}
    peers = {"punic": (clean & basis & punic) - ch - prior,
             "southeast": (clean & unrelated & se) - cq,
             "southwest": (clean & unrelated & sw) - sq}
    eligible = {g for g in sw & unrelated if m[g]["tv_only_guard"] == "0" and
                cap[g]["assay"].startswith("Twist") and int(m[g]["called_tv"]) >= 30000}
    shared = read(S / "shared.tsv")
    related = {frozenset((r["a"], r["b"])) for r in shared}
    # Fixed after the population tests. verify.py checks this addition against both rankings.
    focus = sq | {"akbari4:I39667.TW"}
    families = {r["component"] for r in shared if focus.intersection((r["a"], r["b"]))}
    internal = {}
    members = set()
    for family in sorted(families):
        ids = {r[i] for r in shared if r["component"] == family for i in ("a", "b")}
        members.update(ids)
        for key in combinations(sorted(ids), 2):
            internal[key] = "strict" if frozenset(key) in related else "additional"
    require(members <= sw and len(members) == 11 and len(internal) == 7, "Southwest families")
    endpoints["internal"] = internal | LUCENA
    peers["internal"] = peers["southwest"] - members
    kept = set()
    for g in sorted(eligible, key=lambda g: (-int(m[g]["called_tv"]), g)):
        if not any(frozenset((g, j)) in related for j in kept):
            kept.add(g)

    def historical(countries, lo=400, hi=1000):
        return {g for g in basis - islands if p[g]["country"] in countries and
                lo <= float(p[g]["mean_ce"]) <= hi and int(m[g]["called_tv"]) >= 30000}

    groups = dict(SE2500=se, SW1200=sw, Carthage=car, Maghreb=mainland, islands=islands,
                  discovery=sh, nominees=sq, eligible=kept, selected=kept & sq, others=kept - sq,
                  Algeria={g for g in mainland if p[g]["site"].startswith("Sitifis")},
                  Canaries={g for g in islands if int(m[g]["called_tv"]) >= 8000 and g != "gun008.SG"},
                  Iberia=historical({"Spain", "Portugal"}), Italy=historical({"Italy"}),
                  Nubia=historical({"Sudan"}), Levant=historical({"Israel", "Lebanon"}, -1200, -1))
    groups.update({"peers_" + k: v for k, v in peers.items()})
    require(len(groups["Algeria"]) == 3 and all(groups.values()), "Missing contrast populations")
    require(all(not any(m[g]["review_counterpart"] == "1" for g in groups[k])
                for k in ("Algeria", "Canaries", "discovery")), "Reference under review")
    return pools, endpoints, peers, groups, nominations


def prepare(registry, base, root):
    pins, m, p, cap = verify_sources(registry, base)
    pools, endpoints, peers, groups, nominated = define(m, p, cap)
    out = root / "results"
    out.mkdir(parents=True)
    write(out / "inputs.tsv", pins)
    write(out / "groups.tsv", [dict(group=k, id=g) for k, v in groups.items() for g in sorted(v)])
    print("Groups", {k: len(v) for k, v in groups.items()}, flush=True)
    idx = {g: j for j, g in enumerate(m)}
    with np.load(base / "embedding.npz", allow_pickle=False) as z:
        require(z["genetic_id"].tolist() == list(m) and z["basis_profiles"].item() == 7918, "Fit order")
        emb, ratios = z["embedding"], z["r_all"]
    arrays = {k: np.load(base / (k + ".npy"), mmap_mode="r") for k in ("ov_all", "ov_tv", "r_tv")}
    coverage = []
    for label, (past, new) in pools.items():
        for a in sorted(past):
            ii = [idx[b] for b in sorted(new)]
            ov = arrays["ov_all"][idx[a], ii]
            tv = arrays["ov_tv"][idx[a], ii]
            ok = (ov >= 20000) & (tv >= 4000)
            r = ratios[idx[a], ii]
            coverage.append(dict(pool=label, historical=a, tested=len(ii), adequate=int(ok.sum()),
                                 nominated=sum((a, b) in nominated for b in new),
                                 median_adjusted=round(float(np.median(r[ok])), 6) if ok.any() else "NA"))
    write(out / "coverage.tsv", coverage)
    targets = []
    for run, items in endpoints.items():
        for (a, b), role in sorted(items.items()):
            i, j = idx[a], idx[b]
            require(arrays["ov_all"][i, j] >= 20000 and arrays["ov_tv"][i, j] >= 4000,
                    "Sparse pair " + a + " " + b)
            require(min(ratios[i, j], arrays["r_tv"][i, j]) > .65, "Identity concern")
            targets.append(dict(run=run, a=a, b=b, role=role, r_all=ratios[i, j],
                                **{k: v[i, j] for k, v in arrays.items()}))
    write(out / "targets.tsv", targets)
    all_ids = set.union(*groups.values()) | {r[k] for r in targets for k in ("a", "b")}
    people = []
    study36 = index(read(HERE.parent.parent / "36_punic_greek_med/outputs/people.tsv"), "genetic_id")
    for g in sorted(all_ids):
        row, hist, query = m[g], p.get(g, {}), cap.get(g, {})
        people.append(dict(id=g, master=row["master_id"], region=row["region"], mean_bp=row["mean_bp"],
                           sex=row["sex"], mt=row["mt"], tv_guard=row["tv_only_guard"],
                           called=row["called"], called_tv=row["called_tv"], unrelated=row["unrelated"],
                           basis=row["basis"], review_counterpart=row["review_counterpart"],
                           run=query.get("run_accession", ""), sample=query.get("sample_accession", ""),
                           assay=query.get("assay", study36.get(g, {}).get("assay", "")),
                           warnings=study36.get(g, {}).get("warnings", ""),
                           **{k: hist.get(k, "") for k in ("site", "aadr_group", "date_raw", "date_method",
                              "skeletal_code", "family_raw")},
                           publication=hist.get("publication", "AkbariReichNature2026"),
                           doi=hist.get("doi", "https://doi.org/10.1038/s41586-026-10358-1")))
    write(out / "people.tsv", people)
    with np.load(base / "panel/panel.npz", allow_pickle=False) as z:
        require(z["genetic_id"].tolist() == list(m), "Call order")
        snp = z["snp_sha256"].item()
        ids = sorted(all_ids)
        sub = z["packed_mat"][[idx[g] for g in ids]].copy()
    np.savez(root / "data.npz", ids=ids, packed=sub, snp=snp)
    loc = {g: i for i, g in enumerate(ids)}
    for run, items in endpoints.items():
        folder = root / run
        folder.mkdir()
        names = sorted(peers[run] | {g for k in items for g in k})
        sel = [idx[g] for g in names]
        rows = [dict(m[g], eligible=int(g in peers[run])) for g in names]
        write(folder / "panel.tsv", rows)
        write(folder / "pairs.tsv", [dict(a=a, b=b) for a, b in sorted(items)])
        (folder / "markers.snp").symlink_to((base / "panel/markers.snp").resolve())
        np.savez(folder / "panel.npz", genetic_id=names, packed_mat=sub[[loc[g] for g in names]],
                 snp_sha256=snp)
        # Restrict the saved fit to the same rows, retaining the global ancestry basis.
        np.savez(folder / "embedding.npz", genetic_id=names, embedding=emb[sel],
                 r_all=ratios[np.ix_(sel, sel)], snp_sha256=snp, stage2_fit=1,
                 panel_sha256=sha(folder / "panel.npz"), roster_sha256=sha(folder / "panel.tsv"),
                 het_policy="reject", seed=42, exclude_regions=True, primary_only=True,
                 rank=25, basis_profiles=7918)
    print("Ready", Counter(r["run"] for r in targets))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("registry", "base", "root"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    versions()
    prepare(**vars(args))
