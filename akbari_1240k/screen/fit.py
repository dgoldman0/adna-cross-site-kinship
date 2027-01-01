"""Fit the Discovery global prescreen on the reviewed public capture and reference panels."""
import argparse
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import adaptive_kinship
import genetic_kinship
import genetic_network
from adaptive_kinship.bundle import read_bundle, digest
from adaptive_kinship.packed import pack_dosage
from tools import prescreen_global as pg, select_cohort as sc
from tools.markers import load_autosomal_map

HERE = Path(__file__).resolve().parent
INTAKE = HERE.parent
sys.path.insert(0, str(INTAKE))
from ingest import VERSIONS, TARGET, file_pin
from identity import fill, query_map
from roster import BUNDLE, COLLECTION, GRAPH, read, reference, require, write

NQ = 9371
NR = 14399
CHECKS = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"


def versions():
    versions = adaptive_kinship.__version__, genetic_kinship.__version__, genetic_network.__version__
    print("Adaptive Kinship, Genetic Kinship, Discovery", *versions, flush=True)
    require(versions == VERSIONS, "Wrong toolkit versions")


def save_panel(panel, rows, smap, grid, calls):
    panel.mkdir()
    write(panel / "panel.tsv", rows)
    keep = np.zeros(smap.total_markers, bool)
    keep[smap.idx] = True
    with grid.open("rb") as src, (panel / "markers.snp").open("wb") as dst:
        for i, line in enumerate(src):
            if keep[i]:
                dst.write(line)
    # Convert the counter's 0/1/missing=2 to pseudo-haploid 0/2/missing=3.
    code = np.array([0, 2, 3], np.uint8)
    packed = np.empty((len(rows), (calls.shape[1] + 3) // 4), np.uint8)
    for i in range(0, len(rows), 32):
        packed[i:i+32] = pack_dosage(code[calls[i:i+32]])
    np.savez(panel / "panel.npz", genetic_id=np.array([r["genetic_id"] for r in rows]),
             packed_mat=packed, snp_sha256=digest(panel / "markers.snp"))


def prepare(registry, panel, work):
    out = work / "outputs"
    out.mkdir(parents=True)
    source = INTAKE / "outputs"
    release = registry / "releases" / COLLECTION
    pins = [file_pin(INTAKE / "checksums.tsv", "intake_checksums.tsv", "Akbari intake", CHECKS)]
    for item in read(INTAKE / "checksums.tsv"):
        name = item["file"]
        pins.append(file_pin(source / name, name, "Akbari intake", item["sha256"]))
    for name in ("checksums.tsv", "merged.jsonl", "pedigrees.jsonl", "relationships.tsv",
                 "historical_profiles.tsv"):
        path = release / name if name in ("checksums.tsv", "merged.jsonl") else release / "context/merged" / name
        pins.append(file_pin(path, name, "genetic-networks"))
    for module in (pg, sc):
        path = Path(module.__file__)
        pins.append(file_pin(path, path.name, "genetic-network-discovery c8ce6a2"))
    require(pins[-2]["sha256"] == "64533d7d5ad076bdf5f1658a7f24aeb3c18ae666493d6b7dee8790da4c839d24"
            and pins[-1]["sha256"] == "92285971b83580e7f780251232b79ca428c778e2bb290da8b8f754e35088ebed",
            "Discovery tools changed")
    ref = Path(subprocess.check_output([sys.executable, "-B", str(registry / "genotype_bundle.py"),
               str(release), "--bundle-id", BUNDLE], text=True).strip())
    require(ref.name == BUNDLE, "Wrong bundle")
    reg, selected = reference(release, ref)
    graph = sc.load_panel_jsonl(release / "merged.jsonl")
    require(graph["digest"] == GRAPH, "Different reference graph")
    meta = release / "context/merged"
    for f in ("pedigrees.jsonl", "relationships.tsv", "historical_profiles.tsv"):
        reg.read_file("context/merged/" + f)
    ped, _, holds = sc.load_pedigrees_jsonl(meta / "pedigrees.jsonl", GRAPH)
    topo = sc.build_graph_topology(graph, ped, holds)
    profiles = {r["genetic_id"]: r for r in read(meta / "historical_profiles.tsv")}
    controls = [r for r in read(meta / "relationships.tsv") if r["decision"] in ("existing", "accept")
                and r["relationship"] in ("parent_child", "full_sibling")]
    require(len(controls) == 1384 and all(r["release"] == GRAPH for r in controls), "Controls changed")
    control_ids = {r[k] for r in controls for k in ("a", "b")}
    review = read(source / "identity_review.tsv")
    omit, retained = ({r[k] for r in review} for k in ("capture", "other"))
    query = read_bundle(panel)
    require(query.digests == {r["name"]: r["sha256"] for r in read(source / "bundle.tsv")},
            "Capture inputs differ from the 22-autosome guard")
    qi = [i for i, r in enumerate(query.rows) if r["genetic_id"] not in omit]
    require(len(qi) == NQ and len(selected.indices) == NR, "Selection changed")
    smap = query_map(load_autosomal_map(panel / "markers.snp"), query.packed[qi])
    require(len(smap.idx) == 704968, "Unexpected capture mask")
    print("Mask", len(smap.idx), "transversions", int(smap.tv.sum()), flush=True)
    rows = []
    calls = np.empty((NQ + NR, len(smap.idx)), np.uint8)
    fill(calls[:NQ], query.packed, qi, smap.idx)
    for i in qi:
        r = query.rows[i]
        focus = r["region"] == "SE" and r["mean_bp"] in ("2075", "2026")
        rows.append(dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY",
                         panel="akbari4", cohort_role="query", region=r["region"], mean_bp=r["mean_bp"],
                         sex=r["sex"], mt=r["mt_library_labels"], tv_only_guard=r["tv_only_guard"],
                         unrelated=r["unrelated_set"], focus=int(focus), prior_component="",
                         prior_size=0, review_counterpart=0, control=0))
    del query
    previous = read_bundle(ref)
    require(previous.digests["markers.snp"] == TARGET, "Map mismatch")
    for k, v in previous.digests.items():
        pins.append(file_pin(ref / k, "reference_" + k, "genetic-networks", v))
    pins.append(file_pin(ref / "merge_manifest.tsv", "merge_manifest.tsv", "genetic-networks", BUNDLE))
    fill(calls[NQ:], previous.packed, selected.indices, smap.idx)
    for i in selected.indices:
        r = previous.rows[i]
        name = r["genetic_id"]
        p = profiles[name]
        size = topo["fam_csz"][name]
        require(p["master_id"] == r["master_id"] and name not in reg.held, "Profile disagreement")
        rows.append(dict(genetic_id=name, master_id=r["master_id"], role="PRIMARY",
                         panel=p["primary_panel"], cohort_role="isolated" if size == 1 else "connected",
                         region=p["country"], mean_bp=1950 - float(p["mean_ce"]) if p["mean_ce"] else "",
                         sex=p["sex_pedigree"] or p["sex_aadr"], mt=p["mt_branch"],
                         tv_only_guard=r["tv_only_guard"], unrelated="", focus=0,
                         prior_component=topo["fam_cid"][name], prior_size=size,
                         review_counterpart=int(name in retained), control=int(name in control_ids)))
    del previous
    require(len({r["genetic_id"] for r in rows}) == len(rows) and
            sum(r["focus"] for r in rows) == 27 and sum(r["review_counterpart"] for r in rows) == 55,
            "Review and focus populations changed")
    for r, x in zip(rows, calls):
        mask = x != 2
        r["called"] = int(mask.sum())
        r["called_tv"] = int((mask & smap.tv).sum())
        r["basis"] = int(r["cohort_role"] == "isolated" and not r["control"] and
                         not r["review_counterpart"] and r["tv_only_guard"] == "0" and
                         r["called"] >= 20000 and r["called_tv"] >= 4000)
    print("Selected", len(rows), "basis", sum(r["basis"] for r in rows), flush=True)
    save_panel(work / "panel", rows, smap, panel / "markers.snp", calls)
    write(out / "inputs.tsv", pins)
    check_panel(work, calls, rows)


def check_panel(work, calls, rows):
    out = work / "outputs"
    check = read_bundle(work / "panel")
    require(check.rows == [{k: str(v) for k, v in r.items()} for r in rows], "Roster readback")
    decoder = np.array([0, 3, 1, 2], np.uint8)[
        (np.arange(256)[:, None] >> [6, 4, 2, 0]) & 3].copy().view(np.uint32).ravel()
    for i in range(0, len(rows), 32):
        restored = decoder[check.packed[i:i+32]].view(np.uint8)[:, :calls.shape[1]]
        require(np.array_equal(restored, calls[i:i+32]), f"Packed call disagreement at row {i}")
    write(out / "screen_panel.tsv", [dict(name=k, bytes=(work / "panel" / k).stat().st_size, sha256=v)
                                      for k, v in check.digests.items()])


def fit(work, backend, nq=NQ, nr=NR, width=704968):
    panel, out = work / "panel", work / "outputs"
    rows, smap, G, digests, het = pg.load_packed_bundle(panel, het_policy="reject")
    require(digests == {p["name"]: p["sha256"] for p in read(out / "screen_panel.tsv")}
            and not het and G.shape == (nq + nr, width), "Screen panel changed")
    basis = np.array([i for i, r in enumerate(rows) if r["basis"] == "1"])
    ids = [r["genetic_id"] for r in rows]
    checks = []
    sample = np.linspace(0, len(rows) - 1, 16, dtype=int)
    t0 = time.monotonic()

    def counted(left, right, *, chunk):
        result = counter(left, right, chunk=chunk)
        cpu = pg._accumulate_gemm_block(left[sample], right[sample], chunk=chunk)
        for got, want in zip(result, cpu):
            require(np.array_equal(got[np.ix_(sample, sample)], want), "CPU count mismatch")
        c = len(checks) // 2 + 1
        tv = len(checks) % 2
        require(left.shape[1] == ((smap.chrom == c) & (smap.tv if tv else True)).sum(), "Wrong fold")
        checks.append(dict(chrom=c, mode="tv" if tv else "all", markers=left.shape[1],
                           checked_cells=len(sample)**2, disagreements=0))
        print("Counted", c, checks[-1]["mode"], round(time.monotonic()-t0, 1), "s", flush=True)
        return result

    print("Fitting", G.shape, "basis", len(basis), "backend", backend, flush=True)
    with pg.counting_backend(backend, None) as counter:
        fit = pg.fit_oof_svd(G, smap, basis_idx=basis, rank=25, seed=42, emb_seed=99,
                             cal_seed=777, count_block=counted)
    del G
    require(len(checks) == 44 and fit["basis_mode"] == "reference_projection", "Incomplete fit")
    print("Calibration", fit["calibration"], flush=True)
    write(out / "calibration.tsv", fit["calibration"])
    write(out / "counter_checks.tsv", checks)
    write(out / "fit.tsv", [dict(backend=backend, profiles=len(rows), queries=nq, reference=nr,
          basis_mode=fit["basis_mode"], basis=len(basis), het_profiles=het, markers=len(smap.idx),
          transversions=int(smap.tv.sum()), seed=42, rank=25, folds=3)])
    np.savez(work / "embedding.npz", genetic_id=ids, embedding=fit["embedding"], r_all=fit["r_all"],
             snp_sha256=digests["markers.snp"], panel_sha256=digests["panel.npz"],
             roster_sha256=digests["panel.tsv"], stage2_fit=1, het_policy="reject", seed=42,
             exclude_regions=True, primary_only=True, rank=25, basis_profiles=len(basis))
    for key in ("ov_all", "ov_tv", "r_tv", "z_all", "z_tv"):
        np.save(work / (key + ".npy"), fit[key])
    files = [work / "embedding.npz", *sorted(work.glob("*.npy"))]
    write(out / "fit_files.tsv", [file_pin(p, p.name, "screen") for p in files])
    print("Finished fit in", round(time.monotonic()-t0, 1), "s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=("prepare", "fit"))
    p.add_argument("--registry", type=Path, required=True)
    p.add_argument("--capture", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--backend", choices=("numpy", "rocm"), default="numpy")
    args = p.parse_args()
    versions()
    if args.step == "prepare":
        prepare(args.registry, args.capture, args.work)
    else:
        fit(args.work, args.backend)
