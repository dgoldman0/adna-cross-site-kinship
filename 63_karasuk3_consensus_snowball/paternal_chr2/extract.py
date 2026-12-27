"""Verify public caches and identities, then save only the local test interval as scratch."""
import argparse
import importlib
import importlib.metadata
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
from cohort import DIPLOID, FAMILY, TARGETS, read, write, record

BUNDLES = ("diploid_karasuk3", "afanasievo_targets", "target_32panel_dated")
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
IND = SNP.replace(".snp", ".ind")


def versions():
    values = [dict(package="python", version=platform.python_version()),
              dict(package="numpy", version=np.__version__)]
    for package, module, expected in [
        ("adaptive-kinship", "adaptive_kinship", "0.4.0"),
        ("genetic-kinship", "genetic_kinship", "0.2.3"),
        ("genetic-network-discovery", "genetic_network", "0.8.3"),
    ]:
        mod = importlib.import_module(module)
        installed = importlib.metadata.version(package)
        version = getattr(mod, "__version__", installed)
        print(package, "__version__" if hasattr(mod, "__version__") else "metadata", version)
        if version != expected or installed != expected:
            raise RuntimeError(f"Wrong version of {package}")
        values.append(dict(package=package, version=version))
    return values


def public_rows(ind, geno, wanted, markers):
    ids = [line.split()[0] for line in ind.read_text().splitlines() if line.strip()]
    assert not wanted.difference(ids), sorted(wanted.difference(ids))
    width = max(48, (markers + 3) // 4)
    rows = {}
    with subprocess.Popen(["zstdcat", str(geno)], stdout=subprocess.PIPE) as proc:
        header = proc.stdout.read(48).split(b"\0")[0].split()
        assert header[0] == b"TGENO" and list(map(int, header[1:3])) == [len(ids), markers]
        for gid in ids:
            data = proc.stdout.read(width)
            assert len(data) == width
            if gid in wanted:
                assert gid not in rows
                rows[gid] = np.frombuffer(data, dtype=np.uint8)
        assert proc.stdout.read() == b"" and proc.wait() == 0
    return rows


def prepare(args):
    assert __debug__
    versions_used = versions()
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    write(out / "versions.tsv", versions_used)
    inputs = read(args.selection / "sources.tsv")
    checks = {r["input_id"]: r["sha256"] for r in inputs}
    assert record(args.selection / "original.tsv", "", "")["sha256"] == checks["original/inputs.tsv"]
    pins = {r["input_id"]: r for r in read(args.selection / "original.tsv")}

    def check(path, name, original=None, source="Study 63"):
        item = record(path, name, source)
        if name in checks:
            assert item["sha256"] == checks[name], name
        else:
            inputs.append(item)
        if original:
            assert item["sha256"] == pins[original]["sha256"], name

    for name in ("prescreen_global.py", "scan_consensus.py"):
        check(args.toolkit / name, name, name if name in pins else None)
    sys.path.insert(0, str(args.toolkit))
    import scan_consensus as sc
    import prescreen_global as pg
    assert Path(sc.__file__).resolve().parent == Path(pg.__file__).resolve().parent == args.toolkit.resolve()
    check(args.selection / "roster.tsv", "roster.tsv")
    roster = read(args.selection / "roster.tsv")
    write(out / "roster.tsv", roster)
    gids = [r["genetic_id"] for r in roster]
    wanted = set(gids + DIPLOID)
    assert len(wanted) == len(gids) + 4
    for name in (IND, "2M.geno.zst", SNP):
        check(args.aadr / name, name, name, "AADR v66.p1 doi:10.7910/DVN/FFIDCW")
    schedule = args.archive / "loci_all22_8cm.tsv"
    check(schedule, schedule.name, schedule.name)
    seeds = [r for r in read(schedule) if r["locus_id"] in ("K3_PAT_S1_c02_24", "K3_PAT_S2_c02_24")]
    assert len(seeds) == 2 and all((r["start_bp"], r["end_bp"]) == ("73193440", "79859819") for r in seeds)
    smap = sc.load_allelic_map(args.aadr / SNP, exclude_regions=False)
    original = public_rows(args.aadr / IND, args.aadr / "2M.geno.zst", wanted, smap.total_markers)
    print("Public rows read", len(original), "autosomal markers", len(smap.idx))

    # Compare selected records on the full autosomal grid. The family SG rows
    # supply the duplicate audit only, never extra haplotype observations.
    raw = {g: sc.unpack_subset(v[None, :], np.array([0]), smap.idx)[0] for g, v in original.items()}
    seen = {}
    for name in BUNDLES:
        folder = args.archive / name
        check(folder / "markers.snp", name + "/markers.snp", SNP)
        meta = folder / "panel.tsv"
        check(meta, name + "/panel.tsv", "target_32panel_dated_panel.tsv" if name == BUNDLES[2] else None)
        path = folder / "panel.npz"
        check(path, name + "/panel.npz", "partitioned_cohort_panel.npz"
              if name == BUNDLES[2] else name + "_panel.npz")
        with np.load(path, allow_pickle=False) as z:
            assert str(z["snp_sha256"]) == pins[SNP]["sha256"]
            ids = list(map(str, z["genetic_id"]))
            assert [r["genetic_id"] for r in read(meta)] == ids and len(ids) == len(set(ids))
            packed = z["packed_mat"]
            assert packed.shape == (len(ids), (smap.total_markers + 3) // 4)
            for i, g in enumerate(ids):
                if g in wanted:
                    assert g not in seen
                    copy = sc.unpack_subset(packed, np.array([i]), smap.idx)[0]
                    differences = int((copy != raw[g]).sum())
                    assert differences == 0, (g, name, differences)
                    seen[g] = name
            del packed
        print("Verified", name, sum(v == name for v in seen.values()), "rows")
    assert all(i in seen for i in DIPLOID + TARGETS)
    available = [dict(genetic_id=g, bundle=seen.get(g, "public_only"),
                      autosomal_calls=int((raw[g] < 3).sum())) for g in sorted(wanted)]
    write(out / "availability.tsv", available)

    concordance = []
    for dg, sg in zip(DIPLOID, FAMILY):
        a, b = raw[dg], raw[sg]
        ok = (a < 3) & (a != 1) & (b < 3) & (b != 1)
        n = int(ok.sum())
        same = int((a[ok] == b[ok]).sum())
        print(dg, sg, same, n)
        assert same / n >= 0.995
        concordance.append(dict(diploid=dg, replicate=sg, same=same, jointly_called=n))
    write(out / "replicates.tsv", concordance)
    single = np.vstack([raw[g] for g in gids])
    assert not (single == 1).any()
    # prescreen_global uses 0, 1 and missing=2 rather than dosage 0, 2, missing=3.
    codes = np.array([0, 2, 1, 2], np.uint8)[single]
    centers, flagged, count = pg.run_identity_audit(codes, smap, gids)
    print("Identity", len(gids), "rows", count, "sites", len(flagged), "flags")
    assert len(centers) == 22 and all(r["median"] != "NA" for r in centers)
    if flagged:
        write(out / "identity_flags.tsv", flagged)
        raise ValueError(f"Identity review needed: {flagged}")
    write(out / "identity.tsv", centers)
    write(out / "inputs.tsv", inputs)

    cm = smap.cm.round(8)  # avoid moving integer-cM markers across a bin edge on conversion
    region = (smap.chrom == 2) & (cm >= 92) & (cm <= 108)
    bp = smap.bp[region]
    core = (cm[region] >= 96) & (cm[region] <= 104)
    assert (bp[core][0], bp[core][-1]) == (73193440, 79859819)
    assert np.all(np.diff(bp) > 0) and np.all(np.diff(cm[region]) >= 0)
    family = np.stack([raw[g][region] for g in DIPLOID])
    templates = np.stack([sc.build_consensus_template(family[[0, s]])[0] for s in (2, 3)])
    np.savez(out / "interval.npz", family=family, single=single[:, region], gids=np.array(gids),
             templates=templates, cm=cm[region], bp=bp, tv=smap.tv[region])
    print("Prepared chromosome 2", len(bp), int(core.sum()), "core positions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("selection", "toolkit", "archive", "aadr", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    prepare(parser.parse_args())
