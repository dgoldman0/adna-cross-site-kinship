#!/usr/bin/env python3
"""Part B1 of Study 53 (53_network_sweep_27panel):
Build the unified multi-archive 27-panel packed Adaptive Kinship bundle
(AADR v66.p1 2M + 5 public Poseidon / Cell non-AADR releases = 8,173 / 8,180 profiles)
harmonized onto v66.p1_2M_compatibility.aadr.patch.PUB.snp (1,243,531 SNPs)
using genetic-network-discovery/tools/experimental/{pack_panel.py, merge_panels.py}.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RELEASE = "7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e"


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def extract_aadr_rows(
    geno_zst: Path, ind_path: Path, snp_path: Path, target_ids: list[str], meta_by_id: dict[str, dict], out_dir: Path
) -> None:
    """Stream-extract selected AADR v66.p1 2M rows into Adaptive Kinship bundle format."""
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ind_rows = [line.split()[0] for line in ind_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ind_pos = {gid: i for i, gid in enumerate(ind_rows)}
    n_ind = len(ind_rows)
    missing = [gid for gid in target_ids if gid not in ind_pos]
    if missing:
        raise ValueError(f"Missing {len(missing)} AADR IDs in .ind: {missing[:5]}")

    want_map = {ind_pos[gid]: out_i for out_i, gid in enumerate(target_ids)}
    max_want = max(want_map)
    n_snps = sum(1 for line in snp_path.open("rb") if line.strip())
    row_bytes = (n_snps + 3) // 4
    packed = np.full((len(target_ids), row_bytes), 0xFF, dtype=np.uint8)

    proc = subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE)
    assert proc.stdout is not None
    header = proc.stdout.read(48)
    hdr = header.split(b"\0")[0].split()
    if hdr[0] != b"TGENO" or int(hdr[1]) != n_ind or int(hdr[2]) != n_snps:
        raise ValueError(f"Unexpected TGENO header: {hdr!r} vs ind={n_ind} snp={n_snps}")

    for src_i in range(max_want + 1):
        buf = proc.stdout.read(row_bytes)
        if len(buf) != row_bytes:
            raise ValueError(f"Short TGENO read at individual {src_i}: got {len(buf)} bytes")
        out_i = want_map.get(src_i)
        if out_i is not None:
            packed[out_i] = np.frombuffer(buf, dtype=np.uint8)

    proc.stdout.close()
    proc.terminate()
    proc.wait()

    shutil.copy2(snp_path, out_dir / "markers.snp")
    snp_sha = sha256_file(out_dir / "markers.snp")
    np.savez(
        out_dir / "panel.npz",
        packed_mat=packed,
        genetic_id=np.array(target_ids, dtype="U"),
        snp_sha256=np.array(snp_sha, dtype="U"),
    )
    rows = [meta_by_id[gid] for gid in target_ids]
    write_tsv(out_dir / "panel.tsv", rows, ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
    print(f"Extracted AADR bundle: {len(target_ids)} samples x {n_snps} SNPs -> {out_dir}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True, help="Directory with 2M.geno.zst and v66.p1_2M_compatibility.aadr.patch.PUB.{snp,ind}")
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--reuse-sweep26", type=Path, default=None, help="Optional sweep26_autosomal directory to reuse bundle_aadr and bundle_poseidon51")
    args = ap.parse_args()

    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    rel_dir = args.registry / "releases" / RELEASE
    merged = Panel.read(rel_dir / "merged.jsonl")
    target_snp = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = args.aadr_dir / "2M.geno.zst"
    aadr_anno = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"

    # Build AADR damage/country lookup from AADR annotation
    aadr_info: dict[str, dict[str, str]] = {}
    with aadr_anno.open(encoding="utf-8") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        next(rdr)
        for row in rdr:
            if not row:
                continue
            gid = row[0].strip()
            dmg = row[20].strip().lower() if len(row) > 20 else ""
            tv_guard = "1" if ("minus" in dmg and "half" not in dmg and "plus" not in dmg) else "0"
            aadr_info[gid] = dict(
                country=row[14].strip() if len(row) > 14 else "..",
                site=row[13].strip() if len(row) > 13 else "..",
                tv_only_guard=tv_guard,
                damage=row[20].strip() if len(row) > 20 else "..",
            )

    # Read owning panel + metadata for every merged person from release context/*/people.tsv
    ctx_meta: dict[str, dict[str, str]] = {}
    for pfile in sorted((rel_dir / "context").glob("*/people.tsv")):
        pname = pfile.parent.name
        id_col = {"jewish": "id", "pacific": "person"}.get(pname, "genetic_id")
        with pfile.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = row.get(id_col, "").strip()
                if gid not in merged.people:
                    continue
                if gid in ctx_meta and pname == "jewish":
                    continue
                dmg = (row.get("damage") or row.get("udg") or "").strip().lower()
                ds_minus = row.get("ds_minus", "")
                tv_guard = "1" if (ds_minus == "1" or ("minus" in dmg and "half" not in dmg and "plus" not in dmg)) else "0"
                if gid in aadr_info and tv_guard == "0":
                    tv_guard = aadr_info[gid]["tv_only_guard"]
                ctx_meta[gid] = dict(
                    genetic_id=gid,
                    master_id=merged.people[gid]["master_id"],
                    role="PRIMARY",
                    owning_panel=",".join(sorted(merged.people[gid]["networks"])),
                    country=row.get("country") or aadr_info.get(gid, {}).get("country", ".."),
                    site=merged.people[gid].get("site") or row.get("locality") or row.get("site") or "..",
                    tv_only_guard=tv_guard,
                    source_dataset=row.get("source_dataset", "AADR_v66p1"),
                    source_row=row.get("source_row", ""),
                )

    aadr_ind_set = {line.split()[0] for line in aadr_ind.read_text(encoding="utf-8").splitlines() if line.strip()}

    # Partition all 8,180 merged people by source genotype archive
    aadr_ids = sorted(gid for gid in merged.people if gid in aadr_ind_set)
    non_aadr_ids = sorted(gid for gid in merged.people if gid not in aadr_ind_set)
    feldman_ids = [g for g in non_aadr_ids if ctx_meta.get(g, {}).get("source_dataset") == "FeldmanCell2026"]
    sirak_ids = [g for g in non_aadr_ids if ctx_meta.get(g, {}).get("source_dataset") == "SirakCell2026"]
    carrion_ids = [g for g in non_aadr_ids if ctx_meta.get(g, {}).get("source_dataset") == "CarrionCell2026"]
    poseidon51_ids = [g for g in non_aadr_ids if ctx_meta.get(g, {}).get("source_dataset") in ("SchutzCell2025", "GolubinskiGenomeBiol2026", "GhalichiSciAdv2026")]
    tarrega_ids = [g for g in non_aadr_ids if g not in set(feldman_ids + sirak_ids + carrion_ids + poseidon51_ids)]

    print(
        f"Merged 27-panel partition (N={len(merged.people)}): "
        f"AADR={len(aadr_ids)}, Poseidon51={len(poseidon51_ids)}, Feldman={len(feldman_ids)}, "
        f"Sirak={len(sirak_ids)}, Carrion={len(carrion_ids)}, Unpacked(Tarrega)={len(tarrega_ids)} ({tarrega_ids})"
    )

    pack_script = args.builder / "tools/experimental/pack_panel.py"
    merge_script = args.builder / "tools/experimental/merge_panels.py"
    py = sys.executable

    bundles: list[tuple[str, Path]] = []

    # 1. AADR bundle (reuse sweep26 bundle_aadr + extract only missing AADR rows such as swahili_coast!)
    if args.reuse_sweep26 and (args.reuse_sweep26 / "bundle_aadr/panel.npz").exists():
        b_old = args.reuse_sweep26 / "bundle_aadr"
        old_rows = list(csv.DictReader((b_old / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
        old_set = {r["genetic_id"] for r in old_rows}
        # Re-annotate owning_panel cleanly in a lightweight copy/symlink bundle
        b_aadr_base = work / "bundle_aadr_base"
        if b_aadr_base.exists():
            shutil.rmtree(b_aadr_base)
        b_aadr_base.mkdir(parents=True)
        (b_aadr_base / "markers.snp").symlink_to((b_old / "markers.snp").resolve())
        (b_aadr_base / "panel.npz").symlink_to((b_old / "panel.npz").resolve())
        base_rows = [ctx_meta[r["genetic_id"]] for r in old_rows]
        write_tsv(b_aadr_base / "panel.tsv", base_rows, ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
        bundles.append(("aadr_base", b_aadr_base))
        extra_aadr = [g for g in aadr_ids if g not in old_set]
        if extra_aadr:
            b_aadr_new = work / "bundle_aadr_new"
            extract_aadr_rows(aadr_geno, aadr_ind, target_snp, extra_aadr, ctx_meta, b_aadr_new)
            bundles.append(("aadr_new", b_aadr_new))
    else:
        b_aadr = work / "bundle_aadr"
        extract_aadr_rows(aadr_geno, aadr_ind, target_snp, aadr_ids, ctx_meta, b_aadr)
        bundles.append(("aadr", b_aadr))

    # 2. Poseidon51 bundle (reuse sweep26 bundle_poseidon51 with owning_panel column added)
    if args.reuse_sweep26 and (args.reuse_sweep26 / "bundle_poseidon51/panel.npz").exists():
        b_p51_old = args.reuse_sweep26 / "bundle_poseidon51"
        p51_rows = list(csv.DictReader((b_p51_old / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
        assert {r["genetic_id"] for r in p51_rows} == set(poseidon51_ids), "Poseidon51 ID mismatch"
        b_p51 = work / "bundle_poseidon51"
        if b_p51.exists():
            shutil.rmtree(b_p51)
        b_p51.mkdir(parents=True)
        (b_p51 / "markers.snp").symlink_to((b_p51_old / "markers.snp").resolve())
        (b_p51 / "panel.npz").symlink_to((b_p51_old / "panel.npz").resolve())
        write_tsv(b_p51 / "panel.tsv", [ctx_meta[r["genetic_id"]] for r in p51_rows],
                  ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
        bundles.append(("poseidon51", b_p51))
    else:
        raise FileNotFoundError("Expected reusable bundle_poseidon51")

    # 3. Feldman (2026_Feldman_Oceania) via pack_panel.py
    feld_raw = work / "raw_feldman"
    if not (feld_raw / "2026_Feldman_Oceania.bed").exists():
        feld_raw.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(ROOT / "02_pacific/work/feldman.zip") as zf:
            zf.extractall(feld_raw)
    feld_roster = work / "feldman_roster.tsv"
    write_tsv(feld_roster, [ctx_meta[g] for g in feldman_ids],
              ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
    b_feld = work / "bundle_feldman"
    if b_feld.exists():
        shutil.rmtree(b_feld)
    subprocess.run([
        py, "-B", str(pack_script),
        "--plink", str(feld_raw / "2026_Feldman_Oceania"),
        "--target-snp", str(target_snp),
        "--roster", str(feld_roster),
        "--het-policy", "pseudo-haploid", "--seed", "53",
        "--out", str(b_feld),
    ], check=True)
    bundles.append(("feldman", b_feld))

    # 4. Sirak (2026_Sirak_Colombia) via pack_panel.py
    sirak_raw = work / "raw_sirak"
    if not (sirak_raw / "2026_Sirak_Colombia.bed").exists():
        sirak_raw.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(ROOT / "05_americas/sweep/work/colombia.zip") as zf:
            zf.extractall(sirak_raw)
    sirak_roster = work / "sirak_roster.tsv"
    write_tsv(sirak_roster, [ctx_meta[g] for g in sirak_ids],
              ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
    b_sirak = work / "bundle_sirak"
    if b_sirak.exists():
        shutil.rmtree(b_sirak)
    subprocess.run([
        py, "-B", str(pack_script),
        "--plink", str(sirak_raw / "2026_Sirak_Colombia"),
        "--target-snp", str(target_snp),
        "--roster", str(sirak_roster),
        "--het-policy", "pseudo-haploid", "--seed", "53",
        "--out", str(b_sirak),
    ], check=True)
    bundles.append(("sirak", b_sirak))

    # 5. Carrión et al. Cell 2026 via pack_panel.py --eigenstrat (renaming .ind IDs by source_row)
    car_src = ROOT / "32_roman_iberia/work/raw_public"
    car_raw = work / "raw_carrion"
    if car_raw.exists():
        shutil.rmtree(car_raw)
    car_raw.mkdir(parents=True)
    (car_raw / "carrion.geno").symlink_to((car_src / "Roman_Visigoth_Iberia.geno").resolve())
    (car_raw / "carrion.snp").symlink_to((car_src / "Roman_Visigoth_Iberia.snp").resolve())
    row_to_gid = {int(ctx_meta[g]["source_row"]): g for g in carrion_ids}
    orig_ind_lines = (car_src / "Roman_Visigoth_Iberia.ind").read_text(encoding="utf-8").splitlines()
    new_ind_lines = []
    for idx, line in enumerate(orig_ind_lines):
        parts = line.split()
        if not parts:
            continue
        gid = row_to_gid.get(idx, parts[0])
        new_ind_lines.append(f"{gid}\t{parts[1]}\t{parts[2]}")
    (car_raw / "carrion.ind").write_text("\n".join(new_ind_lines) + "\n", encoding="utf-8")
    car_roster = work / "carrion_roster.tsv"
    write_tsv(car_roster, [ctx_meta[g] for g in carrion_ids],
              ["genetic_id", "master_id", "role", "owning_panel", "country", "site", "tv_only_guard"])
    b_car = work / "bundle_carrion"
    if b_car.exists():
        shutil.rmtree(b_car)
    subprocess.run([
        py, "-B", str(pack_script),
        "--eigenstrat", str(car_raw / "carrion"),
        "--target-snp", str(target_snp),
        "--roster", str(car_roster),
        "--het-policy", "pseudo-haploid", "--seed", "53",
        "--out", str(b_car),
    ], check=True)
    bundles.append(("carrion", b_car))

    # 6. Merge all 6 bundles into one unified 27-panel bundle via merge_panels.py
    merged_out = work / "merged_bundle"
    if merged_out.exists():
        shutil.rmtree(merged_out)
    cmd = [py, "-B", str(merge_script)]
    for _lbl, bdir in bundles:
        cmd.extend(["--bundle", str(bdir)])
    cmd.extend(["--labels", ",".join(lbl for lbl, _ in bundles), "--out", str(merged_out)])
    subprocess.run(cmd, check=True)

    # Audit uniform autosomal overlap across all source_bundles
    npz = np.load(merged_out / "panel.npz", allow_pickle=False)
    pm = npz["packed_mat"]
    gids = [str(x) for x in npz["genetic_id"]]
    prows = list(csv.DictReader((merged_out / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    snp_lines = [line.split() for line in (merged_out / "markers.snp").open(encoding="utf-8") if line.strip()]
    n_snps = len(snp_lines)
    auto_mask = np.array([1 <= int(s[1]) <= 22 for s in snp_lines], dtype=bool)
    by_bundle: dict[str, list[int]] = {}
    for i, r in enumerate(prows):
        by_bundle.setdefault(r["source_bundle"], []).append(i)
    uniform = auto_mask.copy()
    per_b = {}
    for lbl, idxs in by_bundle.items():
        # Any site observed (!=3) in at least 1 individual of this bundle
        sub = pm[idxs]
        obs = np.zeros(n_snps, dtype=bool)
        for shift, rem in ((6, 0), (4, 1), (2, 2), (0, 3)):
            vals = (sub >> shift) & 0x3
            has = np.any(vals != 3, axis=0)
            limit = len(obs[rem::4])
            obs[rem::4] = has[:limit]
        per_b[lbl] = int((obs & auto_mask).sum())
        uniform &= obs
    print("Per-bundle observed autosomal SNPs:", per_b)
    print(f"Uniform autosomal SNP intersection across all {len(by_bundle)} bundles: {int(uniform.sum())} / {int(auto_mask.sum())}")

    # Write known linked + held pairs file for stage2_validate.py --exclude-pairs
    excl_pairs = set()
    for lk in merged.links:
        excl_pairs.add(tuple(sorted((lk.a, lk.b))))
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r.get("kind") == "arm" and r.get("evidence") in ("recorded", "parent_child", "hold", "screen_segment", "lead"):
            excl_pairs.add(tuple(sorted((r["a"], r["b"]))))
    write_tsv(work / "exclude_pairs.tsv", [dict(a=a, b=b) for a, b in sorted(excl_pairs)], ["a", "b"])
    print(f"Wrote exclude_pairs.tsv ({len(excl_pairs)} pairs) and merged_bundle ({len(gids)} profiles).")


if __name__ == "__main__":
    main()
