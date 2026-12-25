#!/usr/bin/env python3
"""Extract Karasuk-3 true diploid .DG nuclear family and unpaneled Afanasievo targets from AADR v66.p1 2M."""
from __future__ import annotations

import argparse
import csv
import subprocess
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np

KARASUK_DG = ["I3950.DG", "I3388.DG", "I3949.DG", "I6714.DG"]
KARASUK_SG = ["I3950.SG", "I3388.SG", "I3949.SG", "I6714.SG"]
KARASUK_ROLES = {
    "I3950.DG": "Father",
    "I3388.DG": "Mother",
    "I3949.DG": "Son1",
    "I6714.DG": "Son2",
}
KARASUK_BASE = {"I3950", "I3388", "I3949", "I6714"}


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Path to v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--aadr-ind", type=Path, required=True, help="Path to v66.p1_2M_compatibility.aadr.patch.PUB.ind")
    ap.add_argument("--aadr-snp", type=Path, required=True, help="Path to v66.p1_2M_compatibility.aadr.patch.PUB.snp")
    ap.add_argument("--aadr-geno", type=Path, required=True, help="Path to AADR v66.p1 2M.geno.zst (TGENO)")
    ap.add_argument("--network-panel-tsv", type=Path, required=True, help="32-panel partitioned_cohort/panel.tsv")
    ap.add_argument("--work-dir", type=Path, required=True, help="Output directory for packed bundles")
    ap.add_argument("--qc-out", type=Path, required=True, help="Output TSV for Karasuk-3 diploid/polarity/Mendelian QC")
    ap.add_argument("--min-snps", type=int, default=20000, help="Minimum 1240K SNPs for unpaneled Afanasievo targets")
    args = ap.parse_args()

    owned_gids: set[str] = set()
    with args.network_panel_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            owned_gids.add(r["genetic_id"])

    ind_gids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.strip()]
    gid_to_ind = {g: i for i, g in enumerate(ind_gids)}

    anno_meta: dict[str, dict[str, str]] = {}
    afan_by_base: dict[str, list[tuple[int, bool, bool, dict[str, str]]]] = defaultdict(list)
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames or []
        gid_c, mid_c = cols[0], cols[1]
        date_c = [c for c in cols if "Date mean in BP" in c][0]
        cov_c = [c for c in cols if "Mean coverage on 1.15M" in c][0]
        snps_c = [c for c in cols if "SNPs hit on autosomal targets (Computed using easystats on 1240k" in c][0]
        grp_c = [c for c in cols if "Group ID" in c][0]
        cntry_c = [c for c in cols if "Political Entity" in c][0]
        loc_c = [c for c in cols if "Locality" in c][0]
        fam_c = [c for c in cols if "Family relations" in c][0]
        sex_c = [c for c in cols if "Molecular Sex" in c][0]
        ass_c = [c for c in cols if "ASSESSMENT" in c][0]
        for r in rd:
            gid = r[gid_c]
            if gid not in gid_to_ind:
                continue
            ass = (r[ass_c] or "").strip().upper()
            if "FAIL" in ass or "CRITICAL" in ass:
                continue
            try:
                ce = str(round(1950.0 - float(r[date_c]), 1))
            except ValueError:
                ce = ""
            try:
                snps = int(float(r[snps_c]))
            except ValueError:
                snps = 0
            try:
                cov = round(float(r[cov_c]), 2)
            except ValueError:
                cov = 0.0
            rec = dict(
                genetic_id=gid,
                master_id=r[mid_c],
                role="PRIMARY",
                mean_ce=ce,
                country=r[cntry_c],
                site=r[loc_c],
                group=r[grp_c],
                sex=r[sex_c],
                snps_1240k=str(snps),
                cov=str(cov),
                fam=r[fam_c],
            )
            anno_meta[gid] = rec
            if "Afanasievo" in r[grp_c] or "Karasuk-3" in r[loc_c]:
                if snps >= args.min_snps and gid not in owned_gids:
                    base = gid.split(".")[0]
                    afan_by_base[base].append((snps, gid.endswith(".SG"), not gid.endswith(".DG"), rec))

    afan_rows: list[dict[str, str]] = []
    for base, lst in sorted(afan_by_base.items()):
        if base in KARASUK_BASE:
            continue
        non_dg = [x for x in lst if x[2]]
        if not non_dg:
            continue
        best = max(non_dg, key=lambda x: (x[0], x[1]))[3]
        best["is_ctrl"] = "1" if best["genetic_id"].startswith("I3951.") else "0"
        afan_rows.append(best)

    want_gids = KARASUK_DG + KARASUK_SG + [r["genetic_id"] for r in afan_rows]
    want_idx = {gid_to_ind[g]: g for g in want_gids}
    max_want = max(want_idx)

    proc = subprocess.Popen(["zstdcat", str(args.aadr_geno)], stdout=subprocess.PIPE)
    assert proc.stdout is not None
    hdr = proc.stdout.read(48)
    parts = hdr.split(b"\x00", 1)[0].decode("ascii").split()
    assert parts[0] == "TGENO", f"Unexpected header: {parts}"
    _, n_snp = int(parts[1]), int(parts[2])
    rlen = max(48, (n_snp + 3) // 4)

    extracted: dict[str, np.ndarray] = {}
    for i in range(max_want + 1):
        buf = proc.stdout.read(rlen)
        if len(buf) < rlen:
            raise RuntimeError(f"Short read at individual index {i}")
        if i in want_idx:
            extracted[want_idx[i]] = np.frombuffer(buf, dtype=np.uint8).copy()
    proc.terminate()
    proc.wait()

    aut_idx = []
    with args.aadr_snp.open(encoding="utf-8") as f:
        for i, ln in enumerate(f):
            c = int(ln.split()[1])
            if 1 <= c <= 22:
                aut_idx.append(i)
    aut_arr = np.asarray(aut_idx, dtype=np.int64)
    b_idx = aut_arr >> 2
    sh = ((3 - (aut_arr & 3)) * 2).astype(np.uint8)

    def unpack_aut(raw_bytes: np.ndarray) -> np.ndarray:
        return ((raw_bytes[b_idx] >> sh) & 3).astype(np.uint8)

    qc_rows: list[dict[str, object]] = []
    dg_unp: dict[str, np.ndarray] = {}
    for dg, sg in zip(KARASUK_DG, KARASUK_SG):
        vd = unpack_aut(extracted[dg])
        vs = unpack_aut(extracted[sg])
        dg_unp[dg] = vd
        c0, c1, c2 = int((vd == 0).sum()), int((vd == 1).sum()), int((vd == 2).sum())
        called = c0 + c1 + c2
        hom = ((vd == 0) | (vd == 2)) & ((vs == 0) | (vs == 2))
        conc = float((vd[hom] == vs[hom]).mean())
        meta = anno_meta[dg]
        qc_rows.append(
            dict(
                record_type="individual",
                id_or_pair=dg,
                role_or_relation=KARASUK_ROLES[dg],
                sex=meta["sex"],
                mean_ce=meta["mean_ce"],
                coverage_1240k=meta["cov"],
                snps_1240k=meta["snps_1240k"],
                aut_called=called,
                aut_total=len(aut_arr),
                aut_call_rate_pct=round(100.0 * called / len(aut_arr), 2),
                n_hom0=c0,
                n_het1=c1,
                n_hom2=c2,
                het_rate_pct=round(100.0 * c1 / max(1, called), 3),
                sg_shared_hom=int(hom.sum()),
                sg_hom_concordance=round(conc, 5),
                pair_both_hom="",
                pair_oh="",
                pair_oh_pct="",
            )
        )

    fa, mo, s1, s2 = (dg_unp[g] for g in KARASUK_DG)
    for label, rel, a, b in [
        ("I3950.DG x I3949.DG", "Father x Son1", fa, s1),
        ("I3950.DG x I6714.DG", "Father x Son2", fa, s2),
        ("I3388.DG x I3949.DG", "Mother x Son1", mo, s1),
        ("I3388.DG x I6714.DG", "Mother x Son2", mo, s2),
        ("I3950.DG x I3388.DG", "Father x Mother", fa, mo),
        ("I3949.DG x I6714.DG", "Son1 x Son2", s1, s2),
    ]:
        hom = ((a == 0) | (a == 2)) & ((b == 0) | (b == 2))
        oh = hom & (a != b)
        n_hom, n_oh = int(hom.sum()), int(oh.sum())
        qc_rows.append(
            dict(
                record_type="mendelian_pair",
                id_or_pair=label,
                role_or_relation=rel,
                sex="",
                mean_ce="",
                coverage_1240k="",
                snps_1240k="",
                aut_called="",
                aut_total=len(aut_arr),
                aut_call_rate_pct="",
                n_hom0="",
                n_het1="",
                n_hom2="",
                het_rate_pct="",
                sg_shared_hom="",
                sg_hom_concordance="",
                pair_both_hom=n_hom,
                pair_oh=n_oh,
                pair_oh_pct=round(100.0 * n_oh / max(1, n_hom), 3),
            )
        )

    write_tsv(
        args.qc_out,
        qc_rows,
        [
            "record_type",
            "id_or_pair",
            "role_or_relation",
            "sex",
            "mean_ce",
            "coverage_1240k",
            "snps_1240k",
            "aut_called",
            "aut_total",
            "aut_call_rate_pct",
            "n_hom0",
            "n_het1",
            "n_hom2",
            "het_rate_pct",
            "sg_shared_hom",
            "sg_hom_concordance",
            "pair_both_hom",
            "pair_oh",
            "pair_oh_pct",
        ],
    )

    snp_sha = sha256(args.aadr_snp.read_bytes()).hexdigest()

    def save_bundle(bdir: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
        bdir.mkdir(parents=True, exist_ok=True)
        pmat = np.vstack([extracted[r["genetic_id"]] for r in rows])
        np.savez_compressed(
            bdir / "panel.npz",
            genetic_id=np.asarray([r["genetic_id"] for r in rows], dtype=str),
            packed_mat=pmat,
            snp_sha256=np.asarray(snp_sha),
        )
        mlink = bdir / "markers.snp"
        if mlink.exists() or mlink.is_symlink():
            mlink.unlink()
        mlink.symlink_to(args.aadr_snp.resolve())
        write_tsv(bdir / "panel.tsv", rows, fields)

    dip_rows = [anno_meta[g] for g in KARASUK_DG]
    save_bundle(
        args.work_dir / "diploid_karasuk3",
        dip_rows,
        ["genetic_id", "master_id", "role", "mean_ce", "country", "site", "group", "sex", "snps_1240k", "cov"],
    )
    save_bundle(
        args.work_dir / "afanasievo_targets",
        afan_rows,
        [
            "genetic_id",
            "master_id",
            "role",
            "mean_ce",
            "country",
            "site",
            "group",
            "sex",
            "snps_1240k",
            "cov",
            "is_ctrl",
        ],
    )
    print(f"Wrote Karasuk-3 QC ({args.qc_out}), diploid bundle (4), and Afanasievo targets ({len(afan_rows)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
