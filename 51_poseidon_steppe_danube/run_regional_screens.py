#!/usr/bin/env python3
"""Part B of Study 51 (51_poseidon_steppe_danube):
Two dedicated ancestry-matched Adaptive Kinship regional screens (full cross_fit,
regional_fit, 20-seed forward + reverse schedule-replay stability, window_audit,
and exact 22-autosome duplicate-skeleton guard on uniform 1240K x 2M markers):
  - 51B (kazakh_elite_nomads): 45 focal (Ghalichi >=20k) + Steppe/Altai/Xinjiang/Mongolia AADR anchors
  - 51A (sarmatian_wielbark): 193 focal (156 Schuetz + 37 Golubinski) + Europe/Danube/Sarmatian AADR anchors
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
    str(ROOT / "46_network_sweep"),
]
from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
from score import window_audit
from scan_autosomal import km_dist

from scan_poseidon import (
    EXTRA_AADR_IDS,
    GOLUBINSKI_PUB_CONTROLS,
    RELEASE,
    load_poseidon_cohorts,
)

STEPPE_PANELS = {"iron_age_kazakhstan", "steppe_altai", "xinjiang", "xiongnu_mongolia"}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def run_adaptive_screen(
    tag: str,
    focal_rows: list[dict],
    anchor_rows: list[dict],
    packed_by_id: dict[str, np.ndarray],
    snp_path: Path,
    work_dir: Path,
    out_dir: Path,
    pub_status_fn,
    workers: int = 16,
):
    out_dir.mkdir(parents=True, exist_ok=True)
    wdir = work_dir / f"regional_{tag}"
    wdir.mkdir(parents=True, exist_ok=True)

    all_rows = focal_rows + anchor_rows
    n_foc = len(focal_rows)
    N = len(all_rows)
    log(f"=== Regional Adaptive Screen {tag}: {n_foc} focal + {len(anchor_rows)} anchors = {N} total ===")

    # Restrict strictly to markers observed in >=1 focal Poseidon profile so Poseidon x AADR
    # and AADR x AADR pairs share the EXACT same 1240K x 2M SNP ascertainment!
    snp_lines = snp_path.read_text(encoding="utf-8").splitlines(keepends=True)
    n_snp = len(snp_lines)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    row_bytes = (n_snp + 3) // 4
    packed_mat = np.full((N, row_bytes), 0xFF, dtype=np.uint8)
    for i, r in enumerate(all_rows):
        packed_mat[i] = packed_by_id[r["genetic_id"]]

    lut = ((np.arange(256)[:, None] >> shifts) & 3).astype(np.uint8)
    has_focal = np.zeros(n_snp, dtype=bool)
    for i in range(n_foc):
        dec = lut[packed_mat[i]].ravel()[:n_snp]
        has_focal |= (dec != 3)
    keep_idx = np.flatnonzero(has_focal)
    log(f"  [{tag}] Uniform 1240K x 2M mask: {len(keep_idx)}/{n_snp} markers observed in focal Poseidon")

    sub_snp_path = wdir / "markers.snp"
    sub_snp_path.write_bytes("".join(snp_lines[int(i)] for i in keep_idx).encode("utf-8"))
    sub_snp_sha = digest(sub_snp_path)

    n_sub = len(keep_idx)
    sub_bytes = (n_sub + 3) // 4
    sub_mat = np.full((N, sub_bytes), 0xFF, dtype=np.uint8)
    pad = (-n_sub) % 4
    for i in range(N):
        arr = lut[packed_mat[i]].ravel()[keep_idx]
        if pad:
            arr = np.concatenate([arr, np.full(pad, 3, dtype=np.uint8)])
        a4 = arr.reshape(-1, 4)
        sub_mat[i] = (a4[:, 0] << 6) | (a4[:, 1] << 4) | (a4[:, 2] << 2) | a4[:, 3]
    del packed_mat

    panel_tsv = wdir / "panel.tsv"
    roster_ak = []
    for r in all_rows:
        # Use unique genetic_id as Adaptive Kinship master_id to prevent cross-archive Master_ID collisions;
        # retain original master_id in orig_master_id.
        roster_ak.append(dict(
            genetic_id=r["genetic_id"],
            master_id=r["genetic_id"],
            orig_master_id=r["master_id"],
            role="PRIMARY",
            group=r["group"],
            family=r["genetic_id"],
            country=r["country"],
            site=r["site"],
        ))
    write(panel_tsv, roster_ak)
    npz_path = wdir / "panel.npz"
    np.savez(
        npz_path,
        genetic_id=np.array([r["genetic_id"] for r in all_rows], dtype="U"),
        packed_mat=sub_mat,
        snp_sha256=sub_snp_sha,
    )
    del sub_mat

    # Exact argument order: load_panel(roster, archive, snp)
    panel = load_panel(panel_tsv, npz_path, sub_snp_path)
    pdict = {r["genetic_id"]: r for r in all_rows}
    keys = [r["genetic_id"] for r in panel.rows]
    gid_to_idx = {k: i for i, k in enumerate(keys)}
    ii, jj = np.triu_indices(N, 1)

    # 1. Exact 22-autosome duplicate-skeleton guard on the uniform 1240K x 2M SNP set!
    is_foc_pair = (ii < n_foc) | (jj < n_foc)
    ratios = []
    centers = []
    for c, lo, hi in panel.slices:
        d = np.zeros((N, N), dtype=np.float64)
        ov = np.zeros((N, N), dtype=np.float64)
        for s in range(lo, hi, 16384):
            e = min(s + 16384, hi)
            x = panel.g[:, s:e]
            m = (x != 3).astype(np.float32)
            g_arr = np.where(x != 3, x * 0.5, 0.0).astype(np.float32)
            ov += m @ m.T
            d += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(ov[ii, jj] >= 30, d[ii, jj] / ov[ii, jj], np.nan)
        center = float(np.nanmedian(rate))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        ratios.append((rate / center).astype(np.float32))
    write(out_dir / "identity_centers.tsv", centers)

    stack = np.stack(ratios)
    obs_chr = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan, dtype=np.float32)
    med = np.full(len(ii), np.nan, dtype=np.float32)
    high = np.full(len(ii), np.nan, dtype=np.float32)
    n_le65 = np.zeros(len(ii), dtype=np.int16)
    has_any = obs_chr > 0
    low[has_any] = np.nanmin(stack[:, has_any], axis=0)
    med[has_any] = np.nanmedian(stack[:, has_any], axis=0)
    high[has_any] = np.nanmax(stack[:, has_any], axis=0)
    n_le65[has_any] = np.nansum(stack[:, has_any] <= 0.65, axis=0)

    dup_hold = is_foc_pair & (obs_chr >= 15) & ((high <= 0.65) | ((med <= 0.58) & (n_le65 >= np.maximum(15, obs_chr - 2))))
    dup_close = is_foc_pair & (obs_chr >= 15) & np.isfinite(high) & (high <= 0.68)
    dup_rows = []
    held_pairs = set()
    for idx_p in np.flatnonzero(dup_hold | dup_close):
        a, b = sorted((keys[int(ii[idx_p])], keys[int(jj[idx_p])]))
        pa, pb = pdict[a], pdict[b]
        flag = bool(dup_hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        dist = km_dist(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        dup_rows.append(dict(
            a=a, b=b, master_a=pa["master_id"], master_b=pb["master_id"],
            group_a=pa["group"], group_b=pb["group"],
            panel_a=pa["panel"], panel_b=pb["panel"],
            site_a=pa["site"], site_b=pb["site"],
            km=round(dist, 2) if dist is not None else "NA",
            skel_a=pa["skeletal_code"], skel_b=pb["skeletal_code"],
            sex_a=pa["sex"], sex_b=pb["sex"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            autosomes=int(obs_chr[idx_p]),
            minimum=round(float(low[idx_p]), 5),
            median=round(float(med[idx_p]), 5),
            maximum=round(float(high[idx_p]), 5),
            n_le65=int(n_le65[idx_p]),
            status="hold" if flag else "close_usable",
        ))
    dup_rows.sort(key=lambda r: (r["status"] != "hold", r["median"], r["a"], r["b"]))
    write(out_dir / "identity.tsv", dup_rows, [
        "a", "b", "master_a", "master_b", "group_a", "group_b", "panel_a", "panel_b",
        "site_a", "site_b", "km", "skel_a", "skel_b", "sex_a", "sex_b",
        "y_a", "y_b", "mt_a", "mt_b", "autosomes", "minimum", "median", "maximum", "n_le65", "status",
    ])
    log(f"  [{tag}] 22-autosome duplicate audit: {len(held_pairs)} holds, {len(dup_rows)} total flagged")
    for dr in dup_rows:
        log(f"    DUP [{dr['status']}]: {dr['a']} ({dr['panel_a']}) x {dr['b']} ({dr['panel_b']}) km={dr['km']} chr={dr['autosomes']} med={dr['median']} max={dr['maximum']}")

    # 2. Adaptive Kinship moments + cross_fit + quality + identity holds + regional_fit!
    log(f"  [{tag}] Computing Adaptive Kinship moments + cross_fit ({len(panel.hs)} sites, {int(panel.tv.sum())} TV)...")
    sums = moments(panel)
    fit = cross_fit(sums)
    apply_quality(fit, panel.rows)
    for a, b in held_pairs:
        ia, ib = gid_to_idx[a], gid_to_idx[b]
        fit.reason[ia, ib] = fit.reason[ib, ia] = 6

    write(
        out_dir / "main_fit.tsv",
        [dict(fit=tag, people=len(panel.rows), floor=panel.floor, sites=len(panel.hs), tv=int(panel.tv.sum()), **q) for q in fit.quality],
    )

    with TemporaryDirectory(prefix=f"ak_{tag}_") as tmp:
        data, _ = regional_fit(panel, sums, fit, compiler(Path(tmp)))

    # Select all focal-involved pairs that triggered, passed relaxed TV threshold, or are published controls
    focal_set = {r["genetic_id"] for r in focal_rows}
    selected_ks = []
    for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True)):
        i, j = int(i), int(j)
        a, b = keys[i], keys[j]
        if not (a in focal_set or b in focal_set):
            continue
        pstat, _ = pub_status_fn(a, b)
        ov_a = int(fit.overlap[0, i, j])
        ov_t = int(fit.overlap[1, i, j])
        r_a = float(data["ratio"][0, k])
        z_a = float(data["z"][0, k])
        z_t = float(data["z"][1, k])
        is_tr = bool(data["trigger"][k])
        is_rel = (ov_a >= 20000 and ov_t >= 4000 and r_a <= 0.985 and z_a >= 3.0 and z_t >= 2.0)
        if is_tr or is_rel or pstat == "published_control":
            selected_ks.append(k)

    n_foc_trig = sum(
        1 for k in selected_ks if bool(data["trigger"][k])
    )
    log(f"  [{tag}] Adaptive focal-involved targets: {len(selected_ks)} pairs (strict triggers={n_foc_trig}, total scored={len(data['i'])})")

    # 3. 20-seed marker-priority stability (forward + reverse schedule replay)
    fwd_batch, rev_batch = [], []
    if selected_ks:
        log(f"  [{tag}] Running 20-seed forward + reverse stability on {len(selected_ks)} pairs ({workers} workers)...")
        fwd_batch = execute(f"{tag}_fwd", panel, fit, data, selected_ks, PILOT_FILE, workers, reverse=False)
        rev_batch = execute(f"{tag}_rev", panel, fit, data, selected_ks, PILOT_FILE, workers, reverse=True)

    lead_rows = []
    win_rows = []
    for k, (rf, _, _, _), (rr, _, _, _) in zip(selected_ks, fwd_batch, rev_batch, strict=True):
        check_schedule(rf, rr)
        i, j = int(data["i"][k]), int(data["j"][k])
        require((rf["id1"], rf["id2"]) == (keys[i], keys[j]), "Stability order mismatch")
        a, b = sorted((keys[i], keys[j]))
        pa, pb = pdict[a], pdict[b]
        pstat, pnote = pub_status_fn(a, b)
        dist = km_dist(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        gap = max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))
        scope = (
            "within_cohort" if (pa["group"] == "focal" and pb["group"] == "focal" and pa["panel"] == pb["panel"])
            else "cross_poseidon" if (pa["group"] == "focal" and pb["group"] == "focal")
            else "poseidon_x_aadr"
        )
        geo = "within_site" if (dist is not None and dist < 10.0) else "cross_site"
        row = dict(
            a=a, b=b, master_a=pa["master_id"], master_b=pb["master_id"],
            scope=scope, geo=geo, published_status=pstat, published_note=pnote,
            panel_a=pa["panel"], panel_b=pb["panel"],
            site_a=pa["site"], site_b=pb["site"],
            km=round(dist, 2) if dist is not None else -1.0,
            date_a=pa["date"], date_b=pb["date"], date_gap_yr=gap,
            udg_a=pa["udg"], udg_b=pb["udg"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
            ratio=round(float(data["ratio"][0, k]), 5),
            ratio_tv=round(float(data["ratio"][1, k]), 5),
            z=round(float(data["z"][0, k]), 3),
            z_tv=round(float(data["z"][1, k]), 3),
            trigger=int(rf["trigger"]),
            original=rf["original"],
            joint=int(rf["joint"]),
            baseline=rf["baseline"],
            priority_passes_fwd=rf["priority_passes"],
            priority_votes_fwd=rf["priority_votes"],
            priority_window_fwd=rf["priority_window"],
            priority_passes_rev=rr["priority_passes"],
            priority_votes_rev=rr["priority_votes"],
            priority_window_rev=rr["priority_window"],
            density_votes=rf["density_votes"],
            evidence=rf["evidence"],
        )
        row["reproducible"] = int(reproducible(row))
        lead_rows.append(row)

        vf = rf["priority_votes"]
        wf = rf["priority_window"]
        if wf not in ("", "NA", "-") and vf not in ("", "NA", "-") and (int(vf) >= 11 or (int(vf) >= 6 and geo == "cross_site")):
            au = window_audit(panel, fit, data, k, wf)
            au["scope"] = scope
            au["geography"] = geo
            au["published_status"] = pstat
            au["priority_votes"] = int(vf)
            win_rows.append(au)

    lead_rows.sort(key=lambda r: (
        r["published_status"] == "published_control",
        -r["reproducible"],
        -(int(r["priority_votes_fwd"]) if str(r["priority_votes_fwd"]) not in ("NA", "", "-") else -1),
        -r["z_tv"],
        -r["z"],
    ))
    if lead_rows:
        write(out_dir / "main_leads.tsv", lead_rows)
    if win_rows:
        write(out_dir / "main_windows.tsv", win_rows)

    log(f"  [{tag}] Complete: leads={len(lead_rows)}, repro={sum(r['reproducible'] for r in lead_rows)}, wins={len(win_rows)}")
    print(f"\n=== [{tag}] TOP UNANNOTATED REGIONAL LEADS ===", flush=True)
    for r in [x for x in lead_rows if x["published_status"] == "unannotated"][:30]:
        print(
            f"  [{r['scope']:15s} {r['geo']:11s}] {r['a']:14s} ({r['panel_a'][:14]:14s}|{r['site_a'][:14]:14s}) x "
            f"{r['b']:14s} ({r['panel_b'][:14]:14s}|{r['site_b'][:14]:14s}) km={r['km']:6.1f} gap={r['date_gap_yr']:3d} "
            f"r={r['ratio']:.4f}/{r['ratio_tv']:.4f} z={r['z']:5.2f}/{r['z_tv']:4.2f} tr={r['trigger']} j={r['joint']} "
            f"v={r['priority_votes_fwd']}/{r['priority_votes_rev']} repro={r['reproducible']} win={r['priority_window_fwd']}"
        )
    print(f"\n=== [{tag}] PUBLISHED CONTROLS RECOVERY ===", flush=True)
    for r in [x for x in lead_rows if x["published_status"] == "published_control"][:30]:
        print(
            f"  [{r['scope']:15s} {r['geo']:11s}] {r['a']:14s} x {r['b']:14s} km={r['km']:6.1f} "
            f"r={r['ratio']:.4f}/{r['ratio_tv']:.4f} z={r['z']:5.2f}/{r['z_tv']:4.2f} tr={r['trigger']} j={r['joint']} "
            f"v={r['priority_votes_fwd']}/{r['priority_votes_rev']} repro={r['reproducible']} | {r['published_note'][:50]}"
        )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--work", type=Path, default=HERE / "work")
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    t0 = monotonic()
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from relaxed_cross_site_scan import parse_date_bounds

    packer = args.builder / "tools/experimental/pack_panel.py"
    snp_path = args.archive / SNP
    n_snp = sum(1 for _ in snp_path.open())

    pos_rows, pos_packed, _, _, sch_ck, sch_ibd, gh_rel = load_poseidon_cohorts(args.work, snp_path, packer)
    for r in pos_rows:
        r["group"] = "focal"
        r["panel"] = r["cohort"]

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")
    births = {}
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))

    ind_row = {}
    with (args.archive / IND).open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    anno_meta = {}
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) < 48:
                continue
            gid = r[0].strip()
            if gid not in panel.people and gid not in EXTRA_AADR_IDS:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            anno_meta[gid] = dict(
                genetic_id=gid, master_id=r[2].strip(), country=r[16].strip(),
                site=r[14].strip(), lat=lat, lon=lon, date=r[10].strip(),
                bp_mean=r[8].strip(), bp_sd=r[9].strip(),
                skeletal_code=r[3].strip(), sex=r[30].strip(),
                udg="minus" if "minus" in r[44].lower() else "treated",
                y=r[34].strip(), mt=r[38].strip(),
                snps=int(r[26]) if r[26].isdigit() else 0,
            )

    def make_anchor(gid: str) -> dict:
        am = anno_meta[gid]
        if gid in births:
            e_y, l_y = births[gid][0] + 100, births[gid][1]
        else:
            e_y, l_y = parse_date_bounds(am["date"], am["bp_mean"], am["bp_sd"])
            e_y += 100
        p_lbl = ",".join(sorted(panel.people[gid]["networks"])) if gid in panel.people else "aadr_unowned_seam"
        return dict(
            genetic_id=gid, master_id=am["master_id"], group="anchor", panel=p_lbl,
            country=am["country"], site=panel.people[gid]["site"] if gid in panel.people else am["site"],
            lat=am["lat"], lon=am["lon"], early=e_y, late=l_y, date=am["date"],
            skeletal_code=am["skeletal_code"], sex=am["sex"], udg=am["udg"],
            y=am["y"], mt=am["mt"],
        )

    # Pull any AADR partner that triggered in Part A (outputs/poseidon_triggers.tsv) into the matching anchor pool
    pos_cohort_by_id = {r["genetic_id"]: r["cohort"] for r in pos_rows}
    extra_steppe_trigs, extra_eu_trigs = set(), set()
    trig_path = OUT / "poseidon_triggers.tsv"
    if trig_path.is_file():
        for tr in read(trig_path):
            a, b = tr["a"], tr["b"]
            if a in pos_cohort_by_id and b in anno_meta:
                (extra_steppe_trigs if pos_cohort_by_id[a] == "ghalichi_nomads" else extra_eu_trigs).add(b)
            elif b in pos_cohort_by_id and a in anno_meta:
                (extra_steppe_trigs if pos_cohort_by_id[b] == "ghalichi_nomads" else extra_eu_trigs).add(a)

    # 51B anchors: all Steppe/Altai/Xinjiang/Mongolia AADR profiles + unowned Sarmatian DA/MJ + Part-A Ghalichi triggers
    steppe_forced = {"DA139.SG", "DA141.SG", "DA145.SG", "DA202.SG", "MJ-38.SG"} | extra_steppe_trigs
    steppe_anchor_ids = sorted(
        gid for gid in (set(panel.people) | steppe_forced)
        if gid in ind_row and gid in anno_meta
        and (gid in steppe_forced or bool(set(panel.people[gid]["networks"]) & STEPPE_PANELS))
    )

    # 51A anchors: key overlapping sites + contemporary Hungary/Romania/Poland/Ukraine/Slovakia/Serbia + Part-A EU triggers
    eu_forced = {
        "TMH-199.SG", "TMH-509.SG", "TMH-798.SG", "SZOD1-829.SG",
        "R10658.SG", "R6759.SG", "DA139.SG", "chy001.SG",
        "PCA0105.SG", "PCA0113.SG", "PCA0090.SG", "CGG_2_021902.SG", "CGG_2_017682.SG",
    } | extra_eu_trigs
    eu_anchor_ids = []
    for gid in sorted(set(panel.people) | set(EXTRA_AADR_IDS) | eu_forced):
        if gid not in ind_row or gid not in anno_meta:
            continue
        if gid in eu_forced:
            eu_anchor_ids.append(gid)
            continue
        am = anno_meta[gid]
        nets = set(panel.people[gid]["networks"]) if gid in panel.people else set()
        if not (nets & {"iron_age_nw_europe", "carpathian_migration", "roman_balkans"}):
            continue
        site_l = (panel.people[gid]["site"] if gid in panel.people else am["site"]).lower()
        is_key_site = any(k in site_l for k in (
            "madaras", "masłom", "maslom", "kiskundorozsma", "szeged", "tiszafüred",
            "szólád", "kowalewko", "wielbark", "sarmat", "gąski", "pruszcz", "węgrowo",
        ))
        e_y = births[gid][0] + 100 if gid in births else 0
        l_y = births[gid][1] if gid in births else 0
        if is_key_site or (am["country"] in {"Hungary", "Romania", "Poland", "Ukraine", "Slovakia", "Serbia"} and l_y >= -200 and e_y <= 650 and am["snps"] >= 150000):
            eu_anchor_ids.append(gid)
    eu_anchor_ids = sorted(set(eu_anchor_ids))
    log(f"Selected anchors: 51B steppe={len(steppe_anchor_ids)} (+{len(extra_steppe_trigs)} trig), 51A europe={len(eu_anchor_ids)} (+{len(extra_eu_trigs)} trig)")

    needed_aadr = sorted(set(steppe_anchor_ids) | set(eu_anchor_ids))
    log(f"Streaming {len(needed_aadr)} unique AADR anchor genomes from {GENO}...")
    raw_aadr = stream_aadr(args.archive / GENO, n_ind, n_snp, [dict(source_row=ind_row[g], genetic_id=g) for g in needed_aadr])
    packed_all = dict(pos_packed)
    packed_all.update(raw_aadr)

    meta_by_gid = {r["genetic_id"]: r for r in pos_rows}
    for gid in needed_aadr:
        meta_by_gid[gid] = make_anchor(gid)

    def pub_status_fn(pa_id: str, pb_id: str) -> tuple[str, str]:
        ma, mb = meta_by_gid[pa_id], meta_by_gid[pb_id]
        pk = tuple(sorted((pa_id, pb_id)))
        mk = tuple(sorted((ma["master_id"], mb["master_id"])))
        notes = []
        if pk in GOLUBINSKI_PUB_CONTROLS:
            notes.append(GOLUBINSKI_PUB_CONTROLS[pk])
        if mk in sch_ck:
            notes.append(sch_ck[mk])
        if mk in sch_ibd:
            mx, s8, s12 = sch_ibd[mk]
            notes.append(f"Schuetz2025_S6a_ancIBD(max={mx:.1f},sum8={s8:.1f},sum12={s12:.1f})")
        if pk in gh_rel:
            notes.append(gh_rel[pk])
        if mk in gh_rel and pk != mk:
            notes.append(gh_rel[mk])
        return ("published_control", "; ".join(notes)) if notes else ("unannotated", "none")

    # 51B: Kazakh Iron Age Elite Nomads
    gh_focal = [r for r in pos_rows if r["cohort"] == "ghalichi_nomads"]
    steppe_anchors = [meta_by_gid[g] for g in steppe_anchor_ids]
    run_adaptive_screen(
        "kazakh_elite_nomads", gh_focal, steppe_anchors, packed_all,
        snp_path, args.work, OUT / "kazakh_elite_nomads", pub_status_fn,
        workers=args.workers,
    )

    # 51A: Carpathian Sarmatians & Wielbark Poland
    eu_focal = [r for r in pos_rows if r["cohort"] in ("schuetz_sarmatians", "golubinski_maslomecz")]
    eu_anchors = [meta_by_gid[g] for g in eu_anchor_ids]
    run_adaptive_screen(
        "sarmatian_wielbark", eu_focal, eu_anchors, packed_all,
        snp_path, args.work, OUT / "sarmatian_wielbark", pub_status_fn,
        workers=args.workers,
    )
    log(f"Both regional Adaptive Kinship screens complete in {monotonic()-t0:.1f}s!")


if __name__ == "__main__":
    main()
