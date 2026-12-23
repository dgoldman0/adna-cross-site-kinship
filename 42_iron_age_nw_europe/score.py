#!/usr/bin/env python3
"""Compute-host cross-site & cross-publication kinship scorer for Study 42 (42_iron_age_nw_europe):
Runs vectorized all-pairs (~780k pairs) 03_adaptive_kinship + Genetic Kinship 0.2.1 screening
across Iron Age and Roman-era Northwestern, Northern, Central, and Baltic/Ukrainian European
genomes (950 BCE-399 CE) plus registry-disjoint seam anchors (punic_anchor, med_anchor,
jewish_anchor, and 400-450 CE carpathian_anchor):
  1. 22-autosome duplicate-skeleton / cross-study re-sequencing identity audit across all pairs.
  2. Full all-pairs adaptive cross_fit + regional_fit.
  3. Complete archive control recovery audit (within-site, cross-site, cross-publication) and
     complete catalog of ALL unannotated adaptive triggers.
  4. Full-trigger + archive-control + relaxed cross-site/cross-pub 20-seed fwd/rev stability.
  5. Deep 4-way Stage-2 pHMM, pedigree_model, Genetic Kinship pairwise ladder + 22-chr LOCO +
     6-class substitution audit + pedigree-amplified unordered 152-history trios + European
     reference multi-chromosome tract export for >=25 km cross-site discoveries.
  6. Standalone registry-compatible panel.jsonl (min_cm="4") and evidence.jsonl for focal burials.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import REASONS, apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz, window_audit
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit, ungated_stage2_phmm

DISCOVERY_PIN = "e526ce1d10d6747170d6fa279c3bd0f24c9340c2"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}

# Exact review labels matching arm-free profiles already present in the live `jewish` comparison panel
SHARED_JEWISH_REVIEW = {
    "A181024": "mt_unknown", "A181025": "mt_unknown", "BOL002_antiquity": "mt_unknown",
    "BOL007": "mt_unknown", "BOL008": "mt_unknown", "CSN013": "mt_unknown,damage_unknown",
    "DA134": "mt_unknown,damage_unknown", "DA136": "mt_unknown,damage_unknown",
    "DA143": "mt_unknown,damage_unknown", "I0574": "none", "I10944": "none", "I10947": "none",
    "I11153": "warning", "I11675": "mt_unknown,damage_unknown", "I11716": "warning",
    "I11991": "none", "I12778": "none", "I12793": "none", "I12844": "warning", "I12848": "none",
    "I12927": "none", "I13685": "none", "I14106": "none", "I14347": "warning", "I14348": "warning",
    "I14688": "none", "I14986": "none", "I15049": "none", "I15520": "none", "I15552": "none",
    "I15951": "warning", "I16268": "none", "I1639": "none", "I16441": "none", "I16641": "none",
    "I16644": "none", "I16645": "none", "I17016": "none", "I17263": "none", "I18193": "none",
    "I18226": "none", "I18830": "warning", "I19327": "none", "I19500": "none", "I19910": "none",
    "I19991": "none", "I20000": "warning", "I20752": "none", "I20983": "none", "I20989": "none",
    "I21182": "none", "I21276": "none", "I21310": "none", "I21850": "none",
    "I21964": "mt_unknown,damage_unknown", "I22060": "warning", "I22119": "none", "I22122": "none",
    "I24208": "none", "I24213": "none", "I24554": "none", "I24555": "none", "I26707": "none",
    "I26752": "none", "I26753": "none", "I26762": "none", "I26763": "warning", "I26764": "none",
    "I26932": "none", "I27017": "none", "I27018": "none", "I27019": "none", "I27020": "none",
    "I27117": "none", "I28447": "none", "I28448": "none", "I28504": "warning", "I3014": "warning",
    "I31735": "none", "I32627": "warning", "I32629": "none", "I3320": "warning", "I33812": "none",
    "I33889": "none", "I33890": "none", "I34292": "none", "I34294": "none", "I35285": "warning",
    "I35327": "none", "I35344": "none", "I3758": "mt_unknown,damage_unknown",
    "I3916": "damage_unknown", "I4472": "none", "I4529": "mt_unknown,damage_unknown",
    "I4530": "none", "I5505": "mt_unknown,damage_unknown,warning", "I5506": "none",
    "I5696": "mt_unknown,damage_unknown", "I5726": "none", "I7218": "none",
    "I7833": "mt_unknown,damage_unknown", "I8208": "warning", "I8211": "warning",
    "I8341": "warning", "I8475": "none", "KRY001": "mt_unknown",
    "MA2198": "mt_unknown,damage_unknown", "MJ-43": "mt_unknown,damage_unknown",
    "MJ-44": "mt_unknown,damage_unknown", "MLE001": "mt_unknown", "PCA0059": "mt_unknown",
    "PCA0100": "mt_unknown", "QED-7": "mt_unknown,damage_unknown",
    "R10338": "mt_unknown,damage_unknown", "R10341": "mt_unknown,damage_unknown",
    "R10477": "mt_unknown,damage_unknown", "R10631": "mt_unknown,damage_unknown",
    "R10658": "mt_unknown,damage_unknown", "R10660": "mt_unknown,damage_unknown",
    "R10667": "mt_unknown,damage_unknown", "R10766": "mt_unknown,damage_unknown",
    "R11118": "mt_unknown,damage_unknown", "R11540": "mt_unknown,damage_unknown",
    "R11550": "mt_unknown,damage_unknown", "R11554": "mt_unknown,damage_unknown",
    "R11557": "mt_unknown,damage_unknown", "R11559": "mt_unknown,damage_unknown",
    "R11653": "mt_unknown,damage_unknown", "R11833": "mt_unknown,damage_unknown",
    "R132": "mt_unknown,damage_unknown", "R1545": "mt_unknown,damage_unknown",
    "R1548": "mt_unknown,damage_unknown", "R1550": "mt_unknown,damage_unknown",
    "R2200": "mt_unknown,damage_unknown", "R2204": "mt_unknown,damage_unknown",
    "R37": "mt_unknown,warning", "R3745": "mt_unknown,damage_unknown",
    "R3746": "mt_unknown,damage_unknown", "R38": "mt_unknown,damage_unknown",
    "R42": "mt_unknown,damage_unknown", "R436": "mt_unknown,damage_unknown",
    "R437": "mt_unknown,damage_unknown", "R50": "mt_unknown,damage_unknown",
    "R51": "mt_unknown,damage_unknown", "R6701": "mt_unknown,damage_unknown",
    "R69": "mt_unknown,damage_unknown", "R81": "mt_unknown,damage_unknown",
    "R9673": "mt_unknown,damage_unknown", "SBL001": "mt_unknown",
    "SFI-15": "mt_unknown,damage_unknown", "SFI-50": "mt_unknown,damage_unknown",
    "SGZ001": "mt_unknown", "SGZ002": "mt_unknown", "SHD001": "mt_unknown",
    "SMV001": "mt_unknown", "SMV002": "mt_unknown", "TAQ002": "mt_unknown,damage_unknown",
    "TAQ004": "mt_unknown,damage_unknown", "TAQ018": "mt_unknown,damage_unknown",
    "UKR045": "mt_unknown,damage_unknown", "UKR051": "mt_unknown,damage_unknown",
    "UKR090-I": "mt_unknown,damage_unknown", "UKR132": "mt_unknown,damage_unknown",
    "UKR152": "mt_unknown,damage_unknown", "UKR174-I": "mt_unknown,damage_unknown",
    "UN129": "mt_unknown", "VK532": "mt_unknown,damage_unknown",
    "WBK05": "mt_unknown,X_unknown,damage_unknown", "WBK19": "mt_unknown,damage_unknown",
    "WBK20": "mt_unknown,X_unknown,damage_unknown", "WBK43": "mt_unknown,X_unknown,damage_unknown",
    "hvr009": "mt_unknown",
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def km_dist(pa, pb):
    for r in (pa, pb):
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            return None
    x1, y1 = math.radians(float(pa["lat"])), math.radians(float(pa["lon"]))
    x2, y2 = math.radians(float(pb["lat"])), math.radians(float(pb["lon"]))
    h = math.sin((x1 - x2) / 2) ** 2 + math.cos(x1) * math.cos(x2) * math.sin((y1 - y2) / 2) ** 2
    return round(12742.0 * math.asin(min(1.0, math.sqrt(h))), 2)


def date_gap(pa, pb):
    return max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))


def verify_inputs(archive: Path) -> None:
    for r in read(OUT / "inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            p = archive / r["input_id"]
            require(p.stat().st_size == int(r["size_bytes"]), "Size mismatch " + r["input_id"])
            require(digest(p) == r["sha256"], "SHA-256 mismatch " + r["input_id"])
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")


def identity_audit(pdict, dosage, smap, out_dir):
    keys = list(pdict)
    n = len(keys)
    fam = np.array([pdict[k]["family"] for k in keys])
    ii, jj = np.triu_indices(n, 1)
    different = fam[ii] != fam[jj]

    ratios, centers = [], []
    for c in range(1, 23):
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        d = np.zeros((n, n), dtype=np.float64)
        ov = np.zeros((n, n), dtype=np.float64)
        for start in range(lo, hi, 16384):
            stop = min(start + 16384, hi)
            x = np.stack([dosage[k][start:stop] for k in keys])
            m = (x != 3).astype(np.float32)
            g = np.where(x != 3, x * 0.5, 0.0).astype(np.float32)
            ov += m @ m.T
            d += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(ov[ii, jj] > 0, d[ii, jj] / ov[ii, jj], np.nan)
        center = float(np.nanmedian(rate[different]))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        ratios.append((rate / center).astype(np.float32))

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan, dtype=np.float32)
    med = np.full(len(ii), np.nan, dtype=np.float32)
    high = np.full(len(ii), np.nan, dtype=np.float32)
    n_le65 = np.zeros(len(ii), dtype=np.int16)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        med[has_any] = np.nanmedian(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
        n_le65[has_any] = np.nansum(stack[:, has_any] <= 0.65, axis=0)
    hold = (observed < 22) | (high <= 0.65) | ((observed == 22) & (med <= 0.58) & (n_le65 >= 20))

    rows = []
    held_pairs = set()
    hold_idxs = np.flatnonzero(hold | (np.isfinite(high) & (high <= 0.68)))
    for idx_p in hold_idxs:
        a_i, b_i = int(ii[idx_p]), int(jj[idx_p])
        a, b = sorted((keys[a_i], keys[b_i]))
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa, pb)
        rows.append(dict(
            a=a, b=b, group_a=pa["group"], group_b=pb["group"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km=dist if dist is not None else "NA",
            pub_a=pa["publication"], pub_b=pb["publication"],
            cross_pub=int(pa["publication"] != pb["publication"]),
            sex_a=pa["sex"], sex_b=pb["sex"],
            mt_a=pa["mt"], mt_b=pb["mt"],
            y_a=pa["y"], y_b=pb["y"],
            autosomes=int(observed[idx_p]),
            minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
            median=round(float(med[idx_p]), 6) if np.isfinite(med[idx_p]) else "NA",
            maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
            n_le65=int(n_le65[idx_p]),
            status="hold" if flag else "close_usable",
        ))
    rows.sort(key=lambda r: (r["status"] != "hold", -r["cross_pub"], r["a"], r["b"]))
    write(
        out_dir / "identity.tsv",
        rows,
        ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b", "km",
         "pub_a", "pub_b", "cross_pub", "sex_a", "sex_b", "mt_a", "mt_b", "y_a", "y_b",
         "autosomes", "minimum", "median", "maximum", "n_le65", "status"],
    )
    write(out_dir / "identity_centers.tsv", centers)
    log(f"Identity audit complete: {len(held_pairs)} held pairs ({sum(1 for r in rows if r['cross_pub'] and r['status']=='hold')} cross-pub holds, {sum(1 for r in rows if r['status']=='close_usable')} close_usable)")
    return held_pairs


def intersect_intervals(track_lists):
    by_chr = []
    for trs in track_lists:
        d = defaultdict(list)
        for tr in trs:
            d[tr["chrom"]].append((float(tr["start_cm"]), float(tr["end_cm"])))
        by_chr.append(d)
    common = []
    for c in range(1, 23):
        cur = by_chr[0].get(c, [])
        if not cur:
            continue
        for nxt_map in by_chr[1:]:
            nxt = nxt_map.get(c, [])
            merged = []
            for s1, e1 in cur:
                for s2, e2 in nxt:
                    lo, hi = max(s1, s2), min(e1, e2)
                    if hi - lo >= 12.0:
                        merged.append((lo, hi))
            cur = merged
            if not cur:
                break
        for lo, hi in cur:
            common.append((c, round(lo, 2), round(hi, 2), round(hi - lo, 2)))
    common.sort(key=lambda x: (-x[3], x[0], x[1]))
    return common


def export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, builder, out_dir):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {(r["a"], r["b"]): r for r in main_wins if r["a"] in focal_dict and r["b"] in focal_dict}
    held_focal = {(a, b) for (a, b) in held_pairs if a in focal_dict and b in focal_dict}
    held_people = {u for pair in held_focal for u in pair}

    rows = [dict(
        kind="panel", schema=1, name="Iron Age and Roman Northwestern and Central Europe", min_cm="4", build="GRCh37",
        toolkit=DISCOVERY_PIN, inputs=digest(out_dir / "inputs.tsv"),
        measurements=digest(out_dir / "main_leads.tsv"), protocol="study42-iron-age-nw-europe-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(focal_dict.items()):
        if m in SHARED_JEWISH_REVIEW:
            review_str = SHARED_JEWISH_REVIEW[m]
        else:
            review = [] if p["assessment"] == "Pass" else [p["assessment"]]
            if p["warnings"] not in ("", ".."):
                review.append("archive warning")
            if m in held_people:
                review.append("identity hold on pairwise check")
            review_str = ", ".join(review) or "none"
        rows.append(dict(
            kind="person", id=p["genetic_id"], master_id=m, date=p["date"], mean_ce=p["mean_ce"],
            site=p["locality"], assay=p["assay"], archive_assessment=p["assessment"],
            review=review_str, root=True, reserved=False,
        ))

    links = []
    for r in main_leads:
        if r["a"] not in focal_dict or r["b"] not in focal_dict:
            continue
        pk = (r["a"], r["b"])
        if pk in held_focal or pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
        if (
            r["trigger"] == 1 and r["joint"] == 1 and reproducible(r)
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) == 0
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=focal_dict[r["a"]]["genetic_id"],
                b=focal_dict[r["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{r['a']}/{r['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_dict), "Study 42 Panel.read check")

    ev_rows = [
        dict(
            kind="birth",
            release=panel.digest,
            person=p["genetic_id"],
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source="AADR v66.p1 burial range with age 0 to 100",
        )
        for _m, p in sorted(focal_dict.items())
    ]
    lead_by_gids = {
        (focal_dict[r["a"]]["genetic_id"], focal_dict[r["b"]]["genetic_id"]): r
        for r in main_leads if r["a"] in focal_dict and r["b"] in focal_dict
    }
    seen_arms = set()
    for lk in links:
        lr = lead_by_gids.get((lk["a"], lk["b"])) or lead_by_gids.get((lk["b"], lk["a"]))
        seen_arms.add(tuple(sorted((lk["a"], lk["b"]))))
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=lk["a"],
            b=lk["b"],
            evidence="recorded" if lr["recorded"] != "-" else "screen_segment",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]),
            source=("AADR v66.p1 " + lr["recorded"]) if lr["recorded"] != "-" else "Study 42 Iron Age NW/Central Europe adaptive + 20-seed stability",
        ))
    for (a, b), deg in sorted(rel_map.items()):
        if a not in focal_dict or b not in focal_dict:
            continue
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk = tuple(sorted((ga, gb)))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        lr = lead_by_gids.get((ga, gb)) or lead_by_gids.get((gb, ga))
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="hold" if (a, b) in held_focal else "recorded",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
            source="Identity hold on 22-autosome duplicate check" if (a, b) in held_focal else ("AADR v66.p1 " + deg),
        ))
    for a, b in sorted(held_focal):
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk = tuple(sorted((ga, gb)))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="hold",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=0,
            source="Identity hold on 22-autosome duplicate check",
        ))
    ev_path = out_dir / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")
    log(f"Exported panel.jsonl (digest={panel.digest}, people={len(reloaded.people)}, links={len(links)}, arms={len(seen_arms)})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--export-only", action="store_true")
    args = ap.parse_args()

    t0 = monotonic()
    people_list = read(OUT / "people.tsv")
    pdict = {r["master_id"]: r for r in people_list}
    focal_dict = {r["master_id"]: r for r in people_list if r["group"] == "focal"}
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in read(OUT / "relationships.tsv")}

    if args.export_only:
        held_pairs = {tuple(sorted((r["a"], r["b"]))) for r in read(OUT / "identity.tsv") if r["status"] == "hold"}
        main_leads = read(OUT / "main_leads.tsv")
        for r in main_leads:
            for k in ("trigger", "joint", "date_gap_yr", "overlap"):
                if r[k] not in ("NA", "", "-"):
                    r[k] = int(r[k])
            for k in ("priority_votes_fwd", "priority_votes_rev"):
                if r[k] not in ("NA", "", "-"):
                    r[k] = int(r[k])
        main_wins = read(OUT / "main_windows.tsv")
        export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, args.builder, OUT)
        return

    require(args.archive is not None, "Need --archive")
    verify_inputs(args.archive)

    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)

    n_ind = sum(1 for l in (args.archive / IND).open() if l.strip())
    n_snp = sum(1 for _ in snp_path.open())
    targets = [dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people_list]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    dosage, is_single = decode_calls(raw_dict, pdict, smap)
    log(f"Decoded {len(dosage)} individuals ({sum(is_single.values())} single-allele)")

    held_pairs = identity_audit(pdict, dosage, smap, OUT)

    with TemporaryDirectory(prefix="study42_ia_nweu_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "ia_nweu_main.tsv"
        write(roster_tsv, people_list)
        npz_path = pack_npz(tmp / "ia_nweu_main.npz", people_list, raw_dict, snp_sha)
        p = load_panel(roster_tsv, npz_path, snp_path)
        log("Computing 3-fold moments and adaptive cross_fit...")
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
        for a, b in held_pairs:
            if a in offsets and b in offsets:
                ia, ib = offsets[a], offsets[b]
                fit.reason[ia, ib] = fit.reason[ib, ia] = 6

        write(
            OUT / "main_fit.tsv",
            [dict(fit="main", people=len(p.rows), floor=p.floor, sites=len(p.hs), tv=int(p.tv.sum()), **q) for q in fit.quality],
        )

        log("Running regional_fit across all scorable pairs...")
        data, _ = regional_fit(p, sums, fit, compiler(tmp))
        log(f"regional_fit complete: {len(data['i'])} scored pairs")

        z_all = data["z"][0]
        z_tv = data["z"][1]
        r_all = data["ratio"][0]
        r_tv = data["ratio"][1]
        is_trig_arr = (r_all <= 0.95) & (z_all >= 4.43) & (z_tv >= 2.0)
        is_relax_arr = (z_all >= 3.5) & (z_tv >= 2.0)

        ctrl_idx_set = set()
        for (a, b) in rel_map:
            if a in offsets and b in offsets:
                ia, ib = sorted((offsets[a], offsets[b]))
                ctrl_idx_set.add((ia, ib))

        cand_k = np.flatnonzero(is_trig_arr | is_relax_arr)
        log(f"Vectorized scan: total_triggers={int(is_trig_arr.sum())}, relaxed(z>=3.5,ztv>=2.0)={len(cand_k)}")

        N = len(p.rows)
        pair_code = data["i"].astype(np.int64) * N + data["j"].astype(np.int64)
        ctrl_codes = np.array([ia * N + ib for (ia, ib) in ctrl_idx_set], dtype=np.int64)
        ctrl_mask = np.isin(pair_code, ctrl_codes)
        ctrl_k_map = {}
        for k in np.flatnonzero(ctrl_mask):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[ia]["master_id"], p.rows[ib]["master_id"]))
            ctrl_k_map[(a, b)] = int(k)

        # 1. Control recovery audit across ALL archive controls
        ctrl_summary = defaultdict(lambda: [0, 0, 0])
        for (a, b), deg in sorted(rel_map.items()):
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            is_xs = dist is not None and dist >= 10.0
            is_xp = pa["publication"] != pb["publication"]
            cat = "cross_site" if is_xs else "within_site"
            ctrl_summary["all"][0] += 1
            ctrl_summary[cat][0] += 1
            if is_xp:
                ctrl_summary["cross_pub"][0] += 1
            k = ctrl_k_map.get((a, b))
            if k is not None:
                ctrl_summary["all"][1] += 1
                ctrl_summary[cat][1] += 1
                if is_xp:
                    ctrl_summary["cross_pub"][1] += 1
                tr = int(is_trig_arr[k])
                ctrl_summary["all"][2] += tr
                ctrl_summary[cat][2] += tr
                if is_xp:
                    ctrl_summary["cross_pub"][2] += tr

        write(
            OUT / "control_recovery.tsv",
            [dict(category=cat, total=v[0], scored=v[1], triggered=v[2]) for cat, v in sorted(ctrl_summary.items())],
        )
        log("Control recovery:", {k: tuple(v) for k, v in sorted(ctrl_summary.items())})

        # 2. Classify ALL triggers and relaxed cross-site / cross-pub leads
        unannot_trigs = []
        xsite_unannot_relax = []
        xpub_unannot_relax = []
        for k in cand_k:
            k = int(k)
            ia, ib = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[ia]["master_id"], p.rows[ib]["master_id"]))
            if (a, b) in rel_map or (a, b) in held_pairs:
                continue
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            is_xs = dist is not None and dist >= 10.0
            is_xp = pa["publication"] != pb["publication"]
            tr = int(is_trig_arr[k])
            zv, ztv = float(z_all[k]), float(z_tv[k])
            rv, rtv = float(r_all[k]), float(r_tv[k])
            rec = dict(
                k=k, a=a, b=b,
                group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(is_xp), km=dist if dist is not None else "NA",
                geography="cross_site" if is_xs else ("within_site" if dist is not None else "unknown"),
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                sex_a=pa["sex"], sex_b=pb["sex"],
                y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                overlap=int(fit.overlap[0, ia, ib]), tv=int(fit.overlap[1, ia, ib]),
                ratio=round(rv, 6), ratio_tv=round(rtv, 6), z=round(zv, 4), z_tv=round(ztv, 4),
                trigger=tr,
            )
            if tr == 1:
                unannot_trigs.append(rec)
            elif is_xs and zv >= 3.5 and ztv >= 2.0:
                xsite_unannot_relax.append(rec)
            elif is_xp and not is_xs and zv >= 3.8 and ztv >= 2.0:
                xpub_unannot_relax.append(rec)

        unannot_trigs.sort(key=lambda r: (r["geography"] != "cross_site", -r["cross_pub"], -r["z"]))
        xsite_unannot_relax.sort(key=lambda r: (-r["cross_pub"], -r["z"]))
        xpub_unannot_relax.sort(key=lambda r: -r["z"])

        write(
            OUT / "all_unannotated_triggers.tsv",
            [{k_: v_ for k_, v_ in r.items() if k_ != "k"} for r in unannot_trigs],
            ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b",
             "pub_a", "pub_b", "cross_pub", "km", "geography", "date_a", "date_b", "date_gap_yr",
             "sex_a", "sex_b", "y_a", "y_b", "mt_a", "mt_b", "overlap", "tv", "ratio", "ratio_tv", "z", "z_tv", "trigger"],
        )
        n_u_xs = sum(1 for r in unannot_trigs if r["geography"] == "cross_site")
        n_u_xp = sum(1 for r in unannot_trigs if r["cross_pub"] == 1)
        log(f"Unannotated triggers: total={len(unannot_trigs)} (cross_site={n_u_xs}, cross_pub={n_u_xp}) | relaxed xsite(z>=3.5)={len(xsite_unannot_relax)}, xpub_within(z>=3.8)={len(xpub_unannot_relax)}")

        # 3. Full-trigger + all-controls + relaxed cross-site/cross-pub 20-seed stability
        sel_k_set = set(int(k) for k in np.flatnonzero(is_trig_arr))
        for k in ctrl_k_map.values():
            sel_k_set.add(k)
        for r in xsite_unannot_relax[:150]:
            sel_k_set.add(r["k"])
        for r in xpub_unannot_relax[:50]:
            sel_k_set.add(r["k"])

        selected = sorted(sel_k_set)
        log(f"Running 20-seed stability (fwd & rev) on {len(selected)} pairs (all triggers + controls + relaxed xsite/xpub)...")
        first_batch = execute("ia_main_fwd", p, fit, data, selected, PILOT_FILE, args.workers, reverse=False)
        replay_batch = execute("ia_main_rev", p, fit, data, selected, PILOT_FILE, args.workers, reverse=True)

        def as_int_or_na(v):
            return "NA" if str(v) in ("NA", "", "-") else int(v)

        lead_rows, win_rows = [], []
        for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, first_batch, replay_batch, strict=True):
            check_schedule(rf, rr)
            i, j = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[i]["master_id"], p.rows[j]["master_id"]))
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            dgap = date_gap(pa, pb)
            z_val, zt_val = float(z_all[k]), float(z_tv[k])
            r_val, rt_val = float(r_all[k]), float(r_tv[k])
            pv_f = as_int_or_na(rf["priority_votes"])
            pv_r = as_int_or_na(rr["priority_votes"])
            geo = "cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown")
            lead_rows.append(dict(
                a=a, b=b, group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=dist if dist is not None else "NA", geography=geo,
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=dgap,
                sex_a=pa["sex"], sex_b=pb["sex"],
                y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                recorded=rel_map.get((a, b), "-"),
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio=round(r_val, 6), ratio_tv=round(rt_val, 6),
                z=round(z_val, 4), z_tv=round(zt_val, 4),
                trigger=int(rf["trigger"]), original=rf["original"], joint=int(rf["joint"]),
                baseline=rf["baseline"],
                priority_votes_fwd=pv_f, priority_window_fwd=rf["priority_window"],
                density_votes_fwd=as_int_or_na(rf["density_votes"]),
                priority_votes_rev=pv_r, priority_window_rev=rr["priority_window"],
                evidence=rf["evidence"],
            ))
            pwin = rf["priority_window"]
            if pwin not in ("-", "NA", "") and isinstance(pv_f, int) and pv_f >= 11:
                wrec = window_audit(p, fit, data, k, pwin)
                wrec["geography"] = geo
                wrec["cross_pub"] = int(pa["publication"] != pb["publication"])
                wrec["recorded"] = rel_map.get((a, b), "-")
                wrec["priority_votes_fwd"] = pv_f
                wrec["priority_votes_rev"] = pv_r
                win_rows.append(wrec)

        lead_rows.sort(key=lambda r: (
            r["recorded"] != "-",
            r["geography"] != "cross_site",
            -r["cross_pub"],
            -(1 if r["trigger"] == 1 else 0),
            -r["z"],
        ))
        write(OUT / "main_leads.tsv", lead_rows)
        if win_rows:
            write(OUT / "main_windows.tsv", win_rows)
        else:
            write(
                OUT / "main_windows.tsv", [],
                ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
                 "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
                 "geography", "cross_pub", "recorded", "priority_votes_fwd", "priority_votes_rev"],
            )

        # 4. Deep 4-way pHMM, Genetic Kinship, 22-chr LOCO, 6-class sub audit & pedigree-amplified trios
        sys.path.insert(0, str(args.builder.resolve()))
        from genetic_kinship import fit_trio, fit_unordered_trio
        from genetic_network.pedigrees.families import families as trio_families

        fams = trio_families()
        sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}
        dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)

        refs = sorted(
            [m for m in sc if pdict[m]["group"] == "focal" and pdict[m]["family_labels"].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)")],
            key=lambda m: (-int(pdict[m]["markers"]), m),
        )[:100]
        ones = sum((sc[m] == 1).astype(np.int16) for m in refs)
        zeros = sum((sc[m] == 0).astype(np.int16) for m in refs)
        lib = pm.engine(tmp)
        g = pm.grid(smap)

        # Prioritize all unannotated cross-site + all unannotated cross-pub leads, plus top unannotated within-site triggers
        deep_cands = [
            r for r in lead_rows
            if r["recorded"] == "-" and (r["geography"] == "cross_site" or r["cross_pub"] == 1 or r["trigger"] == 1)
        ]
        deep_cands.sort(key=lambda r: (
            -(1 if (r["geography"] == "cross_site" and r["trigger"] == 1) else 0),
            -(1 if (r["cross_pub"] == 1 and r["trigger"] == 1) else 0),
            -(1 if r["geography"] == "cross_site" else 0),
            -(1 if r["cross_pub"] == 1 else 0),
            -r["z"],
        ))
        deep_cands = deep_cands[:100]
        log(f"Running deep 4-way pHMM, GK, LOCO & 6-class sub audit on {len(deep_cands)} prioritized unannotated leads...")

        dist_rows, dist_loco_rows, dist_sub_rows, validated_discoveries = [], [], [], []
        for r in deep_cands:
            a, b = r["a"], r["b"]
            if a not in sc or b not in sc:
                continue
            ia, ib = sorted((offsets[a], offsets[b]))
            fwd_tr = ungated_stage2_phmm(p, fit, ia, ib, reverse=False)
            rev_tr = ungated_stage2_phmm(p, fit, ia, ib, reverse=True)
            tracks = [
                [t for t in fwd_tr if t["mode"] == "all"],
                [t for t in fwd_tr if t["mode"] == "tv"],
                [t for t in rev_tr if t["mode"] == "all"],
                [t for t in rev_tr if t["mode"] == "tv"],
            ]
            common = intersect_intervals(tracks)
            longest_common = common[0][3] if common else 0.0
            total_common = round(sum(x[3] for x in common), 2)
            common_str = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
            _, sa10 = pm.infer(lib, g, obs_a.score, 10)
            _, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            loco_all_same, loco_tv_same = "NA", "NA"
            is_strong = (longest_common >= 12.0) or (lra >= 25.0 and lrt >= 12.0) or (r["trigger"] == 1 and r["geography"] == "cross_site")
            if is_strong:
                if longest_common >= 12.0 or (lra >= 25.0 and lrt >= 12.0):
                    validated_discoveries.append((a, b, r, longest_common, total_common, lra, lrt))
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros, exclude=(omit,))
                    boa = max(r_o["all"][1], key=r_o["all"][1].get)
                    bot = max(r_o["tv"][1], key=r_o["tv"][1].get)
                    la_cnt += int(boa == ba); lt_cnt += int(bot == bt)
                    for mk, bm, scs in (("all", boa, r_o["all"][1]), ("tv", bot, r_o["tv"][1])):
                        dist_loco_rows.append(dict(
                            a=a, b=b, omitted_chr=omit, markers=mk, best_model=bm,
                            lr_best=round(scs[bm], 4), lr_onlyAB_3=round(scs["onlyAB_3"], 4), lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                        ))
                loco_all_same, loco_tv_same = la_cnt, lt_cnt
                dist_sub_rows.extend(substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, np.ones(len(smap.chrom), bool), "genome"))
                if common:
                    cmask = np.zeros(len(smap.chrom), bool)
                    for c, s_cm, e_cm, _ in common:
                        cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                    dist_sub_rows.extend(substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, cmask, "common_4way"))

            pa, pb = pdict[a], pdict[b]
            dist_rows.append(dict(
                a=a, b=b, geography=r["geography"], cross_pub=r["cross_pub"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                km=r["km"], date_a=pa["date"], date_b=pb["date"], date_gap_yr=r["date_gap_yr"],
                trigger=r["trigger"], joint=r["joint"],
                priority_votes_fwd=r["priority_votes_fwd"], priority_votes_rev=r["priority_votes_rev"],
                overlap=r["overlap"], ratio=r["ratio"], ratio_tv=r["ratio_tv"], z=r["z"], z_tv=r["z_tv"],
                common_4way_longest_cm=longest_common, common_4way_total_cm=total_common,
                common_4way_intervals=common_str,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 4), gk_tv_best=bt, gk_tv_llr=round(lrt, 4),
                loco_all_same=loco_all_same, loco_tv_same=loco_tv_same,
                y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                fam_a=pa["family_labels"], fam_b=pb["family_labels"],
            ))

        dist_rows.sort(key=lambda r: (r["geography"] != "cross_site", -r["common_4way_total_cm"], -r["gk_tv_llr"]))
        write(OUT / "distant_leads.tsv", dist_rows)
        write(OUT / "distant_loco.tsv", dist_loco_rows, ["a", "b", "omitted_chr", "markers", "best_model", "lr_best", "lr_onlyAB_3", "lr_onlyAB_4"])
        write(OUT / "distant_substitutions.tsv", dist_sub_rows, ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"])

        # 5. Pedigree-amplified trios (pull in local archive or triggered relatives of A or B!)
        local_rel_adj = defaultdict(list)
        for (x, y), deg in rel_map.items():
            if x in sc and y in sc and pdict[x]["site"] == pdict[y]["site"]:
                prio = 0 if deg.startswith("1.") else (1 if deg.startswith("2.0") else 2)
                local_rel_adj[x].append((prio, -int(pdict[y]["markers"]), y, deg))
                local_rel_adj[y].append((prio, -int(pdict[x]["markers"]), x, deg))
        for r in lead_rows:
            if r["trigger"] == 1 and r["geography"] == "within_site" and r["a"] in sc and r["b"] in sc:
                x, y = r["a"], r["b"]
                if (x, y) not in rel_map:
                    local_rel_adj[x].append((3, -int(pdict[y]["markers"]), y, "screen_trig"))
                    local_rel_adj[y].append((3, -int(pdict[x]["markers"]), x, "screen_trig"))
        for k_node in local_rel_adj:
            local_rel_adj[k_node].sort()

        trio_rows = []
        triples_done = set()
        validated_discoveries.sort(key=lambda x: (x[2]["geography"] != "cross_site", -x[4], -x[6]))
        for a, b, r_info, longest_c, total_c, lra, lrt in validated_discoveries[:30]:
            anchors = []
            for side, node, other in (("A", a, b), ("B", b, a)):
                for _, _, rel_u, deg in local_rel_adj.get(node, [])[:2]:
                    if rel_u != other:
                        anchors.append((side, node, rel_u, deg))
            for side, host, rel_u, deg in anchors:
                tk = tuple(sorted((a, b, rel_u)))
                if tk in triples_done:
                    continue
                triples_done.add(tk)
                x1, x2, x3 = tk
                tdat = dict(
                    chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                    ones=ones, zeros=zeros,
                    calls=np.column_stack([sc[x1], sc[x2], sc[x3]]),
                    tv=smap.tv,
                )
                fitted, _ = fit_unordered_trio(tdat, [x1, x2, x3])
                for mode in ("all", "tv"):
                    grp = [s for s in fitted if s["markers"] == mode and s["log_ratio"] != "NA"]
                    if not grp:
                        continue
                    peak = max(s["log_ratio"] for s in grp)
                    close = sorted([s for s in grp if peak - s["log_ratio"] <= 2.0], key=lambda s: -s["log_ratio"])
                    best = [s for s in grp if s["best"]]
                    centres_w2 = sorted({s["b"] if s["centered"] else "none" for s in close})
                    one_pair = [s for s in grp if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                    best_one = max(one_pair, key=lambda s: s["log_ratio"])
                    trio_rows.append(dict(
                        lead_pair=f"{a}x{b}", lead_geo=r_info["geography"], lead_km=r_info["km"],
                        anchor_host=host, anchor_rel=rel_u, anchor_deg=deg,
                        members=f"{x1},{x2},{x3}",
                        sites=";".join(sorted({pdict[u]["site"] for u in (x1, x2, x3)})),
                        markers=mode, sites_n=grp[0]["sites"], refs=len(refs),
                        peak_ll=round(peak, 4),
                        top_templates=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in best),
                        n_within_2ll=len(close),
                        centres_within_2ll=",".join(centres_w2),
                        within_2ll_models=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in close[:8]),
                        gain_over_single_pair=round(peak - best_one["log_ratio"], 4),
                    ))
        write(
            OUT / "trios.tsv", trio_rows,
            ["lead_pair", "lead_geo", "lead_km", "anchor_host", "anchor_rel", "anchor_deg",
             "members", "sites", "markers", "sites_n", "refs", "peak_ll", "top_templates",
             "n_within_2ll", "centres_within_2ll", "within_2ll_models", "gain_over_single_pair"],
        )

        # 6. NW/Central European multi-chromosome tract export for all validated >=25 km cross-site discoveries
        eur_refs = sorted(
            [m for m in sc if pdict[m]["country"] in ("United Kingdom", "France", "Denmark", "Germany", "Czechia", "Hungary", "Netherlands")
             and pdict[m]["family_labels"].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)")],
            key=lambda m: (-int(pdict[m]["markers"]), m),
        )[:80]
        e_ones = sum((sc[m] == 1).astype(np.int16) for m in eur_refs)
        e_zeros = sum((sc[m] == 0).astype(np.int16) for m in eur_refs)
        e_af = e_ones / np.maximum(e_ones + e_zeros, 1)
        e_het = 2.0 * e_af * (1.0 - e_af)
        tract_rows = []
        for a, b, r_info, longest_c, total_c, lra, lrt in validated_discoveries:
            if r_info["km"] == "NA" or float(r_info["km"]) < 25.0:
                continue
            m_all = (sc[a] != 2) & (sc[b] != 2) & ((e_ones + e_zeros) >= 20)
            m_tv = m_all & smap.tv
            for mode, tvf, cpen in (("all_c10", False, 10), ("tv_c6", True, 6)):
                obs = pm.observation(lib, smap, g, (e_ones, e_zeros), sc[a], sc[b], tv=tvf, gap=0.02)
                path, st = pm.infer(lib, g, obs.score, cpen)
                for seg in pm.segments(g, path):
                    chrom, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                    if e_cm - s_cm < 10.0:
                        continue
                    sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                    if not sm.any():
                        continue
                    st_m = sm & m_tv
                    tv_n = int(st_m.sum())
                    tv_mis = int((sc[a][st_m] != sc[b][st_m]).sum())
                    tv_exp = float(e_het[st_m].sum())
                    r00 = int(((sc[a][st_m] == 0) & (sc[b][st_m] == 0)).sum()) - float(((1.0 - e_af[st_m]) ** 2).sum())
                    r11 = int(((sc[a][st_m] == 1) & (sc[b][st_m] == 1)).sum()) - float((e_af[st_m] ** 2).sum())
                    tract_rows.append(dict(
                        a=a, b=b, km=r_info["km"], cross_pub=r_info["cross_pub"],
                        site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                        mode=mode, total12_cm=st["total12"], n12=st["n12"],
                        chrom=chrom, start_cm=round(s_cm, 2), end_cm=round(e_cm, 2), length_cm=round(e_cm - s_cm, 2),
                        start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
                        tv_sites=tv_n, tv_mis=tv_mis, tv_exp=round(tv_exp, 2),
                        tv_ratio=round(tv_mis / tv_exp, 4) if tv_exp > 0 else "NA",
                        d00=round(r00, 2), d11=round(r11, 2), both_alleles=int(r00 > 0 and r11 > 0),
                    ))
        write(
            OUT / "headline_tracts.tsv", tract_rows,
            ["a", "b", "km", "cross_pub", "site_a", "site_b", "mode", "total12_cm", "n12",
             "chrom", "start_cm", "end_cm", "length_cm", "start_bp", "end_bp",
             "tv_sites", "tv_mis", "tv_exp", "tv_ratio", "d00", "d11", "both_alleles"],
        )

        # 7. Export standalone portable panel + evidence for focal burials
        export_panel(focal_dict, lead_rows, win_rows, held_pairs, rel_map, args.builder, OUT)

        # Write compact study summary
        focal_trigs = [r for r in lead_rows if r["a"] in focal_dict and r["b"] in focal_dict and r["trigger"] == 1]
        focal_repro = [r for r in focal_trigs if r["joint"] == 1 and reproducible(r)]
        write(OUT / "summary.tsv", [dict(
            people=len(p.rows),
            focal_people=len(focal_dict),
            scored_pairs=len(data["i"]),
            identity_holds=len(held_pairs),
            total_triggers=int(is_trig_arr.sum()),
            focal_triggers=len(focal_trigs),
            focal_reproducible=len(focal_repro),
            controls_total=ctrl_summary["all"][0],
            controls_scored=ctrl_summary["all"][1],
            controls_triggered=ctrl_summary["all"][2],
            xsite_controls_total=ctrl_summary["cross_site"][0],
            xsite_controls_triggered=ctrl_summary["cross_site"][2],
            xpub_controls_total=ctrl_summary["cross_pub"][0],
            xpub_controls_triggered=ctrl_summary["cross_pub"][2],
            unannot_triggers_total=len(unannot_trigs),
            unannot_triggers_xsite=n_u_xs,
            unannot_triggers_xpub=n_u_xp,
            deep_audited_leads=len(dist_rows),
            validated_4way_or_gk=len(validated_discoveries),
            pedigree_trio_rows=len(trio_rows),
        )])
        log(f"Study 42 complete in {monotonic()-t0:.1f}s: focal_repro={len(focal_repro)}, validated_discoveries={len(validated_discoveries)}, trio_rows={len(trio_rows)}")


if __name__ == "__main__":
    main()
