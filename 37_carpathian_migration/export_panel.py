#!/usr/bin/env python3
"""Full-trigger 20-seed schedule-replay stability pass & portable panel exporter for Study 37
(37_carpathian_migration — Carpathian Basin, Danube, and Volga-Ural Migration Horizon, 400-1200 CE).

Runs on geekom (~9-10 min):
  1. Re-runs the deterministic 3-fold adaptive screen (moments + cross_fit + regional_fit) across
     all 1,718 Study 37 genomes.
  2. Runs 20-seed forward + reverse schedule-replay stability across ALL adaptive triggers inside
     the 1,611-person exported panel (1,526 focal + 114 steppe_bridge minus 29 individuals carrying
     existing pedigree arms in genetic-networks' jewish panel), plus all previously audited cross-site
     and cross-publication leads.
  3. Overwrites outputs/main_leads.tsv and outputs/main_windows.tsv with complete panel-coverage
     tables (including pair_role = focal vs non_focal), and exports standalone outputs/panel.jsonl
     and outputs/evidence.jsonl verified by genetic-network-discovery's Panel.read().
"""
from __future__ import annotations

import argparse
import json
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
from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
from score import decode_calls, load_autosomal_map, pack_npz, window_audit

DISCOVERY_PIN = "genetic-network-discovery/0.8.0"
SEX_MAP = {"M": "M", "F": "F", "U": "?", "?": "?"}

# 29 individuals carrying pedigree arms in genetic-networks' jewish panel stay owned by jewish
JEWISH_ARM_GIDS = frozenset({
    "ASZK-1.SG", "CSK025.AG", "KFJ033.AG", "KFJ036.AG", "KFJ043.AG", "KUP026.AG",
    "LEO020.AG", "LEO039.AG", "LEO067.AG", "LEO087.AG", "LEO098.AG", "LEO104.AG",
    "LEO139.AG", "LEO153.AG", "MGS039.AG", "MGS110.AG", "MGS115.AG", "MGS248.AG",
    "MGS292.AG", "MGS307.AG", "MGS315.AG", "MGS316.AG", "OBT-3.SG", "OBT-56.SG",
    "PTL013.AG", "TGB023.AG", "TGH015.AG", "TGH016.AG", "TGH058.AG",
})

# Exact review strings for the 88 arm-free shared jewish profiles so union identity checks match
SHARED_JEWISH_REVIEW = {
    "A1806": "mt_unknown", "A1810": "mt_unknown", "A181015": "mt_unknown",
    "A181024": "mt_unknown", "A181025": "mt_unknown", "A181029": "mt_unknown",
    "A1812": "mt_unknown", "A1814": "mt_unknown", "A1824": "mt_unknown",
    "ADN001": "mt_unknown", "AHPS206W": "mt_unknown,damage_unknown",
    "ALT-369": "mt_unknown,warning", "ALT-442": "mt_unknown,warning",
    "ALT-596": "mt_unknown", "ARK-38": "mt_unknown", "CSK009": "mt_unknown",
    "CSPF-182": "mt_unknown,warning", "HNJ003": "mt_unknown", "HNJ015": "mt_unknown",
    "I12991": "none", "I16744": "none", "I16751": "none", "I18743": "none",
    "I19104": "none", "I19110": "none",
    "I19265": "mt_unknown,X_unknown,damage_unknown",
    "I19266": "mt_unknown,X_unknown,damage_unknown",
    "I32376": "none", "IND009": "mt_unknown",
    "KBS14": "mt_unknown,damage_unknown", "KD-16": "mt_unknown,warning",
    "KD-29": "mt_unknown", "KFJ004": "mt_unknown", "KFP-7": "mt_unknown,warning",
    "KK1-252": "mt_unknown,warning", "KK2-429": "mt_unknown",
    "KUP011": "mt_unknown,X_unknown", "KUP016": "none", "LEO054": "mt_unknown",
    "MGS001": "mt_unknown", "MGS030": "mt_unknown,X_unknown", "MGS055": "mt_unknown",
    "MGS142": "mt_unknown,X_unknown", "MGS143": "mt_unknown,X_unknown",
    "MGS150": "mt_unknown", "MGS151": "mt_unknown,X_unknown", "MGS174": "mt_unknown",
    "MGS206": "mt_unknown,X_unknown", "MGS215": "mt_unknown",
    "MGS263": "mt_unknown,X_unknown", "MGS286": "mt_unknown,X_unknown",
    "MGS305": "mt_unknown", "MGS407": "mt_unknown,X_unknown",
    "MM-61": "mt_unknown,warning", "MT-74": "mt_unknown,warning",
    "R10665": "mt_unknown,damage_unknown", "RKC017": "none", "RKC029": "none",
    "RKF017": "mt_unknown", "RKF038": "mt_unknown,X_unknown",
    "RKF054": "mt_unknown,X_unknown", "RKF055": "mt_unknown",
    "RKF062": "mt_unknown,X_unknown", "RKF074": "mt_unknown,X_unknown",
    "RKF116": "mt_unknown", "RKF117": "X_unknown",
    "RKF124": "mt_unknown,X_unknown", "RKF134": "mt_unknown",
    "RKF189": "mt_unknown", "RKF222": "none", "RKF226": "mt_unknown,X_unknown",
    "RKF247": "mt_unknown,X_unknown", "RKO005": "mt_unknown,X_unknown",
    "RKO014": "mt_unknown", "RKO018": "mt_unknown,X_unknown",
    "SSD-35": "mt_unknown", "SZ15": "mt_unknown", "SZ2": "mt_unknown",
    "SZ23": "mt_unknown", "SZ43": "mt_unknown", "SZF-181": "mt_unknown",
    "SZF-371": "mt_unknown", "SZK-180": "mt_unknown,warning",
    "SZKT-311": "mt_unknown,warning", "SZRV-147": "mt_unknown,warning",
    "SZRV-67": "mt_unknown", "TGH068": "mt_unknown,damage_unknown",
    "TMH-509": "mt_unknown,warning",
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def is_panel_member(r: dict) -> bool:
    return r["group"] in ("focal", "steppe_bridge") and r["genetic_id"] not in JEWISH_ARM_GIDS


def export_panel_files(panel_dict, main_leads, main_wins, held_pairs, rel_map, builder: Path, out_dir: Path) -> None:
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in main_wins if r["pair_role"] == "focal"}
    held_panel = {tuple(sorted((a, b))) for (a, b) in held_pairs if a in panel_dict and b in panel_dict}
    held_people = {u for pair in held_panel for u in pair}

    rows = [dict(
        kind="panel", schema=1,
        name="Carpathian Basin, Danube, and Volga-Ural Migration Horizon",
        min_cm="4", build="GRCh37", toolkit=DISCOVERY_PIN,
        inputs=digest(out_dir / "inputs.tsv"),
        measurements=digest(out_dir / "main_leads.tsv"),
        protocol="study37-carpathian-migration-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(panel_dict.items()):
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
        if r["pair_role"] != "focal":
            continue
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in held_panel or pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
        if (
            int(r["trigger"]) == 1 and int(r["joint"]) == 1 and reproducible(r)
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) == 0
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=panel_dict[r["a"]]["genetic_id"],
                b=panel_dict[r["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{r['a']}/{r['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(panel_dict), "Study 37 Panel.read check")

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
        for _m, p in sorted(panel_dict.items())
    ]
    lead_by_gids = {
        tuple(sorted((panel_dict[r["a"]]["genetic_id"], panel_dict[r["b"]]["genetic_id"]))): r
        for r in main_leads if r["pair_role"] == "focal"
    }
    seen_arms = set()
    for lk in links:
        pk_g = tuple(sorted((lk["a"], lk["b"])))
        lr = lead_by_gids[pk_g]
        seen_arms.add(pk_g)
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
            source=("AADR v66.p1 " + lr["recorded"]) if lr["recorded"] != "-" else "Study 37 Carpathian migration adaptive + 20-seed stability",
        ))
    for (a, b), deg in sorted(rel_map.items()):
        if a not in panel_dict or b not in panel_dict:
            continue
        ga, gb = panel_dict[a]["genetic_id"], panel_dict[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
        lr = lead_by_gids.get(pk_g)
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="hold" if tuple(sorted((a, b))) in held_panel else "recorded",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
            source="Identity hold on 22-autosome duplicate check" if tuple(sorted((a, b))) in held_panel else ("AADR v66.p1 " + deg),
        ))
    for a, b in sorted(held_panel):
        ga, gb = panel_dict[a]["genetic_id"], panel_dict[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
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

    # Add Stage 3 diploid-validated non-triggering cross-site leads (e.g. CGG_2_018927 x MGS231, HMSZ-231 x SP-2)
    s3_path = out_dir / "stage3_validation_summary.tsv"
    if s3_path.exists():
        for sr in read(s3_path):
            if float(sr["ancibd_sum_ge12_cm"]) < 20.0:
                continue
            a, b = [x.strip() for x in sr["pair"].split(" x ")]
            if a not in panel_dict or b not in panel_dict:
                continue
            ga, gb = panel_dict[a]["genetic_id"], panel_dict[b]["genetic_id"]
            pk_g = tuple(sorted((ga, gb)))
            if pk_g in seen_arms:
                continue
            seen_arms.add(pk_g)
            lr = lead_by_gids.get(pk_g)
            ev_rows.append(dict(
                kind="arm",
                release=panel.digest,
                a=ga,
                b=gb,
                evidence="lead",
                parent="unknown",
                copy="unknown",
                detection=None,
                markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
                source=f"Study 37 Stage 3 diploid ancIBD ({sr['ancibd_sum_ge8_cm']} cM >=8 cM, {sr['best_degree']})",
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

    # Import helper functions cleanly from local score.py without circular issue
    import importlib.util
    spec = importlib.util.spec_from_file_location("study37_score", HERE / "score.py")
    s37 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s37)

    people_list = read(OUT / "people.tsv")
    pdict = {r["master_id"]: r for r in people_list}
    panel_dict = {r["master_id"]: r for r in people_list if is_panel_member(r)}
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in read(OUT / "relationships.tsv")}
    held_pairs = {tuple(sorted((r["a"], r["b"]))) for r in read(OUT / "identity.tsv") if r["status"] == "hold"}

    if args.export_only:
        main_leads = read(OUT / "main_leads.tsv")
        for r in main_leads:
            for k in ("trigger", "joint", "date_gap_yr", "overlap", "priority_votes_fwd", "priority_votes_rev"):
                if r[k] not in ("NA", "", "-"):
                    r[k] = int(r[k])
        main_wins = read(OUT / "main_windows.tsv")
        export_panel_files(panel_dict, main_leads, main_wins, held_pairs, rel_map, args.builder, OUT)
        return

    require(args.archive is not None, "Need --archive")
    t0 = monotonic()
    s37.verify_inputs(args.archive)
    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)
    n_ind = sum(1 for l in (args.archive / IND).open() if l.strip())
    n_snp = sum(1 for _ in snp_path.open())
    targets = [dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people_list]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    prev_leads_keys = {tuple(sorted((r["a"], r["b"]))) for r in read(OUT / "main_leads.tsv")}

    with TemporaryDirectory(prefix="study37_export_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "carpathian_main.tsv"
        write(roster_tsv, people_list)
        npz_path = pack_npz(tmp / "carpathian_main.npz", people_list, raw_dict, snp_sha)
        p = load_panel(roster_tsv, npz_path, snp_path)
        log("Running 3-fold moments + adaptive cross_fit + regional_fit...")
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
        for a, b in held_pairs:
            if a in offsets and b in offsets:
                ia, ib = offsets[a], offsets[b]
                fit.reason[ia, ib] = fit.reason[ib, ia] = 6
        data, _ = regional_fit(p, sums, fit, compiler(tmp))

        z_all, z_tv = data["z"][0], data["z"][1]
        r_all, r_tv = data["ratio"][0], data["ratio"][1]
        is_trig = (r_all <= 0.95) & (z_all >= 4.43) & (z_tv >= 2.0)

        # Select ALL triggers + all previously audited leads (ensuring strict superset!)
        sel_k = set(int(k) for k in np.flatnonzero(is_trig))
        N = len(p.rows)
        pair_code = data["i"].astype(np.int64) * N + data["j"].astype(np.int64)
        prev_codes = np.array([
            min(offsets[a], offsets[b]) * N + max(offsets[a], offsets[b])
            for (a, b) in prev_leads_keys if a in offsets and b in offsets
        ], dtype=np.int64)
        for k in np.flatnonzero(np.isin(pair_code, prev_codes)):
            sel_k.add(int(k))

        selected = sorted(sel_k)
        log(f"Running full 20-seed fwd+rev schedule replay on {len(selected)} pairs (all triggers + audited leads)...")
        first_batch = execute("carp_full_fwd", p, fit, data, selected, PILOT_FILE, args.workers, reverse=False)
        replay_batch = execute("carp_full_rev", p, fit, data, selected, PILOT_FILE, args.workers, reverse=True)

        def as_int_or_na(v):
            return "NA" if str(v) in ("NA", "", "-") else int(v)

        lead_rows, win_rows = [], []
        for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, first_batch, replay_batch, strict=True):
            check_schedule(rf, rr)
            i, j = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[i]["master_id"], p.rows[j]["master_id"]))
            pa, pb = pdict[a], pdict[b]
            dist = s37.km_dist(pa, pb)
            dgap = s37.date_gap(pa, pb)
            pv_f = as_int_or_na(rf["priority_votes"])
            pv_r = as_int_or_na(rr["priority_votes"])
            geo = "cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown")
            role = "focal" if (a in panel_dict and b in panel_dict) else "non_focal"
            lead_rows.append(dict(
                a=a, b=b, pair_role=role,
                group_a=pa["group"], group_b=pb["group"],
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
                ratio=round(float(r_all[k]), 6), ratio_tv=round(float(r_tv[k]), 6),
                z=round(float(z_all[k]), 4), z_tv=round(float(z_tv[k]), 4),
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
                wrec["pair_role"] = role
                wrec["geography"] = geo
                wrec["cross_pub"] = int(pa["publication"] != pb["publication"])
                wrec["recorded"] = rel_map.get((a, b), "-")
                wrec["priority_votes_fwd"] = pv_f
                wrec["priority_votes_rev"] = pv_r
                win_rows.append(wrec)

        lead_rows.sort(key=lambda r: (
            r["pair_role"] != "focal",
            r["recorded"] != "-",
            r["geography"] != "cross_site",
            -r["cross_pub"],
            -(1 if r["trigger"] == 1 else 0),
            -r["z"],
        ))
        write(OUT / "main_leads.tsv", lead_rows)
        write(OUT / "main_windows.tsv", win_rows)
        export_panel_files(panel_dict, lead_rows, win_rows, held_pairs, rel_map, args.builder, OUT)

    log(f"Full Carpathian panel export complete in {monotonic()-t0:.1f}s")


if __name__ == "__main__":
    main()
