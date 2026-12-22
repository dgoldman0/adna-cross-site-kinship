#!/usr/bin/env python3
"""
Compute-host scorer for Substudy 28C (Full KumarFuScience2022 Xinjiang Cohort, n=153, 38 sites).
Runs strictly on public AADR v66.p1 files using the full two-repository toolkit:
  1. 22-autosome identity/duplicate audit across all 11,628 pairs.
  2. 03_adaptive_kinship cross-fitted adaptive screen, regional fit, forward & reverse
     20-seed marker-priority stability, and window-level ref/alt balance across 3 fits:
       - main (all 153 Xinjiang)
       - ia_hist (Iron Age + Historical, n=127)
       - bronze_age (Bronze Age, n=26)
  3. Geodesic distance (km) & calendar overlap audit separating within-site vs cross-site leads.
  4. Single-allele IBD spans (pedigree_model.py all, ts, tv) for every triggered pair.
  5. genetic-network-discovery genetic_kinship.fit_trio (70 models) on every connected
     family cluster of >=3 individuals.
  6. Validated standalone portable panel export (outputs/panel.jsonl & evidence.jsonl).
"""
import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(STUDY),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import ANNO, DISCOVERY_PIN, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import REASONS, apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from stability import RUN_FIELDS, execute
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz, window_audit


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


def verify_inputs(archive):
    for r in read(OUT / "inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            p = archive / r["input_id"]
            require(p.stat().st_size == int(r["size_bytes"]), "Size mismatch " + r["input_id"])
            require(digest(p) == r["sha256"], "SHA-256 mismatch " + r["input_id"])
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")


def identity_audit(pdict, dosage, smap):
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
        ratios.append(rate / center)

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan)
    high = np.full(len(ii), np.nan)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
    hold = (observed < 22) | (high <= 0.65)

    rows = []
    held_pairs = set()
    for idx_p, (a_i, b_i) in enumerate(zip(ii, jj)):
        a, b = keys[a_i], keys[b_i]
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        if flag or (np.isfinite(high[idx_p]) and high[idx_p] <= 0.78):
            rows.append(dict(
                a=a, b=b,
                site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                sex_a=pdict[a]["sex"], sex_b=pdict[b]["sex"],
                mt_a=pdict[a]["mt"], mt_b=pdict[b]["mt"],
                y_a=pdict[a]["y"], y_b=pdict[b]["y"],
                autosomes=int(observed[idx_p]),
                minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
                maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
                status="hold" if flag else "close_usable",
            ))
    write(
        OUT / "identity.tsv",
        rows,
        ["a", "b", "site_a", "site_b", "sex_a", "sex_b", "mt_a", "mt_b", "y_a", "y_b",
         "autosomes", "minimum", "maximum", "status"],
    )
    write(OUT / "identity_centers.tsv", centers)
    return held_pairs


def run_fit(fit_name, sub_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, workers):
    roster_tsv = tmp / f"xj_{fit_name}.tsv"
    write(roster_tsv, sub_list)
    npz_path = pack_npz(tmp / f"xj_{fit_name}.npz", sub_list, raw_dict, snp_sha)
    p = load_panel(roster_tsv, npz_path, snp_path)
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, p.rows)

    offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
    for a, b in held_pairs:
        if a in offsets and b in offsets:
            ia, ib = offsets[a], offsets[b]
            fit.reason[ia, ib] = fit.reason[ib, ia] = 6

    write(
        OUT / f"{fit_name}_fit.tsv",
        [dict(fit=fit_name, people=len(p.rows), floor=p.floor, sites=len(p.hs), tv=int(p.tv.sum()), **q) for q in fit.quality],
    )

    data, _ = regional_fit(p, sums, fit, compiler(tmp))
    lookup = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))}

    # Select: ALL adaptive triggers, ALL documented AADR controls, AND any cross-site (>=10 km) with z>=3.5 & z_tv>=2.0
    selected = []
    for (i, j), k in lookup.items():
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        pk = tuple(sorted((ma, mb)))
        dist = km_dist(pdict[ma], pdict[mb])
        is_trig = (data["ratio"][0, k] <= 0.95) and (data["z"][0, k] >= 4.43) and (data["z"][1, k] >= 2.0)
        is_ctrl = pk in rel_map
        is_xsite_cand = (dist is not None and dist >= 10.0) and (data["z"][0, k] >= 3.5) and (data["z"][1, k] >= 2.0)
        if is_trig or is_ctrl or is_xsite_cand:
            selected.append(k)

    batch_fwd = execute(f"xj_{fit_name}_fwd", p, fit, data, selected, PILOT_FILE, workers, reverse=False)
    batch_rev = execute(f"xj_{fit_name}_rev", p, fit, data, selected, PILOT_FILE, workers, reverse=True)

    def as_int_or_na(v):
        return "NA" if str(v) in ("NA", "", "-") else int(v)

    pair_rows = []
    win_rows = []
    for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, batch_fwd, batch_rev, strict=True):
        i, j = int(data["i"][k]), int(data["j"][k])
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        a, b = sorted((ma, mb))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa, pb)
        dgap = date_gap(pa, pb)
        z_val, zt_val = float(data["z"][0, k]), float(data["z"][1, k])
        r_val, rt_val = float(data["ratio"][0, k]), float(data["ratio"][1, k])
        rank_z = int(1 + (data["z"][0] > z_val).sum())
        pv_f = as_int_or_na(rf["priority_votes"])
        pv_r = as_int_or_na(rr["priority_votes"])
        pair_rows.append(dict(
            a=a, b=b,
            site_a=pa["site"], site_b=pb["site"],
            era_a=pa["era"], era_b=pb["era"],
            km=dist if dist is not None else "NA",
            geography="cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown"),
            date_a=pa["date"], date_b=pb["date"],
            date_gap_yr=dgap,
            sex_a=pa["sex"], sex_b=pb["sex"],
            y_a=pa["y"], y_b=pb["y"],
            mt_a=pa["mt"], mt_b=pb["mt"],
            recorded=rel_map.get((a, b), "-"),
            status="scored",
            overlap=int(fit.overlap[0, i, j]),
            tv=int(fit.overlap[1, i, j]),
            ratio=round(r_val, 6),
            ratio_tv=round(rt_val, 6),
            z=round(z_val, 4),
            z_tv=round(zt_val, 4),
            rank_z=rank_z,
            total_scored_pairs=len(data["i"]),
            trigger=int(rf["trigger"]),
            original=rf["original"],
            joint=int(rf["joint"]),
            baseline=rf["baseline"],
            priority_votes_fwd=pv_f,
            priority_window_fwd=rf["priority_window"],
            density_votes_fwd=as_int_or_na(rf["density_votes"]),
            priority_votes_rev=pv_r,
            priority_window_rev=rr["priority_window"],
            evidence=rf["evidence"],
        ))
        pwin = rf["priority_window"]
        if pwin not in ("-", "NA", "") and isinstance(pv_f, int) and pv_f >= 11:
            wrec = window_audit(p, fit, data, k, pwin)
            wrec["geography"] = "cross_site" if (dist is not None and dist >= 10.0) else "within_site"
            wrec["priority_votes_fwd"] = pv_f
            wrec["priority_votes_rev"] = pv_r
            win_rows.append(wrec)

    # Also add any withheld control pair
    sub_masters = {r["master_id"] for r in sub_list}
    seen_p = {(r["a"], r["b"]) for r in pair_rows}
    reasons_ext = REASONS + ("identity_hold",)
    for (a, b), deg in sorted(rel_map.items()):
        if a in sub_masters and b in sub_masters and (a, b) not in seen_p:
            i, j = offsets[a], offsets[b]
            pa, pb = pdict[a], pdict[b]
            pair_rows.append(dict(
                a=a, b=b, site_a=pa["site"], site_b=pb["site"], era_a=pa["era"], era_b=pb["era"],
                km=km_dist(pa, pb), geography="within_site", date_a=pa["date"], date_b=pb["date"],
                date_gap_yr=date_gap(pa, pb), sex_a=pa["sex"], sex_b=pb["sex"], y_a=pa["y"], y_b=pb["y"],
                mt_a=pa["mt"], mt_b=pb["mt"], recorded=deg, status=reasons_ext[int(fit.reason[i, j])],
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio="NA", ratio_tv="NA", z="NA", z_tv="NA", rank_z="NA",
                total_scored_pairs=len(data["i"]), trigger="NA", original="NA", joint="NA", baseline="NA",
                priority_votes_fwd="NA", priority_window_fwd="NA", density_votes_fwd="NA",
                priority_votes_rev="NA", priority_window_rev="NA", evidence="NA",
            ))

    pair_rows.sort(key=lambda r: (
        -(1 if r["trigger"] == 1 else 0),
        -(float(r["z"]) if r["z"] != "NA" else -999.0),
        r["a"], r["b"],
    ))
    write(OUT / f"{fit_name}_leads.tsv", pair_rows)
    if win_rows:
        write(OUT / f"{fit_name}_windows.tsv", win_rows)
    else:
        write(
            OUT / f"{fit_name}_windows.tsv",
            [],
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "geography", "priority_votes_fwd", "priority_votes_rev"],
        )
    n_trig = sum(1 for r in pair_rows if r["trigger"] == 1)
    n_seg = sum(1 for r in pair_rows if r["trigger"] == 1 and r["joint"] == 1 and isinstance(r["priority_votes_fwd"], int) and r["priority_votes_fwd"] >= 11)
    n_xsite = sum(1 for r in pair_rows if r["trigger"] == 1 and r["geography"] == "cross_site")
    log(f"  xinjiang/{fit_name}: n={len(p.rows)}, scored={len(data['i'])}, triggered={n_trig} (repro_seg={n_seg}, cross_site={n_xsite})")
    return pair_rows, win_rows


def run_pedigree_and_clusters(pdict, dosage, is_single, smap, main_leads, builder, tmp):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families

    # Build connected components of ALL triggered pairs in main
    trig_pairs = [(r["a"], r["b"]) for r in main_leads if r["trigger"] == 1]
    adj = defaultdict(set)
    for a, b in trig_pairs:
        adj[a].add(b)
        adj[b].add(a)

    visited = set()
    clusters = []
    for node in sorted(adj):
        if node in visited:
            continue
        comp = []
        stack = [node]
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.append(u)
            stack.extend(adj[u] - visited)
        clusters.append(sorted(comp))

    # Build outside-family single-allele reference bank: top 100 highest-SNP single-allele people
    # NOT in any triggered cluster (or pick 1 rep per cluster if needed)
    in_any_cluster = {u for comp in clusters for u in comp}
    outside_refs = sorted(
        [m for m, p in pdict.items() if m not in in_any_cluster and is_single[m]],
        key=lambda m: (-int(pdict[m]["markers"]), m),
    )[:100]
    require(len(outside_refs) >= 20, f"Too few outside Xinjiang single-allele refs: {len(outside_refs)}")

    sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}
    ones = sum((sc[m] == 1).astype(np.int16) for m in outside_refs)
    zeros = sum((sc[m] == 0).astype(np.int16) for m in outside_refs)

    # 1. pedigree_model single-allele IBD intervals (all, ts, tv at cost=10) for every triggered pair
    lib = pm.engine(tmp)
    g = pm.grid(smap)
    ts_map = SimpleNamespace(tv=~smap.tv, chrom=smap.chrom, cm=smap.cm)
    meas_rows = []
    for a, b in trig_pairs:
        if not (is_single[a] and is_single[b]):
            continue
        for mode, m_obj, tv_flag in (("all", smap, False), ("ts", ts_map, True), ("tv", smap, True)):
            obs = pm.observation(lib, m_obj, g, (ones, zeros), sc[a], sc[b], tv=tv_flag, gap=0.02)
            path, st = pm.infer(lib, g, obs.score, 10)
            parts = list(pm.segments(g, path))
            meas_rows.append(dict(
                a=a, b=b, site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                mode=mode, refs=len(outside_refs), markers=len(obs.idx),
                segments=len(parts), **st,
            ))
    write(OUT / "pedigree_measures.tsv", meas_rows)

    # 2. Clusters summary & genetic_kinship.fit_trio on every connected cluster of >= 3 individuals!
    fams = trio_families()
    cluster_rows = []
    trio_rows = []
    for cid, comp in enumerate(clusters, 1):
        sites = sorted({pdict[u]["site"] for u in comp})
        cluster_rows.append(dict(
            cluster_id=f"XJ_C{cid:02d}",
            size=len(comp),
            sites=";".join(sites),
            cross_site=int(len(sites) > 1),
            members=",".join(comp),
        ))
        if len(comp) >= 3 and all(is_single[u] for u in comp):
            # Place the highest-degree hub node in middle slot B (where genetic_kinship
            # models separate/descent/branches center the intermediary) for 3-person clusters.
            if len(comp) == 3:
                hub = max(comp, key=lambda u: (len(adj[u]), u))
                ends = sorted(u for u in comp if u != hub)
                triples = [(ends[0], hub, ends[1])]
            else:
                triples = list(combinations(comp, 3))
            for a, b, c in triples[:20]:
                data = dict(
                    chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                    ones=ones, zeros=zeros,
                    calls=np.column_stack([sc[a], sc[b], sc[c]]),
                    tv=smap.tv,
                )
                rows_t, aud_t = fit_trio(data, models=fams)
                for mode in ("all", "tv"):
                    jrows = [r for r in rows_t if r["markers"] == mode and r["view"] == "joint" and r["log_ratio"] != "NA"]
                    if not jrows:
                        continue
                    best = max(jrows, key=lambda r: float(r["log_ratio"]))
                    tied = [r["model"] for r in jrows if float(best["log_ratio"]) - float(r["log_ratio"]) <= 2.0]
                    trio_rows.append(dict(
                        cluster_id=f"XJ_C{cid:02d}",
                        a=a, b=b, c=c,
                        sites=";".join(sorted({pdict[u]["site"] for u in (a, b, c)})),
                        markers=mode, sites_n=best["sites"],
                        best_model=best["model"],
                        best_log_ratio=round(float(best["log_ratio"]), 4),
                        models_within_2ll=",".join(tied[:6]),
                        n_models_within_2ll=len(tied),
                    ))
    write(OUT / "clusters.tsv", cluster_rows)
    write(
        OUT / "trios.tsv",
        trio_rows,
        ["cluster_id", "a", "b", "c", "sites", "markers", "sites_n", "best_model", "best_log_ratio",
         "models_within_2ll", "n_models_within_2ll"],
    )
    log(f"  Clusters={len(clusters)} (size>=3: {sum(len(c)>=3 for c in clusters)}), trio-modes={len(trio_rows)}")


def export_panel(pdict, main_leads, main_wins, held_pairs, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {(r["a"], r["b"]): r for r in main_wins}
    held_people = {u for pair in held_pairs for u in pair}

    rows = [dict(
        kind="panel",
        schema=1,
        name="Xinjiang Bronze Age to Historical (Kumar et al. 2022)",
        min_cm="4",
        build="GRCh37",
        toolkit=DISCOVERY_PIN,
        inputs=digest(OUT / "inputs.tsv"),
        measurements=digest(OUT / "main_leads.tsv"),
        protocol="study28c-xinjiang-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(pdict.items()):
        review = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            review.append("archive warning")
        if m in held_people:
            review.append("identity hold on pairwise check")
        rows.append(dict(
            kind="person",
            id=p["genetic_id"],
            master_id=m,
            date=p["date"],
            mean_ce=p["mean_ce"],
            site=p["locality"],
            assay=p["assay"],
            archive_assessment=p["assessment"],
            review=", ".join(review) or "none",
            root=True,
            reserved=False,
        ))

    links = []
    for r in main_leads:
        pk = (r["a"], r["b"])
        if pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
        if (
            r["trigger"] == 1
            and r["joint"] == 1
            and isinstance(r["priority_votes_fwd"], int)
            and r["priority_votes_fwd"] >= 11
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) == 0
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=pdict[r["a"]]["genetic_id"],
                b=pdict[r["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{r['a']}/{r['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = OUT / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(r, sort_keys=True) for r in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(pdict), "Xinjiang Panel.read check")

    sex_map = {"U": "?", "F": "F", "M": "M"}
    ev_rows = [
        dict(
            kind="birth",
            release=panel.digest,
            person=p["genetic_id"],
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=sex_map.get(p["sex"], p["sex"]),
            source="AADR v66.p1 burial range with age 0 to 100",
        )
        for p in pdict.values()
    ]
    lead_by_gids = {(pdict[r["a"]]["genetic_id"], pdict[r["b"]]["genetic_id"]): r for r in main_leads}
    seen_arms = set()
    for lk in links:
        lr = lead_by_gids[(lk["a"], lk["b"])]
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
            source="AADR v66.p1 " + lr["recorded"] if lr["recorded"] != "-" else "Study 28C adaptive + 20-seed stability (unannotated in AADR v66.p1)",
        ))
    # Also retain documented AADR controls without 12 cM measured segments (e.g. C390 x C402)
    for lr in main_leads:
        if lr["recorded"] == "-":
            continue
        ga, gb = pdict[lr["a"]]["genetic_id"], pdict[lr["b"]]["genetic_id"]
        pk = tuple(sorted((ga, gb)))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="recorded",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]),
            source="AADR v66.p1 " + lr["recorded"],
        ))
    (OUT / "evidence.jsonl").write_text("\n".join(json.dumps(r, sort_keys=True) for r in ev_rows) + "\n", encoding="utf-8")
    log(f"Exported validated Xinjiang panel.jsonl (digest={panel.digest}, people={len(reloaded.people)}, links={len(links)})")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, choices=range(1, 17), default=12)
    args = ap.parse_args()

    require(__debug__, "Run Python in normal mode")
    verify_inputs(args.archive)
    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)

    pdict = {r["master_id"]: r for r in read(OUT / "people.tsv")}
    rels = read(OUT / "relationships.tsv")
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in rels}

    with (args.archive / IND).open() as f:
        n_ind = sum(1 for _ in f)
    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)

    order = [dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in pdict.values()]
    log(f"Streaming {len(order)} Xinjiang assays from 2M.geno.zst...")
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_markers, order)
    smap = load_autosomal_map(snp_path)
    dosage, is_single = decode_calls(raw_dict, pdict, smap)

    held = identity_audit(pdict, dosage, smap)
    log(f"Identity audit complete: {len(held)} holds")

    work_dir = HERE / "work"
    work_dir.mkdir(parents=True, exist_ok=True)
    summary = []
    with TemporaryDirectory(dir=work_dir) as tmpdir:
        tmp = Path(tmpdir)
        fits = [
            ("main", list(pdict.values())),
            ("ia_hist", [p for p in pdict.values() if p["era"] in ("iron_age", "historical")]),
            ("bronze_age", [p for p in pdict.values() if p["era"] == "bronze_age"]),
        ]
        main_leads, main_wins = None, None
        for fname, slist in fits:
            leads, wins = run_fit(fname, slist, rel_map, held, pdict, raw_dict, snp_path, snp_sha, tmp, args.workers)
            if fname == "main":
                main_leads, main_wins = leads, wins
            trigs = [r for r in leads if r["trigger"] == 1]
            repro = [r for r in trigs if r["joint"] == 1 and isinstance(r["priority_votes_fwd"], int) and r["priority_votes_fwd"] >= 11]
            xsite = [r for r in trigs if r["geography"] == "cross_site"]
            ctrls = [r for r in leads if r["recorded"] != "-"]
            summary.append(dict(
                fit=fname, people=len(slist),
                triggered=len(trigs),
                reproducible_segments=len(repro),
                within_site_triggered=len(trigs) - len(xsite),
                cross_site_triggered=len(xsite),
                aadr_controls=len(ctrls),
                aadr_controls_triggered=sum(1 for r in ctrls if r["trigger"] == 1),
            ))

        run_pedigree_and_clusters(pdict, dosage, is_single, smap, main_leads, args.builder, tmp)
        export_panel(pdict, main_leads, main_wins, held, args.builder)

    write(OUT / "summary.tsv", summary)
    log("XINJIANG SUBSTUDY COMPLETE!")


if __name__ == "__main__":
    main()
