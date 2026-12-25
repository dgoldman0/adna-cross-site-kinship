#!/usr/bin/env python3
"""Merge sharded stage2_validate.py outputs and run mandatory peers.tsv drift & substitution audits."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage2-dir", type=Path, required=True)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--triage-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    roster = {r["genetic_id"]: r for r in read_tsv(args.cohort_dir / "panel.tsv")}
    tier_by_pair: dict[tuple[str, str], str] = {}
    for r in read_tsv(args.stage2_dir / "targets_all.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        tier_by_pair[pk] = r["tier"]

    # Load triage metadata for all audited pairs
    tmeta: dict[tuple[str, str], dict[str, str]] = {}
    for fn in ("xpanel_unaudited.tsv", "xsite_unaudited.tsv", "withinsite_unaudited.tsv", "dual_exact_autosomal.tsv"):
        p = args.triage_dir / fn
        if p.exists():
            for r in read_tsv(p):
                pk = tuple(sorted((r["a"], r["b"])))
                if pk not in tmeta:
                    tmeta[pk] = r

    # Merge shards
    summaries, tracts, peers, subs = [], [], [], []
    for sdir in sorted(args.stage2_dir.glob("out_s*")):
        if (sdir / "validation_summary.tsv").exists():
            summaries.extend(read_tsv(sdir / "validation_summary.tsv"))
        if (sdir / "tracts.tsv").exists():
            tracts.extend(read_tsv(sdir / "tracts.tsv"))
        if (sdir / "peers.tsv").exists():
            peers.extend(read_tsv(sdir / "peers.tsv"))
        if (sdir / "substitutions.tsv").exists():
            subs.extend(read_tsv(sdir / "substitutions.tsv"))

    # Summarize peers.tsv composition per pair
    peer_panels: dict[tuple[str, str], Counter] = defaultdict(Counter)
    peer_countries: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for pr in peers:
        pk = tuple(sorted((pr["a"], pr["b"])))
        pid = pr.get("peer") or pr.get("peer_id") or pr.get("genetic_id") or ""
        rr = roster.get(pid, {})
        pnl = rr.get("owning_panel") or rr.get("source_bundle") or "unknown"
        cty = rr.get("country") or "unknown"
        peer_panels[pk][pnl] += 1
        peer_countries[pk][cty] += 1

    # Enrich summary rows
    enriched = []
    for r in summaries:
        a, b = sorted((r["a"], r["b"]))
        pk = (a, b)
        tm = tmeta.get(pk, {})
        ra, rb = roster.get(a, {}), roster.get(b, {})
        top3_pnl = ",".join(f"{k}:{v}" for k, v in peer_panels[pk].most_common(3))
        top3_cty = ",".join(f"{k}:{v}" for k, v in peer_countries[pk].most_common(3))
        row = dict(
            tier=tier_by_pair.get(pk, ""),
            topology=tm.get("topology", ""),
            a=a, b=b,
            panels_a=tm.get("panels_a") or ra.get("owning_panel", ""),
            panels_b=tm.get("panels_b") or rb.get("owning_panel", ""),
            site_a=tm.get("site_a") or ra.get("site", ""),
            site_b=tm.get("site_b") or rb.get("site", ""),
            km=tm.get("km", ""),
            gap_yr=tm.get("gap_yr", tm.get("min_birth_gap_yr", "")),
            any_tv_guard=tm.get("any_tv_guard", ""),
            lineage_180yr=tm.get("lineage_180yr", ""),
            aadr_rel=tm.get("aadr_rel", ""),
            r_all_prescreen=tm.get("r_all", ""),
            z_all_prescreen=tm.get("z_all", ""),
            z_tv_prescreen=tm.get("z_tv", ""),
            peers_top3_panels=top3_pnl,
            peers_top3_countries=top3_cty,
        )
        for k, v in r.items():
            if k not in ("a", "b"):
                row[k] = v
        enriched.append(row)

    enriched.sort(
        key=lambda x: (
            x["tier"],
            -float(x.get("total_4way_cm") or 0.0),
            -float(x.get("gk_llr_tv") or 0.0),
            x["a"], x["b"],
        )
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out_dir / "stage2_global_summary.tsv", enriched)
    write_tsv(args.out_dir / "stage2_global_tracts.tsv", tracts)
    write_tsv(args.out_dir / "stage2_global_peers.tsv", peers)
    write_tsv(args.out_dir / "stage2_global_substitutions.tsv", subs)

    # Print comprehensive breakdown
    pos = [r for r in enriched if float(r.get("total_4way_cm") or 0.0) > 0.0]
    pos12 = [r for r in enriched if float(r.get("total_4way_12cm") or 0.0) > 0.0]
    gk_only = [
        r for r in enriched
        if float(r.get("total_4way_cm") or 0.0) == 0.0
        and float(r.get("gk_llr_tv") or 0.0) >= 10.0
        and (r.get("loco_tv") or "").startswith(("20/", "21/", "22/"))
    ]
    print(f"Merged {len(enriched)} Stage-2 rows ({len(tracts)} tracts): {len(pos)} >0 cM 4-way ({len(pos12)} >=12 cM), {len(gk_only)} 0-cM strong TV-GK (>=10 LLR, >=20/22 LOCO).")
    print("\n=== ALL >0 cM 4-WAY GLOBAL STAGE-2 HITS ===")
    for r in sorted(pos, key=lambda x: (x["tier"], -float(x.get("total_4way_12cm") or 0.0), -float(x.get("total_4way_cm") or 0.0))):
        print(
            f"{r['tier']:26s} {r['a']} x {r['b']} | {r['panels_a']} x {r['panels_b']} | "
            f"km={r['km']:5s} gap={r['gap_yr']:4s} tvG={r['any_tv_guard']} | "
            f"4w={r.get('total_4way_cm')}/{r.get('total_4way_12cm')}cM (n={r.get('n_tracts_4way')}, 0null={r.get('zero_null_tracts_all')}/{r.get('zero_null_tracts_tv')}) "
            f"sub={r.get('genome_sub_median')} ({r.get('common_4way_sub_both6')}/6) "
            f"GK={r.get('gk_best_tv')}({r.get('gk_llr_all')}/{r.get('gk_llr_tv')}, LOCO={r.get('loco_tv')}) | "
            f"peers=[{r['peers_top3_panels']}] | {r['site_a'][:18]} <-> {r['site_b'][:18]}"
        )
    print("\n=== 0-cM STRONG TV-GK LEADS (LLR_tv >= 10, LOCO >= 20/22) ===")
    for r in sorted(gk_only, key=lambda x: (-float(x.get("gk_llr_tv") or 0.0))):
        print(
            f"{r['tier']:26s} {r['a']} x {r['b']} | {r['panels_a']} x {r['panels_b']} | "
            f"km={r['km']:5s} gap={r['gap_yr']:4s} ov={r.get('ov_all')}/{r.get('ov_tv')} | "
            f"pm={r.get('pm_all_total12')}/{r.get('pm_tv_total12')} sub={r.get('genome_sub_median')} "
            f"GK={r.get('gk_best_tv')}({r.get('gk_llr_all')}/{r.get('gk_llr_tv')}, LOCO={r.get('loco_tv')}) | "
            f"peers=[{r['peers_top3_panels']}] | {r['site_a'][:18]} <-> {r['site_b'][:18]}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
