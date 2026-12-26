#!/usr/bin/env python3
"""Merge sharded stage2_validate.py outputs and run mandatory peers.tsv drift & substitution audits
for Study 64 Wave 5 (10_unified_deep_sweep)."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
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
    tier_by_pair: dict[tuple[str, str], tuple[str, str]] = {}
    for r in read_tsv(args.stage2_dir / "targets_all.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        tier_by_pair[pk] = (r["tier"], r.get("note", ""))

    tmeta: dict[tuple[str, str], dict[str, str]] = {}
    for fn in (
        "xpanel_unaudited_study64.tsv",
        "xpanel_unaudited_older32.tsv",
        "xsite_unaudited_study64.tsv",
        "withinsite_unaudited_study64.tsv",
        "s64_parked_reconciliation.tsv",
        "identity_triage.tsv",
    ):
        p = args.triage_dir / fn
        if p.exists():
            for r in read_tsv(p):
                pk = tuple(sorted((r["a"], r["b"])))
                if pk not in tmeta:
                    tmeta[pk] = r

    summaries, tracts, peers, subs = [], [], [], []
    for sdir in sorted(args.stage2_dir.glob("out_s*")):
        summaries.extend(read_tsv(sdir / "validation_summary.tsv"))
        tracts.extend(read_tsv(sdir / "tracts.tsv"))
        peers.extend(read_tsv(sdir / "peers.tsv"))
        subs.extend(read_tsv(sdir / "substitutions.tsv"))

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

    enriched = []
    for r in summaries:
        a, b = sorted((r["a"], r["b"]))
        pk = (a, b)
        tm = tmeta.get(pk, {})
        ra, rb = roster.get(a, {}), roster.get(b, {})
        tier, note = tier_by_pair.get(pk, ("", ""))
        top3_pnl = ",".join(f"{k}:{v}" for k, v in peer_panels[pk].most_common(3))
        top3_cty = ",".join(f"{k}:{v}" for k, v in peer_countries[pk].most_common(3))
        row = dict(
            tier=tier,
            note=note,
            topology=tm.get("topology", ""),
            a=a, b=b,
            panels_a=tm.get("panels_a") or ra.get("owning_panel", ""),
            panels_b=tm.get("panels_b") or rb.get("owning_panel", ""),
            country_a=tm.get("country_a") or ra.get("country", ""),
            country_b=tm.get("country_b") or rb.get("country", ""),
            site_a=tm.get("site_a") or ra.get("site", ""),
            site_b=tm.get("site_b") or rb.get("site", ""),
            km=tm.get("km", ""),
            gap_yr=tm.get("gap_yr", tm.get("date_gap_yr", "")),
            any_tv_guard=tm.get("any_tv_guard", str(int(ra.get("tv_only_guard") == "1" or rb.get("tv_only_guard") == "1"))),
            lineage_180yr=tm.get("lineage_180yr", ""),
            aadr_rel=tm.get("aadr_rel", tm.get("aadr_relation", "")),
            r_all_prescreen=tm.get("r_all", tm.get("global_r_all", "")),
            z_all_prescreen=tm.get("z_all", tm.get("global_z_all", "")),
            z_tv_prescreen=tm.get("z_tv", tm.get("global_z_tv", "")),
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

    pos = [r for r in enriched if float(r.get("total_4way_cm") or 0.0) > 0.0]
    pos12 = [r for r in enriched if float(r.get("total_4way_12cm") or 0.0) > 0.0]
    print(f"Merged {len(enriched)} Stage-2 rows ({len(tracts)} tracts): {len(pos)} >0 cM 4-way ({len(pos12)} >=12 cM).")
    print("\n=== ALL >0 cM 4-WAY GLOBAL STAGE-2 HITS ===")
    for r in sorted(pos, key=lambda x: (x["tier"], -float(x.get("total_4way_12cm") or 0.0), -float(x.get("total_4way_cm") or 0.0))):
        print(
            f"{r['tier']:28s} {r['a']} x {r['b']} | {r['panels_a']} x {r['panels_b']} | "
            f"km={r['km']:5s} gap={r['gap_yr']:4s} tvG={r['any_tv_guard']} | "
            f"4w={r.get('total_4way_cm')}/{r.get('total_4way_12cm')}cM (n={r.get('n_tracts_4way')}, 0null={r.get('zero_null_tracts_all')}/{r.get('zero_null_tracts_tv')}) "
            f"sub={r.get('genome_sub_median')} ({r.get('common_4way_sub_both6')}/6) "
            f"GK={r.get('gk_best_tv')}({r.get('gk_llr_all')}/{r.get('gk_llr_tv')}, LOCO={r.get('loco_tv')}) | "
            f"peers=[{r['peers_top3_panels']}] | {r['site_a'][:18]} <-> {r['site_b'][:18]}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
