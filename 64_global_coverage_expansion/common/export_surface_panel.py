#!/usr/bin/env python3
"""Conservative Study 64 surface-pass panel exporter.

Applies the locked Study 64 surface-pass promotion rules:
  - Auto-promotes ONLY strictly within-site >=12 cM links passing main (Tier 1) or
    tv_only quarantine rescue (Tier 2) gates, with an explicit coarse-leaf compression
    guard (< 0.990 site median requires tv_only confirmation).
  - Strictly parks ALL cross-site, date-gap (> 100 yr), compressed-unconfirmed, and
    sub-12 cM focal triggers as `lead` arms in evidence.jsonl + rows in distant_leads.tsv
    (role: context) for Wave 5 local-peer Stage-2/3 deep verification.
  - Emits `recorded` arms for unlinked AADR Family relations controls that triggered.
  - Chains monotonic trees.tsv extension (Yleaf YFull 14 + PhyloTree RSRS 17.2).
  - Writes standalone panel.jsonl, evidence.jsonl, people.tsv, excluded.tsv, identity.tsv,
    duplicate_clusters.tsv, within_site_baselines.tsv, distant_leads.tsv, seam_leads.tsv,
    clusters.tsv, panel_summary.tsv, and inputs.tsv.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET


DISCOVERY_PIN = "7bdeab9"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        require(bool(rows), f"Cannot infer columns for empty TSV {path}")
        fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _float_or_zero(val: str | None) -> float:
    if not val or val in ("NA", "-"):
        return 0.0
    try:
        return float(val)
    except ValueError:
        return 0.0


def filter_replay_leads(
    raw_ml: list[dict[str, str]],
    raw_tl: list[dict[str, str]],
    raw_mw: list[dict[str, str]],
    raw_tw: list[dict[str, str]],
    focal_set: set[str],
    fam_by_pair: dict[tuple[str, str], str],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Retain compact focal replay rows for main_leads.tsv and tv_only_leads.tsv.

    Keeps the symmetric union of focal pairs that qualify in either main or tv_only
    (trigger=1, joint=1, reproducible=1, original=quarantine, or cross_site with
    z>=4.0 and z_tv>=2.5), appear in main_windows/tv_only_windows, or belong to
    aadr_family_edges. Raw unfiltered tables remain in work/.
    """
    keep_pairs: set[tuple[str, str]] = set(fam_by_pair)
    for w in raw_mw + raw_tw:
        if w["a"] in focal_set and w["b"] in focal_set:
            keep_pairs.add(tuple(sorted((w["a"], w["b"]))))
    for r in raw_ml + raw_tl:
        if r.get("scope") == "cross_panel":
            continue
        if r["a"] not in focal_set or r["b"] not in focal_set:
            continue
        if (
            r.get("trigger") == "1"
            or r.get("joint") == "1"
            or r.get("reproducible") == "1"
            or r.get("original") == "quarantine"
            or (
                r.get("geo") == "cross_site"
                and _float_or_zero(r.get("z")) >= 4.0
                and _float_or_zero(r.get("z_tv")) >= 2.5
            )
        ):
            keep_pairs.add(tuple(sorted((r["a"], r["b"]))))
    filt_ml = [
        r for r in raw_ml
        if r.get("scope") != "cross_panel"
        and r["a"] in focal_set and r["b"] in focal_set
        and tuple(sorted((r["a"], r["b"]))) in keep_pairs
    ]
    filt_tl = [
        r for r in raw_tl
        if r.get("scope") != "cross_panel"
        and r["a"] in focal_set and r["b"] in focal_set
        and tuple(sorted((r["a"], r["b"]))) in keep_pairs
    ]
    return filt_ml, filt_tl


def extend_trees(base_trees: Path, refs_dir: Path, focal_people: list[dict], out_path: Path) -> tuple[int, int, int, int, int]:
    y_children = json.loads((refs_dir / "y.json").read_text(encoding="utf-8"))
    mt_root = ET.parse(refs_dir / "mt.xml").getroot()
    mt_children = {
        n.get("name"): [c.get("name") for c in n.findall("haplogroup")]
        for n in mt_root.iter("haplogroup")
    }
    par_maps: dict[str, dict[str, str | None]] = {}
    for system, children, origin in (
        ("Y", y_children, 'ROOT (Y-Chromosome "Adam")'),
        ("mt", mt_children, "mtMRCA"),
    ):
        par: dict[str, str | None] = {origin: None}
        for node, kids in children.items():
            for child in kids:
                par[child] = node
        par_maps[system] = par

    def lineage_path(node: str, par_map: dict[str, str | None]) -> list[str] | None:
        if node not in par_map:
            return None
        out, cur, seen = [], node, set()
        while cur is not None and cur not in seen:
            seen.add(cur)
            out.append(cur)
            cur = par_map.get(cur)
        return list(reversed(out))

    base_rows = read_tsv(base_trees)
    nodes = {(r["system"], r["branch"]): (r["parent"], int(r["depth"])) for r in base_rows}
    n_before = len(nodes)
    added = {"Y": 0, "mt": 0}
    mt_unmapped: set[str] = set()

    for r in focal_people:
        for sys_k, col in (("Y", "y"), ("mt", "mt")):
            val = (r.get(col) or "").strip()
            if (
                not val
                or val in ("..", "NA", "n/a", "n/a (female)", "n/a (<2x)", "n/a (sex unknown)", "low.cov", "inconclusive", "rCRS")
                or ";" in val
                or "(?)" in val
            ):
                continue
            path = lineage_path(val, par_maps[sys_k])
            if path is None:
                if sys_k == "mt":
                    mt_unmapped.add(val)
                continue
            for depth, node in enumerate(path):
                parent = "" if depth == 0 else path[depth - 1]
                key = (sys_k, node)
                if key not in nodes:
                    nodes[key] = (parent, depth)
                    added[sys_k] += 1
                else:
                    require(nodes[key] == (parent, depth), f"Non-monotonic tree conflict at {key}")

    out_rows = [dict(system=s, branch=b, parent=par, depth=dep) for (s, b), (par, dep) in sorted(nodes.items())]
    write_tsv(out_path, out_rows, ["system", "branch", "parent", "depth"])
    print(f"  trees.tsv: {n_before} -> {len(out_rows)} (Y=+{added['Y']}, mt=+{added['mt']}, unmapped_mt={len(mt_unmapped)})")
    return n_before, len(out_rows), added["Y"], added["mt"], len(mt_unmapped)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spec", type=Path, required=True)
    ap.add_argument("--reg-dir", type=Path, required=True, help="Regional screen outputs dir")
    ap.add_argument("--pre-excl", type=Path, required=True, help="excluded_pre_dup.tsv")
    ap.add_argument("--aadr-fam", type=Path, default=None, help="aadr_family_edges.tsv")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--gn-current", type=Path, required=True)
    ap.add_argument("--base-trees", type=Path, required=True)
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--extra-input", action="append", default=[], help="Extra input formatted as id|accession|path")
    ap.add_argument("--extra-input-meta", action="append", default=[], help="Extra input formatted as id|accession|size|sha256")
    ap.add_argument("--keep-raw-leads", action="store_true",
                    help="Write unfiltered main_leads.tsv and tv_only_leads.tsv (legacy reproduction only)")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    spec = json.loads(args.spec.read_text(encoding="utf-8"))
    panel_name = spec["panel_name"]
    panel_title = spec["panel_title"]
    cluster_prefix = spec["cluster_prefix"]
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Provenance inputs.tsv
    gn_rel = args.gn_current.resolve().name
    in_specs = [
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 doi:10.7910/DVN/FFIDCW", args.aadr_anno),
        ("v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 2M compatibility IND (doi:10.7910/DVN/FFIDCW)", args.aadr_ind),
        ("genetic-networks_base_merged.jsonl", f"genetic-networks release {gn_rel}", args.gn_current / "merged.jsonl"),
        ("base_trees.tsv", f"Monotonic base trees ({args.base_trees.name})", args.base_trees),
    ]
    in_rows = [
        dict(input_id=name, public_source_accession=src, size_bytes=p.stat().st_size, sha256=file_sha256(p))
        for name, src, p in in_specs
    ]
    in_rows.insert(1, dict(
        input_id="v66.p1_2M_compatibility.aadr.patch.PUB.snp",
        public_source_accession="AADR v66.p1 2M compatibility SNP map (doi:10.7910/DVN/FFIDCW)",
        size_bytes=78342453,
        sha256="8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    ))
    in_rows.insert(2, dict(
        input_id="2M.geno.zst",
        public_source_accession="AADR v66.p1 2M compatibility GENO (doi:10.7910/DVN/FFIDCW)",
        size_bytes=3798700047,
        sha256="298918b354106031b568d552e5655219a7e919c05c7f15060c5c7eb447c1bd92",
    ))
    for item in args.extra_input:
        iid, acc, pstr = item.split("|", 2)
        ep = Path(pstr)
        in_rows.append(dict(input_id=iid, public_source_accession=acc, size_bytes=ep.stat().st_size, sha256=file_sha256(ep)))
    for item in args.extra_input_meta:
        iid, acc, sz, dig = item.split("|", 3)
        in_rows.append(dict(input_id=iid, public_source_accession=acc, size_bytes=int(sz), sha256=dig))
    write_tsv(args.out / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    # 2. People, duplicate clusters, identity, excluded
    aadr_y_auto: dict[str, str] = {}
    with args.aadr_anno.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fn = rd.fieldnames or []
        for row in rd:
            aadr_y_auto[row[fn[0]].strip()] = row[fn[34]].strip()

    people_all = [{k: v.strip() for k, v in r.items()} for r in read_tsv(args.reg_dir / "people_all_candidates.tsv")]
    for p in people_all:
        p["date"] = re.sub(r"\s+", " ", p["date"]).strip()
        if p["genetic_id"] in aadr_y_auto:
            p["y"] = aadr_y_auto[p["genetic_id"]]
    people_all.sort(key=lambda r: (r["group"] != "focal", r["country"], r["site"], r["genetic_id"]))
    write_tsv(args.out / "people.tsv", people_all)

    focal_people = [r for r in people_all if r["group"] == "focal"]
    focal_by_id = {r["genetic_id"]: r for r in focal_people}
    focal_set = set(focal_by_id)
    rep_map = {r["genetic_id"]: r["primary_rep"] for r in people_all}

    dup_cl_rows = read_tsv(args.reg_dir / "duplicate_clusters.tsv")
    id_rows = read_tsv(args.reg_dir / "identity.tsv")
    write_tsv(args.out / "duplicate_clusters.tsv", dup_cl_rows, [
        "cluster_id", "size", "representative", "dropped", "site", "country", "sex",
        "skeletal_codes", "snps_by_member", "mt_by_member", "y_by_member", "mt_discordant", "y_discordant",
    ])
    write_tsv(args.out / "identity.tsv", id_rows, [
        "a", "b", "cluster_id", "representative", "site_a", "site_b", "country_a", "country_b",
        "km", "snps_a", "snps_b", "sex_a", "sex_b", "skeletal_a", "skeletal_b", "mt_a", "mt_b",
        "y_a", "y_b", "pub_a", "pub_b", "observed_chroms", "n_le65", "min_ratio", "median_ratio",
        "max_ratio", "status", "note",
    ])

    exc_fields = ["genetic_id", "master_id", "country", "site", "mean_ce", "snps_1240k", "assessment", "publication", "reason", "detail"]
    excl_rows = list(read_tsv(args.pre_excl))
    excl_rows.extend(read_tsv(args.reg_dir / "excluded_cross_panel_dups.tsv"))
    for r in people_all:
        if r["group"] == "duplicate_within_pkg":
            excl_rows.append(dict(
                genetic_id=r["genetic_id"], master_id=r["master_id"], country=r["country"], site=r["site"],
                mean_ce=str(r["mean_ce"]), snps_1240k=str(r["snps_1240k"]),
                assessment=r["assessment"], publication=r["publication"],
                reason="duplicate_within_cohort",
                detail=f"cluster={r['dup_cluster']};representative={r['primary_rep']}",
            ))
    excl_rows.sort(key=lambda r: (r["reason"], r["country"], r["genetic_id"]))
    write_tsv(args.out / "excluded.tsv", excl_rows, exc_fields)

    # 3. Copy fit, baselines, leads, windows, seam_leads, aadr_family_edges
    write_tsv(args.out / "main_fit.tsv", read_tsv(args.reg_dir / "main_fit.tsv"))
    write_tsv(args.out / "tv_only_fit.tsv", read_tsv(args.reg_dir / "tv_only_fit.tsv"))

    fam_rows = read_tsv(args.aadr_fam) if args.aadr_fam else []
    write_tsv(args.out / "aadr_family_edges.tsv", fam_rows, [
        "a", "b", "master_a", "master_b", "site_a", "site_b", "country_a", "country_b", "aadr_relation", "raw_token",
    ])
    fam_by_pair: dict[tuple[str, str], str] = {}
    for r in fam_rows:
        ra, rb = rep_map.get(r["a"], r["a"]), rep_map.get(r["b"], r["b"])
        if ra != rb and ra in focal_set and rb in focal_set:
            fam_by_pair[tuple(sorted((ra, rb)))] = r["aadr_relation"]

    ws_main = read_tsv(args.reg_dir / "main_within_site_baselines.tsv")
    ws_tv = {(r["country"], r["site"]): r for r in read_tsv(args.reg_dir / "tv_only_within_site_baselines.tsv")}
    compressed_main_sites: set[tuple[str, str]] = set()
    compressed_tv_sites: set[tuple[str, str]] = set()
    site_med_main: dict[tuple[str, str], float] = {}
    site_med_tv: dict[tuple[str, str], float] = {}
    ws_comb = []
    for r in ws_main:
        key = (r["country"], r["site"])
        tr = ws_tv.get(key, {})
        c_m = int(r.get("compressed_lt_099") or 0)
        c_t = int(tr.get("compressed_lt_099") or 0)
        if c_m:
            compressed_main_sites.add(key)
        if c_t:
            compressed_tv_sites.add(key)
        if r.get("median_ratio_all") not in ("", "NA"):
            site_med_main[key] = float(r["median_ratio_all"])
        if tr.get("median_ratio_all") not in ("", "NA"):
            site_med_tv[key] = float(tr["median_ratio_all"])
        ws_comb.append(dict(
            country=r["country"], site=r["site"], n_focal=r["n_focal"],
            n_scored_pairs_main=r["n_scored_pairs"],
            main_median_ratio_all=r["median_ratio_all"],
            main_median_ratio_tv=r["median_ratio_tv"],
            tv_only_scored_pairs=tr.get("n_scored_pairs", "0"),
            tv_only_median_ratio=tr.get("median_ratio_all", "NA"),
            main_compressed_lt_099=c_m,
            tv_compressed_lt_099=c_t,
        ))
    write_tsv(args.out / "within_site_baselines.tsv", ws_comb, [
        "country", "site", "n_focal", "n_scored_pairs_main", "main_median_ratio_all",
        "main_median_ratio_tv", "tv_only_scored_pairs", "tv_only_median_ratio",
        "main_compressed_lt_099", "tv_compressed_lt_099",
    ])

    raw_ml = read_tsv(args.reg_dir / "main_leads.tsv")
    raw_mw = read_tsv(args.reg_dir / "main_windows.tsv")
    raw_tl = read_tsv(args.reg_dir / "tv_only_leads.tsv")
    raw_tw = read_tsv(args.reg_dir / "tv_only_windows.tsv")
    seam_leads = read_tsv(args.reg_dir / "seam_leads.tsv")

    lead_fields = [
        "a", "b", "scope", "geo", "panel_a", "panel_b", "country_a", "country_b", "site_a", "site_b",
        "km", "date_a", "date_b", "date_gap_yr", "sex_a", "sex_b", "udg_a", "udg_b", "y_a", "y_b",
        "mt_a", "mt_b", "overlap", "tv", "ratio", "ratio_tv", "z", "z_tv", "trigger", "original",
        "joint", "baseline", "priority_passes_fwd", "priority_votes_fwd", "priority_window_fwd",
        "priority_passes_rev", "priority_votes_rev", "priority_window_rev", "density_votes",
        "evidence", "reproducible",
    ]
    win_fields = [
        "a", "b", "window", "chrom", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected",
        "tv_sites", "tv_observed", "tv_expected", "both_alleles_excess", "scope", "geography", "priority_votes",
    ]
    if args.keep_raw_leads:
        out_ml, out_tl = raw_ml, raw_tl
    else:
        out_ml, out_tl = filter_replay_leads(raw_ml, raw_tl, raw_mw, raw_tw, focal_set, fam_by_pair)
        print(f"  leads compacted: main {len(raw_ml)} -> {len(out_ml)}, tv_only {len(raw_tl)} -> {len(out_tl)}")
    write_tsv(args.out / "main_leads.tsv", out_ml, lead_fields)
    write_tsv(args.out / "main_windows.tsv", raw_mw, win_fields if not raw_mw else list(raw_mw[0].keys()))
    write_tsv(args.out / "tv_only_leads.tsv", out_tl, lead_fields)
    write_tsv(args.out / "tv_only_windows.tsv", raw_tw, win_fields if not raw_tw else list(raw_tw[0].keys()))

    # Augment seam_leads with any cross-panel AK anchor triggers
    seen_seams = {(r["a"], r["b"]) for r in seam_leads}
    for r in raw_ml + raw_tl:
        if r["scope"] != "cross_panel":
            continue
        if int(r["trigger"]) == 1 or int(r["reproducible"]) == 1:
            pk = tuple(sorted((r["a"], r["b"])))
            if pk not in seen_seams:
                seen_seams.add(pk)
                fid = pk[0] if pk[0] in focal_set else pk[1]
                pid = pk[1] if fid == pk[0] else pk[0]
                seam_leads.append(dict(
                    a=pk[0], b=pk[1], focal_id=fid, partner_id=pid,
                    partner_panel=r["panel_b"] if pid == r["b"] else r["panel_a"],
                    focal_country=r["country_a"] if fid == r["a"] else r["country_b"],
                    focal_site=r["site_a"] if fid == r["a"] else r["site_b"],
                    partner_country=r["country_b"] if pid == r["b"] else r["country_a"],
                    partner_site=r["site_b"] if pid == r["b"] else r["site_a"],
                    km=r["km"], date_a=r["date_a"], date_b=r["date_b"], date_gap_yr=r["date_gap_yr"],
                    ov_all=r["overlap"], ov_tv=r["tv"], r_all=r["ratio"], r_tv=r["ratio_tv"],
                    z_all=r["z"], z_tv=r["z_tv"], identity_hold="0",
                    source="regional_ak_anchor_trigger",
                ))
    write_tsv(args.out / "seam_leads.tsv", seam_leads, [
        "a", "b", "focal_id", "partner_id", "partner_panel", "focal_country", "focal_site",
        "partner_country", "partner_site", "km", "date_a", "date_b", "date_gap_yr",
        "ov_all", "ov_tv", "r_all", "r_tv", "z_all", "z_tv", "identity_hold", "source",
    ])

    # 4. Build standalone panel.jsonl under strict conservative within-site surface rules
    mw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_mw if w["a"] in focal_set and w["b"] in focal_set}
    tw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_tw if w["a"] in focal_set and w["b"] in focal_set}
    ml_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in out_ml if r["a"] in focal_set and r["b"] in focal_set}
    tl_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in out_tl if r["a"] in focal_set and r["b"] in focal_set}

    clean_lbl = lambda s: re.sub(r"\s+", " ", (s or "")).strip()
    panel_rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name=panel_title,
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=file_sha256(args.out / "inputs.tsv"),
            measurements=file_sha256(args.out / "main_leads.tsv"),
            protocol=f"study64-{panel_name}-surface-within-site-12cm-tvgated-v1",
        )
    ]
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        rev_parts = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p.get("warnings", "") not in ("", "..", "n/a"):
            rev_parts.append("archive warning")
        if p.get("dup_cluster"):
            rev_parts.append(f"collapsed within-cohort duplicate cluster {p['dup_cluster']}")
        if p.get("qc_flags") and "mt_discordant" in p["qc_flags"]:
            rev_parts.append("mt-discordant duplicate cluster")
        panel_rows.append(dict(
            kind="person",
            id=gid,
            master_id=clean_lbl(p["master_id"]),
            date=clean_lbl(p["date"]),
            mean_ce=str(p["mean_ce"]),
            site=clean_lbl(p["locality"]),
            assay=clean_lbl(p["assay"]),
            archive_assessment=clean_lbl(p["assessment"]),
            review=", ".join(rev_parts) if rev_parts else "none",
            root=True,
            reserved=False,
        ))

    def votes_match_11(r: dict) -> bool:
        vf, vr = str(r["priority_votes_fwd"]), str(r["priority_votes_rev"])
        return (
            vf not in ("NA", "", "-")
            and vf == vr
            and r["priority_window_fwd"] == r["priority_window_rev"]
            and int(vf) >= 11
        )

    def tv_confirmed_12cm(pk: tuple[str, str]) -> bool:
        rt = tl_by_pair.get(pk)
        wt = tw_by_pair.get(pk)
        return (
            rt is not None and wt is not None
            and votes_match_11(rt)
            and int(wt["both_alleles_excess"]) == 1
            and float(wt["tv_observed"]) < float(wt["tv_expected"])
        )

    links: list[dict] = []
    link_pairs: set[tuple[str, str]] = set()
    link_meta: dict[tuple[str, str], tuple[int, str]] = {}
    parked_leads: dict[tuple[str, str], dict] = {}

    def park_lead(pk: tuple[str, str], reason: str, rm: dict | None, rt: dict | None) -> None:
        if pk in link_pairs:
            return
        if pk in parked_leads:
            if reason not in parked_leads[pk]["queue_reason"]:
                parked_leads[pk]["queue_reason"] += ";" + reason
            return
        ref = rm or rt
        pa, pb = focal_by_id[pk[0]], focal_by_id[pk[1]]
        parked_leads[pk] = dict(
            a=pk[0], b=pk[1],
            geo=ref["geo"],
            country_a=pa["country"], site_a=pa["site"],
            country_b=pb["country"], site_b=pb["site"],
            km=ref["km"], date_a=pa["date"], date_b=pb["date"], date_gap_yr=ref["date_gap_yr"],
            sex_a=pa["sex"], sex_b=pb["sex"], udg_a=pa["udg"], udg_b=pb["udg"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            aadr_relation=fam_by_pair.get(pk, ""),
            ov_all=rm["overlap"] if rm else rt["overlap"],
            ov_tv=rm["tv"] if rm else rt["tv"],
            main_r=rm["ratio"] if rm else "", main_z=rm["z"] if rm else "", main_ztv=rm["z_tv"] if rm else "",
            main_tr=rm["trigger"] if rm else "0", main_j=rm["joint"] if rm else "0",
            main_votes=f"{rm['priority_votes_fwd']}/{rm['priority_votes_rev']}" if rm else "",
            main_win=rm["priority_window_fwd"] if rm else "",
            tv_r=rt["ratio"] if rt else "", tv_z=rt["z"] if rt else "",
            tv_tr=rt["trigger"] if rt else "0", tv_j=rt["joint"] if rt else "0",
            tv_votes=f"{rt['priority_votes_fwd']}/{rt['priority_votes_rev']}" if rt else "",
            tv_win=rt["priority_window_fwd"] if rt else "",
            queue_reason=reason,
        )

    # Small-pocket deep-ancestry / drift guard:
    # Any focal individual showing a cross-site main trigger (e.g., Mesolithic CHG KK1/NEO281
    # against Satsurblia, or Cape York Mapoon against Weipa) sits in a small ancestry pocket
    # (< floor=50) whose leaf baseline may be compressed; park its within-site hits > 0.85
    # for Wave 5 local-peer validation instead of auto-promoting.
    cross_site_triggered_ids: set[str] = set()
    for pk, r in ml_by_pair.items():
        if r["geo"] == "cross_site" and int(r["trigger"]) == 1:
            cross_site_triggered_ids.add(pk[0])
            cross_site_triggered_ids.add(pk[1])

    def small_pocket_guard_trips(pk: tuple[str, str], r_val: float, rtv_val: float) -> bool:
        pa, pb = focal_by_id[pk[0]], focal_by_id[pk[1]]
        is_deep_paleo = (int(pa["mean_ce"]) < -6000 or int(pb["mean_ce"]) < -6000)
        has_cs_trig = (pk[0] in cross_site_triggered_ids or pk[1] in cross_site_triggered_ids)
        if not (is_deep_paleo or has_cs_trig):
            return False
        # Only unmistakable close kin (<= 0.85 on both all & TV) bypasses small-pocket parking
        return not (r_val <= 0.85 and rtv_val <= 0.85)

    # Tier 1: strict within-site main Adaptive Kinship 12 cM
    n_t1 = 0
    for pk, r in sorted(ml_by_pair.items()):
        w = mw_by_pair.get(pk)
        pa, pb = focal_by_id[pk[0]], focal_by_id[pk[1]]
        same_site = (r["geo"] == "within_site")
        site_key = (pa["country"], pa["site"])
        passes_win = (
            w is not None
            and int(r["trigger"]) == 1
            and int(r["joint"]) == 1
            and votes_match_11(r)
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
        )
        if passes_win and same_site and int(r["date_gap_yr"]) <= 100:
            s_med_m = site_med_main.get(site_key, 1.0)
            s_med_t = site_med_tv.get(site_key, 1.0)
            both_comp_near_med = (
                site_key in compressed_main_sites and site_key in compressed_tv_sites
                and (float(r["ratio"]) > s_med_m - 0.05 or float(r["ratio_tv"]) > s_med_t - 0.05)
            )
            if small_pocket_guard_trips(pk, float(r["ratio"]), float(r["ratio_tv"])):
                park_lead(pk, "small_pocket_drift_guard_deferred_wave5", r, tl_by_pair.get(pk))
            elif both_comp_near_med:
                park_lead(pk, "compressed_site_near_site_median_deferred_wave5", r, tl_by_pair.get(pk))
            elif site_key in compressed_main_sites and not tv_confirmed_12cm(pk):
                park_lead(pk, "compressed_site_unconfirmed_tv", r, tl_by_pair.get(pk))
            else:
                c, x, y = w["window"].split(":")
                links.append(dict(
                    kind="link", a=pk[0], b=pk[1],
                    ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                    span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
                ))
                link_pairs.add(pk)
                link_meta[pk] = (int(r["overlap"]), f"Study 64 ({panel_name}) main adaptive 20-seed stability (within-site)")
                n_t1 += 1
        elif passes_win and not same_site:
            park_lead(pk, "cross_site_reproducible_deferred_wave5", r, tl_by_pair.get(pk))
        elif passes_win and int(r["date_gap_yr"]) > 100:
            park_lead(pk, "date_gap_gt100_reproducible_deferred_wave5", r, tl_by_pair.get(pk))
        elif int(r["trigger"]) == 1:
            reason = "cross_site_trigger_deferred_wave5" if not same_site else "within_site_trigger_no_12cm_segment"
            park_lead(pk, reason, r, tl_by_pair.get(pk))
        elif not same_site and int(r["reproducible"]) == 1:
            park_lead(pk, "cross_site_relaxed_reproducible_deferred_wave5", r, tl_by_pair.get(pk))
        elif not same_site and float(r["z"]) >= 4.0 and float(r["z_tv"]) >= 2.5:
            park_lead(pk, "cross_site_relaxed_z_deferred_wave5", r, tl_by_pair.get(pk))

    # Tier 2: within-site tv_only quarantine rescue (main quarantined/absent, tv_only triggers + joint + >=12 cM)
    n_t2 = 0
    for pk, rt in sorted(tl_by_pair.items()):
        if pk in link_pairs:
            continue
        rm = ml_by_pair.get(pk)
        wt = tw_by_pair.get(pk)
        pa = focal_by_id[pk[0]]
        site_key = (pa["country"], pa["site"])
        same_site = (rt["geo"] == "within_site")
        main_quarantined_or_absent = (rm is None) or (int(rm["trigger"]) == 1) or (rm.get("original") == "quarantine")
        tv_ok = (
            wt is not None
            and int(rt["trigger"]) == 1
            and int(rt["joint"]) == 1
            and int(rt["reproducible"]) == 1
            and votes_match_11(rt)
            and int(wt["both_alleles_excess"]) == 1
            and float(wt["tv_observed"]) < float(wt["tv_expected"])
        )
        if tv_ok and same_site and main_quarantined_or_absent and int(rt["date_gap_yr"]) <= 100 and site_key not in compressed_tv_sites:
            if small_pocket_guard_trips(pk, float(rt["ratio"]), float(rt["ratio_tv"])):
                park_lead(pk, "small_pocket_tv_drift_guard_deferred_wave5", rm, rt)
            else:
                c, x, y = wt["window"].split(":")
                links.append(dict(
                    kind="link", a=pk[0], b=pk[1],
                    ref=f"tv_only_windows.tsv/{wt['a']}/{wt['b']}",
                    span=[int(c), int(wt["start_bp"]), int(wt["end_bp"]), x, y],
                ))
                link_pairs.add(pk)
                parked_leads.pop(pk, None)
                link_meta[pk] = (int(rt["overlap"]), f"Study 64 ({panel_name}) tv_only quarantine rescue (within-site)")
                n_t2 += 1
        elif tv_ok and not same_site:
            park_lead(pk, "cross_site_tv_reproducible_deferred_wave5", rm, rt)
        elif tv_ok and int(rt["date_gap_yr"]) > 100:
            park_lead(pk, "date_gap_gt100_tv_reproducible_deferred_wave5", rm, rt)
        elif int(rt["trigger"]) == 1 or (wt is not None and int(rt["reproducible"]) == 1 and votes_match_11(rt)):
            reason = "cross_site_tv_lead_deferred_wave5" if not same_site else "within_site_tv_lead_deferred_wave5"
            park_lead(pk, reason, rm, rt)

    # Guard: strictly verify zero cross-site links in surface panel.jsonl
    for lk in links:
        require(focal_by_id[lk["a"]]["site"] == focal_by_id[lk["b"]]["site"], f"Surface pass must not auto-promote cross-site link: {lk}")

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    panel_rows.extend(links)
    panel = Panel(panel_rows)
    panel_path = args.out / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_people), "Panel.read round-trip failed")

    # 5. Write distant_leads.tsv (all parked focal leads for Wave 5)
    dl_rows = sorted(
        parked_leads.values(),
        key=lambda r: (r["geo"] == "within_site", -(float(r["main_ztv"] or r["tv_z"] or 0)), -(float(r["main_z"] or 0))),
    )
    dl_fields = [
        "a", "b", "geo", "country_a", "site_a", "country_b", "site_b", "km", "date_a", "date_b",
        "date_gap_yr", "sex_a", "sex_b", "udg_a", "udg_b", "y_a", "y_b", "mt_a", "mt_b",
        "aadr_relation", "ov_all", "ov_tv", "main_r", "main_z", "main_ztv", "main_tr", "main_j",
        "main_votes", "main_win", "tv_r", "tv_z", "tv_tr", "tv_j", "tv_votes", "tv_win", "queue_reason",
    ]
    write_tsv(args.out / "distant_leads.tsv", dl_rows, dl_fields)

    # 6. Export evidence.jsonl (births + screen_segment + recorded + lead arms)
    ev_rows: list[dict] = []
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        src_str = "AADR v66.p1 calendar bounds with age 0 to 100" if p.get("source_dataset", "AADR_v66.p1") == "AADR_v66.p1" else f"{p['source_dataset']} calendar bounds with age 0 to 100"
        ev_rows.append(dict(
            kind="birth", release=panel.digest, person=gid,
            early=int(p["early"]) - 100, late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"), source=src_str,
        ))

    seen_arms: set[tuple[str, str]] = set()
    for lk in links:
        pk = (lk["a"], lk["b"])
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        ov_n, src_lbl = link_meta[pk]
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=pk[0], b=pk[1],
            evidence="screen_segment", parent="unknown", copy="unknown",
            detection=None, markers=ov_n, source=src_lbl,
        ))

    n_recorded = 0
    for pk, rel_lbl in sorted(fam_by_pair.items()):
        if pk in seen_arms or pk[0] not in focal_set or pk[1] not in focal_set:
            continue
        rm, rt = ml_by_pair.get(pk), tl_by_pair.get(pk)
        is_tr = (
            (rm is not None and (rm["trigger"] == "1" or rm["reproducible"] == "1"))
            or (rt is not None and (rt["trigger"] == "1" or rt["reproducible"] == "1"))
        )
        if is_tr:
            ov_n = int(rm["overlap"]) if rm else int(rt["overlap"])
            ev_rows.append(dict(
                kind="arm", release=panel.digest, a=pk[0], b=pk[1],
                evidence="recorded", parent="unknown", copy="unknown",
                detection=None, markers=ov_n,
                source=f"AADR v66.p1 {rel_lbl} supported by Study 64 surface trigger (pending Wave 5 deep check)",
            ))
            seen_arms.add(pk)
            n_recorded += 1

    n_lead_arms = 0
    for pk, dr in sorted(parked_leads.items()):
        if pk in seen_arms:
            continue
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=pk[0], b=pk[1],
            evidence="lead", parent="unknown", copy="unknown",
            detection=None, markers=int(dr["ov_all"]),
            source=f"Study 64 ({panel_name}) surface-pass lead queued for Wave 5 ({dr['queue_reason']})",
        ))
        seen_arms.add(pk)
        n_lead_arms += 1

    ev_path = args.out / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")

    # 7. Connected-component cluster inventory (links + recorded arms only; exclude unverified lead arms from clusters)
    adj: dict[str, set[str]] = defaultdict(set)
    for a, b in link_pairs:
        adj[a].add(b)
        adj[b].add(a)
    for pk in fam_by_pair:
        if pk in seen_arms and pk not in link_pairs and pk not in parked_leads:
            adj[pk[0]].add(pk[1])
            adj[pk[1]].add(pk[0])

    visited: set[str] = set()
    cluster_rows: list[dict] = []
    for node in sorted(adj):
        if node in visited:
            continue
        comp, q = [], [node]
        visited.add(node)
        while q:
            u = q.pop()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        comp.sort()
        c_set = set(comp)
        n_lk = sum(1 for a, b in link_pairs if a in c_set and b in c_set)
        sites = sorted({focal_by_id[u]["site"] for u in comp})
        ctrys = sorted({focal_by_id[u]["country"] for u in comp})
        ces = [int(focal_by_id[u]["mean_ce"]) for u in comp]
        cluster_rows.append(dict(
            cluster_id="", size=len(comp), n_links=n_lk, cross_site=int(len(sites) > 1),
            countries=",".join(ctrys), sites="; ".join(sites),
            date_span_ce=f"{min(ces)}..{max(ces)}", members=",".join(comp),
        ))
    cluster_rows.sort(key=lambda r: (-r["size"], -r["n_links"], r["members"]))
    for i_c, r in enumerate(cluster_rows, 1):
        r["cluster_id"] = f"{cluster_prefix}_C{i_c:03d}"
    write_tsv(args.out / "clusters.tsv", cluster_rows, [
        "cluster_id", "size", "n_links", "cross_site", "countries", "sites", "date_span_ce", "members",
    ])

    # 8. Monotonic trees.tsv
    t_before, t_after, y_add, mt_add, mt_unm = extend_trees(args.base_trees, args.refs, focal_people, args.out / "trees.tsv")

    # 9. Summary row
    n_xp_dups = sum(1 for r in people_all if r["group"] == "duplicate_cross_panel")
    n_ctrl_trig = sum(
        1 for pk in fam_by_pair
        if (pk in ml_by_pair and (ml_by_pair[pk]["trigger"] == "1" or ml_by_pair[pk]["reproducible"] == "1"))
        or (pk in tl_by_pair and (tl_by_pair[pk]["trigger"] == "1" or tl_by_pair[pk]["reproducible"] == "1"))
    )
    summary_row = dict(
        panel=panel_name,
        base_registry_release=gn_rel,
        candidates_pre_dup=len(people_all),
        focal_people=len(focal_people),
        excluded_total=len(excl_rows),
        cross_panel_duplicates=n_xp_dups,
        within_cohort_duplicate_clusters=len(dup_cl_rows),
        compressed_sites_main=len(compressed_main_sites),
        aadr_family_controls=len(fam_by_pair),
        aadr_controls_triggered=n_ctrl_trig,
        panel_links_total=len(links),
        panel_links_tier1_main=n_t1,
        panel_links_tier2_tv_rescue=n_t2,
        panel_links_cross_site=0,
        evidence_arms_total=len(seen_arms),
        evidence_arms_screen_segment=len(links),
        evidence_arms_recorded=n_recorded,
        evidence_arms_lead=n_lead_arms,
        parked_distant_leads=len(dl_rows),
        parked_cross_site_leads=sum(1 for r in dl_rows if r["geo"] == "cross_site"),
        parked_seam_leads=len(seam_leads),
        clusters_total=len(cluster_rows),
        clustered_people=sum(r["size"] for r in cluster_rows),
        trees_before=t_before,
        trees_after=t_after,
        trees_y_added=y_add,
        trees_mt_added=mt_add,
        trees_mt_unmapped=mt_unm,
        panel_digest=panel.digest,
    )
    write_tsv(args.out / "panel_summary.tsv", [summary_row])
    print(f"Exported {panel_name}:", json.dumps(summary_row, indent=2))


if __name__ == "__main__":
    main()
