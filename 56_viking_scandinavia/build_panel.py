#!/usr/bin/env python3
"""Export curated Study 56 (56_viking_scandinavia/) tables, standalone portable
genetic-networks main panel (panel.jsonl + evidence.jsonl), companion cross-panel
canonical-registry-v1 seam evidence layer (seam_evidence_layer.jsonl), and monotonic
trees.tsv extension for the Viking-Age & Early Medieval Nordic-Baltic horizon.

All paths are supplied via CLI flags; no private or machine-specific paths are embedded.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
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


def extend_trees(
    base_trees: Path,
    refs_dir: Path,
    focal_people: list[dict],
    out_path: Path,
) -> tuple[int, int, int, int, int]:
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

    out_rows = [
        dict(system=s, branch=b, parent=par, depth=dep)
        for (s, b), (par, dep) in sorted(nodes.items())
    ]
    write_tsv(out_path, out_rows, ["system", "branch", "parent", "depth"])
    print(
        f"Extended trees.tsv monotonically: {n_before} -> {len(out_rows)} "
        f"(Y=+{added['Y']}, mt=+{added['mt']}, remaining_unmapped_mt={len(mt_unmapped)}: {sorted(mt_unmapped)[:10]})"
    )
    return n_before, len(out_rows), added["Y"], added["mt"], len(mt_unmapped)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--gn-current", type=Path, required=True, help="genetic-networks/current release dir")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    ap.add_argument("--pilot-dir", type=Path, required=True, help="01_viking_age_pilot/outputs directory")
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Public AADR v66.p1 .anno")
    ap.add_argument("--aadr-snp", type=Path, default=None, help="Optional local path to AADR v66.p1 2M compatibility .snp")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    reg = args.work / "regional_out"
    s2_root = args.work / "stage2"
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Provenance inputs.tsv (strictly public accessions & repo-relative paths)
    gn_rel = args.gn_current.resolve().name
    in_specs = [
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 doi:10.7910/DVN/FFIDCW", args.aadr_anno),
        ("genetic-networks_28panel_merged.jsonl", f"genetic-networks release {gn_rel}", args.gn_current / "merged.jsonl"),
        ("genetic-networks_28panel_trees.tsv", f"genetic-networks release {gn_rel}", args.gn_current / "context/merged/trees.tsv"),
        ("01_viking_age_pilot/outputs/viking_roster.tsv", "Study 1 AADR v66.p1 Viking-Age roster", args.pilot_dir / "viking_roster.tsv"),
        ("01_viking_age_pilot/outputs/c1_ibd_tracts.tsv", "Study 1 GLIMPSE2/ancIBD tracts for VK20.SG x wes056.SG", args.pilot_dir / "c1_ibd_tracts.tsv"),
    ]
    in_rows = [
        dict(input_id=name, public_source_accession=src, size_bytes=p.stat().st_size, sha256=file_sha256(p))
        for name, src, p in in_specs
    ]
    if args.aadr_snp is not None and args.aadr_snp.is_file():
        snp_sz, snp_sha = args.aadr_snp.stat().st_size, file_sha256(args.aadr_snp)
    else:
        snp_sz, snp_sha = 78342453, "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
    in_rows.insert(1, dict(
        input_id="v66.p1_2M_compatibility.aadr.patch.PUB.snp",
        public_source_accession="AADR v66.p1 2M compatibility SNP map (doi:10.7910/DVN/FFIDCW)",
        size_bytes=snp_sz,
        sha256=snp_sha,
    ))
    write_tsv(args.out / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    # 2. People (579 >=20k: 575 focal + 4 duplicate_within_pkg), excluded.tsv, identity.tsv, duplicate_clusters.tsv
    # Align `y` strictly with AADR v66.p1 col 34 automatic Y calls (preserving archive lineage fidelity)
    aadr_y_auto: dict[str, str] = {}
    with args.aadr_anno.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fn = rd.fieldnames or []
        for row in rd:
            aadr_y_auto[row[fn[0]].strip()] = row[fn[34]].strip()
    people_all = [{k: v.strip() for k, v in r.items()} for r in read_tsv(reg / "people_all579.tsv")]
    for p in people_all:
        if p["genetic_id"] in aadr_y_auto:
            p["y"] = aadr_y_auto[p["genetic_id"]]
    people_all.sort(key=lambda r: (r["group"] != "focal", r["country"], r["site"], r["genetic_id"]))
    write_tsv(args.out / "people.tsv", people_all)

    focal_people = [r for r in people_all if r["group"] == "focal"]
    focal_by_id = {r["genetic_id"]: r for r in focal_people}
    focal_set = set(focal_by_id)
    require(len(focal_people) == 575, f"Expected 575 unique focal individuals, got {len(focal_people)}")

    dup_cl_rows = read_tsv(reg / "duplicate_clusters.tsv")
    id_rows = read_tsv(reg / "identity.tsv")
    write_tsv(args.out / "duplicate_clusters.tsv", dup_cl_rows)
    write_tsv(args.out / "identity.tsv", id_rows)

    pre_excl = read_tsv(args.work / "excluded_pre_dup.tsv")
    excl_rows = list(pre_excl)
    for r in people_all:
        if r["group"] == "duplicate_within_pkg":
            excl_rows.append(dict(
                genetic_id=r["genetic_id"],
                master_id=r["master_id"],
                country=r["country"],
                site=r["site"],
                snps_1240k=r["snps_1240k"],
                publication=r["publication"],
                reason="duplicate_within_cohort",
                detail=f"cluster={r['dup_cluster']};representative={r['primary_rep']}",
            ))
    excl_rows.sort(key=lambda r: (r["reason"], r["country"], r["genetic_id"]))
    write_tsv(args.out / "excluded.tsv", excl_rows)

    # 3. Fit tables, within-site baseline audit, main & tv_only leads/windows
    write_tsv(args.out / "main_fit.tsv", read_tsv(reg / "main_fit.tsv"))
    write_tsv(args.out / "tv_only_fit.tsv", read_tsv(reg / "tv_only_fit.tsv"))

    ws_main = read_tsv(reg / "main_within_site_baselines.tsv")
    ws_tv = {(r["country"], r["site"]): r for r in read_tsv(reg / "tv_only_within_site_baselines.tsv")}
    ws_comb = []
    for r in ws_main:
        tr = ws_tv.get((r["country"], r["site"]), {})
        ws_comb.append(dict(
            country=r["country"],
            site=r["site"],
            n_focal=r["n_focal"],
            n_scored_pairs_main=r["n_scored_pairs"],
            main_median_ratio_all=r["median_ratio_all"],
            main_median_ratio_tv=r["median_ratio_tv"],
            tv_only_scored_pairs=tr.get("n_scored_pairs", "0"),
            tv_only_median_ratio=tr.get("median_ratio_all", "NA"),
            main_compressed_lt_099=r["compressed_lt_099"],
        ))
    write_tsv(args.out / "within_site_baselines.tsv", ws_comb)

    raw_ml = read_tsv(reg / "main_leads.tsv")
    raw_mw = read_tsv(reg / "main_windows.tsv")
    raw_tl = read_tsv(reg / "tv_only_leads.tsv")
    raw_tw = read_tsv(reg / "tv_only_windows.tsv")
    write_tsv(args.out / "main_leads.tsv", raw_ml)
    write_tsv(args.out / "main_windows.tsv", raw_mw)
    write_tsv(args.out / "tv_only_leads.tsv", raw_tl)
    write_tsv(args.out / "tv_only_windows.tsv", raw_tw)

    # 4. Assemble Stage-2 validation audit (53 global-peer + 10 Nordic-peer sensitivity) & tracts
    gn_people: dict[str, dict] = {}
    with (args.gn_current / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "person":
                gn_people[o["id"]] = o
    # Also read raw owning main panel person records so person_check matches exact panel fields (e.g. jewish omits master_id)
    gn_raw_master_id: dict[str, str | None] = {}
    for pfile in sorted(args.gn_current.glob("*.jsonl")):
        if pfile.name == "merged.jsonl":
            continue
        with pfile.open("r", encoding="utf-8") as f:
            for line in f:
                o = json.loads(line)
                if o.get("kind") == "person":
                    if o["id"] not in gn_raw_master_id or gn_raw_master_id[o["id"]] is None:
                        gn_raw_master_id[o["id"]] = o.get("master_id")
    gn_panels: dict[str, str] = {}
    gn_maps: dict[str, str] = {}
    for r in read_tsv(args.gn_current / "membership.tsv"):
        gn_panels[r["id"]] = r["panels"]
        gn_maps[r["id"]] = r["map_id"]

    s2_global: list[dict[str, str]] = []
    s2_tracts_global: list[dict[str, str]] = []
    peers_by_pair: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for s in range(4):
        d = s2_root / f"out_s{s}"
        s2_global.extend(read_tsv(d / "validation_summary.tsv"))
        for tr in read_tsv(d / "tracts.tsv"):
            tr2 = dict(tr)
            tr2["peer_pool"] = "global_non_minus"
            s2_tracts_global.append(tr2)
        for pr in read_tsv(d / "peers.tsv"):
            peers_by_pair[tuple(sorted((pr["a"], pr["b"])))].append(pr)

    s2_nordic_rows = read_tsv(s2_root / "out_nordic_sens/validation_summary.tsv")
    s2_nordic = {tuple(sorted((r["a"], r["b"]))): r for r in s2_nordic_rows}
    s2_tracts_nordic = []
    for tr in read_tsv(s2_root / "out_nordic_sens/tracts.tsv"):
        tr2 = dict(tr)
        tr2["peer_pool"] = "nordic_viking_bundle"
        s2_tracts_nordic.append(tr2)

    all_s2_tracts = s2_tracts_global + s2_tracts_nordic
    write_tsv(args.out / "stage2_tracts.tsv", all_s2_tracts)

    # Map curated Stage-2 verdict categories explicitly
    aadr_recorded_xpanel = {
        tuple(sorted(("VK153.SG", "VK154.SG"))): "AADR 2.0d Bodzia",
        tuple(sorted(("VK160.SG", "VK161.SG"))): "AADR 1.0d Kurevanikha",
        tuple(sorted(("I14540.AG", "I14541.AG"))): "AADR 1.0d father-daughter Rookery Hill",
        tuple(sorted(("I14540.AG", "I14534.AG"))): "AADR 2.5d Rookery Hill",
        tuple(sorted(("I11568.AG", "I20637.AG"))): "AADR 1.0d son-father Worth Matravers",
        tuple(sorted(("I11569.AG", "I11580.AG"))): "AADR 1.0d Worth Matravers",
        tuple(sorted(("I11576.AG", "I11578.AG"))): "AADR 1.0d Worth Matravers",
        tuple(sorted(("cambridgeshire942.SG", "cambridgeshire952.SG"))): "AADR 1.0d Cambridgeshire",
        tuple(sorted(("cambridgeshire934.SG", "cambridgeshire952.SG"))): "AADR 1.0d siblings Cambridgeshire",
        tuple(sorted(("SHE002.AG", "SHE006.AG"))): "AADR 2.0d Shekshovo-9",
    }
    xpanel_validated_links = {
        tuple(sorted(("VK144.SG", "VK279.SG"))),
        tuple(sorted(("VK153.SG", "VK156.SG"))),
        tuple(sorted(("VK20.SG", "wes056.SG"))),
    }
    xpanel_validated_leads = {
        tuple(sorted(("PCA0186.SG", "PCA0203.SG"))): "Stolarek Ląd 2nd-deg seam (GK onlyAB_2 +34.4/+9.4, 22/22 LOCO)",
        tuple(sorted(("PCA0155.SG", "PCA0156.SG"))): "Stolarek Markowice 1st-deg seam (GK onlyAB_1 +36.4/+9.4, 22/22 LOCO)",
        tuple(sorted(("PCA0246.SG", "PCA0247.SG"))): "Study 1 Rumin family 1st-deg seam (GK onlyAB_1 +20.6/+9.5, 22/22 LOCO)",
        tuple(sorted(("PCA0244.SG", "PCA0247.SG"))): "Study 1 Rumin family 2nd-deg seam (GK onlyAB_2/1 +12.5/+4.3, Study 1 Rdc=0.853)",
        tuple(sorted(("VK482.SG", "VK555.SG"))): "Salme ship-burial kin seam (pm=181.0 cM, GK onlyAB_4 +31.3/+18.3, 22/22 LOCO)",
    }
    within_4way_links = {
        tuple(sorted(("VK490.SG", "VK555.SG"))),
        tuple(sorted(("VK497.SG", "VK555.SG"))),
        tuple(sorted(("VK102.SG", "VK225.SG"))),
        tuple(sorted(("VK484.SG", "VK554.SG"))),
        tuple(sorted(("VK489.SG", "VK512.SG"))),
    }
    within_lead_arms = {
        tuple(sorted(("VK483.SG", "VK555.SG"))): "Salme brother-relative lead (pm=114.5/24.5 cM, GK onlyAB_4 +28.9/+11.0, 22/22 LOCO)",
        tuple(sorted(("VK485.SG", "VK555.SG"))): "Salme brother-relative lead (pm=214.5/21.0 cM, GK onlyAB_4 +45.6/+9.6, 22/22 LOCO)",
        tuple(sorted(("CGG_2_106778.SG", "VK288.SG"))): "Cross-study Bogøvej (1.1 km) lead (GK onlyAB_3 +36.7/+9.0, 22/22 LOCO)",
    }
    mixture_hold = tuple(sorted(("PCA0333.SG", "PCA0386.SG")))

    def panel_of(gid: str) -> str:
        if gid in focal_set:
            return "viking_scandinavia"
        return gn_panels.get(gid, "external")

    def site_of(gid: str) -> str:
        if gid in focal_by_id:
            return focal_by_id[gid]["site"]
        return gn_people.get(gid, {}).get("site", "external")

    s2_audit: list[dict] = []
    for r in s2_global:
        pk = tuple(sorted((r["a"], r["b"])))
        scope = "within_cohort" if (r["a"] in focal_set and r["b"] in focal_set) else "cross_panel"
        ps = peers_by_pair.get(pk, [])
        p_top = ",".join(f"{k}:{v}" for k, v in Counter(panel_of(x["peer_id"]) for x in ps).most_common(3))
        ns = s2_nordic.get(pk)
        if pk == mixture_hold:
            verdict = "cross_library_mixture_hold"
        elif pk in {tuple(sorted(("PCA0238.SG", "PCA0244.SG"))), tuple(sorted(("PCA0238.SG", "PCA0246.SG")))}:
            verdict = "unresolved_low_cov_shared_lane"
        elif pk in xpanel_validated_links:
            verdict = "validated_cross_panel_link"
        elif pk in aadr_recorded_xpanel:
            verdict = "validated_cross_panel_recorded"
        elif pk in xpanel_validated_leads:
            verdict = "validated_cross_panel_lead"
        elif pk in {tuple(sorted(("VK342.SG", "VK517.SG"))), tuple(sorted(("VK342.SG", "VK527.SG")))}:
            verdict = "validated_within_cohort_cross_site_link"
        elif pk in {tuple(sorted(("CGG_2_106787.SG", "CGG_2_106790_rmContam.SG"))), tuple(sorted(("CGG_2_107017.SG", "CGG_2_107019.SG")))}:
            verdict = "validated_within_cohort_20of20_link"
        elif pk in within_4way_links:
            verdict = "validated_within_cohort_4way_link"
        elif pk == tuple(sorted(("VK215.SG", "VK216.SG"))):
            verdict = "validated_within_cohort_recorded_low_ov"
        elif pk in within_lead_arms:
            verdict = "validated_within_cohort_lead"
        elif pk == tuple(sorted(("cambridgeshire933.SG", "cambridgeshire936.SG"))):
            verdict = "borderline_low_ov_unpromoted"
        else:
            verdict = "unrelated_background"

        s2_audit.append(dict(
            a=pk[0], b=pk[1],
            scope=scope,
            panel_a=panel_of(pk[0]), panel_b=panel_of(pk[1]),
            site_a=site_of(pk[0]), site_b=site_of(pk[1]),
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            global_peers_top3=p_top,
            global_4way_cm=r["total_4way_cm"],
            global_4way_tracts=r["n_tracts_4way"],
            global_zero_null_tv=r["zero_null_tracts_tv"],
            global_pm_all=r["pm_all_total12"],
            global_pm_tv=r["pm_tv_total12"],
            global_sub_med=r["genome_sub_median"],
            global_sub_both6=r["genome_sub_both6"],
            gk_best_all=r["gk_best_all"], gk_llr_all=r["gk_llr_all"],
            gk_best_tv=r["gk_best_tv"], gk_llr_tv=r["gk_llr_tv"],
            loco_all=r["loco_all"], loco_tv=r["loco_tv"],
            nordic_4way_cm=ns["total_4way_cm"] if ns else "",
            nordic_zero_null_tv=ns["zero_null_tracts_tv"] if ns else "",
            nordic_sub_med=ns["genome_sub_median"] if ns else "",
            nordic_gk_llr_tv=ns["gk_llr_tv"] if ns else "",
            verdict=verdict,
        ))

    s2_audit.sort(key=lambda x: (x["scope"] != "within_cohort", x["verdict"], -float(x["gk_llr_tv"])))
    write_tsv(args.out / "stage2_audit.tsv", s2_audit)

    # 5. Export standalone portable panel.jsonl (575 people, 22 measured >=12 cM links)
    mw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_mw if w["a"] in focal_set and w["b"] in focal_set}
    tw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_tw if w["a"] in focal_set and w["b"] in focal_set}
    ml_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_ml if r["a"] in focal_set and r["b"] in focal_set}
    tl_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tl if r["a"] in focal_set and r["b"] in focal_set}
    s2_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in s2_global}

    panel_rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name="Viking-Age & Early Medieval Nordic-Baltic Horizon (AADR v66.p1)",
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=file_sha256(args.out / "inputs.tsv"),
            measurements=file_sha256(args.out / "main_leads.tsv"),
            protocol="study56-viking-scandinavia-22-autosomes-12cm-tvgated-v1",
        )
    ]
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        rev_parts = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", "..", "n/a"):
            rev_parts.append("archive warning")
        panel_rows.append(dict(
            kind="person",
            id=gid,
            master_id=p["master_id"],
            date=p["date"],
            mean_ce=str(p["mean_ce"]),
            site=p["locality"],
            assay=p["assay"],
            archive_assessment=p["assessment"],
            review=", ".join(rev_parts) if rev_parts else "none",
            root=True,
            reserved=False,
        ))

    links: list[dict] = []
    link_pairs: set[tuple[str, str]] = set()
    link_meta: dict[tuple[str, str], tuple[int, str]] = {}

    # 5a. 15 strict main+tv_only 20/20 within-site Adaptive Kinship 12 cM links
    n_main_links = 0
    for pk, r in sorted(ml_by_pair.items()):
        w = mw_by_pair.get(pk)
        if w is None:
            continue
        pv_f, pv_r = r["priority_votes_fwd"], r["priority_votes_rev"]
        votes_ok = (
            str(pv_f) not in ("NA", "", "-")
            and str(pv_f) == str(pv_r)
            and r["priority_window_fwd"] == r["priority_window_rev"]
            and int(pv_f) >= 11
        )
        if (
            int(r["trigger"]) == 1
            and int(r["joint"]) == 1
            and votes_ok
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) <= 100
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=pk[0],
                b=pk[1],
                ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_pairs.add(pk)
            link_meta[pk] = (int(r["overlap"]), "Study 56 Viking Scandinavia main + tv_only adaptive 20-seed stability")
            n_main_links += 1

    # 5b. 2 cross-site Öland x Skomsta links (VK342 x VK517, VK342 x VK527) passing tv_only 18-20/20 both_alleles_excess==1 + Stage-2 0/135-null 4-way + Study 1 diploid IBD
    n_tv_cs_links = 0
    for pk in sorted((("VK342.SG", "VK517.SG"), ("VK342.SG", "VK527.SG"))):
        require(pk not in link_pairs, f"Duplicate cross-site link {pk}")
        w = tw_by_pair[pk]
        r_m = ml_by_pair[pk]
        r_t = tl_by_pair[pk]
        require(
            int(w["both_alleles_excess"]) == 1
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(r_t["priority_votes_fwd"]) == int(r_t["priority_votes_rev"]) >= 18,
            f"tv_only cross-site gate failed on {pk}",
        )
        c, x, y = w["window"].split(":")
        links.append(dict(
            kind="link",
            a=pk[0],
            b=pk[1],
            ref=f"tv_only_windows.tsv/{w['a']}/{w['b']}",
            span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
        ))
        link_pairs.add(pk)
        link_meta[pk] = (
            int(r_m["overlap"]),
            "Study 56 tv_only adaptive 18-20/20 window + Stage-2 0/135-null 4-way TV IBD (Study 1 C2/C3 control)",
        )
        n_tv_cs_links += 1

    # 5c. 5 Stage-2 0/135-null 4-way TV pHMM-validated within-site links (Salme & Hofstaðir)
    n_4way_links = 0
    tract_by_pair: dict[tuple[str, str], dict[str, str]] = {}
    # Prefer global_non_minus tract when present, else nordic_viking_bundle
    for tr in s2_tracts_global:
        pk = tuple(sorted((tr["a"], tr["b"])))
        if pk in within_4way_links and int(tr["null_le_pair_tv"]) == 0 and Decimal(tr["length_cm"]) >= Decimal("12"):
            prev = tract_by_pair.get(pk)
            if prev is None or Decimal(tr["length_cm"]) > Decimal(prev["length_cm"]):
                tract_by_pair[pk] = tr
    for tr in s2_tracts_nordic:
        pk = tuple(sorted((tr["a"], tr["b"])))
        if pk in within_4way_links and pk not in tract_by_pair and int(tr["null_le_pair_tv"]) == 0 and Decimal(tr["length_cm"]) >= Decimal("12"):
            tract_by_pair[pk] = tr

    for pk in sorted(within_4way_links):
        require(pk in tract_by_pair and pk not in link_pairs, f"Missing 4-way tract for {pk}")
        tr = tract_by_pair[pk]
        links.append(dict(
            kind="link",
            a=pk[0],
            b=pk[1],
            ref=f"stage2_tracts.tsv/{pk[0]}/{pk[1]}/chr{tr['chrom']}",
            span=[int(tr["chrom"]), int(tr["start_bp"]), int(tr["end_bp"]), tr["start_cm"], tr["end_cm"]],
        ))
        link_pairs.add(pk)
        ov_n = int(s2_by_pair[pk]["ov_all"])
        link_meta[pk] = (
            ov_n,
            f"Study 56 Stage-2 0/135-null 4-way TV tract ({tr['peer_pool']}, {tr['length_cm']} cM)",
        )
        n_4way_links += 1

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    panel_rows.extend(links)
    panel = Panel(panel_rows)
    panel_path = args.out / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == 575, "Panel.read round-trip failed")

    # 6. Export evidence.jsonl (575 births + 22 screen_segment + 1 recorded + 3 lead = 26 arms)
    ev_rows: list[dict] = []
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        ev_rows.append(dict(
            kind="birth",
            release=panel.digest,
            person=gid,
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source="AADR v66.p1 calendar bounds with age 0 to 100",
        ))

    seen_arms: set[tuple[str, str]] = set()
    for lk in links:
        pk = (lk["a"], lk["b"])
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        ov_n, src_lbl = link_meta[pk]
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=pk[0],
            b=pk[1],
            evidence="screen_segment",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=ov_n,
            source=src_lbl,
        ))

    # Recorded low-overlap Gerdrup 1st-degree pair VK215.SG x VK216.SG
    gerdrup_pk = ("VK215.SG", "VK216.SG")
    require(gerdrup_pk not in seen_arms, "Gerdrup already armed")
    seen_arms.add(gerdrup_pk)
    ev_rows.append(dict(
        kind="arm",
        release=panel.digest,
        a=gerdrup_pk[0],
        b=gerdrup_pk[1],
        evidence="recorded",
        parent="unknown",
        copy="unknown",
        detection=None,
        markers=int(s2_by_pair[gerdrup_pk]["ov_all"]),
        source="AADR v66.p1 1.0d Gerdrup (confirmed Stage-2 GK onlyAB_1 +18.0/+4.9, 22/22 LOCO)",
    ))

    # 3 conservative within-cohort Stage-2 lead arms
    for pk, desc in sorted(within_lead_arms.items()):
        require(pk not in seen_arms, f"Lead already armed: {pk}")
        seen_arms.add(pk)
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=pk[0],
            b=pk[1],
            evidence="lead",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(s2_by_pair[pk]["ov_all"]),
            source=f"Study 56 Stage-2 {desc}",
        ))

    ev_path = args.out / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")

    # 7. Export companion cross-panel canonical-registry-v1 seam_evidence_layer.jsonl
    seam_links: list[dict] = []
    seam_arms: list[dict] = []
    seam_people: set[str] = set()

    # 7a. VK144.SG x VK279.SG (Oxford x Galgedil, Study 1 K1): main 20/20 both=1 window
    k1_w = next(w for w in raw_mw if tuple(sorted((w["a"], w["b"]))) == ("VK144.SG", "VK279.SG"))
    require(int(k1_w["both_alleles_excess"]) == 1, "K1 main window both_alleles_excess != 1")
    c, x, y = k1_w["window"].split(":")
    seam_links.append(dict(
        kind="link", a="VK144.SG", b="VK279.SG",
        ref="study56/seam_vk144_vk279_ak12cm",
        span=[int(c), int(k1_w["start_bp"]), int(k1_w["end_bp"]), x, y],
    ))
    seam_arms.append(dict(
        kind="arm", a="VK144.SG", b="VK279.SG",
        evidence="screen_segment", parent="unknown", copy="unknown", detection=None,
        markers=int(s2_by_pair[("VK144.SG", "VK279.SG")]["ov_all"]),
        source="Study 56 cross-panel seam (Oxford x Galgedil 868.5 km, 20/20 main+tv_only, 117.1 cM 0/135-null 4-way, Study 1 K1)",
    ))
    seam_people.update(("VK144.SG", "VK279.SG"))

    # 7b. VK153.SG x VK156.SG (Bodzia 1st-degree father-son): tv_only 20/20 both=1 window
    bd_w = next(w for w in raw_tw if tuple(sorted((w["a"], w["b"]))) == ("VK153.SG", "VK156.SG"))
    require(int(bd_w["both_alleles_excess"]) == 1, "Bodzia tv_only window both_alleles_excess != 1")
    c, x, y = bd_w["window"].split(":")
    seam_links.append(dict(
        kind="link", a="VK153.SG", b="VK156.SG",
        ref="study56/seam_vk153_vk156_tv12cm",
        span=[int(c), int(bd_w["start_bp"]), int(bd_w["end_bp"]), x, y],
    ))
    seam_arms.append(dict(
        kind="arm", a="VK153.SG", b="VK156.SG",
        evidence="screen_segment", parent="unknown", copy="unknown", detection=None,
        markers=int(s2_by_pair[("VK153.SG", "VK156.SG")]["ov_all"]),
        source="Study 56 cross-panel seam (Bodzia 1.0d father-son, 20/20 tv_only, 155.0 cM 0/135-null 4-way, GK +272.6/+70.1)",
    ))
    seam_people.update(("VK153.SG", "VK156.SG"))

    # 7c. VK20.SG x wes056.SG (Staraya-Ladoga x Västerhus 1,002.4 km, Study 1 C1): 8 clean non-MHC >=12 cM ancIBD tracts
    c1_tracts = [
        t for t in read_tsv(args.pilot_dir / "c1_ibd_tracts.tsv")
        if t["engine"] == "ancIBD_v0.8" and t["chrom"].isdigit() and Decimal(t["len_cm"]) >= Decimal("12")
    ]
    c1_clean = []
    for t in c1_tracts:
        ch, sbp, ebp = int(t["chrom"]), int(t["start_bp"]), int(t["end_bp"])
        if ch == 6 and not (ebp < 25_000_000 or sbp > 35_000_000):
            continue
        c1_clean.append(t)
    require(len(c1_clean) == 8, f"Expected 8 non-MHC >=12 cM ancIBD tracts for VK20 x wes056, got {len(c1_clean)}")
    for idx_t, t in enumerate(c1_clean, 1):
        seam_links.append(dict(
            kind="link", a="VK20.SG", b="wes056.SG",
            ref=f"study1_c1/ancibd_chr{t['chrom']}_{idx_t}",
            span=[int(t["chrom"]), int(t["start_bp"]), int(t["end_bp"]), t["start_cm"], t["end_cm"]],
        ))
    seam_arms.append(dict(
        kind="arm", a="VK20.SG", b="wes056.SG",
        evidence="screen_segment", parent="unknown", copy="unknown", detection=None,
        markers=int(s2_by_pair[("VK20.SG", "wes056.SG")]["ov_all"]),
        source="Study 1 & 56 cross-panel seam (Staraya-Ladoga x Västerhus 1,002.4 km, 8 ancIBD >=12 cM tracts 205.1 cM + kindred-1 Mendelian trio + GK 22/22 LOCO)",
    ))
    seam_people.update(("VK20.SG", "wes056.SG"))

    # Verify zero map conflicts on all seam_links external endpoints
    for lk in seam_links:
        for who in (lk["a"], lk["b"]):
            if who not in focal_set:
                mp = gn_maps.get(who, "")
                require(mp in ("", "grch37_1240k_std"), f"Map conflict on cross-panel link endpoint {who}: {mp}")

    # 7d. 10 AADR-recorded & Stage-2 22/22 LOCO-validated cross-panel arms
    for pk, desc in sorted(aadr_recorded_xpanel.items()):
        seam_arms.append(dict(
            kind="arm", a=pk[0], b=pk[1],
            evidence="recorded", parent="unknown", copy="unknown", detection=None,
            markers=int(s2_by_pair[pk]["ov_all"]),
            source=f"Study 56 cross-panel seam ({desc}, GK {s2_by_pair[pk]['gk_best_all']}/{s2_by_pair[pk]['gk_best_tv']} 22/22 LOCO)",
        ))
        seam_people.update(pk)

    # 7e. 5 Stage-2 validated unannotated cross-panel lead arms
    for pk, desc in sorted(xpanel_validated_leads.items()):
        seam_arms.append(dict(
            kind="arm", a=pk[0], b=pk[1],
            evidence="lead", parent="unknown", copy="unknown", detection=None,
            markers=int(s2_by_pair[pk]["ov_all"]),
            source=f"Study 56 cross-panel seam ({desc})",
        ))
        seam_people.update(pk)

    # 7f. 1 explicit hold arm for Study 1 cross-library mixture PCA0333.SG x PCA0386.SG
    seam_arms.append(dict(
        kind="arm", a=mixture_hold[0], b=mixture_hold[1],
        evidence="hold", parent="unknown", copy="unknown", detection=None,
        markers=int(s2_by_pair[mixture_hold]["ov_all"]),
        source="Study 1 & 56 cross-panel hold (Ostrów Lednicki x Santok ~40% male chrX cross-library mixture; do not link)",
    ))
    seam_people.update(mixture_hold)

    # Build person_check records for all referenced people in seam_evidence_layer.jsonl
    seam_rows: list[dict] = [
        dict(
            kind="evidence_layer",
            schema=1,
            name="Viking Scandinavia Cross-Panel Seam Bridges (Study 56)",
            build="GRCh37",
            min_cm="4",
            map_id="grch37_1240k_std",
        )
    ]
    for who in sorted(seam_people):
        if who in focal_by_id:
            p = focal_by_id[who]
            seam_rows.append(dict(kind="person_check", id=who, master_id=p["master_id"], assay=p["assay"]))
        else:
            p = gn_people[who]
            pc = dict(kind="person_check", id=who, assay=p["assay"])
            raw_mid = gn_raw_master_id.get(who)
            if raw_mid:
                pc["master_id"] = raw_mid
            seam_rows.append(pc)
    seam_links.sort(key=lambda lk: (lk["a"], lk["b"], lk["span"][0], lk["span"][1]))
    seam_arms.sort(key=lambda ar: (ar["a"], ar["b"]))
    seam_rows.extend(seam_links)
    seam_rows.extend(seam_arms)

    seam_path = args.out / "seam_evidence_layer.jsonl"
    seam_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in seam_rows) + "\n", encoding="utf-8")

    # 8. Connected family clusters within viking_scandinavia (22 panel links + 1 recorded + 3 leads)
    adj: dict[str, set[str]] = defaultdict(set)
    edge_kind: dict[tuple[str, str], str] = {}
    for pk in link_pairs:
        adj[pk[0]].add(pk[1]); adj[pk[1]].add(pk[0])
        edge_kind[pk] = "panel_12cm"
    adj[gerdrup_pk[0]].add(gerdrup_pk[1]); adj[gerdrup_pk[1]].add(gerdrup_pk[0])
    edge_kind[gerdrup_pk] = "recorded_low_ov"
    for pk in within_lead_arms:
        adj[pk[0]].add(pk[1]); adj[pk[1]].add(pk[0])
        edge_kind[pk] = "stage2_lead"

    seen_n: set[str] = set()
    comps: list[list[str]] = []
    for u in sorted(adj):
        if u in seen_n:
            continue
        q, comp = [u], []
        seen_n.add(u)
        while q:
            cur = q.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in seen_n:
                    seen_n.add(nb)
                    q.append(nb)
        comp.sort()
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), focal_by_id[c[0]]["country"], focal_by_id[c[0]]["site"], c[0]))

    cl_rows = []
    for idx_c, comp in enumerate(comps, 1):
        sites = sorted({focal_by_id[g]["site"] for g in comp})
        ctrys = sorted({focal_by_id[g]["country"] for g in comp})
        edges = [
            (comp[i], comp[j])
            for i in range(len(comp))
            for j in range(i + 1, len(comp))
            if (comp[i], comp[j]) in edge_kind
        ]
        cl_rows.append(dict(
            cluster_id=f"VK_C{idx_c:03d}",
            size=len(comp),
            countries=";".join(ctrys),
            sites=";".join(sites),
            cross_site=int(len(sites) > 1),
            n_edges=len(edges),
            n_panel_links=sum(1 for e in edges if edge_kind[e] == "panel_12cm"),
            n_other_arms=sum(1 for e in edges if edge_kind[e] != "panel_12cm"),
            members=",".join(comp),
        ))
    write_tsv(args.out / "clusters.tsv", cl_rows)

    # 9. Monotonic trees.tsv extension
    t_before, t_after, t_y, t_mt, mt_rem = extend_trees(
        args.gn_current / "context/merged/trees.tsv",
        args.refs,
        focal_people,
        args.out / "trees.tsv",
    )

    # 10. Panel summary
    n_cs_links = sum(1 for pk in link_pairs if focal_by_id[pk[0]]["site"] != focal_by_id[pk[1]]["site"])
    summary = [dict(
        panel="viking_scandinavia",
        raw_study1_rows=1102,
        excluded_self_ctrl=sum(1 for r in excl_rows if r["reason"] == "self_ctrl_replicate"),
        excluded_already_owned=sum(1 for r in excl_rows if r["reason"] == "already_owned_genetic_id"),
        excluded_lt20k=sum(1 for r in excl_rows if r["reason"] == "below_min_snps_20000"),
        duplicate_within_cohort_dropped=len(people_all) - len(focal_people),
        duplicate_clusters=len(dup_cl_rows),
        cross_panel_duplicates=0,
        focal_unique_people=len(focal_people),
        panel_links_total=len(links),
        panel_links_main_20of20=n_main_links,
        panel_links_tv_cross_site=n_tv_cs_links,
        panel_links_stage2_4way=n_4way_links,
        cross_site_panel_links=n_cs_links,
        evidence_arms_total=len(ev_rows) - len(focal_people),
        seam_person_checks=len(seam_people),
        seam_link_segments=len(seam_links),
        seam_linked_pairs=len({(lk["a"], lk["b"]) for lk in seam_links}),
        seam_arms_total=len(seam_arms),
        seam_hold_arms=sum(1 for a in seam_arms if a["evidence"] == "hold"),
        family_clusters=len(cl_rows),
        clustered_people=sum(r["size"] for r in cl_rows),
        cross_site_clusters=sum(r["cross_site"] for r in cl_rows),
        trees_before=t_before,
        trees_after=t_after,
        trees_added_y=t_y,
        trees_added_mt=t_mt,
        remaining_unmapped_mt=mt_rem,
        panel_digest=panel.digest,
    )]
    write_tsv(args.out / "panel_summary.tsv", summary)
    print(
        f"Exported viking_scandinavia panel: people={len(focal_people)}, links={len(links)} "
        f"(main20={n_main_links}, tv_cs={n_tv_cs_links}, 4way={n_4way_links}, cross_site={n_cs_links}), "
        f"arms={len(ev_rows) - len(focal_people)}, clusters={len(cl_rows)}, "
        f"seam_layer=({len(seam_people)} pc, {len(seam_links)} segs / 3 pairs, {len(seam_arms)} arms incl 1 hold), "
        f"digest={panel.digest[:12]}"
    )


if __name__ == "__main__":
    main()
