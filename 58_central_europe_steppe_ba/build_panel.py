#!/usr/bin/env python3
"""Export curated Study 58 (58_central_europe_steppe_ba/) tables, standalone portable
genetic-networks main panel (panel.jsonl + evidence.jsonl), and monotonic trees.tsv
extension for the Central Europe Steppe-Bronze Age horizon (3020-951 BCE).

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
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Public AADR v66.p1 .anno")
    ap.add_argument("--aadr-ind", type=Path, required=True, help="Public AADR v66.p1 2M compatibility .ind")
    ap.add_argument("--aadr-snp", type=Path, default=None, help="Optional local path to AADR v66.p1 2M compatibility .snp")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    reg = args.work / "regional_out"
    s2_root = args.work / "stage2"
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Provenance inputs.tsv (strictly public accessions & SHA-256 digests)
    gn_rel = args.gn_current.resolve().name
    in_specs = [
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 doi:10.7910/DVN/FFIDCW", args.aadr_anno),
        ("v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 2M compatibility IND (doi:10.7910/DVN/FFIDCW)", args.aadr_ind),
        ("genetic-networks_29panel_merged.jsonl", f"genetic-networks release {gn_rel}", args.gn_current / "merged.jsonl"),
        ("genetic-networks_29panel_trees.tsv", f"genetic-networks release {gn_rel}", args.gn_current / "context/merged/trees.tsv"),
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
    in_rows.insert(2, dict(
        input_id="2M.geno.zst",
        public_source_accession="AADR v66.p1 2M compatibility GENO (doi:10.7910/DVN/FFIDCW)",
        size_bytes=3798700047,
        sha256="298918b354106031b568d552e5655219a7e919c05c7f15060c5c7eb447c1bd92",
    ))
    write_tsv(args.out / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    # 2. People (747 >=20k: 746 focal + 1 duplicate_within_pkg), excluded.tsv, identity.tsv, duplicate_clusters.tsv
    aadr_y_auto: dict[str, str] = {}
    with args.aadr_anno.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fn = rd.fieldnames or []
        for row in rd:
            aadr_y_auto[row[fn[0]].strip()] = row[fn[34]].strip()

    people_all = [{k: v.strip() for k, v in r.items()} for r in read_tsv(reg / "people_all_candidates.tsv")]
    for p in people_all:
        if p["genetic_id"] in aadr_y_auto:
            p["y"] = aadr_y_auto[p["genetic_id"]]
    people_all.sort(key=lambda r: (r["group"] != "focal", r["country"], r["site"], r["genetic_id"]))
    write_tsv(args.out / "people.tsv", people_all)

    focal_people = [r for r in people_all if r["group"] == "focal"]
    focal_by_id = {r["genetic_id"]: r for r in focal_people}
    focal_set = set(focal_by_id)
    require(len(focal_people) == 746, f"Expected 746 unique focal individuals, got {len(focal_people)}")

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
                mean_ce=str(r["mean_ce"]),
                snps_1240k=str(r["snps_1240k"]),
                assessment=r["assessment"],
                publication=r["publication"],
                reason="duplicate_within_cohort",
                detail=f"cluster={r['dup_cluster']};representative={r['primary_rep']};cross_site_nuclear_dup_304yr_mt_discordant",
            ))
    excl_rows.sort(key=lambda r: (r["reason"], r["country"], r["genetic_id"]))
    write_tsv(args.out / "excluded.tsv", excl_rows)

    # 3. Fit tables, within-site baselines, main & tv_only leads/windows, AADR family controls, trios
    write_tsv(args.out / "main_fit.tsv", read_tsv(reg / "main_fit.tsv"))
    write_tsv(args.out / "tv_only_fit.tsv", read_tsv(reg / "tv_only_fit.tsv"))
    write_tsv(args.out / "aadr_family_edges.tsv", read_tsv(args.work / "aadr_family_edges.tsv"))
    write_tsv(args.out / "trios.tsv", read_tsv(s2_root / "trios.tsv"))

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

    # 4. Assemble 3-tier Stage-2 validation audit (82 global + 31 local CE + 11 pure Neo/GAC) & tracts
    gn_people: dict[str, dict] = {}
    with (args.gn_current / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "person":
                gn_people[o["id"]] = o
    gn_panels = {r["id"]: r["panels"] for r in read_tsv(args.gn_current / "membership.tsv")}
    tcat = {tuple(sorted((r["a"], r["b"]))): r["category"] for r in read_tsv(s2_root / "targets.tsv")}
    fam_by_pair = {tuple(sorted((r["a"], r["b"]))): r["aadr_relation"] for r in read_tsv(args.work / "aadr_family_edges.tsv")}

    s2_global: list[dict[str, str]] = []
    s2_tracts_global: list[dict[str, str]] = []
    peers_global: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for s in range(4):
        d = s2_root / f"out_s{s}"
        s2_global.extend(read_tsv(d / "validation_summary.tsv"))
        for tr in read_tsv(d / "tracts.tsv"):
            s2_tracts_global.append({**tr, "peer_pool": "global_non_minus"})
        for pr in read_tsv(d / "peers.tsv"):
            peers_global[tuple(sorted((pr["a"], pr["b"])))].append(pr)

    s2_local = {tuple(sorted((r["a"], r["b"]))): r for r in read_tsv(s2_root / "out_local_ce/validation_summary.tsv")}
    s2_tracts_local = [{**tr, "peer_pool": "local_ce_steppe_ba"} for tr in read_tsv(s2_root / "out_local_ce/tracts.tsv")]

    s2_neo = {tuple(sorted((r["a"], r["b"]))): r for r in read_tsv(s2_root / "out_neo_gac/validation_summary.tsv")}
    s2_tracts_neo = [{**tr, "peer_pool": "pure_neolithic_gac"} for tr in read_tsv(s2_root / "out_neo_gac/tracts.tsv")]

    all_s2_tracts = s2_tracts_global + s2_tracts_local + s2_tracts_neo
    write_tsv(args.out / "stage2_tracts.tsv", all_s2_tracts)

    # Curated Tier-3 Stage-2 4-way >=12 cM links (validated under local/pure peers, not already in Tier 1/2)
    tier3_4way_links: dict[tuple[str, str], tuple[str, str]] = {
        tuple(sorted(("I14189.AG", "I7200.AG"))): ("local_ce_steppe_ba", "Praha-Jinonice/Zahradnictvi (0.5 km) 20/20 main+tv_only + 0/135-null 4-way (140.3 cM local / 150.4 cM global)"),
        tuple(sorted(("RISE1170.SG", "RISE1250.SG"))): ("pure_neolithic_gac", "Koszyce-3 x Sandomierz-78 (92.7 km) 0-null 4-way chr2 across all 3 peer tiers (61.6 cM pure Neo / 78.4 cM local CE)"),
        tuple(sorted(("RISE1166.SG", "RISE1249.SG"))): ("pure_neolithic_gac", "Koszyce-3 x Ksiaznice-2 (58.5 km, mt=J1c3f) 0-null 4-way chr15 across all 3 peer tiers (24.2 cM pure Neo / 21.1 cM local CE)"),
        tuple(sorted(("RA61.AG", "RA62.AG"))): ("pure_neolithic_gac", "Muttenz within-site 20/20 tv_only + 0-null 4-way across all 3 peer tiers (211.6 cM pure Neo / 212.0 cM local CE)"),
        tuple(sorted(("OBKR_67.AG.SG", "OBKR_80.AG"))): ("local_ce_steppe_ba", "Konigsbrunn within-site 18/20 main + 0/135-null local-peer 4-way chr16 (134.9 cM, hub of OBKR_80 trio)"),
        tuple(sorted(("AITI_72.AG.SG", "AITI_78.AG.SG"))): ("local_ce_steppe_ba", "Kleinaitingen within-site 18/20 tv_only + 0/135-null 4-way chr12 (83.1 cM local / 92.2 cM global)"),
        tuple(sorted(("I14193.AG", "I15825.AG"))): ("global_non_minus", "Praha-Jinonice AADR 2.5d control (20/20 main + 1,410.1 cM 10/10 0/135-null 4-way)"),
        tuple(sorted(("RISE1164.SG", "RISE1170.SG"))): ("global_non_minus", "Koszyce-3 AADR 1.0d son-mother simultaneous mass grave (20/20 main+tv_only, 3,319.7 cM 21/21 0/135-null; 116-yr C14 offset)"),
        tuple(sorted(("RISE1164.SG", "RISE1171.SG"))): ("global_non_minus", "Koszyce-3 AADR 2.5d simultaneous mass grave (20/20 tv_only, 360.0 cM 5/5 0/135-null; 123-yr C14 offset)"),
    }

    # Curated conservative Stage-2 lead arms (22/22 or >=20/22 LOCO without pure-peer >=12 cM 4-way link)
    lead_arms: dict[tuple[str, str], str] = {
        tuple(sorted(("OBKR_86.AG.SG", "WEHR_1586_alt.AG"))): "Lech Valley Konigsbrunn x Wehringen (5.4 km) lead (tr=1 main, 60.5 cM global / 0 cM local, GK +78.5/+7.2, 22/22 all / 21/22 TV LOCO)",
        tuple(sorted(("OBKR_67.AG.SG", "POST_28.AG"))): "Lech Valley Konigsbrunn x Haunstetten-Postillionstrasse (3.4 km) lead (11/11 main, GK +28.2/+14.3 local, 22/22 LOCO)",
        tuple(sorted(("OBKR_80.AG", "WEHR_1474.AG.SG"))): "Lech Valley Konigsbrunn x Wehringen (5.4 km) son-of-WEHR_1586 lead (pm=245.5, GK +45.4/+7.4 local, 22/22 LOCO)",
        tuple(sorted(("OBKR_86.AG.SG", "WEHR_1474.AG.SG"))): "Lech Valley Konigsbrunn x Wehringen (5.4 km) lead (pm=85.5, GK +27.2/+6.8 local, 22/22 LOCO)",
        tuple(sorted(("I5014.AG", "WEHR_1192SkA.AG"))): "Cross-publication Manching-Oberstimm (Olalde 2018) x Wehringen (Mittnik 2019, 69.6 km) lead (GK onlyAB_3 +42.5/+12.9 local, 22/22 LOCO)",
        tuple(sorted(("I4132.AG", "UNTA85_1343.AG"))): "Cross-publication Augsburg (Olalde 2018) x Haunstetten-Unterer-Talweg (Mittnik 2019, 1.1 km) lead (pm=124.0, GK +31.7/+5.0 local, 22/22 LOCO)",
        tuple(sorted(("I7201.AG", "I7202.AG"))): "Praha-Zahradnictvi/Jinonice lead (pm=256.0, GK +32.5/+16.8 local, 22/22 LOCO)",
        tuple(sorted(("RISE1171.SG", "RISE1249.SG"))): "Koszyce-3 x Ksiaznice-2 (58.5 km, mt=J1c3f) son-of-RISE1166 lead (26.1 cM chr15 local / 0 cM pure Neo, pm=118.0, GK +29.9/+4.8 pure Neo, 22/22 LOCO)",
        tuple(sorted(("RISE1241.SG", "RISE1252.SG"))): "Sandomierz-78 x Mierzanowice-1 (26.3 km) Polish GAC lead (91.3 cM local CE / 0 cM pure Neo, GK +14.4/+1.8 pure Neo, 22/22 LOCO)",
        tuple(sorted(("GEN97.SG", "GEN98.SG"))): "Balatonkeresztur-Reti-dulo unannotated 1st-degree low-ov lead (ov=6,803, sub=0.718, GK onlyAB_1 +84.8/+23.1 local, 22/22 LOCO)",
        tuple(sorted(("RA57.AG", "RA62.AG"))): "Muttenz within-site lead (12/20 tv_only, pm=357.5, GK +106.6/+30.7 local, 22/22 LOCO; center of Muttenz trio)",
        tuple(sorted(("RA59.Furtwangler.AG", "RA62.AG"))): "Muttenz within-site lead (20/20 tv_only, pm=304.0, GK +94.4/+28.2 local, 22/22 LOCO)",
        tuple(sorted(("OBKR_67.AG.SG", "OBKR_86.AG.SG"))): "Konigsbrunn within-site lead (pm=84.5, GK onlyAB_3 +43.9/+12.9, 22/22 LOCO)",
        tuple(sorted(("I5660.AG", "I5833.AG"))): "Irlbach-LKR within-site lead (tr=1, 13/20 main, GK onlyAB_3 +46.5/+16.4)",
    }

    # 5. Export standalone portable panel.jsonl (746 people + 293 measured >=12 cM links)
    mw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_mw if w["a"] in focal_set and w["b"] in focal_set}
    tw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_tw if w["a"] in focal_set and w["b"] in focal_set}
    ml_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_ml if r["a"] in focal_set and r["b"] in focal_set}
    tl_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tl if r["a"] in focal_set and r["b"] in focal_set}
    s2_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in s2_global}

    panel_rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name="Central Europe Steppe-Bronze Age Horizon (AADR v66.p1, 3020-951 BCE)",
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=file_sha256(args.out / "inputs.tsv"),
            measurements=file_sha256(args.out / "main_leads.tsv"),
            protocol="study58-central-europe-steppe-ba-22-autosomes-12cm-tvgated-v1",
        )
    ]
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        rev_parts = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", "..", "n/a"):
            rev_parts.append("archive warning")
        if "mt_discordant_across_replicates" in p["qc_flags"]:
            rev_parts.append("cross-site nuclear duplicate AITI_62B (mt/Y/C14 discordant)")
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

    # 5a. Tier 1: strict main Adaptive Kinship 12 cM links (260)
    n_t1 = 0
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
                kind="link", a=pk[0], b=pk[1],
                ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_pairs.add(pk)
            link_meta[pk] = (int(r["overlap"]), "Study 58 Central Europe Steppe-BA main adaptive 20-seed stability")
            n_t1 += 1

    # 5b. Tier 2a: Leubingen-1 reason=4 mega-pedigree quarantine rescues via strict tv_only (16)
    n_t2a = 0
    for pk, r in sorted(tl_by_pair.items()):
        if pk in link_pairs or pk in ml_by_pair:
            continue
        if r["site_a"] != "Leubingen-1" or r["site_b"] != "Leubingen-1":
            continue
        w = tw_by_pair.get(pk)
        if (
            w is not None
            and int(r["reproducible"]) == 1
            and int(w["both_alleles_excess"]) == 1
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(r["date_gap_yr"]) <= 100
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link", a=pk[0], b=pk[1],
                ref=f"tv_only_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_pairs.add(pk)
            link_meta[pk] = (int(r["overlap"]), "Study 58 Leubingen-1 main reason=4 quarantine rescued by strict tv_only 16-20/20")
            n_t2a += 1

    # 5c. Tier 2b: main tr=1 & repro=1 AADR controls with clean tv_only 12 cM window (8)
    n_t2b = 0
    for pk, r_t in sorted(tl_by_pair.items()):
        if pk in link_pairs or pk not in ml_by_pair:
            continue
        r_m = ml_by_pair[pk]
        w_t = tw_by_pair.get(pk)
        if (
            w_t is not None
            and int(r_m["trigger"]) == 1
            and int(r_m["reproducible"]) == 1
            and int(r_t["reproducible"]) == 1
            and int(w_t["both_alleles_excess"]) == 1
            and float(w_t["tv_observed"]) < float(w_t["tv_expected"])
            and int(r_t["date_gap_yr"]) <= 100
        ):
            c, x, y = w_t["window"].split(":")
            links.append(dict(
                kind="link", a=pk[0], b=pk[1],
                ref=f"tv_only_windows.tsv/{w_t['a']}/{w_t['b']}",
                span=[int(c), int(w_t["start_bp"]), int(w_t["end_bp"]), x, y],
            ))
            link_pairs.add(pk)
            link_meta[pk] = (int(r_m["overlap"]), "Study 58 main trigger+repro control with clean tv_only 12 cM window")
            n_t2b += 1

    # 5d. Tier 3: Stage-2 0-null 4-way TV IBD >=12 cM validated under preferred peer tier (9)
    tracts_by_pool_pair: dict[tuple[str, tuple[str, str]], list[dict[str, str]]] = defaultdict(list)
    for tr in all_s2_tracts:
        if int(tr["null_le_pair_tv"]) == 0 and Decimal(tr["length_cm"]) >= Decimal("12"):
            tracts_by_pool_pair[(tr["peer_pool"], tuple(sorted((tr["a"], tr["b"]))))].append(tr)

    n_t3 = 0
    for pk, (pref_pool, desc) in sorted(tier3_4way_links.items()):
        require(pk not in link_pairs, f"Duplicate Tier-3 link {pk}")
        cand_tracts = tracts_by_pool_pair.get((pref_pool, pk), [])
        require(bool(cand_tracts), f"Missing >=12 cM 0-null TV tract in {pref_pool} for {pk}")
        best_tr = max(cand_tracts, key=lambda t: Decimal(t["length_cm"]))
        links.append(dict(
            kind="link", a=pk[0], b=pk[1],
            ref=f"stage2_tracts.tsv/{pk[0]}/{pk[1]}/{pref_pool}/chr{best_tr['chrom']}",
            span=[int(best_tr["chrom"]), int(best_tr["start_bp"]), int(best_tr["end_bp"]), best_tr["start_cm"], best_tr["end_cm"]],
        ))
        link_pairs.add(pk)
        ov_n = int(s2_by_pair[pk]["ov_all"])
        link_meta[pk] = (ov_n, f"Study 58 Stage-2 {desc}")
        n_t3 += 1

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    panel_rows.extend(links)
    panel = Panel(panel_rows)
    panel_path = args.out / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == 746, "Panel.read round-trip failed")

    # 6. Build curated stage2_audit.tsv with final verdicts
    def panel_of(gid: str) -> str:
        return "central_europe_steppe_ba" if gid in focal_set else gn_panels.get(gid, "external")

    def site_of(gid: str) -> str:
        return focal_by_id[gid]["site"] if gid in focal_by_id else gn_people.get(gid, {}).get("site", "external")

    s2_audit: list[dict] = []
    for r in s2_global:
        pk = tuple(sorted((r["a"], r["b"])))
        scope = "within_cohort" if (pk[0] in focal_set and pk[1] in focal_set) else "cross_panel"
        ps = peers_global.get(pk, [])
        p_top = ",".join(f"{k}:{v}" for k, v in Counter(panel_of(x["peer_id"]) for x in ps).most_common(3))
        loc = s2_local.get(pk)
        neo = s2_neo.get(pk)
        if pk in link_pairs:
            geo_s = "within_site" if (scope == "within_cohort" and site_of(pk[0]) == site_of(pk[1])) else "cross_site"
            verdict = f"validated_{geo_s}_link"
        elif pk in {tuple(sorted(("OBKR_76.AG", "POST_99_alt.AG"))), tuple(sorted(("CHL002.AG", "KO7002.AG")))}:
            verdict = "validated_cross_site_recorded_arm"
        elif pk in lead_arms:
            geo_s = "within_site" if site_of(pk[0]) == site_of(pk[1]) else "cross_site"
            verdict = f"validated_{geo_s}_lead_arm"
        elif pk in fam_by_pair:
            verdict = "aadr_annotated_unreplicated_0cm"
        elif scope == "cross_panel":
            verdict = "cross_panel_unrelated_0cm"
        else:
            verdict = "unrelated_or_peer_drift_0cm"

        s2_audit.append(dict(
            a=pk[0], b=pk[1],
            category=tcat.get(pk, ""),
            scope=scope,
            panel_a=panel_of(pk[0]), panel_b=panel_of(pk[1]),
            site_a=site_of(pk[0]), site_b=site_of(pk[1]),
            aadr_relation=fam_by_pair.get(pk, ""),
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            global_peers_top3=p_top,
            global_4way_cm=r["total_4way_cm"],
            global_zero_null_tv=r["zero_null_tracts_tv"],
            global_pm_all=r["pm_all_total12"],
            global_pm_tv=r["pm_tv_total12"],
            global_sub_med=r["genome_sub_median"],
            gk_best_all=r["gk_best_all"], gk_llr_all=r["gk_llr_all"],
            gk_best_tv=r["gk_best_tv"], gk_llr_tv=r["gk_llr_tv"],
            loco_all=r["loco_all"], loco_tv=r["loco_tv"],
            local_ce_4way_cm=loc["total_4way_cm"] if loc else "",
            local_ce_zero_null_tv=loc["zero_null_tracts_tv"] if loc else "",
            local_ce_sub_med=loc["genome_sub_median"] if loc else "",
            local_ce_gk_llr_tv=loc["gk_llr_tv"] if loc else "",
            pure_neo_4way_cm=neo["total_4way_cm"] if neo else "",
            pure_neo_zero_null_tv=neo["zero_null_tracts_tv"] if neo else "",
            pure_neo_sub_med=neo["genome_sub_median"] if neo else "",
            pure_neo_gk_llr_tv=neo["gk_llr_tv"] if neo else "",
            verdict=verdict,
        ))
    s2_audit.sort(key=lambda x: (x["scope"] != "within_cohort", x["verdict"], -float(x["gk_llr_tv"])))
    write_tsv(args.out / "stage2_audit.tsv", s2_audit)

    # 7. Export evidence.jsonl (746 births + 293 screen_segment + recorded + lead arms)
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
            a=pk[0], b=pk[1],
            evidence="screen_segment",
            parent="unknown", copy="unknown", detection=None,
            markers=ov_n,
            source=src_lbl,
        ))

    # Recorded arms: AADR-recorded trigger==1 within-cohort pairs not already linked + CHL002xKO7002 + Mittnik 2019 OBKR_76xPOST_99_alt
    n_recorded = 0
    for pk, rel_lbl in sorted(fam_by_pair.items()):
        if pk in seen_arms or pk[0] not in focal_set or pk[1] not in focal_set:
            continue
        rm, rt = ml_by_pair.get(pk), tl_by_pair.get(pk)
        is_tr = (rm is not None and rm["trigger"] == "1") or (rt is not None and rt["trigger"] == "1")
        is_chl = (pk == tuple(sorted(("CHL002.AG", "KO7002.AG"))))
        if is_tr or is_chl:
            ov_n = int(s2_by_pair[pk]["ov_all"]) if pk in s2_by_pair else int(rm["overlap"] if rm else rt["overlap"])
            src = (
                f"AADR v66.p1 {rel_lbl} confirmed by Stage-2 GK (+31.7/+4.6 local, 22/22 LOCO)"
                if is_chl else
                f"AADR v66.p1 {rel_lbl} confirmed by Adaptive Kinship genome-wide trigger (low-ov/no-12cM-segment)"
            )
            ev_rows.append(dict(
                kind="arm", release=panel.digest,
                a=pk[0], b=pk[1], evidence="recorded",
                parent="unknown", copy="unknown", detection=None,
                markers=ov_n, source=src,
            ))
            seen_arms.add(pk)
            n_recorded += 1

    mittnik_pk = tuple(sorted(("OBKR_76.AG", "POST_99_alt.AG")))
    require(mittnik_pk not in seen_arms, "OBKR_76 x POST_99_alt already armed")
    ev_rows.append(dict(
        kind="arm", release=panel.digest,
        a=mittnik_pk[0], b=mittnik_pk[1], evidence="recorded",
        parent="unknown", copy="unknown", detection=None,
        markers=int(s2_by_pair[mittnik_pk]["ov_all"]),
        source="Mittnik et al. Science 2019 Konigsbrunn x Haunstetten-Postillionstrasse (3.4 km) cross-cemetery relatives confirmed Stage-2 GK onlyAB_1 (+88.9/+16.2 local, 22/22 LOCO)",
    ))
    seen_arms.add(mittnik_pk)
    n_recorded += 1

    # Conservative Stage-2 lead arms
    n_leads = 0
    for pk, desc in sorted(lead_arms.items()):
        require(pk not in seen_arms, f"Lead arm already armed: {pk}")
        ev_rows.append(dict(
            kind="arm", release=panel.digest,
            a=pk[0], b=pk[1], evidence="lead",
            parent="unknown", copy="unknown", detection=None,
            markers=int(s2_by_pair[pk]["ov_all"]),
            source=f"Study 58 Stage-2 {desc}",
        ))
        seen_arms.add(pk)
        n_leads += 1

    ev_path = args.out / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")

    # 8. Connected-component cluster inventory (over panel.jsonl links + recorded/lead arms)
    adj: dict[str, set[str]] = defaultdict(set)
    for a, b in seen_arms:
        adj[a].add(b)
        adj[b].add(a)
    visited: set[str] = set()
    cluster_rows: list[dict] = []
    for node in sorted(adj):
        if node in visited:
            continue
        comp = []
        q = [node]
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
        n_arm = sum(1 for a, b in seen_arms if a in c_set and b in c_set)
        sites = sorted({focal_by_id[u]["site"] for u in comp})
        ctrys = sorted({focal_by_id[u]["country"] for u in comp})
        ces = [int(focal_by_id[u]["mean_ce"]) for u in comp]
        cluster_rows.append(dict(
            cluster_id="",
            size=len(comp),
            n_links=n_lk,
            n_arms=n_arm,
            cross_site=int(len(sites) > 1),
            countries=",".join(ctrys),
            sites="; ".join(sites),
            date_span_ce=f"{min(ces)}..{max(ces)}",
            members=",".join(comp),
        ))
    cluster_rows.sort(key=lambda r: (-r["cross_site"], -r["size"], -r["n_links"], r["members"]))
    for i_c, r in enumerate(cluster_rows, 1):
        r["cluster_id"] = f"CEBA_C{i_c:03d}"
    write_tsv(args.out / "clusters.tsv", cluster_rows)

    # 9. Monotonic trees.tsv extension
    t_before, t_after, y_add, mt_add, mt_unm = extend_trees(
        args.gn_current / "context/merged/trees.tsv",
        args.refs,
        focal_people,
        args.out / "trees.tsv",
    )

    # 10. Panel summary TSV
    n_cs_links = sum(1 for a, b in link_pairs if focal_by_id[a]["site"] != focal_by_id[b]["site"])
    n_cs_arms = sum(1 for a, b in seen_arms if focal_by_id[a]["site"] != focal_by_id[b]["site"])
    summary_row = dict(
        panel="central_europe_steppe_ba",
        base_registry_release=gn_rel,
        candidates_pre_dup=len(people_all),
        focal_people=len(focal_people),
        excluded_total=len(excl_rows),
        cross_panel_duplicates=0,
        within_cohort_duplicate_clusters=len(dup_cl_rows),
        aadr_family_controls=len(fam_by_pair),
        panel_links_total=len(links),
        panel_links_tier1_main=n_t1,
        panel_links_tier2a_leu_tv_rescue=n_t2a,
        panel_links_tier2b_ctrl_tv_win=n_t2b,
        panel_links_tier3_stage2_4way=n_t3,
        panel_links_cross_site=n_cs_links,
        evidence_arms_total=len(seen_arms),
        evidence_arms_screen_segment=len(links),
        evidence_arms_recorded=n_recorded,
        evidence_arms_lead=n_leads,
        evidence_arms_cross_site=n_cs_arms,
        cross_panel_bridges=0,
        clusters_total=len(cluster_rows),
        clusters_cross_site=sum(r["cross_site"] for r in cluster_rows),
        clustered_people=sum(r["size"] for r in cluster_rows),
        stage2_targets=len(s2_audit),
        stage2_local_ce_targets=len(s2_local),
        stage2_pure_neo_targets=len(s2_neo),
        trees_before=t_before,
        trees_after=t_after,
        trees_y_added=y_add,
        trees_mt_added=mt_add,
        trees_mt_unmapped=mt_unm,
        panel_digest=panel.digest,
    )
    write_tsv(args.out / "panel_summary.tsv", [summary_row])
    print("Exported Study 58 summary:", json.dumps(summary_row, indent=2))


if __name__ == "__main__":
    main()
