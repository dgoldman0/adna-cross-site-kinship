#!/usr/bin/env python3
"""Export curated Study 59 (59_central_europe_neolithic_ca/) tables, standalone portable
genetic-networks main panel (panel.jsonl + evidence.jsonl), and monotonic trees.tsv
extension for Central Europe Neolithic & Copper Age (10000-3021 BCE).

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
    ap.add_argument("--s58-people", type=Path, required=True, help="Study 58 outputs/people.tsv for cross-panel lookup")
    ap.add_argument("--s60-people", type=Path, default=None, help="Optional Study 60 people_all_candidates.tsv")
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

    # 2. People (704 unique focal), excluded.tsv, identity.tsv, duplicate_clusters.tsv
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
    require(len(focal_people) == 704, f"Expected 704 unique focal individuals, got {len(focal_people)}")

    dup_cl_rows = read_tsv(reg / "duplicate_clusters.tsv")
    id_rows = read_tsv(reg / "identity.tsv")
    dup_cl_fields = [
        "cluster_id", "size", "representative", "dropped", "site", "country", "sex",
        "skeletal_codes", "snps_by_member", "mt_by_member", "y_by_member",
        "mt_discordant", "y_discordant",
    ]
    id_fields = [
        "a", "b", "cluster_id", "representative", "site_a", "site_b", "country_a", "country_b",
        "km", "snps_a", "snps_b", "sex_a", "sex_b", "skeletal_a", "skeletal_b", "mt_a", "mt_b",
        "y_a", "y_b", "pub_a", "pub_b", "observed_chroms", "n_le65", "min_ratio", "median_ratio",
        "max_ratio", "status", "note",
    ]
    write_tsv(args.out / "duplicate_clusters.tsv", dup_cl_rows, dup_cl_fields)
    write_tsv(args.out / "identity.tsv", id_rows, id_fields)

    excl_rows = read_tsv(args.work / "excluded_pre_dup.tsv")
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

    # 4. Assemble 3-tier Stage-2 validation audit (57 global + 44 local CE Neo + 6 pure WHG) & tracts
    gn_people: dict[str, dict] = {}
    with (args.gn_current / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "person":
                gn_people[o["id"]] = o
    gn_panels = {r["id"]: r["panels"] for r in read_tsv(args.gn_current / "membership.tsv")}
    ext_sites: dict[str, str] = {}
    for r in read_tsv(args.s58_people):
        gn_panels[r["genetic_id"]] = "central_europe_steppe_ba"
        ext_sites[r["genetic_id"]] = r["site"]
    if args.s60_people and args.s60_people.is_file():
        for r in read_tsv(args.s60_people):
            gn_panels[r["genetic_id"]] = "pontic_volga_steppe_ba"
            ext_sites[r["genetic_id"]] = r["site"]

    tcat = {tuple(sorted((r["a"], r["b"]))): r["category"] for r in read_tsv(s2_root / "targets.tsv")}
    fam_by_pair = {tuple(sorted((r["a"], r["b"]))): r["aadr_relation"] for r in read_tsv(args.work / "aadr_family_edges.tsv")}

    s2_global: list[dict[str, str]] = []
    s2_tracts_global: list[dict[str, str]] = []
    peers_global: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for s in range(3):
        d = s2_root / f"out_s{s}"
        s2_global.extend(read_tsv(d / "validation_summary.tsv"))
        for tr in read_tsv(d / "tracts.tsv"):
            s2_tracts_global.append({**tr, "peer_pool": "global_non_minus"})
        for pr in read_tsv(d / "peers.tsv"):
            peers_global[tuple(sorted((pr["a"], pr["b"])))].append(pr)

    s2_local = {tuple(sorted((r["a"], r["b"]))): r for r in read_tsv(s2_root / "out_local_ce_neo/validation_summary.tsv")}
    s2_tracts_local = [{**tr, "peer_pool": "local_ce_neo"} for tr in read_tsv(s2_root / "out_local_ce_neo/tracts.tsv")]

    s2_whg = {tuple(sorted((r["a"], r["b"]))): r for r in read_tsv(s2_root / "out_pure_whg/validation_summary.tsv")}
    s2_tracts_whg = [{**tr, "peer_pool": "pure_whg"} for tr in read_tsv(s2_root / "out_pure_whg/tracts.tsv")]

    all_s2_tracts = s2_tracts_global + s2_tracts_local + s2_tracts_whg
    write_tsv(args.out / "stage2_tracts.tsv", all_s2_tracts)

    # Curated Tier-3 Stage-2 local 4-way >=12 cM links (validated under local CE Neo peers)
    tier3_4way_links: dict[tuple[str, str], tuple[str, str]] = {
        tuple(sorted(("I16551.AG", "I29888.TW"))): ("local_ce_neo", "Polgar-Nagy-Kasziba x Polgar-Csoszhalom mother-daughter (20/20 main+tv_only, 3,121.3 cM local 4-way, sole separate_1_1 trio)"),
        tuple(sorted(("MX187.AG", "MX211.AG"))): ("local_ce_neo", "Oberbipp Horgen AADR 2.5d (20/20 tv_only + 135.9 cM local 0-null 4-way chr1, GK +127.6/+45.4, 22/22 LOCO)"),
    }

    # Curated conservative Stage-2 lead arms (within-cohort only)
    lead_arms: dict[tuple[str, str], str] = {
        tuple(sorted(("Stuttgart.SG", "XN164.AG"))): "Cross-publication Viesenhaeuser Hof (Akbari 2026) x Stuttgart-Muhlhausen-1 (Rivollat 2020) lead (0 cM 4-way, GK onlyAB_4 +63.7/+19.1 local, 22/22 LOCO)",
        tuple(sorted(("GFW007.AG", "GFW008.AG"))): "Gross Fredenwalde Mesolithic WHG within-site lead (collapsed 976.7 -> 128.3 -> 0 cM on pure WHG peers; GK +16.6 TV pure WHG)",
        tuple(sorted(("GFW001.AG", "GFW008.AG"))): "Gross Fredenwalde Mesolithic WHG within-site lead (0 cM local/pure WHG; GK +60.6/+12.1 local, +3.9 pure WHG)",
    }

    # 5. Export standalone portable panel.jsonl (704 people + 161 measured >=12 cM links)
    mw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_mw if w["a"] in focal_set and w["b"] in focal_set}
    tw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in raw_tw if w["a"] in focal_set and w["b"] in focal_set}
    ml_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_ml if r["a"] in focal_set and r["b"] in focal_set}
    tl_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tl if r["a"] in focal_set and r["b"] in focal_set}
    s2_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in s2_global}

    panel_rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name="Central Europe Neolithic & Copper Age Horizon (AADR v66.p1, 10000-3021 BCE)",
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=file_sha256(args.out / "inputs.tsv"),
            measurements=file_sha256(args.out / "main_leads.tsv"),
            protocol="study59-central-europe-neolithic-ca-22-autosomes-12cm-tvgated-v1",
        )
    ]
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        rev_parts = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", "..", "n/a"):
            rev_parts.append("archive warning")
        if "aadr_uncal_bp_mean_repaired" in p["qc_flags"]:
            rev_parts.append("AADR uncalibrated BP mean repaired to calBCE midpoint")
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

    # 5a. Tier 1: strict main Adaptive Kinship 12 cM links (153)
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
            link_meta[pk] = (int(r["overlap"]), "Study 59 Central Europe Neolithic-CA main adaptive 20-seed stability")
            n_t1 += 1

    # 5b. Tier 2a: main-absent pairs rescued by strict tv_only (4: Oberbipp MX187 x3 + Ostorf OST002xOST003, all Stage-2 verified)
    n_t2a = 0
    for pk, r in sorted(tl_by_pair.items()):
        if pk in link_pairs or pk in ml_by_pair:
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
            link_meta[pk] = (int(r["overlap"]), "Study 59 main-absent pair rescued by strict tv_only 19-20/20 and local Stage-2")
            n_t2a += 1

    # 5c. Tier 2b: main tr=1 & repro=1 pairs with clean tv_only 12 cM window (2: HGO-26xNEO148, MX150xMX183)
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
            link_meta[pk] = (int(r_m["overlap"]), "Study 59 main trigger+repro pair with clean tv_only 12 cM window")
            n_t2b += 1

    # 5d. Tier 3: Stage-2 local 0-null 4-way TV IBD >=12 cM (2)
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
        link_meta[pk] = (ov_n, f"Study 59 Stage-2 {desc}")
        n_t3 += 1

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    panel_rows.extend(links)
    panel = Panel(panel_rows)
    panel_path = args.out / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == 704, "Panel.read round-trip failed")

    # 6. Build curated stage2_audit.tsv with final verdicts
    def panel_of(gid: str) -> str:
        return "central_europe_neolithic_ca" if gid in focal_set else gn_panels.get(gid, "external")

    def site_of(gid: str) -> str:
        if gid in focal_by_id:
            return focal_by_id[gid]["site"]
        if gid in ext_sites:
            return ext_sites[gid]
        return gn_people.get(gid, {}).get("site", "external")

    s2_audit: list[dict] = []
    for r in s2_global:
        pk = tuple(sorted((r["a"], r["b"])))
        scope = "within_cohort" if (pk[0] in focal_set and pk[1] in focal_set) else "cross_panel"
        ps = peers_global.get(pk, [])
        p_top = ",".join(f"{k}:{v}" for k, v in Counter(panel_of(x["peer_id"]) for x in ps).most_common(3))
        loc = s2_local.get(pk)
        whg = s2_whg.get(pk)
        if pk in link_pairs:
            geo_s = "within_site" if (scope == "within_cohort" and site_of(pk[0]) == site_of(pk[1])) else "cross_site"
            verdict = f"validated_{geo_s}_link"
        elif pk in lead_arms:
            geo_s = "within_site" if site_of(pk[0]) == site_of(pk[1]) else "cross_site"
            verdict = f"validated_{geo_s}_lead_arm"
        elif pk in fam_by_pair:
            verdict = "validated_aadr_recorded_arm" if (loc and float(loc["gk_llr_tv"]) >= 8.0) else "aadr_annotated_unreplicated_0cm"
        elif scope == "cross_panel":
            verdict = "cross_panel_0cm_local_gk_lead" if (loc and float(loc["gk_llr_tv"]) >= 10.0) else "cross_panel_unrelated_0cm"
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
            global_sub_med=r["genome_sub_median"],
            gk_best_all=r["gk_best_all"], gk_llr_all=r["gk_llr_all"],
            gk_best_tv=r["gk_best_tv"], gk_llr_tv=r["gk_llr_tv"],
            loco_all=r["loco_all"], loco_tv=r["loco_tv"],
            local_ce_neo_4way_cm=loc["total_4way_cm"] if loc else "",
            local_ce_neo_zero_null_tv=loc["zero_null_tracts_tv"] if loc else "",
            local_ce_neo_sub_med=loc["genome_sub_median"] if loc else "",
            local_ce_neo_gk_llr_tv=loc["gk_llr_tv"] if loc else "",
            pure_whg_4way_cm=whg["total_4way_cm"] if whg else "",
            pure_whg_zero_null_tv=whg["zero_null_tracts_tv"] if whg else "",
            pure_whg_sub_med=whg["genome_sub_median"] if whg else "",
            pure_whg_gk_llr_tv=whg["gk_llr_tv"] if whg else "",
            verdict=verdict,
        ))
    s2_audit.sort(key=lambda x: (x["scope"] != "within_cohort", x["verdict"], -float(x["gk_llr_tv"])))
    write_tsv(args.out / "stage2_audit.tsv", s2_audit)

    # 7. Export evidence.jsonl (704 births + 161 screen_segment + recorded + lead arms)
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

    n_recorded = 0
    for pk, rel_lbl in sorted(fam_by_pair.items()):
        if pk in seen_arms or pk[0] not in focal_set or pk[1] not in focal_set:
            continue
        rm, rt = ml_by_pair.get(pk), tl_by_pair.get(pk)
        loc = s2_local.get(pk)
        is_tr = (
            (rm is not None and (rm["trigger"] == "1" or rm["reproducible"] == "1"))
            or (rt is not None and (rt["trigger"] == "1" or rt["reproducible"] == "1"))
            or (loc is not None and float(loc["gk_llr_tv"]) >= 8.0)
        )
        if is_tr:
            ov_n = int(s2_by_pair[pk]["ov_all"]) if pk in s2_by_pair else int(rm["overlap"] if rm else rt["overlap"])
            ev_rows.append(dict(
                kind="arm", release=panel.digest,
                a=pk[0], b=pk[1], evidence="recorded",
                parent="unknown", copy="unknown", detection=None,
                markers=ov_n,
                source=f"AADR v66.p1 {rel_lbl} supported by Adaptive Kinship trigger/stability or local Stage-2 GK",
            ))
            seen_arms.add(pk)
            n_recorded += 1

    n_leads = 0
    for pk, desc in sorted(lead_arms.items()):
        require(pk not in seen_arms, f"Lead arm already armed: {pk}")
        ev_rows.append(dict(
            kind="arm", release=panel.digest,
            a=pk[0], b=pk[1], evidence="lead",
            parent="unknown", copy="unknown", detection=None,
            markers=int(s2_by_pair[pk]["ov_all"]),
            source=f"Study 59 Stage-2 {desc}",
        ))
        seen_arms.add(pk)
        n_leads += 1

    ev_path = args.out / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")

    # 8. Connected-component cluster inventory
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
        r["cluster_id"] = f"CENEO_C{i_c:03d}"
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
        panel="central_europe_neolithic_ca",
        base_registry_release=gn_rel,
        candidates_pre_dup=len(people_all),
        focal_people=len(focal_people),
        excluded_total=len(excl_rows),
        cross_panel_duplicates=0,
        within_cohort_duplicate_clusters=len(dup_cl_rows),
        aadr_family_controls=len(fam_by_pair),
        panel_links_total=len(links),
        panel_links_tier1_main=n_t1,
        panel_links_tier2a_tv_rescue=n_t2a,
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
        stage2_local_ce_neo_targets=len(s2_local),
        stage2_pure_whg_targets=len(s2_whg),
        trees_before=t_before,
        trees_after=t_after,
        trees_y_added=y_add,
        trees_mt_added=mt_add,
        trees_mt_unmapped=mt_unm,
        panel_digest=panel.digest,
    )
    write_tsv(args.out / "panel_summary.tsv", [summary_row])
    print("Exported Study 59 summary:", json.dumps(summary_row, indent=2))


if __name__ == "__main__":
    main()
