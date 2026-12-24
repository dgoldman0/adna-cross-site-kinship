#!/usr/bin/env python3
"""Export curated Study 54 (54_slavic_period/) tables, standalone portable
genetic-networks panel (panel.jsonl + evidence.jsonl), and monotonic trees.tsv
extension for 2025_Gretzinger_SlavicPeriod (Gretzinger et al. Nature 2025).

All paths are supplied via CLI flags; no private or machine-specific paths are embedded.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

DISCOVERY_PIN = "7bdeab9"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}

# Static verified public-input provenance (all hashes recorded from Poseidon community-archive,
# AADR v66.p1, and genetic-networks release 7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e).
PUBLIC_INPUTS = [
    (
        "2025_Gretzinger_SlavicPeriod.zip",
        "Poseidon community-archive 2025_Gretzinger_SlavicPeriod v1.0.0 (doi:10.1038/s41586-025-09437-6)",
        138292915,
        "15c4fd6f91e4c19a3d10573ea3ab6394a20fee3a083370dc3336ef2f84963749",
    ),
    (
        "POSEIDON.yml",
        "Poseidon community-archive 2025_Gretzinger_SlavicPeriod v1.0.0 manifest",
        967,
        "2c36d866c1977c74975812756a0961dacedc8f7d0495a381fb7e6d298b17e50f",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.bed",
        "Poseidon community-archive PLINK 1240K genotypes (MD5 cbbdfbd3e286828d4f9d847035ef10c3)",
        182485927,
        "a71c1198c38786e09c711d0192d54947374188a97b5f133828f0a57aafc225fb",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.bim",
        "Poseidon community-archive PLINK 1240K SNP map (MD5 a2d415e2b937164c0cc890f8be599a36)",
        56884045,
        "56bf1ca4889e6cf4dd20b554badd21b98e24ca507fda68b63adab80f38dcd216",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.fam",
        "Poseidon community-archive PLINK 1240K sample table (MD5 71f2df918bf469f2964067ff89a07f68)",
        16920,
        "3797d91cbfe42e5cd125f1d0de43f27dd3ae7abe60b1c410fb728c5729e853e1",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.janno",
        "Poseidon community-archive metadata table (MD5 d8733610cd71ac54e3539d87b60fb667)",
        179059,
        "eeefc068d9d73ba5489278c45c7ad751be32e01e6b7a69173f3c4ffed9fc08c2",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.ssf",
        "Poseidon community-archive ENA sequencing source file (MD5 51faac06f6a9a3478200fc2f941185f3)",
        272690,
        "c7b81af996ca63f7b441abd6e63630af6e743364531f6a8f764f2a691b659e19",
    ),
    (
        "2025_Gretzinger_SlavicPeriod.bib",
        "Poseidon community-archive bibliography (MD5 8f8cf0fffac404d2d8fcdd86a9c03d10)",
        1392,
        "8fc293780edad93d209e146a03b17c70f290c19e0ef0504140d9a272be97ce2f",
    ),
    (
        "v66.p1_1240K.aadr.PUB.anno",
        "AADR v66.p1 doi:10.7910/DVN/FFIDCW",
        13443726,
        "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a",
    ),
    (
        "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
        "AADR v66.p1 public 2M compatibility SNP map (doi:10.7910/DVN/FFIDCW)",
        78342453,
        "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    ),
    (
        "genetic-networks_27panel_merged.jsonl",
        "genetic-networks release 7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e",
        3849143,
        "bee666cf22a3b322c4421090a1dea39544c3eb79a25ff637f93e00a272e81c26",
    ),
    (
        "genetic-networks_27panel_trees.tsv",
        "genetic-networks release 7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e",
        117658,
        "a0589bf82399176b6b7c9a78feded69343d3a0af3f2162da6fdbea0af47a0716",
    ),
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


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
    mt_unmapped = set()

    for r in focal_people:
        for sys_k, col in (("Y", "y"), ("mt", "mt")):
            val = (r.get(col) or "").strip()
            if (
                not val
                or val in ("..", "NA", "n/a", "n/a (female)", "n/a (<2x)", "low.cov", "inconclusive", "rCRS")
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
    ap.add_argument("--work", type=Path, required=True, help="Synced Study 54 work directory")
    ap.add_argument("--out", type=Path, required=True, help="Tracked Study 54 outputs directory")
    ap.add_argument("--builder", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--base-trees", type=Path, required=True, help="Current genetic-networks trees.tsv")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    reg = args.work / "regional_out"
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Provenance inputs.tsv & excluded.tsv
    in_rows = [
        dict(input_id=i, public_source_accession=src, size_bytes=sz, sha256=h)
        for i, src, sz, h in PUBLIC_INPUTS
    ]
    write_tsv(args.out / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    excl_rows = read_tsv(args.work / "meta/excluded.tsv")
    write_tsv(args.out / "excluded.tsv", excl_rows)

    # 2. People (all 526 >=20k: 492 deduplicated focal + 34 duplicate_within_pkg), identity, clusters
    people_all = read_tsv(reg / "people_all526.tsv")
    for p in people_all:
        p["locality"] = p["site"]
        p["skeletal_code"] = p["genetic_id"]
        p["assessment"] = "Pass" if p["janno_note"] in ("", "n/a") else "Questionable"
        warn_parts = []
        if p["janno_note"] not in ("", "n/a"):
            warn_parts.append(p["janno_note"])
        if "mt_discordant_across_replicates" in p["qc_flags"]:
            warn_parts.append("mt_discordant_across_replicates")
        p["warnings"] = "; ".join(warn_parts) if warn_parts else ".."
    people_all.sort(key=lambda r: (r["group"] != "focal", r["country"], r["site"], r["genetic_id"]))
    write_tsv(args.out / "people.tsv", people_all)

    focal_people = [r for r in people_all if r["group"] == "focal"]
    focal_by_id = {r["genetic_id"]: r for r in focal_people}
    focal_set = set(focal_by_id)
    require(len(focal_people) == 492, f"Expected 492 unique focal individuals, got {len(focal_people)}")

    id_rows = read_tsv(reg / "identity.tsv")
    write_tsv(args.out / "identity.tsv", id_rows)

    dup_cl_rows = read_tsv(reg / "duplicate_clusters.tsv")
    write_tsv(args.out / "duplicate_clusters.tsv", dup_cl_rows)

    # 3. Fit tables, within-cohort main_leads / main_windows / tv_only_leads / tv_only_windows
    write_tsv(args.out / "main_fit.tsv", read_tsv(reg / "main_fit.tsv"))
    write_tsv(args.out / "tv_only_fit.tsv", read_tsv(reg / "tv_only_fit.tsv"))

    raw_ml = read_tsv(reg / "main_leads.tsv")
    raw_mw = read_tsv(reg / "main_windows.tsv")
    raw_tl = read_tsv(reg / "tv_only_leads.tsv")
    raw_tw = read_tsv(reg / "tv_only_windows.tsv")

    tl_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tl if r["a"] in focal_set and r["b"] in focal_set}
    tw_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tw if r["a"] in focal_set and r["b"] in focal_set}

    focal_ml = []
    for r in raw_ml:
        if r["a"] in focal_set and r["b"] in focal_set:
            pk = tuple(sorted((r["a"], r["b"])))
            t = tl_by_pair.get(pk)
            row = dict(r)
            row["tv_only_overlap"] = t["overlap"] if t else "NA"
            row["tv_only_ratio"] = t["ratio"] if t else "NA"
            row["tv_only_z"] = t["z"] if t else "NA"
            row["tv_only_trigger"] = t["trigger"] if t else "0"
            row["tv_only_reproducible"] = t["reproducible"] if t else "0"
            row["tv_only_window"] = t["priority_window_fwd"] if t else "NA"
            focal_ml.append(row)

    focal_mw = [w for w in raw_mw if w["a"] in focal_set and w["b"] in focal_set]
    focal_tl = [r for r in raw_tl if r["a"] in focal_set and r["b"] in focal_set]
    focal_tw = [w for w in raw_tw if w["a"] in focal_set and w["b"] in focal_set]

    write_tsv(args.out / "main_leads.tsv", focal_ml)
    write_tsv(args.out / "main_windows.tsv", focal_mw)
    write_tsv(args.out / "tv_only_leads.tsv", focal_tl)
    write_tsv(args.out / "tv_only_windows.tsv", focal_tw)

    # 4. Combined Stage-2 validation table (2 cross-panel + 6 Niederwuensch <-> Steuden cross-site)
    s2_rows_raw = read_tsv(args.work / "stage2_top6/validation_summary.tsv") + read_tsv(
        args.work / "stage2_sdn_extra/validation_summary.tsv"
    )
    raw_ml_by = {tuple(sorted((r["a"], r["b"]))): r for r in raw_ml}
    raw_tl_by = {tuple(sorted((r["a"], r["b"]))): r for r in raw_tl}
    s2_out = []
    for r in s2_rows_raw:
        pk = tuple(sorted((r["a"], r["b"])))
        rm = raw_ml_by.get(pk, {})
        rt = raw_tl_by.get(pk, {})
        scope = "within_cohort_cross_site" if (r["a"] in focal_set and r["b"] in focal_set) else "cross_panel"
        verdict = (
            "validated_cross_site_kin"
            if (scope == "within_cohort_cross_site" and r["loco_tv"] == "22/22" and float(r["gk_llr_tv"]) >= 3.0)
            else "unrelated_background"
        )
        s2_out.append(dict(
            a=r["a"], b=r["b"], scope=scope,
            site_a=rm.get("site_a", focal_by_id.get(r["a"], {}).get("site", "external")),
            site_b=rm.get("site_b", focal_by_id.get(r["b"], {}).get("site", "external")),
            km=rm.get("km", "NA"),
            main_ratio=rm.get("ratio", "NA"), main_ratio_tv=rm.get("ratio_tv", "NA"),
            main_z=rm.get("z", "NA"), main_z_tv=rm.get("z_tv", "NA"),
            main_repro=rm.get("reproducible", "0"), main_window=rm.get("priority_window_fwd", "NA"),
            tv_only_z=rt.get("z", "NA"), tv_only_repro=rt.get("reproducible", "0"),
            tv_only_window=rt.get("priority_window_fwd", "NA"),
            peers_selected=r["peers_selected"],
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            n_tracts_4way=r["n_tracts_4way"], total_4way_cm=r["total_4way_cm"],
            genome_sub_median=r["genome_sub_median"], genome_sub_both6=r["genome_sub_both6"],
            gk_best_all=r["gk_best_all"], gk_llr_all=r["gk_llr_all"],
            gk_best_tv=r["gk_best_tv"], gk_llr_tv=r["gk_llr_tv"],
            loco_all=r["loco_all"], loco_tv=r["loco_tv"],
            verdict=verdict,
        ))
    s2_out.sort(key=lambda x: (x["scope"] != "cross_panel", -float(x["gk_llr_all"])))
    write_tsv(args.out / "cross_panel_and_stage2.tsv", s2_out)

    # 5. Steuden first-degree parent-child vs full-sibling review
    fd_rows = read_tsv(args.work / "first_degree_sdn/summary.tsv")
    write_tsv(args.out / "first_degree_steuden.tsv", fd_rows)

    # 6. Export standalone portable panel.jsonl & evidence.jsonl
    mw_by_pair = {tuple(sorted((w["a"], w["b"]))): w for w in focal_mw}
    main_ml_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in focal_ml}
    main_tr_set = {pk for pk, r in main_ml_by_pair.items() if int(r["trigger"]) == 1}

    panel_rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name="Early Medieval Slavic Horizon & Migration Period Central/SE Europe (Gretzinger 2025)",
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=digest(args.out / "inputs.tsv"),
            measurements=digest(args.out / "main_leads.tsv"),
            protocol="study54-slavic-period-22-autosomes-12cm-tvgated-v1",
        )
    ]
    for gid in sorted(focal_by_id):
        p = focal_by_id[gid]
        rev_parts = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            rev_parts.append("archive warning")
        panel_rows.append(dict(
            kind="person",
            id=gid,
            master_id=gid,
            date=p["date"],
            mean_ce=str(p["mean_ce"]),
            site=p["site"],
            assay=p["assay"],
            archive_assessment=p["assessment"],
            review=", ".join(rev_parts) if rev_parts else "none",
            root=True,
            reserved=False,
        ))

    links: list[dict] = []
    link_pairs: set[tuple[str, str]] = set()
    link_meta: dict[tuple[str, str], tuple[int, str]] = {}

    # 6a. Primary main_windows.tsv links passing full TV-deficit + both-alleles + schedule-invariance + date<=100 gate
    n_main_links = 0
    for r in focal_ml:
        pk = tuple(sorted((r["a"], r["b"])))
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
            link_meta[pk] = (int(r["overlap"]), "Study 54 Slavic Period main + TV-gated adaptive 20-seed stability")
            n_main_links += 1

    # 6b. Pure tv_only-rescued links for pairs quarantined by main 3-fold tree variance around Niederwuensch R1a pedigree
    n_tv_rescued = 0
    for r in focal_tl:
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in link_pairs or pk in main_tr_set:
            continue
        w = tw_by_pair.get(pk)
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
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) <= 100
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=pk[0],
                b=pk[1],
                ref=f"tv_only_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_pairs.add(pk)
            link_meta[pk] = (int(r["overlap"]), "Study 54 Slavic Period pure tv_only adaptive 20-seed stability (rescued from main fold-variance hold)")
            n_tv_rescued += 1

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    panel_rows.extend(links)
    panel = Panel(panel_rows)
    panel_path = args.out / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(
        reloaded.digest == panel.digest and len(reloaded.people) == len(focal_by_id),
        "slavic_period Panel.read round-trip check failed",
    )

    # 6c. evidence.jsonl: 492 births + 335 screen_segment arms + 4 Stage-2 validated cross-site lead arms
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
            source="Gretzinger et al. Nature 2025 .janno burial range with age 0 to 100",
        ))

    seen_arms: set[tuple[str, str]] = set()
    for lk in links:
        pk = (lk["a"], lk["b"])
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

    validated_leads: dict[tuple[str, str], str] = {}
    for sr in s2_out:
        if sr["verdict"] != "validated_cross_site_kin":
            continue
        pk = tuple(sorted((sr["a"], sr["b"])))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        src_desc = (
            f"Study 54 Stage-2 validated cross-site lead ({sr['gk_best_all']}/{sr['gk_best_tv']}, "
            f"GK={sr['gk_llr_all']}/{sr['gk_llr_tv']} LL, LOCO={sr['loco_all']}/{sr['loco_tv']})"
        )
        validated_leads[pk] = src_desc
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=pk[0],
            b=pk[1],
            evidence="lead",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(sr["ov_all"]),
            source=src_desc,
        ))

    ev_path = args.out / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")

    # 7. Connected family clusters across panel_12cm links + Stage-2 validated cross-site leads
    adj: dict[str, set[str]] = defaultdict(set)
    edge_kind: dict[tuple[str, str], str] = {}
    for pk in link_pairs:
        adj[pk[0]].add(pk[1]); adj[pk[1]].add(pk[0])
        edge_kind[pk] = "panel_12cm"
    for pk in validated_leads:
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
            cluster_id=f"SP_C{idx_c:03d}",
            size=len(comp),
            countries=";".join(ctrys),
            sites=";".join(sites),
            cross_site=int(len(sites) > 1),
            n_edges=len(edges),
            n_panel_links=sum(1 for e in edges if edge_kind[e] == "panel_12cm"),
            n_stage2_leads=sum(1 for e in edges if edge_kind[e] == "stage2_lead"),
            members=",".join(comp),
        ))
    write_tsv(args.out / "clusters.tsv", cl_rows)

    # 8. Monotonic trees.tsv extension (PhyloTree 17-FU1 mtDNA + exact Y nodes)
    t_before, t_after, t_y, t_mt, mt_rem = extend_trees(
        args.base_trees, args.refs, focal_people, args.out / "trees.tsv"
    )

    # 9. Summary table
    n_cross_site_links = sum(
        1 for pk in link_pairs if focal_by_id[pk[0]]["site"] != focal_by_id[pk[1]]["site"]
    )
    summary = [dict(
        panel="slavic_period",
        raw_janno_rows=590,
        excluded_lt20k=len(excl_rows),
        ge20k_profiles=len(people_all),
        duplicate_within_pkg_dropped=len(people_all) - len(focal_people),
        duplicate_clusters=len(dup_cl_rows),
        janno_identical_typos_refuted=sum(1 for r in id_rows if r["status"] == "janno_typo_unrelated"),
        cross_panel_duplicates=0,
        cross_panel_kin_links=0,
        focal_unique_people=len(focal_people),
        panel_links_total=len(links),
        panel_links_main=n_main_links,
        panel_links_tv_rescued=n_tv_rescued,
        cross_site_panel_links=n_cross_site_links,
        stage2_cross_site_lead_arms=len(validated_leads),
        evidence_arms_total=len(ev_rows) - len(focal_people),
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
        f"Exported slavic_period panel: people={len(focal_people)}, links={len(links)} "
        f"(main={n_main_links}, tv_rescued={n_tv_rescued}, cross_site={n_cross_site_links}), "
        f"lead_arms={len(validated_leads)}, clusters={len(cl_rows)} "
        f"(cross_site_clusters={sum(r['cross_site'] for r in cl_rows)}), digest={panel.digest[:12]}"
    )


if __name__ == "__main__":
    main()
