#!/usr/bin/env python3
"""Export standalone portable genetic-networks panels and monotonic trees.tsv
extension for Study 51 (51_poseidon_steppe_danube/):

  1. sarmatian_wielbark: 192 unowned Poseidon profiles
     - 155 from 2025_Schuetz_Sarmatians (excluding MDH-342_MNT, duplicate of
       CGG_2_021898.SG owned by iron_age_nw_europe)
     - 37 from 2026_Golubinski_Maslomecz (including PL085, whose duplicate
       PCA0113.SG is unowned in genetic-networks)
  2. kazakh_elite_nomads: 43 unowned Poseidon profiles
     - 43 from 2026_Ghalichi_IAEliteNomads (excluding BIR003 = I3867.SG and
       BIR007 = DA17.SG, both owned by iron_age_kazakhstan)

Uses only committed Study 51 TSV outputs and reference trees on disk.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
TOP_OUT = HERE / "outputs"
SW_OUT = HERE / "sarmatian_wielbark" / "outputs"
KE_OUT = HERE / "kazakh_elite_nomads" / "outputs"

DISCOVERY_PIN = "0637720"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}

# Cross-archive duplicates of profiles already owned by earlier genetic-networks panels.
DUPLICATE_OWNED = {
    "MDH-342_MNT": ("CGG_2_021898.SG", "iron_age_nw_europe"),
    "BIR003": ("I3867.SG", "iron_age_kazakhstan"),
    "BIR007": ("DA17.SG", "iron_age_kazakhstan"),
}

# Published Ghalichi .janno second-degree pairs collapsing to unrelated in regional AK + GK.
REJECTED_PUBLISHED_PAIRS = {
    ("BIR002", "SHI002"),
    ("BIR012.AG", "SHI002"),
}

SOURCE_DATASET_MAP = {
    "schuetz_sarmatians": "SchutzCell2025",
    "golubinski_maslomecz": "GolubinskiGenomeBiol2026",
    "ghalichi_nomads": "GhalichiSciAdv2026",
}

BIRTH_SOURCE_MAP = {
    "SchutzCell2025": "Schutz et al. Cell 2025 Table S1a burial range with age 0 to 100",
    "GolubinskiGenomeBiol2026": "Golubinski et al. Genome Biol 2026 .janno burial range with age 0 to 100",
    "GhalichiSciAdv2026": "Ghalichi et al. Sci Adv 2026 .janno burial range with age 0 to 100",
}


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


def parse_s6a_sum12(note: str) -> float:
    m = re.search(r"sum12=([\d.]+)", note)
    return float(m.group(1)) if m else 0.0


def build_clusters(
    prefix: str,
    focal_by_mid: dict[str, dict],
    link_pairs: list[tuple[str, str]],
    rel_map: dict[tuple[str, str], str],
    lead_arms: dict[tuple[str, str], str],
    out_dir: Path,
) -> list[dict]:
    adj: dict[str, set[str]] = defaultdict(set)
    edge_src: dict[tuple[str, str], set[str]] = defaultdict(set)
    for a, b in link_pairs:
        if a in focal_by_mid and b in focal_by_mid:
            adj[a].add(b)
            adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("panel_12cm")
    for a, b in rel_map:
        if a in focal_by_mid and b in focal_by_mid:
            adj[a].add(b)
            adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("archive")
    for a, b in lead_arms:
        if a in focal_by_mid and b in focal_by_mid:
            adj[a].add(b)
            adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("lead")
    visited: set[str] = set()
    comps: list[list[str]] = []
    for u in sorted(adj):
        if u in visited:
            continue
        stack, comp = [u], []
        visited.add(u)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        comp.sort()
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), focal_by_mid[c[0]]["country"], focal_by_mid[c[0]]["site"], c[0]))
    cl_rows = []
    for idx_c, comp in enumerate(comps, 1):
        sites = sorted({focal_by_mid[m]["site"] for m in comp})
        ctrys = sorted({focal_by_mid[m]["country"] for m in comp})
        pubs = sorted({focal_by_mid[m]["publication"] for m in comp})
        edges = [
            tuple(sorted((a, b)))
            for i_a, a in enumerate(comp)
            for b in comp[i_a + 1 :]
            if tuple(sorted((a, b))) in edge_src
        ]
        cl_rows.append(
            dict(
                cluster_id=f"{prefix}_C{idx_c:03d}",
                size=len(comp),
                countries=";".join(ctrys),
                sites=";".join(sites),
                cross_site=int(len(sites) > 1),
                cross_pub=int(len(pubs) > 1),
                n_edges=len(edges),
                n_panel_links=sum(1 for e in edges if "panel_12cm" in edge_src[e]),
                n_archive=sum(1 for e in edges if "archive" in edge_src[e]),
                n_leads=sum(1 for e in edges if "lead" in edge_src[e]),
                members=",".join(comp),
            )
        )
    write_tsv(
        out_dir / "clusters.tsv",
        cl_rows,
        [
            "cluster_id",
            "size",
            "countries",
            "sites",
            "cross_site",
            "cross_pub",
            "n_edges",
            "n_panel_links",
            "n_archive",
            "n_leads",
            "members",
        ],
    )
    return cl_rows


def export_panel_and_evidence(
    *,
    panel_name: str,
    protocol: str,
    focal_by_mid: dict[str, dict],
    lead_rows: list[dict],
    win_rows: list[dict],
    rel_src_map: dict[tuple[str, str], str],
    validated_leads: dict[tuple[str, str], tuple[int, str]],
    builder: Path,
    out_dir: Path,
    screen_label: str,
) -> tuple[str, list[tuple[str, str]], int]:
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {
        tuple(sorted((r["a"], r["b"]))): r
        for r in win_rows
        if r["a"] in focal_by_mid and r["b"] in focal_by_mid
    }

    rows: list[dict] = [
        dict(
            kind="panel",
            schema=1,
            name=panel_name,
            min_cm="4",
            build="GRCh37",
            toolkit=DISCOVERY_PIN,
            inputs=digest(out_dir / "inputs.tsv"),
            measurements=digest(out_dir / "main_leads.tsv"),
            protocol=protocol,
        )
    ]
    for m, p in sorted(focal_by_mid.items()):
        review = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            review.append("archive warning")
        review_str = ", ".join(review) or "none"
        rows.append(
            dict(
                kind="person",
                id=p["genetic_id"],
                master_id=m,
                date=p["date"],
                mean_ce=p["mean_ce"],
                site=p["locality"],
                assay=p["assay"],
                archive_assessment=p["assessment"],
                review=review_str,
                root=True,
                reserved=False,
            )
        )

    links: list[dict] = []
    link_master_pairs: list[tuple[str, str]] = []
    for r in lead_rows:
        if r["a"] not in focal_by_mid or r["b"] not in focal_by_mid:
            continue
        pk = tuple(sorted((r["a"], r["b"])))
        if pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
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
            links.append(
                dict(
                    kind="link",
                    a=focal_by_mid[w["a"]]["genetic_id"],
                    b=focal_by_mid[w["b"]]["genetic_id"],
                    ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                    span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
                )
            )
            link_master_pairs.append(pk)

    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(
        reloaded.digest == panel.digest and len(reloaded.people) == len(focal_by_mid),
        f"{panel_name} Panel.read check",
    )

    ev_rows: list[dict] = []
    for _m, p in sorted(focal_by_mid.items()):
        ev_rows.append(
            dict(
                kind="birth",
                release=panel.digest,
                person=p["genetic_id"],
                early=int(p["early"]) - 100,
                late=int(p["late"]),
                sex=SEX_MAP.get(p["sex"], "?"),
                source=BIRTH_SOURCE_MAP[p["source_dataset"]],
            )
        )

    lead_by_gids = {
        tuple(sorted((focal_by_mid[r["a"]]["genetic_id"], focal_by_mid[r["b"]]["genetic_id"]))): r
        for r in lead_rows
        if r["a"] in focal_by_mid and r["b"] in focal_by_mid
    }
    seen_arms: set[tuple[str, str]] = set()
    for lk in links:
        pk_g = tuple(sorted((lk["a"], lk["b"])))
        lr = lead_by_gids[pk_g]
        seen_arms.add(pk_g)
        ev_rows.append(
            dict(
                kind="arm",
                release=panel.digest,
                a=lk["a"],
                b=lk["b"],
                evidence="recorded" if lr["recorded"] != "-" else "screen_segment",
                parent="unknown",
                copy="unknown",
                detection=None,
                markers=int(lr["overlap"]),
                source=(lr["recorded_source"] if lr["recorded"] != "-" else screen_label),
            )
        )
    for (a, b), src_label in sorted(rel_src_map.items()):
        if a not in focal_by_mid or b not in focal_by_mid:
            continue
        ga, gb = focal_by_mid[a]["genetic_id"], focal_by_mid[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
        lr = lead_by_gids.get(pk_g)
        ev_rows.append(
            dict(
                kind="arm",
                release=panel.digest,
                a=min(ga, gb),
                b=max(ga, gb),
                evidence="recorded",
                parent="unknown",
                copy="unknown",
                detection=None,
                markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
                source=src_label,
            )
        )
    for (a, b), (markers, src_label) in sorted(validated_leads.items()):
        if a not in focal_by_mid or b not in focal_by_mid:
            continue
        ga, gb = focal_by_mid[a]["genetic_id"], focal_by_mid[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
        ev_rows.append(
            dict(
                kind="arm",
                release=panel.digest,
                a=min(ga, gb),
                b=max(ga, gb),
                evidence="lead",
                parent="unknown",
                copy="unknown",
                detection=None,
                markers=markers,
                source=src_label,
            )
        )

    ev_path = out_dir / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")
    return panel.digest, link_master_pairs, len(ev_rows) - len(focal_by_mid)


def build_regional_panel(
    *,
    slug: str,
    prefix: str,
    panel_name: str,
    protocol: str,
    cohorts: set[str],
    input_ids: list[str],
    out_dir: Path,
    src_screen_dir: Path,
    all_people: list[dict[str, str]],
    all_inputs: dict[str, dict[str, str]],
    stage2_rows: list[dict[str, str]],
    stage3_pairs: list[dict[str, str]],
    builder: Path,
    screen_label: str,
) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    sub_people = [r for r in all_people if r["cohort"] in cohorts]
    people_rows: list[dict] = []
    for r in sub_people:
        gid = r["genetic_id"]
        mid = r["master_id"]
        grp = "duplicate_owned" if gid in DUPLICATE_OWNED else "focal"
        people_rows.append(
            dict(
                master_id=mid,
                genetic_id=gid,
                group=grp,
                source_dataset=SOURCE_DATASET_MAP[r["cohort"]],
                country=r["country"],
                locality=r["site"],
                site=r["site"],
                lat=r["lat"],
                lon=r["lon"],
                date=r["date"],
                mean_ce=r["mean_ce"],
                early=int(r["early"]),
                late=int(r["late"]),
                publication=r["publication"],
                skeletal_code=r["skeletal_code"],
                sex=r["sex"],
                assay=r["capture_type"],
                library_type=r["udg"],
                snps_1240k=r["snps_1240k"],
                y=r["y"],
                y_marker=r["y_marker"],
                mt=r["mt"],
                assessment="Pass",
                warnings=r["warnings"],
                family=mid,
            )
        )
    people_rows.sort(key=lambda x: (x["group"] != "focal", x["master_id"]))
    by_gid = {r["genetic_id"]: r for r in people_rows}
    focal_by_mid = {r["master_id"]: r for r in people_rows if r["group"] == "focal"}
    focal_gids = {r["genetic_id"] for r in focal_by_mid.values()}

    # Provenance inputs
    in_rows = [all_inputs[k] for k in input_ids]
    write_tsv(out_dir / "inputs.tsv", in_rows, ["input_id", "public_source_accession", "size_bytes", "sha256"])

    # Identity audit (preserve cross-archive duplicate records, flagging owned duplicates cleanly)
    raw_id = read_tsv(src_screen_dir / "identity.tsv")
    id_rows: list[dict] = []
    for r in raw_id:
        ga_orig, gb_orig = r["a"], r["b"]
        ga_grp = "duplicate_owned" if ga_orig in DUPLICATE_OWNED else ("focal" if ga_orig in focal_gids else "anchor")
        gb_grp = "duplicate_owned" if gb_orig in DUPLICATE_OWNED else ("focal" if gb_orig in focal_gids else "anchor")
        id_rows.append(
            dict(
                a=r["master_a"],
                b=r["master_b"],
                genetic_a=ga_orig,
                genetic_b=gb_orig,
                group_a=ga_grp,
                group_b=gb_grp,
                panel_a=r["panel_a"],
                panel_b=r["panel_b"],
                site_a=r["site_a"],
                site_b=r["site_b"],
                km=r["km"],
                skel_a=r["skel_a"],
                skel_b=r["skel_b"],
                sex_a=r["sex_a"],
                sex_b=r["sex_b"],
                y_a=r["y_a"],
                y_b=r["y_b"],
                mt_a=r["mt_a"],
                mt_b=r["mt_b"],
                autosomes=r["autosomes"],
                minimum=r["minimum"],
                median=r["median"],
                maximum=r["maximum"],
                n_le65=r["n_le65"],
                status=r["status"],
            )
        )
    write_tsv(
        out_dir / "identity.tsv",
        id_rows,
        [
            "a", "b", "genetic_a", "genetic_b", "group_a", "group_b", "panel_a", "panel_b",
            "site_a", "site_b", "km", "skel_a", "skel_b", "sex_a", "sex_b", "y_a", "y_b",
            "mt_a", "mt_b", "autosomes", "minimum", "median", "maximum", "n_le65", "status",
        ],
    )

    # Relationships (published within-focal controls, excluding structure-confounded Ghalichi false 2nd-degree pairs)
    raw_leads = read_tsv(src_screen_dir / "main_leads.tsv")
    rel_map: dict[tuple[str, str], str] = {}
    rel_src_map: dict[tuple[str, str], str] = {}
    rel_rows: list[dict] = []
    for r in raw_leads:
        ga, gb = r["a"], r["b"]
        if ga not in focal_gids or gb not in focal_gids:
            continue
        if r["published_status"] != "published_control":
            continue
        if tuple(sorted((ga, gb))) in REJECTED_PUBLISHED_PAIRS:
            continue
        note = r["published_note"]
        if slug == "sarmatian_wielbark":
            is_s1d = "S1d_correctKin" in note
            is_gol = "Golubinski" in note
            is_s6a_20 = ("S6a_ancIBD" in note) and (parse_s6a_sum12(note) >= 20.0)
            if not (is_s1d or is_gol or is_s6a_20):
                continue
        ma, mb = sorted((by_gid[ga]["master_id"], by_gid[gb]["master_id"]))
        pa, pb = focal_by_mid[ma], focal_by_mid[mb]
        rel_map[(ma, mb)] = note
        rel_src_map[(ma, mb)] = note
        rel_rows.append(
            dict(
                a=ma,
                b=mb,
                group_a="focal",
                group_b="focal",
                relation=note,
                source=note,
                site_a=pa["site"],
                site_b=pb["site"],
                km=r["km"],
            )
        )
    rel_rows.sort(key=lambda x: (x["a"], x["b"]))
    write_tsv(
        out_dir / "relationships.tsv",
        rel_rows,
        ["a", "b", "group_a", "group_b", "relation", "source", "site_a", "site_b", "km"],
    )

    # Assign connected family labels for people.tsv
    adj: dict[str, set[str]] = defaultdict(set)
    for ma, mb in rel_map:
        adj[ma].add(mb)
        adj[mb].add(ma)
    vis: set[str] = set()
    for u in sorted(focal_by_mid):
        if u in vis:
            continue
        st, comp = [u], []
        vis.add(u)
        while st:
            cur = st.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in vis:
                    vis.add(nb)
                    st.append(nb)
        fam_label = min(comp)
        for m in comp:
            focal_by_mid[m]["family"] = fam_label
    write_tsv(out_dir / "people.tsv", people_rows)

    # Canonical focal main_leads.tsv (master_id in a, b)
    lead_rows: list[dict] = []
    for r in raw_leads:
        ga, gb = r["a"], r["b"]
        if ga not in focal_gids or gb not in focal_gids:
            continue
        ma, mb = sorted((by_gid[ga]["master_id"], by_gid[gb]["master_id"]))
        pa, pb = focal_by_mid[ma], focal_by_mid[mb]
        rec = rel_map.get((ma, mb), "-")
        rec_src = rel_src_map.get((ma, mb), "-")
        lead_rows.append(
            dict(
                a=ma,
                b=mb,
                group_a="focal",
                group_b="focal",
                country_a=pa["country"],
                country_b=pb["country"],
                site_a=pa["site"],
                site_b=pb["site"],
                pub_a=pa["publication"],
                pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=r["km"],
                geography=r["geo"],
                date_a=pa["date"],
                date_b=pb["date"],
                date_gap_yr=int(r["date_gap_yr"]),
                recorded=rec,
                recorded_source=rec_src,
                published_status=r["published_status"],
                published_note=r["published_note"],
                overlap=int(r["overlap"]),
                tv=int(r["tv"]),
                ratio=r["ratio"],
                ratio_tv=r["ratio_tv"],
                z=r["z"],
                z_tv=r["z_tv"],
                trigger=int(r["trigger"]),
                original=r["original"],
                joint=int(r["joint"]),
                baseline=r["baseline"],
                priority_votes_fwd=r["priority_votes_fwd"],
                priority_window_fwd=r["priority_window_fwd"],
                density_votes_fwd=r["density_votes"],
                priority_votes_rev=r["priority_votes_rev"],
                priority_window_rev=r["priority_window_rev"],
                evidence=r["evidence"],
                reproducible=int(r["reproducible"]),
            )
        )
    lead_rows.sort(key=lambda r: (r["recorded"] != "-", r["geography"] != "cross_site", -int(r["trigger"]), -float(r["z"]), r["a"], r["b"]))
    write_tsv(out_dir / "main_leads.tsv", lead_rows)

    # Canonical focal main_windows.tsv (master_id in a, b)
    raw_wins = read_tsv(src_screen_dir / "main_windows.tsv")
    win_rows: list[dict] = []
    for w in raw_wins:
        ga, gb = w["a"], w["b"]
        if ga not in focal_gids or gb not in focal_gids:
            continue
        ma, mb = sorted((by_gid[ga]["master_id"], by_gid[gb]["master_id"]))
        pa, pb = focal_by_mid[ma], focal_by_mid[mb]
        win_rows.append(
            dict(
                a=ma,
                b=mb,
                window=w["window"],
                start_bp=int(w["start_bp"]),
                end_bp=int(w["end_bp"]),
                all_sites=int(w["all_sites"]),
                all_observed=w["all_observed"],
                all_expected=w["all_expected"],
                all_ratio=w["all_ratio"],
                tv_sites=int(w["tv_sites"]),
                tv_observed=w["tv_observed"],
                tv_expected=w["tv_expected"],
                tv_ratio=w["tv_ratio"],
                r00_excess=w["r00_excess"],
                r11_excess=w["r11_excess"],
                both_alleles_excess=int(w["both_alleles_excess"]),
                geography=w["geography"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                recorded=rel_map.get((ma, mb), "-"),
                priority_votes_fwd=int(w["priority_votes"]),
            )
        )
    win_rows.sort(key=lambda w: (w["a"], w["b"]))
    write_tsv(
        out_dir / "main_windows.tsv",
        win_rows,
        [
            "a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed",
            "all_expected", "all_ratio", "tv_sites", "tv_observed", "tv_expected",
            "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
            "geography", "cross_pub", "recorded", "priority_votes_fwd",
        ],
    )

    # Validated within-focal Stage-2 & Stage-3 leads (not in relationships.tsv / panel links)
    validated_leads: dict[tuple[str, str], tuple[int, str]] = {}
    for sr in stage2_rows:
        if sr["screen"] != slug:
            continue
        ga, gb = sr["a"], sr["b"]
        if ga not in focal_gids or gb not in focal_gids:
            continue
        if sr["loco_tv"] in ("", "NA") or int(sr["loco_tv"]) < 20:
            continue
        if float(sr["gk_all_llr"]) >= 20.0 and float(sr["gk_tv_llr"]) >= 7.0:
            ma, mb = sorted((by_gid[ga]["master_id"], by_gid[gb]["master_id"]))
            if (ma, mb) not in rel_src_map:
                src_desc = (
                    f"Study 51 regional Stage-2 validated lead ({sr['gk_all_best']}, "
                    f"GK={sr['gk_all_llr']}/{sr['gk_tv_llr']} LL, LOCO_tv={sr['loco_tv']}/22)"
                )
                validated_leads[(ma, mb)] = (int(sr["ov_all"]), src_desc)

    for s3 in stage3_pairs:
        ga, gb = s3["id1"], s3["id2"]
        if ga not in focal_gids or gb not in focal_gids:
            continue
        if float(s3["sum_ge12_cm"]) >= 20.0:
            ma, mb = sorted((by_gid[ga]["master_id"], by_gid[gb]["master_id"]))
            if (ma, mb) not in rel_src_map and (ma, mb) not in validated_leads:
                src_desc = (
                    f"Study 51 Stage-3 diploid ancIBD lead ({s3['sum_ge4_cm']} cM >=4 cM, "
                    f"{s3['sum_ge12_cm']} cM >=12 cM, max {s3['max_cm']} cM)"
                )
                validated_leads[(ma, mb)] = (int(s3["gw_raw_tv_n"]), src_desc)

    # Cross-panel seam bridges (focal x external panels/anchors from regional screen + Stage-2 + Stage-3)
    s2_by_gids = {tuple(sorted((r["a"], r["b"]))): r for r in stage2_rows if r["screen"] == slug}
    s3_by_gids = {tuple(sorted((r["id1"], r["id2"]))): r for r in stage3_pairs}
    seam_rows: list[dict] = []
    seen_seams: set[tuple[str, str]] = set()
    for r in raw_leads:
        ga, gb = r["a"], r["b"]
        in_a, in_b = ga in focal_gids, gb in focal_gids
        if in_a == in_b:
            continue
        if ga in DUPLICATE_OWNED or gb in DUPLICATE_OWNED:
            continue
        pk = tuple(sorted((ga, gb)))
        if pk in REJECTED_PUBLISHED_PAIRS:
            continue
        s2 = s2_by_gids.get(pk)
        s3 = s3_by_gids.get(pk)
        keep = (
            int(r["reproducible"]) == 1
            or (s2 is not None and s2["gk_all_best"] != "unrelated" and float(s2["gk_all_llr"]) >= 15.0)
            or (s3 is not None and float(s3["sum_ge12_cm"]) >= 12.0)
            or (int(r["trigger"]) == 1 and float(r["z_tv"]) >= 4.0)
        )
        if not keep:
            continue
        seen_seams.add(pk)
        seam_rows.append(
            dict(
                a=ga,
                b=gb,
                panel_a=slug if in_a else r["panel_a"],
                panel_b=slug if in_b else r["panel_b"],
                site_a=r["site_a"],
                site_b=r["site_b"],
                km=r["km"],
                published_status=r["published_status"],
                published_note=r["published_note"],
                ak_ratio=r["ratio"],
                ak_z=r["z"],
                ak_z_tv=r["z_tv"],
                ak_votes=r["priority_votes_fwd"],
                stage2_gk_best=s2["gk_all_best"] if s2 else "NA",
                stage2_gk_llr=f"{s2['gk_all_llr']}/{s2['gk_tv_llr']}" if s2 else "NA",
                stage2_t4_cm=s2["t4_sum12_cm"] if s2 else "NA",
                stage3_sum_ge4_cm=s3["sum_ge4_cm"] if s3 else "NA",
                stage3_sum_ge12_cm=s3["sum_ge12_cm"] if s3 else "NA",
                stage3_max_cm=s3["max_cm"] if s3 else "NA",
            )
        )
    # Add Stage-3 cross-panel bridges not triggered in Stage-1 (e.g., I0562 x SHI008, NUR002 x SHI008, BRE016 x I0562, BRE016 x BRE024, BRE026 x BRE027)
    for pk, s3 in sorted(s3_by_gids.items()):
        ga, gb = pk
        in_a, in_b = ga in focal_gids, gb in focal_gids
        if in_a == in_b or pk in seen_seams:
            continue
        if float(s3["sum_ge12_cm"]) < 12.0:
            continue
        seen_seams.add(pk)
        ext_meta = {
            "I0562.AG": ("iron_age_kazakhstan", "Berel (East Kazakhstan Region, Katonkaragay District)"),
            "NUR002.AG": ("iron_age_kazakhstan", "Nurken-2 (Karaganda Region, Qarqaralı District)"),
            "AKB001.AG": ("iron_age_kazakhstan", "Akbeit-1 (Karaganda Region, Qarqaralı District)"),
            "BRE024.AG": ("steppe_altai", "Berel (East Kazakhstan Region, Katonkaragay District)"),
            "BRE026.AG": ("steppe_altai", "Berel (East Kazakhstan Region, Katonkaragay District)"),
            "CGG_2_021922.SG": ("iron_age_nw_europe", "Kiskundorozsma (Kiskundorozsma)"),
        }
        pa_name, pa_site = (slug, by_gid[ga]["site"]) if in_a else ext_meta.get(ga, ("external", "external"))
        pb_name, pb_site = (slug, by_gid[gb]["site"]) if in_b else ext_meta.get(gb, ("external", "external"))
        seam_rows.append(
            dict(
                a=ga,
                b=gb,
                panel_a=pa_name,
                panel_b=pb_name,
                site_a=pa_site,
                site_b=pb_site,
                km="NA",
                published_status="stage3_diploid",
                published_note=s3["pair_label"],
                ak_ratio="NA",
                ak_z="NA",
                ak_z_tv="NA",
                ak_votes="NA",
                stage2_gk_best="NA",
                stage2_gk_llr="NA",
                stage2_t4_cm="NA",
                stage3_sum_ge4_cm=s3["sum_ge4_cm"],
                stage3_sum_ge12_cm=s3["sum_ge12_cm"],
                stage3_max_cm=s3["max_cm"],
            )
        )
    seam_rows.sort(key=lambda x: (x["stage3_sum_ge12_cm"] == "NA", x["a"], x["b"]))
    write_tsv(
        out_dir / "seam_bridges.tsv",
        seam_rows,
        [
            "a", "b", "panel_a", "panel_b", "site_a", "site_b", "km",
            "published_status", "published_note", "ak_ratio", "ak_z", "ak_z_tv",
            "ak_votes", "stage2_gk_best", "stage2_gk_llr", "stage2_t4_cm",
            "stage3_sum_ge4_cm", "stage3_sum_ge12_cm", "stage3_max_cm",
        ],
    )

    p_dig, link_pairs, n_arms = export_panel_and_evidence(
        panel_name=panel_name,
        protocol=protocol,
        focal_by_mid=focal_by_mid,
        lead_rows=lead_rows,
        win_rows=win_rows,
        rel_src_map=rel_src_map,
        validated_leads=validated_leads,
        builder=builder,
        out_dir=out_dir,
        screen_label=screen_label,
    )
    build_clusters(prefix, focal_by_mid, link_pairs, rel_map, validated_leads, out_dir)
    print(
        f"  {slug}: focal={len(focal_by_mid)} (dup_owned={len(people_rows)-len(focal_by_mid)}), "
        f"links={len(link_pairs)}, recorded={len(rel_map)}, leads={len(validated_leads)}, "
        f"arms={n_arms}, seams={len(seam_rows)}, digest={p_dig[:12]}"
    )
    return dict(
        panel=slug,
        people=len(focal_by_mid),
        duplicate_owned_excluded=len(people_rows) - len(focal_by_mid),
        recorded_controls=len(rel_map),
        validated_leads=len(validated_leads),
        identity_holds_focal=0,
        panel_links=len(link_pairs),
        evidence_arms=n_arms,
        seam_bridges=len(seam_rows),
        panel_digest=p_dig,
    )


def extend_trees(base_trees: Path, refs_dir: Path, out_path: Path) -> tuple[int, int, int, int]:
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

    for sub_out in (SW_OUT, KE_OUT):
        prows = [r for r in read_tsv(sub_out / "people.tsv") if r["group"] == "focal"]
        for r in prows:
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
    print(f"Extended trees.tsv monotonically: {n_before} -> {len(out_rows)} (Y=+{added['Y']}, mt=+{added['mt']})")
    return n_before, len(out_rows), added["Y"], added["mt"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--base-trees", type=Path, required=True, help="Current genetic-networks trees.tsv")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    args = ap.parse_args()

    all_people = read_tsv(TOP_OUT / "poseidon_people.tsv")
    all_inputs = {r["input_id"]: r for r in read_tsv(TOP_OUT / "inputs.tsv")}
    stage2_rows = read_tsv(TOP_OUT / "regional_stage2_audit.tsv")
    stage3_pairs = read_tsv(TOP_OUT / "stage3_pair_summary.tsv")

    s_sw = build_regional_panel(
        slug="sarmatian_wielbark",
        prefix="SW",
        panel_name="Carpathian Basin Sarmatians and Polish Wielbark (Masłomęcz)",
        protocol="study51-sarmatian-wielbark-22-autosomes-12cm-v1",
        cohorts={"schuetz_sarmatians", "golubinski_maslomecz"},
        input_ids=[
            "v66.p1_1240K.aadr.PUB.anno",
            "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
            "schuetz_sarmatians.zip",
            "schuetz_mmc2.xlsx",
            "schuetz_mmc7.xlsx",
            "golubinski_maslomecz.zip",
        ],
        out_dir=SW_OUT,
        src_screen_dir=TOP_OUT / "sarmatian_wielbark",
        all_people=all_people,
        all_inputs=all_inputs,
        stage2_rows=stage2_rows,
        stage3_pairs=stage3_pairs,
        builder=args.builder,
        screen_label="Study 51 Sarmatian/Wielbark adaptive + 20-seed stability",
    )

    s_ke = build_regional_panel(
        slug="kazakh_elite_nomads",
        prefix="KE",
        panel_name="Iron Age Kazakhstan Elite Nomads (Ghalichi 2026)",
        protocol="study51-kazakh-elite-nomads-22-autosomes-12cm-v1",
        cohorts={"ghalichi_nomads"},
        input_ids=[
            "v66.p1_1240K.aadr.PUB.anno",
            "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
            "ghalichi_nomads.zip",
        ],
        out_dir=KE_OUT,
        src_screen_dir=TOP_OUT / "kazakh_elite_nomads",
        all_people=all_people,
        all_inputs=all_inputs,
        stage2_rows=stage2_rows,
        stage3_pairs=stage3_pairs,
        builder=args.builder,
        screen_label="Study 51 Kazakh Elite Nomads adaptive + 20-seed stability",
    )

    write_tsv(TOP_OUT / "panel_summary.tsv", [s_sw, s_ke])
    extend_trees(args.base_trees, args.refs, TOP_OUT / "trees.tsv")
    print("DONE exporting Study 51 portable panels and trees.tsv.")


if __name__ == "__main__":
    main()
