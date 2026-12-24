#!/usr/bin/env python3
"""Study 54 follow-up audit (Part 1 & Part 2):
  1. Build audited ISOGG v15.73 (2020.07.11) -> YFull 14 (y.json) Y-DNA crosswalk for
     2025_Gretzinger_SlavicPeriod (228 focal males), monotonically extend outputs/trees.tsv
     with newly mapped YFull branches, and run a <=180 yr exact cross-panel Y + mtDNA
     lineage sweep against the 27-panel genetic-networks release (7a520ab9...).
  2. Package synced Genetic Kinship 152-model unordered trio results on SP_C008 & SP_C010
     and the Adaptive Kinship Niederwünsch mega-pedigree fold-variance diagnostic into
     tracked 54_slavic_period/outputs/ TSVs.

All paths are supplied via CLI flags; no private or machine-specific paths are embedded.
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

YJSON_SHA256 = "b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86"
NEW_POS_SHA256 = "1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0"
ISOGG_POS_SHA256 = "e7618742e240b114948a5e8a67ed84bbbdee832195428b760eb38cf9af464409"
RELEASE = "7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e"


def file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        assert rows, f"Empty rows for {path}"
        fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_yjson(yjson_path: Path) -> tuple[dict[str, str | None], set[str]]:
    assert file_sha256(yjson_path) == YJSON_SHA256, f"Unexpected y.json SHA-256 at {yjson_path}"
    data = json.loads(yjson_path.read_text(encoding="utf-8"))
    par: dict[str, str | None] = {}
    nodes: set[str] = set()

    def walk(node: str, children: object) -> None:
        nodes.add(node)
        par.setdefault(node, None)
        if isinstance(children, list):
            for ch in children:
                if isinstance(ch, str):
                    nodes.add(ch)
                    par[ch] = node
                elif isinstance(ch, dict):
                    for k, v in ch.items():
                        par[k] = node
                        walk(k, v)
        elif isinstance(children, dict):
            for k, v in children.items():
                par[k] = node
                walk(k, v)

    for r, ch in data.items():
        walk(r, ch)
    return par, nodes


def anc_chain(node: str, par: dict[str, str | None]) -> list[str]:
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par.get(cur)
    return out


def lca(node_set: set[str], par: dict[str, str | None]) -> str | None:
    chains = [anc_chain(n, par)[::-1] for n in node_set if n in par]
    if not chains:
        return None
    res = None
    for step in zip(*chains):
        if len(set(step)) == 1:
            res = step[0]
        else:
            break
    return res


def parse_fallback_date(date_str: str, mean_ce: str | None) -> tuple[int, int] | None:
    s = (date_str or "").strip()
    m = re.search(r"(\d+)\s*(?:cal)?BCE\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (-int(m.group(1)) - 100, int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?BCE", s)
    if m:
        return (-int(m.group(1)) - 100, -int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (int(m.group(1)) - 100, int(m.group(2)))
    if mean_ce not in (None, "", "..", "NA"):
        try:
            mid = int(round(float(mean_ce)))
            return (mid - 250, mid + 150)
        except ValueError:
            pass
    return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True, help="Study 54 work directory")
    ap.add_argument("--out", type=Path, required=True, help="Study 54 tracked outputs directory")
    ap.add_argument("--yleaf", type=Path, required=True, help="Directory holding Yleaf new_positions.txt and isogg_positions_hg19.txt")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    ap.add_argument("--registry", type=Path, required=True, help="genetic-networks checkout")
    ap.add_argument("--builder", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--base-y-crosswalk", type=Path, default=None, help="Optional prior cumulative y_crosswalk.tsv to extend")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    sys.path.insert(0, str(args.registry.resolve()))
    from genetic_network.model import Panel
    from schema_v1 import encode

    # 1. Load YFull 14 tree + Yleaf ISOGG v15.73 tables
    y_par, y_nodes = load_yjson(args.refs / "y.json")
    y_depth = {n: len(anc_chain(n, y_par)) - 1 for n in y_nodes}

    new_pos = args.yleaf / "new_positions.txt"
    isogg_pos = args.yleaf / "isogg_positions_hg19.txt"
    assert file_sha256(new_pos) == NEW_POS_SHA256
    assert file_sha256(isogg_pos) == ISOGG_POS_SHA256

    pos_to_yfull: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    with new_pos.open("r", encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 7 and p[2] in y_nodes:
                pos_to_yfull[(p[3], p[5], p[6])].add(p[2])

    isogg_to_yfull: dict[str, Counter] = defaultdict(Counter)
    isogg_markers: dict[str, list[str]] = defaultdict(list)
    with isogg_pos.open("r", encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 7:
                ib = p[2]
                isogg_markers[ib].append(p[1])
                for yh in pos_to_yfull.get((p[3], p[5], p[6]), ()):
                    isogg_to_yfull[ib][yh] += 1

    # 2. Audit all 228 focal Study 54 males
    people = [r for r in read_tsv(args.out / "people.tsv") if r["group"] == "focal"]
    cw_rows: list[dict] = []
    mapped_y_by_person: dict[str, tuple[str, str]] = {}
    status_cnt = Counter()

    for r in sorted(people, key=lambda x: x["genetic_id"]):
        if r["sex"] != "M":
            continue
        raw = (r["y"] or "").strip()
        if not raw or raw in ("n/a", "..", "NA"):
            continue
        if raw in y_nodes:
            status = "exact_observation"
            tgt = raw
            method = "exact_yjson"
            n_match, n_tot = 0, 0
            note = "Exact match in y.json (projects directly via observation, not crosswalk)"
            mapped_y_by_person[r["genetic_id"]] = (tgt, method)
        elif raw not in isogg_markers:
            status = "unmapped"
            tgt = ""
            method = "absent_from_isogg_table"
            n_match, n_tot = 0, 0
            note = "ISOGG v15.73 string absent from Yleaf isogg_positions_hg19.txt"
        else:
            ym = {k: v for k, v in isogg_to_yfull[raw].items() if k[0] == raw[0]}
            n_tot = len(isogg_markers[raw])
            if len(ym) == 1:
                tgt = next(iter(ym))
                status = "mapped"
                method = "isogg1573_pos_1to1"
                n_match = ym[tgt]
                note = f"Unique hg19-coordinate match ({n_match}/{n_tot} ISOGG v15.73 markers)"
                mapped_y_by_person[r["genetic_id"]] = (tgt, method)
            elif len(ym) > 1:
                l_node = lca(set(ym.keys()), y_par)
                if l_node in ym and "-" in l_node and y_depth.get(l_node, 0) >= 5:
                    tgt = l_node
                    status = "mapped"
                    method = "isogg1573_nested_lca"
                    n_match = sum(ym.values())
                    note = f"Nested single-clade LCA directly observed in hg19 matches (depth={y_depth[l_node]}, hits={dict(sorted(ym.items()))})"
                    mapped_y_by_person[r["genetic_id"]] = (tgt, method)
                else:
                    status = "unmapped"
                    tgt = ""
                    method = "ambiguous_multi_clade"
                    n_match = sum(ym.values())
                    note = f"Non-nested or coarse multi-clade hit (lca={l_node}, hits={dict(sorted(ym.items()))})"
            else:
                status = "unmapped"
                tgt = ""
                method = "no_yfull_pos_overlap"
                n_match = 0
                note = f"ISOGG markers {isogg_markers[raw][:4]} lack matching hg19 coords in new_positions.txt"

        status_cnt[(status, method)] += 1
        cw_rows.append(dict(
            person=r["genetic_id"],
            country=r["country"],
            site=r["site"],
            date=r["date"],
            raw_isogg1573=raw,
            status=status,
            target_yfull14=tgt,
            target_depth=y_depth[tgt] if tgt else "",
            resolution_method=method,
            matched_markers=n_match,
            total_isogg_markers=n_tot,
            audit_note=note,
        ))

    write_tsv(args.out / "y_crosswalk_isogg1573.tsv", cw_rows)
    print(f"Y crosswalk audit ({len(cw_rows)} focal males): {dict(status_cnt)}")

    # 2b. Export cumulative genetic-networks y_crosswalk.tsv (exact extensions.py contract:
    # only unflagged non-exact archive Y observations enter; exact y.json matches project via observations)
    GRETZINGER_ZIP_SHA256 = "15c4fd6f91e4c19a3d10573ea3ab6394a20fee3a083370dc3336ef2f84963749"
    pby_focal = {r["genetic_id"]: r for r in people}
    base_cw_path = args.base_y_crosswalk or (args.registry / "releases" / RELEASE / "context/merged/y_crosswalk.tsv")
    cum_cw = read_tsv(base_cw_path)
    n_base_cw = len(cum_cw)
    n_added_mapped = n_added_unmapped = n_skipped_flagged = 0
    for r in cw_rows:
        if r["status"] == "exact_observation":
            continue
        pr = pby_focal[r["person"]]
        if pr.get("warnings", "..") not in ("", ".."):
            n_skipped_flagged += 1
            continue
        raw = r["raw_isogg1573"]
        if ";" in raw or raw.endswith("?") or "(?)" in raw:
            n_skipped_flagged += 1
            continue
        st = r["status"]
        assert st in ("mapped", "unmapped")
        if st == "mapped":
            n_added_mapped += 1
        else:
            n_added_unmapped += 1
        cum_cw.append(dict(
            status=st,
            panel="slavic_period",
            cohort="gretzinger_slavic_period",
            person=r["person"],
            observation_id=f"{r['person']}/Y",
            source_sha256=GRETZINGER_ZIP_SHA256,
            raw_branch=raw,
            evidence_marker=raw,
            target_branch=r["target_yfull14"] if st == "mapped" else "..",
            resolution_method=r["resolution_method"],
            has_negative_exclusion="0",
            negative_exclusions="..",
            audit_note=r["audit_note"],
        ))
    write_tsv(
        args.out / "y_crosswalk.tsv",
        cum_cw,
        [
            "status", "panel", "cohort", "person", "observation_id", "source_sha256",
            "raw_branch", "evidence_marker", "target_branch", "resolution_method",
            "has_negative_exclusion", "negative_exclusions", "audit_note",
        ],
    )
    print(
        f"Exported cumulative y_crosswalk.tsv: {n_base_cw} -> {len(cum_cw)} "
        f"(slavic_period: +{n_added_mapped} mapped, +{n_added_unmapped} unmapped, {n_skipped_flagged} flagged skipped)"
    )

    # 3. Monotonically extend outputs/trees.tsv to include all mapped YFull 14 nodes & ancestors
    base_tree_rows = read_tsv(args.out / "trees.tsv")
    t_nodes = {(r["system"], r["branch"]): (r["parent"], int(r["depth"])) for r in base_tree_rows}
    n_tree_before = len(t_nodes)
    y_added = 0
    for tgt, _ in mapped_y_by_person.values():
        path = list(reversed(anc_chain(tgt, y_par)))
        for depth, node in enumerate(path):
            parent = "" if depth == 0 else path[depth - 1]
            key = ("Y", node)
            if key not in t_nodes:
                t_nodes[key] = (parent, depth)
                y_added += 1
            else:
                assert t_nodes[key] == (parent, depth), f"Non-monotonic Y tree conflict at {key}"
    write_tsv(
        args.out / "trees.tsv",
        [dict(system=s, branch=b, parent=p, depth=d) for (s, b), (p, d) in sorted(t_nodes.items())],
        ["system", "branch", "parent", "depth"],
    )
    print(f"Extended outputs/trees.tsv with YFull 14 crosswalk branches: {n_tree_before} -> {len(t_nodes)} (Y=+{y_added})")

    # 4. Complete <=180 yr exact cross-panel Y + mtDNA lineage sweep against 27-panel release
    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")
    pacific_sites: dict[str, str] = {}
    pac_path = rel_dir / "context/pacific/people.tsv"
    if pac_path.exists():
        for row in read_tsv(pac_path):
            pacific_sites[row["person"]] = row.get("locality") or row.get("site") or "Mariana Islands"

    births: dict[str, tuple[int, int]] = {}
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        o = json.loads(line)
        if o["kind"] == "birth":
            births[o["person"]] = (int(o["early"]), int(o["late"]))
    for pid, prof in panel.people.items():
        if pid not in births:
            fb = parse_fallback_date(prof.get("date", ""), prof.get("mean_ce"))
            if fb is not None:
                births[pid] = fb

    proj_obs: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    proj_cw: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    for line in (rel_dir / "context/merged/projection.jsonl").read_text(encoding="utf-8").splitlines():
        o = json.loads(line)
        if o["kind"] == "project":
            proj_obs[o["system"]] = o["observations"]
            proj_cw[o["system"]] = o.get("crosswalk", {})

    ext_by_branch: dict[str, dict[str, list[tuple[str, str]]]] = {
        "Y": defaultdict(list),
        "mt": defaultdict(list),
    }
    ext_person_branch: dict[str, dict[str, tuple[str, str]]] = {"Y": {}, "mt": {}}
    for lf in sorted((rel_dir / "context").glob("*/lineages.jsonl")):
        if lf.parent.name == "merged":
            continue
        for line in lf.read_text(encoding="utf-8").splitlines():
            o = json.loads(line)
            if o.get("kind") != "observation":
                continue
            sys_k = o["system"]
            if sys_k not in ("Y", "mt"):
                continue
            k = sha256(encode([o["source_sha256"], o["id"]]).encode()).hexdigest()
            if k in proj_obs[sys_k]:
                br, via = proj_obs[sys_k][k], "exact"
            elif k in proj_cw[sys_k]:
                br, via = proj_cw[sys_k][k], "crosswalk"
            else:
                continue
            prev = ext_person_branch[sys_k].get(o["person"])
            if prev is None or o["method"] == "markers":
                ext_person_branch[sys_k][o["person"]] = (br, via)

    for sys_k in ("Y", "mt"):
        for pid, (br, via) in ext_person_branch[sys_k].items():
            ext_by_branch[sys_k][br].append((pid, via))

    print(
        f"Loaded 27-panel projected placements: Y={len(ext_person_branch['Y'])} ({len(ext_by_branch['Y'])} branches), "
        f"mt={len(ext_person_branch['mt'])} ({len(ext_by_branch['mt'])} branches)"
    )

    # Match all 492 focal Gretzinger individuals against 27-panel release (exact branch, <=180 yr birth gap)
    mt_tree_nodes = {b for (s, b) in t_nodes if s == "mt"}
    match_rows: list[dict] = []
    pair_systems: dict[tuple[str, str], set[str]] = defaultdict(set)

    for r in people:
        gid = r["genetic_id"]
        b1 = (int(r["early"]) - 100, int(r["late"]))
        # Y
        if gid in mapped_y_by_person:
            y_br, y_via = mapped_y_by_person[gid]
            ext_list = ext_by_branch["Y"].get(y_br, [])
            for ep, ep_via in ext_list:
                b2 = births.get(ep)
                if b2 is None:
                    continue
                gap = max(0, max(b1[0], b2[0]) - min(b1[1], b2[1]))
                if gap <= 180:
                    prof = panel.people[ep]
                    nets = ",".join(sorted(prof["networks"]))
                    site2 = prof.get("site") or pacific_sites.get(ep, "")
                    pair_systems[(gid, ep)].add("Y")
                    match_rows.append(dict(
                        system="Y",
                        branch=y_br,
                        branch_depth=t_nodes[("Y", y_br)][1],
                        ext_carriers=len(ext_list),
                        slavic_id=gid,
                        slavic_country=r["country"],
                        slavic_site=r["site"],
                        slavic_date=r["date"],
                        slavic_raw_branch=r["y"],
                        slavic_via=y_via,
                        ext_id=ep,
                        ext_panels=nets,
                        ext_site=site2,
                        ext_date=prof.get("date", ""),
                        ext_via=ep_via,
                        birth_gap_yr=gap,
                    ))
        # mt
        mt_br = (r["mt"] or "").strip()
        if mt_br in mt_tree_nodes:
            ext_list = ext_by_branch["mt"].get(mt_br, [])
            for ep, ep_via in ext_list:
                b2 = births.get(ep)
                if b2 is None:
                    continue
                gap = max(0, max(b1[0], b2[0]) - min(b1[1], b2[1]))
                if gap <= 180:
                    prof = panel.people[ep]
                    nets = ",".join(sorted(prof["networks"]))
                    site2 = prof.get("site") or pacific_sites.get(ep, "")
                    pair_systems[(gid, ep)].add("mt")
                    match_rows.append(dict(
                        system="mt",
                        branch=mt_br,
                        branch_depth=t_nodes[("mt", mt_br)][1],
                        ext_carriers=len(ext_list),
                        slavic_id=gid,
                        slavic_country=r["country"],
                        slavic_site=r["site"],
                        slavic_date=r["date"],
                        slavic_raw_branch=mt_br,
                        slavic_via="exact_phylotree",
                        ext_id=ep,
                        ext_panels=nets,
                        ext_site=site2,
                        ext_date=prof.get("date", ""),
                        ext_via=ep_via,
                        birth_gap_yr=gap,
                    ))

    dual_pairs = {pk for pk, syss in pair_systems.items() if syss == {"Y", "mt"}}
    for m in match_rows:
        m["dual_exact"] = int((m["slavic_id"], m["ext_id"]) in dual_pairs)

    match_rows.sort(key=lambda x: (-x["dual_exact"], x["ext_carriers"], -x["branch_depth"], x["system"], x["branch"], x["slavic_id"], x["ext_id"]))
    write_tsv(args.out / "uniparental_cross_panel.tsv", match_rows)

    y_matches = [m for m in match_rows if m["system"] == "Y"]
    mt_matches = [m for m in match_rows if m["system"] == "mt"]
    by_panel_y = Counter(m["ext_panels"] for m in y_matches)
    by_panel_mt = Counter(m["ext_panels"] for m in mt_matches)
    print(
        f"Cross-panel <=180 yr exact matches: total={len(match_rows)} "
        f"(Y={len(y_matches)} across {len({m['branch'] for m in y_matches})} branches; "
        f"mt={len(mt_matches)} across {len({m['branch'] for m in mt_matches})} branches; "
        f"dual_exact_pairs={len(dual_pairs)})"
    )
    print("  Y top panels:", by_panel_y.most_common(8))
    print("  mt top panels:", by_panel_mt.most_common(8))

    print("\n--- Dual-exact (Y + mt, <=180 yr) pairs ---")
    for gid, ep in sorted(dual_pairs):
        ys = [m for m in y_matches if m["slavic_id"] == gid and m["ext_id"] == ep][0]
        ms = [m for m in mt_matches if m["slavic_id"] == gid and m["ext_id"] == ep][0]
        print(f"  DUAL: {gid} ({ys['slavic_country']}|{ys['slavic_site']} {ys['slavic_date']}) <-> {ep} ({ys['ext_panels']}|{ys['ext_site']} {ys['ext_date']}) | Y={ys['branch']} (n_ext={ys['ext_carriers']}), mt={ms['branch']} (n_ext={ms['ext_carriers']}) gap={ys['birth_gap_yr']}")

    print("\n--- Top 20 rarest/deepest Y cross-panel matches ---")
    seen_b = set()
    for m in y_matches:
        if (m["branch"], m["ext_panels"]) in seen_b:
            continue
        seen_b.add((m["branch"], m["ext_panels"]))
        print(f"  Y n_ext={m['ext_carriers']:3d} dep={m['branch_depth']:2d} {m['branch']:14s} | {m['slavic_id']:12s} ({m['slavic_country']:7s}|{m['slavic_site'][:16]:16s} {m['slavic_date']:11s}) <-> {m['ext_id']:14s} ({m['ext_panels'][:20]:20s}|{m['ext_site'][:22]:22s}) gap={m['birth_gap_yr']}")
        if len(seen_b) >= 20:
            break

    print("\n--- Top 20 rarest/deepest mt cross-panel matches ---")
    seen_b = set()
    for m in mt_matches:
        if (m["branch"], m["ext_panels"]) in seen_b:
            continue
        seen_b.add((m["branch"], m["ext_panels"]))
        print(f"  mt n_ext={m['ext_carriers']:3d} dep={m['branch_depth']:2d} {m['branch']:14s} | {m['slavic_id']:12s} ({m['slavic_country']:7s}|{m['slavic_site'][:16]:16s} {m['slavic_date']:11s}) <-> {m['ext_id']:14s} ({m['ext_panels'][:20]:20s}|{m['ext_site'][:22]:22s}) gap={m['birth_gap_yr']}")
        if len(seen_b) >= 20:
            break

    # 5. Copy synced Part 2 tables into tracked outputs/
    trios = read_tsv(args.work / "regional_out/sp_c008_c010_trios.tsv")
    write_tsv(args.out / "sp_c008_c010_trios.tsv", trios)
    fold_diag = read_tsv(args.work / "regional_out/niederwuensch_fold_diagnostic.tsv")
    write_tsv(args.out / "niederwuensch_fold_diagnostic.tsv", fold_diag)

    # 6. Update panel_summary.tsv with follow-up metrics
    ps = read_tsv(args.out / "panel_summary.tsv")[0]
    total_y_added = len(t_nodes) - int(ps["trees_before"]) - int(ps["trees_added_mt"])
    ps["trees_after"] = str(len(t_nodes))
    ps["trees_added_y"] = str(total_y_added)
    ps["y_males_total"] = str(len(cw_rows))
    ps["y_exact_obs"] = str(sum(1 for r in cw_rows if r["status"] == "exact_observation"))
    ps["y_crosswalk_mapped"] = str(sum(1 for r in cw_rows if r["status"] == "mapped"))
    ps["y_unmapped"] = str(sum(1 for r in cw_rows if r["status"] == "unmapped"))
    ps["cross_panel_y_matches_180yr"] = str(len(y_matches))
    ps["cross_panel_mt_matches_180yr"] = str(len(mt_matches))
    ps["cross_panel_dual_exact_180yr"] = str(len(dual_pairs))
    write_tsv(args.out / "panel_summary.tsv", [ps])


if __name__ == "__main__":
    main()
