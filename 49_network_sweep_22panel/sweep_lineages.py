#!/usr/bin/env python3
"""Part A of Study 49 (49_network_sweep_22panel):
Complete 22-panel (6,463-person) cross-panel uniparental lineage and graph sweep on
genetic-networks release d9ddd37c... (using projected Yleaf YFull 14 + PhyloTree RSRS 17.2
placements including 107 projected Study 43 PRJEB53564 BAM-recovered mtDNA calls and
SB604.SG's BAM-recovered YFull J-ZS4306 call).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [str(ROOT / "03_adaptive_kinship")]
from panels import digest, write

RELEASE = "d9ddd37cd2a9c5d9e5466706c9f0d8bbc1c789629c45fbaa80bf65ef146f8d9c"
NEW_PANELS = {"maghreb_canaries", "nubia_kulubnarti", "steppe_altai"}
NEW_IDS = {"SB604.SG"}


def ancestors(node: str, par: dict[str, str | None]) -> list[str]:
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par.get(cur)
    return out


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
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks repo")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    sys.path.insert(0, str(args.registry.resolve()))
    from genetic_network.model import Panel
    from schema_v1 import encode

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")

    # Load births and holds from merged pedigrees (with fallback calendar bounds for contextual arms)
    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif r["kind"] == "arm" and r["evidence"] == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    n_fallback = 0
    for pid, prof in panel.people.items():
        if pid not in births:
            fb = parse_fallback_date(prof.get("date", ""), prof.get("mean_ce"))
            if fb is not None:
                births[pid] = fb
                n_fallback += 1

    # Load projected reference trees & observations
    trees_par: dict[str, dict[str, str | None]] = {"Y": {}, "mt": {}}
    proj_obs: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    for line in (rel_dir / "context/merged/projection.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "tree":
            trees_par[r["system"]] = r["parents"]
        elif r["kind"] == "project":
            proj_obs[r["system"]] = r["observations"]

    # Map each person -> projected branch + provenance method
    person_branch: dict[str, dict[str, tuple[str, str]]] = {"Y": {}, "mt": {}}
    for lf in sorted((rel_dir / "context").glob("*/lineages.jsonl")):
        if lf.parent.name == "merged":
            continue
        for line in lf.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if r.get("kind") != "observation":
                continue
            sys_k = r["system"]
            if sys_k not in ("Y", "mt"):
                continue
            k = sha256(encode([r["source_sha256"], r["id"]]).encode()).hexdigest()
            if k in proj_obs[sys_k]:
                prev = person_branch[sys_k].get(r["person"])
                if prev is None or r["method"] == "markers":
                    person_branch[sys_k][r["person"]] = (proj_obs[sys_k][k], r["method"])

    def birth_gap(a: str, b: str) -> int | None:
        ba, bb = births.get(a), births.get(b)
        if not ba or not bb:
            return None
        return max(0, max(ba[0], bb[0]) - min(ba[1], bb[1]))

    def involves_new(a: str, b: str) -> int:
        if a in NEW_IDS or b in NEW_IDS:
            return 1
        na = set(panel.people[a]["networks"])
        nb = set(panel.people[b]["networks"])
        return int(bool((na | nb) & NEW_PANELS))

    # Enumerate cross-panel matches <= 180 yr
    exact_rows = []
    panel_pair_counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
    exact_sets = {"Y": set(), "mt": set()}
    nested_sets = {"Y": set(), "mt": set()}
    supp_exact_cnt = 0
    new_exact_cnt = 0

    for sys_k in ("Y", "mt"):
        par = trees_par[sys_k]
        pmap = person_branch[sys_k]
        by_node: dict[str, list[str]] = defaultdict(list)
        for pid, (br, _meth) in pmap.items():
            by_node[br].append(pid)

        for br, pids in sorted(by_node.items()):
            pids.sort()
            ancs = ancestors(br, par)
            # 1. Exact matches
            for i in range(len(pids)):
                a = pids[i]
                na = frozenset(panel.people[a]["networks"])
                for j in range(i + 1, len(pids)):
                    b = pids[j]
                    nb = frozenset(panel.people[b]["networks"])
                    if na & nb:
                        continue
                    pk = (a, b) if a < b else (b, a)
                    if pk in holds:
                        continue
                    gap = birth_gap(a, b)
                    if gap is None or gap > 180:
                        continue
                    exact_sets[sys_k].add(pk)
                    p1, p2 = sorted((",".join(sorted(na)), ",".join(sorted(nb))))
                    panel_pair_counts[(p1, p2)][f"exact_{sys_k}"] += 1
                    ma, mb = pmap[pk[0]][1], pmap[pk[1]][1]
                    has_supp = int("markers" in (ma, mb))
                    supp_exact_cnt += has_supp
                    is_new = involves_new(pk[0], pk[1])
                    new_exact_cnt += is_new
                    pa, pb = panel.people[pk[0]], panel.people[pk[1]]
                    exact_rows.append(dict(
                        a=pk[0], b=pk[1],
                        master_a=pa["master_id"], master_b=pb["master_id"],
                        panels_a=",".join(sorted(pa["networks"])),
                        panels_b=",".join(sorted(pb["networks"])),
                        site_a=pa["site"], site_b=pb["site"],
                        date_a=pa["date"], date_b=pb["date"],
                        min_birth_gap_yr=gap,
                        system=sys_k,
                        branch=br,
                        method_a=ma, method_b=mb,
                        has_supplemental=has_supp,
                        involves_new_panel=is_new,
                    ))
            # 2. Nested matches (descendant br vs strict ancestor anc)
            for anc in ancs[1:]:
                anc_pids = by_node.get(anc)
                if not anc_pids:
                    continue
                for a in pids:
                    na = frozenset(panel.people[a]["networks"])
                    for b in anc_pids:
                        nb = frozenset(panel.people[b]["networks"])
                        if na & nb:
                            continue
                        pk = (a, b) if a < b else (b, a)
                        if pk in holds:
                            continue
                        gap = birth_gap(a, b)
                        if gap is None or gap > 180:
                            continue
                        nested_sets[sys_k].add(pk)
                        p1, p2 = sorted((",".join(sorted(na)), ",".join(sorted(nb))))
                        panel_pair_counts[(p1, p2)][f"nested_{sys_k}"] += 1

    dual_exact = exact_sets["Y"] & exact_sets["mt"]
    dual_any = (exact_sets["Y"] | nested_sets["Y"]) & (exact_sets["mt"] | nested_sets["mt"])
    for r in exact_rows:
        r["dual_exact_y_mt"] = int((r["a"], r["b"]) in dual_exact)

    exact_rows.sort(
        key=lambda r: (
            -r["dual_exact_y_mt"], -r["involves_new_panel"], r["min_birth_gap_yr"],
            r["system"] != "Y", r["panels_a"], r["panels_b"], r["a"], r["b"],
        )
    )
    write(
        OUT / "lineage_exact_180yr.tsv",
        exact_rows,
        ["a", "b", "master_a", "master_b", "panels_a", "panels_b", "site_a", "site_b",
         "date_a", "date_b", "min_birth_gap_yr", "system", "branch", "method_a", "method_b",
         "has_supplemental", "involves_new_panel", "dual_exact_y_mt"],
    )

    pcount_rows = []
    for (p1, p2), c in sorted(
        panel_pair_counts.items(),
        key=lambda kv: (-(kv[1]["exact_Y"] + kv[1]["exact_mt"]), -(kv[1]["nested_Y"] + kv[1]["nested_mt"]), kv[0]),
    ):
        pcount_rows.append(dict(
            panels_1=p1, panels_2=p2,
            exact_Y=c["exact_Y"], exact_mt=c["exact_mt"],
            nested_Y=c["nested_Y"], nested_mt=c["nested_mt"],
            total_exact=c["exact_Y"] + c["exact_mt"],
            total_any=c["exact_Y"] + c["exact_mt"] + c["nested_Y"] + c["nested_mt"],
        ))
    write(OUT / "lineage_panel_counts.tsv", pcount_rows)

    adj = defaultdict(set)
    for lk in panel.links:
        adj[lk.a].add(lk.b); adj[lk.b].add(lk.a)
    seen_v, comp_sizes = set(), []
    for u in adj:
        if u in seen_v:
            continue
        st, sz = [u], 0
        seen_v.add(u)
        while st:
            cur = st.pop()
            sz += 1
            for nb in adj[cur]:
                if nb not in seen_v:
                    seen_v.add(nb); st.append(nb)
        comp_sizes.append(sz)
    comp_sizes.sort(reverse=True)

    write(OUT / "graph_summary.tsv", [dict(
        release=RELEASE,
        panels=22,
        historical_people=len(panel.people),
        historical_roots=len(panel.roots),
        modern_participants=len(panel.modern),
        linked_pairs=len({tuple(sorted((lk.a, lk.b))) for lk in panel.links}),
        measured_segments=len(panel.links),
        reviewed_holds=len(holds),
        fallback_birth_dates=n_fallback,
        connected_components=len(comp_sizes),
        largest_component=comp_sizes[0] if comp_sizes else 0,
        projected_Y_people=len(person_branch["Y"]),
        projected_mt_people=len(person_branch["mt"]),
        xpanel_180yr_exact_Y=len(exact_sets["Y"]),
        xpanel_180yr_nested_Y=len(nested_sets["Y"] - exact_sets["Y"]),
        xpanel_180yr_exact_mt=len(exact_sets["mt"]),
        xpanel_180yr_nested_mt=len(nested_sets["mt"] - exact_sets["mt"]),
        xpanel_180yr_dual_exact=len(dual_exact),
        xpanel_180yr_dual_any=len(dual_any),
        xpanel_180yr_exact_with_supp=supp_exact_cnt,
        xpanel_180yr_exact_new_panel=new_exact_cnt,
    )])

    inputs = []
    for fn, acc in (
        ("merged.jsonl", f"genetic-networks release {RELEASE}"),
        ("context/merged/pedigrees.jsonl", f"genetic-networks release {RELEASE}"),
        ("context/merged/projection.jsonl", f"genetic-networks release {RELEASE}"),
        ("context/supplemental/prjeb53564_mt.tsv", f"genetic-networks release {RELEASE}"),
        ("context/supplemental/prjeb55223_sb604_y.tsv", f"genetic-networks release {RELEASE}"),
    ):
        p = rel_dir / fn
        inputs.append(dict(input_id=fn, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "registry_inputs.tsv", inputs)

    print(
        f"Part A complete ({len(panel.people)} people, 22 panels, fallback_births={n_fallback}): "
        f"exact_Y={len(exact_sets['Y'])}, nested_Y={len(nested_sets['Y']-exact_sets['Y'])}, "
        f"exact_mt={len(exact_sets['mt'])}, nested_mt={len(nested_sets['mt']-exact_sets['mt'])}, "
        f"dual_exact={len(dual_exact)}, supp_exact={supp_exact_cnt}, new_panel_exact={new_exact_cnt}"
    )


if __name__ == "__main__":
    main()
