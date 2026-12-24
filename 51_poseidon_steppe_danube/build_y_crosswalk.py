#!/usr/bin/env python3
"""Build an audited, marker-anchored Y-DNA crosswalk and monotonically extend trees.tsv
for non-AADR/Poseidon archive Y observations onto Yleaf YFull 14 (genid/Yleaf@eaf7b30).

All inputs are passed via CLI flags; no private or machine-specific paths are embedded.
Enforces genetic-network-discovery commit b0f0666's exact projection contract:
  - Exact-name matches in y.json (Sirak, Carrion, Tarrega ROQ2/ROQ7, Ghalichi SHI004)
    are NOT placed in the crosswalk (they project via observations); their nodes and
    ancestor chains are added monotonically to trees.tsv.
  - Only marker-anchored non-identical labels enter status=mapped rows of y_crosswalk.tsv.
  - Negative exclusions *(x...) are audited against Yleaf YFull 14 descendant edges;
    any call whose positive and excluded markers collide on the same target node
    (e.g. MIJ-3_MNT E-FGC11422/etc*(xL142.1)) is conservatively left unmapped.
  - Pure ISOGG-only labels without defining Y markers (Ghalichi 19, Feldman 1) and
    absent/typoed markers (PL082 I1-Z0241, CSO-502_MNT E-BY6500) are explicitly
    recorded with status=unmapped.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re

YJSON_SHA256 = "b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86"
NEW_POS_SHA256 = "1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0"
ISOGG_POS_SHA256 = "e7618742e240b114948a5e8a67ed84bbbdee832195428b760eb38cf9af464409"

CROSSWALK_FIELDS = [
    "status",
    "panel",
    "cohort",
    "person",
    "observation_id",
    "source_sha256",
    "raw_branch",
    "evidence_marker",
    "target_branch",
    "resolution_method",
    "has_negative_exclusion",
    "negative_exclusions",
    "audit_note",
]


def file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def load_yjson_parents(yjson_path: Path) -> tuple[dict[str, str | None], set[str]]:
    assert file_sha256(yjson_path) == YJSON_SHA256, f"Unexpected y.json SHA-256 at {yjson_path}"
    data = json.loads(yjson_path.read_text(encoding="utf-8"))
    parent: dict[str, str | None] = {}
    nodes: set[str] = set()

    def walk(node: str, children: object) -> None:
        nodes.add(node)
        if node not in parent:
            parent[node] = None
        if isinstance(children, list):
            for ch in children:
                if isinstance(ch, str):
                    nodes.add(ch)
                    parent[ch] = node
                elif isinstance(ch, dict):
                    for k, v in ch.items():
                        parent[k] = node
                        walk(k, v)
        elif isinstance(children, dict):
            for k, v in children.items():
                parent[k] = node
                walk(k, v)

    for root, ch in data.items():
        walk(root, ch)
    return parent, nodes


def is_strict_descendant(parent: dict[str, str | None], child: str, anc: str) -> bool:
    cur = parent.get(child)
    while cur is not None:
        if cur == anc:
            return True
        cur = parent.get(cur)
    return False


def load_yleaf_tables(
    yleaf_dir: Path, y_nodes: set[str]
) -> tuple[dict[str, set[str]], dict[tuple[str, str, str], set[str]], dict[str, tuple[str, str, str, str]], Counter]:
    new_pos = yleaf_dir / "new_positions.txt"
    isogg_pos = yleaf_dir / "isogg_positions_hg19.txt"
    assert file_sha256(new_pos) == NEW_POS_SHA256, f"Unexpected new_positions.txt SHA-256 at {new_pos}"
    assert file_sha256(isogg_pos) == ISOGG_POS_SHA256, f"Unexpected isogg_positions_hg19.txt SHA-256 at {isogg_pos}"

    snp_to_yfull: dict[str, set[str]] = defaultdict(set)
    pos_to_yfull: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    with new_pos.open(encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 7 and parts[2] in y_nodes:
                snp_to_yfull[parts[1]].add(parts[2])
                pos_to_yfull[(parts[3], parts[5], parts[6])].add(parts[2])

    isogg_marker: dict[str, tuple[str, str, str, str]] = {}
    e1b_v13_map: Counter = Counter()
    with isogg_pos.open(encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 7:
                isogg_marker[parts[1]] = (parts[2], parts[3], parts[5], parts[6])
                if parts[2] == "E1b1b1a1b1a":
                    for yhg in pos_to_yfull.get((parts[3], parts[5], parts[6]), ()):
                        if yhg.startswith("E"):
                            e1b_v13_map[yhg] += 1
    assert set(e1b_v13_map) == {"E-V13"} and e1b_v13_map["E-V13"] >= 7, f"Unexpected E1b1b1a1b1a map: {e1b_v13_map}"
    return snp_to_yfull, pos_to_yfull, isogg_marker, e1b_v13_map


def cohort_label(panel: str, source: str, p_row: dict[str, str] | None) -> str:
    if p_row is not None and p_row.get("cohort"):
        return p_row["cohort"]
    s = source.lower()
    if "sirak" in s:
        return "sirak_colombia"
    if "carri" in s:
        return "carrion_iberia"
    if "prjeb107193" in s:
        return "tarrega_prjeb107193"
    if "feldman" in s:
        return "feldman_oceania"
    return panel


def parse_negative_exclusions(text: str) -> list[str]:
    m = re.search(r"\(x([^)]+)\)", text)
    if not m:
        return []
    return [tok.strip() for tok in m.group(1).split(",") if tok.strip()]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-trees", type=Path, required=True, help="Existing trees.tsv to extend monotonically")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding pinned y.json")
    ap.add_argument("--yleaf-dir", type=Path, required=True, help="Directory holding Yleaf@eaf7b30 new_positions.txt and isogg_positions_hg19.txt")
    ap.add_argument("--collection", type=Path, required=True, help="genetic-networks current/ release directory")
    ap.add_argument("--poseidon-people", type=Path, required=True, help="Study 51 outputs/poseidon_people.tsv")
    ap.add_argument("--out-crosswalk", type=Path, required=True, help="Output path for y_crosswalk.tsv")
    ap.add_argument("--out-trees", type=Path, required=True, help="Output path for monotonically extended trees.tsv")
    args = ap.parse_args()

    y_parent, y_nodes = load_yjson_parents(args.refs / "y.json")
    snp_to_yfull, pos_to_yfull, isogg_marker, _ = load_yleaf_tables(args.yleaf_dir, y_nodes)

    with args.poseidon_people.open(encoding="utf-8", newline="") as f:
        p_rows = {r["genetic_id"]: r for r in csv.DictReader(f, delimiter="\t")}

    # Collect all distinct eligible (unflagged, non-null, non-uncertain) tree=(None, None) Y observations
    ctx_dir = args.collection / "context"
    elig_none_y: dict[tuple[str, str], tuple[str, dict]] = {}
    for lin_path in sorted(ctx_dir.glob("*/lineages.jsonl")):
        pnl = lin_path.parent.name
        if pnl in ("merged", "supplemental"):
            continue
        with lin_path.open(encoding="utf-8") as f:
            for line in f:
                row = json.loads(line)
                if row.get("kind") != "observation" or row.get("system") != "Y":
                    continue
                if row.get("flags") or row.get("branch") is None or row.get("support") == "uncertain":
                    continue
                if (row.get("tree"), row.get("version")) != (None, None):
                    continue
                key = (row["source_sha256"], row["id"])
                if key in elig_none_y:
                    assert elig_none_y[key][1] == row, f"Conflicting observation for {key}"
                else:
                    elig_none_y[key] = (pnl, row)

    exact_branches: set[str] = set()
    exact_counts: Counter = Counter()
    cw_rows: list[dict[str, str]] = []

    for (_, _), (pnl, obs) in sorted(elig_none_y.items(), key=lambda x: (x[1][0], x[1][1]["person"], x[1][1]["id"])):
        person = obs["person"]
        oid = obs["id"]
        src_sha = obs["source_sha256"]
        raw = obs["branch"]
        pr = p_rows.get(person)
        cohort = cohort_label(pnl, obs["source"], pr)

        # Exact-name matches belong in observations (never crosswalk)
        if raw in y_nodes:
            exact_branches.add(raw)
            exact_counts[cohort] += 1
            continue

        ym = (pr.get("y_marker", "").strip() if pr is not None else "")
        target = ""
        method = ""
        note = ""
        ev_marker = ym if ym else raw
        excls: list[str] = []

        if cohort == "schuetz_sarmatians":
            assert ym and "-" in ym, f"Missing Schuetz y_marker for {person}"
            pref = ym.split("-", 1)[0][:1]
            marker = re.split(r"[\*(/,]", ym.split("-", 1)[1])[0].strip()
            excls = parse_negative_exclusions(ym)
            cand_direct = f"{pref}-{marker}"
            hgs_pos = {h for h in snp_to_yfull.get(marker, set()) if h.startswith(pref)}

            cand_target = ""
            cand_method = ""
            if cand_direct in y_nodes:
                cand_target, cand_method = cand_direct, "yjson_direct"
            elif len(hgs_pos) == 1:
                cand_target, cand_method = next(iter(hgs_pos)), "yleaf_new_positions_marker"
            elif marker in isogg_marker:
                ihg, pos, anc, der = isogg_marker[marker]
                phgs = {h for h in pos_to_yfull.get((pos, anc, der), set()) if h.startswith(pref)}
                if len(phgs) == 1:
                    cand_target = next(iter(phgs))
                    cand_method = "yleaf_hg19_coord_match"
                    note = f"hg19 chrY:{pos} {anc}>{der} matches Yleaf@eaf7b30 {cand_target}"
                elif ihg == "E1b1b1a1b1a" and raw == "E1b1b1a1b1a":
                    cand_target = "E-V13"
                    cand_method = "yleaf_isogg_E1b1b1a1b1a_plus_excl"
                    note = "Page102 is E1b1b1a1b1a in isogg_positions_hg19.txt; 7/7 E-clade coords map to E-V13 and all indexed exclusions descend from E-V13"

            if not cand_target:
                cw_rows.append(dict(
                    status="unmapped", panel=pnl, cohort=cohort, person=person,
                    observation_id=oid, source_sha256=src_sha, raw_branch=raw,
                    evidence_marker=ev_marker, target_branch="..", resolution_method="..",
                    has_negative_exclusion=str(int(bool(excls))),
                    negative_exclusions=",".join(excls) if excls else "..",
                    audit_note=f"marker {marker} absent from Yleaf@eaf7b30 new_positions.txt",
                ))
                continue

            # Negative-exclusion collision check: reject if any excluded SNP's sole {pref}-clade node
            # is NOT a strict descendant of cand_target (e.g., collides on cand_target itself).
            collided = []
            for tok in excls:
                ehgs = [h for h in snp_to_yfull.get(tok, set()) if h.startswith(pref)]
                if ehgs and not any(is_strict_descendant(y_parent, eh, cand_target) for eh in ehgs):
                    collided.append(f"{tok}->{','.join(sorted(ehgs))}")
            if collided:
                cw_rows.append(dict(
                    status="unmapped", panel=pnl, cohort=cohort, person=person,
                    observation_id=oid, source_sha256=src_sha, raw_branch=raw,
                    evidence_marker=ev_marker, target_branch="..", resolution_method="..",
                    has_negative_exclusion="1",
                    negative_exclusions=",".join(excls),
                    audit_note=f"excluded marker collides with target {cand_target} in Yleaf@eaf7b30 ({';'.join(collided)})",
                ))
                continue

            target, method = cand_target, cand_method
            if excls and not note:
                note = "projecting X*(x...) onto X; audit downstream sweep hits against negative_exclusions"

        elif cohort == "golubinski_maslomecz":
            assert "-" in raw, f"Unexpected Golubinski label {raw} for {person}"
            pref, marker = raw.split("-", 1)
            cand_direct = f"{pref[0]}-{marker}"
            if cand_direct in y_nodes:
                target = cand_direct
                method = "clade_prefix_to_yjson_direct"
                note = f"clade prefix {pref} normalized to canonical Yleaf YFull 14 node {cand_direct}"
            else:
                cw_rows.append(dict(
                    status="unmapped", panel=pnl, cohort=cohort, person=person,
                    observation_id=oid, source_sha256=src_sha, raw_branch=raw,
                    evidence_marker=raw, target_branch="..", resolution_method="..",
                    has_negative_exclusion="0", negative_exclusions="..",
                    audit_note=f"{cand_direct} absent from y.json and new_positions.txt (probable typo for I-Z2041)",
                ))
                continue

        elif cohort == "tarrega_prjeb107193":
            excls = parse_negative_exclusions(raw)
            base = raw.split("*", 1)[0].strip()
            assert base in y_nodes and excls, f"Unexpected Tarrega non-exact label {raw} for {person}"
            for tok in excls:
                assert tok in y_nodes and is_strict_descendant(y_parent, tok, base), (
                    f"Tarrega exclusion {tok} not strict descendant of {base}"
                )
            target = base
            method = "tarrega_negative_exclusion_strip"
            note = "projecting G-PH1944*(xG-Y286694,G-Y107250) onto G-PH1944; audit downstream hits against negative_exclusions"

        elif cohort == "ghalichi_nomads":
            cw_rows.append(dict(
                status="unmapped", panel=pnl, cohort=cohort, person=person,
                observation_id=oid, source_sha256=src_sha, raw_branch=raw,
                evidence_marker="..", target_branch="..", resolution_method="..",
                has_negative_exclusion="0", negative_exclusions="..",
                audit_note="ISOGG-only archive call without defining y_marker; left unmapped pending SNP-level audit",
            ))
            continue

        elif cohort == "feldman_oceania":
            cw_rows.append(dict(
                status="unmapped", panel=pnl, cohort=cohort, person=person,
                observation_id=oid, source_sha256=src_sha, raw_branch=raw,
                evidence_marker="..", target_branch="..", resolution_method="..",
                has_negative_exclusion="0", negative_exclusions="..",
                audit_note="ISOGG-only 1-SNP pathPhynder edge without defining y_marker; left unmapped",
            ))
            continue

        else:
            raise AssertionError(f"Unhandled non-exact Y cohort {cohort} for {person}: {raw}")

        assert target in y_nodes and target != raw, f"Invalid crosswalk target {raw} -> {target}"
        cw_rows.append(dict(
            status="mapped", panel=pnl, cohort=cohort, person=person,
            observation_id=oid, source_sha256=src_sha, raw_branch=raw,
            evidence_marker=ev_marker, target_branch=target, resolution_method=method,
            has_negative_exclusion=str(int(bool(excls))),
            negative_exclusions=",".join(excls) if excls else "..",
            audit_note=note or "..",
        ))

    # Deterministic ordering: mapped first, then unmapped
    cw_rows.sort(key=lambda r: (0 if r["status"] == "mapped" else 1, r["panel"], r["cohort"], r["person"], r["observation_id"]))

    mapped_rows = [r for r in cw_rows if r["status"] == "mapped"]
    unmapped_rows = [r for r in cw_rows if r["status"] == "unmapped"]
    assert len(mapped_rows) == 80, f"Expected 80 mapped crosswalk rows, got {len(mapped_rows)}"
    assert len(unmapped_rows) == 23, f"Expected 23 unmapped audit rows, got {len(unmapped_rows)}"
    assert sum(exact_counts.values()) == 184, f"Expected 184 exact non-AADR Y calls, got {sum(exact_counts.values())}"
    assert len({(r["source_sha256"], r["observation_id"]) for r in cw_rows}) == len(cw_rows)

    args.out_crosswalk.parent.mkdir(parents=True, exist_ok=True)
    with args.out_crosswalk.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CROSSWALK_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cw_rows)

    # Monotonically extend trees.tsv with all exact_branches and mapped target_branches (+ ancestor chains)
    def lineage_path(node: str) -> list[str]:
        out, cur, seen = [], node, set()
        while cur is not None and cur not in seen:
            seen.add(cur)
            out.append(cur)
            cur = y_parent.get(cur)
        assert out and out[-1] == 'ROOT (Y-Chromosome "Adam")', f"Incomplete ancestor chain for {node}: {out[-3:]}"
        return list(reversed(out))

    with args.base_trees.open(encoding="utf-8", newline="") as f:
        base_rows = list(csv.DictReader(f, delimiter="\t"))
    nodes: dict[tuple[str, str], tuple[str, int]] = {
        (r["system"], r["branch"]): (r["parent"], int(r["depth"])) for r in base_rows
    }
    n_before = len(nodes)
    needed_y = exact_branches | {r["target_branch"] for r in mapped_rows}

    added_y = 0
    for br in sorted(needed_y):
        path = lineage_path(br)
        for depth, node in enumerate(path):
            par = "" if depth == 0 else path[depth - 1]
            key = ("Y", node)
            if key not in nodes:
                nodes[key] = (par, depth)
                added_y += 1
            else:
                assert nodes[key] == (par, depth), f"Non-monotonic tree conflict at {key}: {nodes[key]} vs {(par, depth)}"

    out_rows = [
        {"system": s, "branch": b, "parent": par, "depth": dep}
        for (s, b), (par, dep) in sorted(nodes.items())
    ]

    # Verify monotonicity and complete parent closure
    for br in needed_y:
        assert ("Y", br) in nodes, f"Missing required Y branch {br} in trees.tsv"
    for (sys_name, br), (par, dep) in nodes.items():
        if par:
            assert (sys_name, par) in nodes, f"Missing parent {(sys_name, par)} for {br}"
            assert nodes[(sys_name, par)][1] == dep - 1, f"Depth mismatch on {br}"

    with args.out_trees.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["system", "branch", "parent", "depth"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    print(f"Exact non-AADR/Poseidon Y observations (projected via observations): {sum(exact_counts.values())} {dict(exact_counts)}")
    print(f"Crosswalk rows written to {args.out_crosswalk}: mapped={len(mapped_rows)}, unmapped={len(unmapped_rows)}")
    print(f"  mapped by cohort: {dict(Counter(r['cohort'] for r in mapped_rows))}")
    print(f"  unmapped by cohort: {dict(Counter(r['cohort'] for r in unmapped_rows))}")
    print(f"  y_crosswalk.tsv SHA-256: {file_sha256(args.out_crosswalk)}")
    print(f"Extended trees.tsv monotonically: {n_before} -> {len(out_rows)} (+{added_y} Y nodes)")
    print(f"  trees.tsv SHA-256: {file_sha256(args.out_trees)}")


if __name__ == "__main__":
    main()
