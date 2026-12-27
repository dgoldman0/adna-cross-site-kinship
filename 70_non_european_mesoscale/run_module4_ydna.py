#!/usr/bin/env python3
"""Study 70 Module 4: Tree-Projected Y-DNA Ancient-to-Modern Continuity across all 4
non-European corridors using genetic-networks release fefae2d7 (Yleaf YFull 14 tree)
and Module 0 deduplicated modern .DG YFull calls."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gn-release", type=Path, required=True)
    ap.add_argument("--mod0-qc", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    gn = args.gn_release
    parent_of: dict[str, str] = {}
    with (gn / "context/merged/trees.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["system"] == "Y":
                parent_of[r["branch"]] = r["parent"]

    def ancestors(branch: str) -> list[str]:
        path, seen, cur = [], set(), branch
        while cur and cur not in seen:
            seen.add(cur)
            path.append(cur)
            cur = parent_of.get(cur, "")
        return path

    def resolve_y(raw_y: str) -> str | None:
        s = (raw_y or "").strip()
        if not s or s in {"..", "n/a (<2x)", "n/a (female)", "n/a (sex unknown)"}:
            return None
        if s in parent_of:
            return s
        s2 = s.rstrip("*~")
        if s2 in parent_of:
            return s2
        return None

    # Load genetic-networks ancient historical profiles & unflagged Y observations
    anc_profs = {}
    with (gn / "context/merged/historical_profiles.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            anc_profs[r["genetic_id"]] = r

    # Extract projected Y branches per ancient person using lineages.jsonl + projection.jsonl
    # In lineages.jsonl, observation rows carry person, system, branch, flags, method, support
    # and can be matched directly against trees.tsv + y_crosswalk.tsv (exact same projection!).
    xwalk = {}
    xw_path = gn / "context/merged/y_crosswalk.tsv"
    if xw_path.is_file():
        with xw_path.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("status") == "mapped" and r.get("target_branch") in parent_of:
                    xwalk[r["raw_branch"]] = r["target_branch"]

    anc_y: dict[str, str] = {}
    for ln in (gn / "context/merged/lineages.jsonl").read_text(encoding="utf-8").splitlines()[1:]:
        if not ln.strip():
            continue
        o = json.loads(ln)
        if o.get("kind") != "observation" or o.get("system") != "Y":
            continue
        if o.get("flags"):
            continue
        raw = o.get("branch") or ""
        br = resolve_y(raw) or xwalk.get(raw)
        if not br:
            continue
        pid = o["person"]
        # Prefer markers (BAM) or deeper branch
        if pid not in anc_y or o.get("method") == "markers" or len(ancestors(br)) > len(ancestors(anc_y[pid])):
            anc_y[pid] = br

    corridor_panels = {
        "A_Africa_IndianOcean": {"swahili_coast", "nubia_kulubnarti", "sub_saharan_africa"},
        "B_South_Central_Asia": {"south_asia_himalayas", "central_asia_bmac_steppe"},
        "C_East_SE_Asia": {"east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "mainland_se_asia", "dulan"},
        "D_Americas_Oceania": {"americas", "oceania_isea", "oceania_australia_ext", "pacific"},
    }
    pan_to_corr = {p: c for c, ps in corridor_panels.items() for p in ps}

    mod_by_branch = defaultdict(list)
    mod_placed_by_corr = Counter()
    with args.mod0_qc.open(encoding="utf-8") as f:
        for m in csv.DictReader(f, delimiter="\t"):
            if int(m["is_dup_drop"]) == 1:
                continue
            br = resolve_y(m["y_hap"])
            if br:
                mod_by_branch[br].append(m)
                mod_placed_by_corr[m["corridor"]] += 1

    # Precompute ancestor paths of all modern branches
    mod_anc_map = {mbr: ancestors(mbr) for mbr in mod_by_branch}

    match_rows = []
    summary_counts = Counter()
    for aid, abr in sorted(anc_y.items()):
        prof = anc_profs.get(aid)
        if not prof:
            continue
        acorr = pan_to_corr.get(prof.get("primary_panel", ""))
        if not acorr:
            continue
        a_anc = ancestors(abr)
        a_depth = len(a_anc)
        if a_depth <= 4:
            continue
        summary_counts[(acorr, "anc_y_placed")] += 1
        exact_mods = mod_by_branch.get(abr, [])
        same_corr_exact = [m for m in exact_mods if m["corridor"] == acorr]

        desc_mods = []
        for mbr, mlist in mod_by_branch.items():
            if mbr == abr:
                continue
            m_anc = mod_anc_map[mbr]
            if abr in m_anc:
                st = m_anc.index(abr)
                for m in mlist:
                    desc_mods.append((st, mbr, m))
        same_corr_desc = [(st, mbr, m) for st, mbr, m in desc_mods if m["corridor"] == acorr]

        if exact_mods:
            summary_counts[(acorr, "anc_with_any_exact")] += 1
        if same_corr_exact:
            summary_counts[(acorr, "anc_with_same_corr_exact")] += 1
        if same_corr_desc:
            summary_counts[(acorr, "anc_with_same_corr_descendant")] += 1

        if exact_mods or any(st <= 2 for st, _, _ in same_corr_desc):
            exact_strata = Counter(m["stratum"] for m in exact_mods)
            desc_strata = Counter(f"{m['stratum']}({mbr},+{st})" for st, mbr, m in same_corr_desc if st <= 2)
            match_rows.append(dict(
                corridor=acorr,
                ancient_id=aid,
                panel=prof.get("primary_panel", ""),
                country=prof.get("country", ""),
                site=prof.get("site", ""),
                mean_ce=prof.get("mean_ce", ""),
                ancient_y_branch=abr,
                tree_depth=a_depth,
                n_exact_mod_total=len(exact_mods),
                n_exact_mod_same_corr=len(same_corr_exact),
                exact_modern_strata="; ".join(f"{k}:{v}" for k, v in exact_strata.most_common(6)),
                n_desc_le2_same_corr=sum(1 for st, _, _ in same_corr_desc if st <= 2),
                desc_le2_modern_examples="; ".join(f"{k}:{v}" for k, v in desc_strata.most_common(6)),
            ))

    sum_rows = []
    for corr in sorted(corridor_panels):
        sum_rows.append(dict(
            corridor=corr,
            modern_y_projected=mod_placed_by_corr[corr],
            ancient_y_projected_depth_gt4=summary_counts[(corr, "anc_y_placed")],
            ancient_with_any_exact_y=summary_counts[(corr, "anc_with_any_exact")],
            ancient_with_same_corr_exact_y=summary_counts[(corr, "anc_with_same_corr_exact")],
            ancient_with_same_corr_descendant_y=summary_counts[(corr, "anc_with_same_corr_descendant")],
        ))
    write_tsv(args.out_dir / "module4_ydna_ancient_modern.tsv", match_rows, list(match_rows[0].keys()))
    write_tsv(args.out_dir / "module4_ydna_corridor_summary.tsv", sum_rows, list(sum_rows[0].keys()))
    print(f"Module 4 DONE: {sum(mod_placed_by_corr.values())} non-Eur modern Y projected; {len(anc_y)} ancient Y loaded; {len(match_rows)} continuity rows.")
    for r in sum_rows:
        print(" ", r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
