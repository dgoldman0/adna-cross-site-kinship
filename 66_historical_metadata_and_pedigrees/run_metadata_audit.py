#!/usr/bin/env python3
"""Study 66 Phase 1 — Strictly Zero-Compute Metadata Audit & Queue Builder.

Reads ONLY local text/TSV/JSONL metadata (`genetic-networks` release + read-only public
`AADR v66.p1` annotation table passed via CLI flags; ZERO genotype matrices, ZERO BAMs,
ZERO remote compute). Produces:
  1. outputs/parent_child_metadata_audit.tsv   — all AADR + non-AADR parent-child records
     audited for sex concordance, reversed AADR ID ordering, reciprocal contradictions,
     Y/mtDNA tree compatibility, birth-date feasibility, osteological age-at-death,
     existing links/arms, and holds.
  2. outputs/compute_queue_first_degree.tsv    — clean queue for Phase 2 autosomal
     `adaptive_kinship.first_degree_review` once toolkit speedups complete.
  3. outputs/unified_historical_profiles.tsv   — unified 13,713-row cultural, geographic,
     bibliographic, burial, osteological-age, and attribution-tier table.
  4. outputs/profile_field_coverage.tsv        — per-panel metadata completeness summary.
  5. outputs/top_components_dossier_queue.tsv  — all >=5-person connected components ranked
     for historical pedigree/site dossier curation.
  6. outputs/out_of_network_historical_aadr.tsv — all remaining Pass >=20k AADR ancient
     genomes dated >=1200 BCE outside the 41 panels, classifying duplicate-collapsed vs.
     genuinely unscreened historical studies.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import glob
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

PARENT_WORDS = {"mother", "father", "parent"}
CHILD_WORDS = {"son", "daughter", "child"}
ROLE_PAIR_RE = re.compile(r"1\.?0?d\s+([a-z]+)-([a-z]+):([^:,]+):([^:,]+)", re.I)

AGE_NUM_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(?:[-–]\s*(\d+(?:\.\d+)?))?\s*(?:yrs?|years?|yo)\b", re.I)
MONTH_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(?:[-–]\s*(\d+(?:\.\d+)?))?\s*(?:mos?|months?)\b", re.I)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_age_at_death(raw: str) -> tuple[str, str, str]:
    """Extract coarse age_class and optional numeric min/max years from AADR col 13."""
    s = (raw or "").strip()
    if not s or s in ("..", "n/a", "unknown"):
        return ("", "", "")
    sl = s.lower()
    amin = amax = ""
    m_yr = AGE_NUM_RE.search(s)
    m_mo = MONTH_RE.search(s)
    if m_yr:
        v1 = float(m_yr.group(1))
        v2 = float(m_yr.group(2)) if m_yr.group(2) else v1
        amin, amax = f"{v1:.1f}", f"{v2:.1f}"
    elif m_mo:
        v1 = float(m_mo.group(1)) / 12.0
        v2 = (float(m_mo.group(2)) / 12.0) if m_mo.group(2) else v1
        amin, amax = f"{v1:.2f}", f"{v2:.2f}"

    if any(w in sl for w in ("fetus", "foetus", "perinate", "neonate", "infant", "infans")):
        cls = "infant"
    elif any(w in sl for w in ("child", "subadult", "juvenile", "adolescent", "immature")):
        cls = "subadult"
    elif "older" in sl or "senile" in sl or "mature" in sl or "elderly" in sl or "old adult" in sl:
        cls = "older_adult"
    elif "middle" in sl:
        cls = "middle_adult"
    elif "young" in sl:
        cls = "young_adult"
    elif "adult" in sl:
        cls = "adult"
    elif amin:
        v = float(amin)
        cls = "infant" if v < 2 else "subadult" if v < 18 else "young_adult" if v < 35 else "middle_adult" if v < 50 else "older_adult"
    else:
        cls = "morph_sex_only"
    return (cls, amin, amax)


def check_lineage_compat(sys_name: str, b1: str | None, b2: str | None, tree_parent: dict[str, dict[str, str]]) -> str:
    if not b1 or not b2:
        return "missing"
    if b1 == b2:
        return "exact"
    tp = tree_parent[sys_name]
    for start, target in ((b1, b2), (b2, b1)):
        cur, seen = start, set()
        while cur and cur not in seen:
            seen.add(cur)
            if cur == target:
                return "nested"
            cur = tp.get(cur)
    if b1 not in tp or b2 not in tp:
        if b1.startswith(b2) or b2.startswith(b1):
            return "prefix_unprojected"
        return "conflict_unprojected"
    return "conflict"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks release directory")
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Path to public v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    rel = args.registry
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    # 1. Load merged.jsonl people and link graph
    people: dict[str, dict] = {}
    adj: dict[str, set[str]] = defaultdict(set)
    link_pairs: set[tuple[str, str]] = set()
    with (rel / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            k = r.get("kind")
            if k == "person":
                people[r["id"]] = r
            elif k == "link":
                a, b = sorted((r["a"], r["b"]))
                link_pairs.add((a, b))
                adj[a].add(b)
                adj[b].add(a)

    # Load membership.tsv for primary panel ownership
    membership = {}
    with (rel / "membership.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            membership[r["id"]] = r

    # Load pedigrees.jsonl births & arms
    births: dict[str, dict] = {}
    arms: dict[tuple[str, str], dict] = {}
    with (rel / "context/merged/pedigrees.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "birth":
                births[r["person"]] = r
            elif r.get("kind") == "arm":
                arms[tuple(sorted((r["a"], r["b"])))] = r

    # Load lineages (best call per person per system) and trees.tsv
    lin_y: dict[str, tuple[int, str, bool]] = {}
    lin_mt: dict[str, tuple[int, str, bool]] = {}
    with (rel / "context/merged/lineages.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") != "observation" or not r.get("branch"):
                continue
            who = r["person"]
            d = lin_y if r["system"] == "Y" else lin_mt
            score = (0 if r.get("flags") else 2) + (1 if r.get("method") == "markers" else 0)
            cur = d.get(who)
            if cur is None or score > cur[0]:
                d[who] = (score, r["branch"], bool(r.get("flags")))

    tree_parent: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    with (rel / "context/merged/trees.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tree_parent[r["system"]][r["branch"]] = r["parent"]

    # Load all context/*/people.tsv metadata indexed by genetic_id
    panel_meta: dict[str, dict] = {}
    panel_files = sorted(glob.glob(str(rel / "context/*/people.tsv")))
    for pf in panel_files:
        pname = Path(pf).parent.name
        with open(pf, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                gid = r.get("genetic_id") or r.get("id") or r.get("person") or ""
                if gid not in people:
                    continue
                # Prefer owning root panel over non-root / jewish comparison entry
                roots = (membership.get(gid, {}).get("roots") or "").split(",")
                is_owner = pname in roots
                prev = panel_meta.get(gid)
                if prev is None or (is_owner and not prev["_is_owner"]):
                    rec = dict(r)
                    rec["_panel"] = pname
                    rec["_is_owner"] = is_owner
                    panel_meta[gid] = rec

    # Load public AADR v66.p1 anno read-only
    aadr_in_net: dict[str, list[str]] = {}
    aadr_all_mids_in_net: set[str] = {r["master_id"] for r in people.values() if r.get("master_id")}
    aadr_all_skels_in_net: set[str] = set()
    out_hist_rows: list[dict] = []
    aadr_rows_raw: list[list[str]] = []
    with args.aadr_anno.open(encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        _hdr = next(rd)
        for row in rd:
            if len(row) < 48:
                continue
            gid = row[0].strip()
            if gid in people:
                aadr_in_net[gid] = row
                sk = row[3].strip()
                if sk and sk not in ("..", "n/a"):
                    aadr_all_skels_in_net.add((row[15].strip(), sk))
            else:
                aadr_rows_raw.append(row)

    # ------------------------------------------------------------------
    # MODULE A2: Unified 13,713-row Historical Profiles & Coverage Table
    # ------------------------------------------------------------------
    profile_rows: list[dict] = []
    panel_cov = defaultdict(lambda: Counter())
    for gid in sorted(people):
        p = people[gid]
        mem = membership.get(gid, {})
        roots = [x for x in (mem.get("roots") or "").split(",") if x]
        panels_list = [x for x in (mem.get("panels") or "").split(",") if x]
        primary_panel = roots[0] if roots else (panels_list[0] if panels_list else "")
        pm = panel_meta.get(gid, {})
        ar = aadr_in_net.get(gid)

        country = (ar[16].strip() if ar else "") or (pm.get("country") or "").strip()
        locality = (ar[15].strip() if ar else "") or (pm.get("locality") or "").strip() or (p.get("site") or "").strip()
        lat = (ar[17].strip() if ar else "") or (pm.get("lat") or "").strip()
        lon = (ar[18].strip() if ar else "") or (pm.get("lon") or "").strip()
        date_method = (ar[9].strip() if ar else "") or (pm.get("date_type") or "").strip()
        direct_c14 = "yes" if ("direct" in date_method.lower() or (pm.get("direct") or "").lower() in ("1", "true", "yes")) else ("no" if date_method else "")
        aadr_group = (ar[14].strip() if ar else "") or (pm.get("aadr_group") or pm.get("group") or "").strip()
        if aadr_group in ("focal", "anchor", "reference", "control"):
            aadr_group = (pm.get("aadr_group") or "").strip()
        pub = (ar[6].strip() if ar else "") or (pm.get("publication") or "").strip()
        doi = (ar[7].strip() if ar else "") or (pm.get("doi") or "").strip()
        skel_code = (ar[3].strip() if ar else "") or (pm.get("skeletal_code") or "").strip()
        skel_elem = (ar[4].strip() if ar else "") or (pm.get("element") or "").strip()
        age_raw = (ar[13].strip() if ar else "") or (pm.get("age") or "").strip()
        age_cls, age_min, age_max = parse_age_at_death(age_raw)
        sex_ped = births.get(gid, {}).get("sex", "")
        sex_aadr = (ar[30].strip() if ar else "") or (pm.get("sex") or "").strip()
        fam_raw = (ar[31].strip() if ar else "") or (pm.get("family_labels") or pm.get("family") or "").strip()
        if fam_raw in ("..", "n/a", "n/a (no relatives detected)", "none"):
            fam_raw = ""
        for k_chk, v_chk in (("country", country), ("lat", lat), ("aadr_group", aadr_group),
                             ("pub", pub), ("skel_code", skel_code), ("age_class", age_cls),
                             ("fam_raw", fam_raw), ("sex_ped", "" if sex_ped in ("", "?") else sex_ped)):
            if v_chk and v_chk not in ("..", "n/a"):
                panel_cov[primary_panel][k_chk] += 1
        panel_cov[primary_panel]["total"] += 1
        if ar:
            panel_cov[primary_panel]["in_aadr"] += 1

        # Conservative attribution tier (default unnamed archaeological burial)
        tier = "unnamed_burial"
        blob = f"{skel_code} | {aadr_group} | {locality}".lower()
        if "griffin warrior" in blob or "royal female burial" in blob:
            tier = "tier4_archaeological_nickname"
        elif any(w in blob for w in ("erfurt", "tarrega", "norwich", "catoctin", "saint helena", "pompeii", "royal hospital", "abbey")):
            tier = "tier3_historical_cemetery"

        b_rec = births.get(gid, {})
        profile_rows.append(dict(
            genetic_id=gid, master_id=p.get("master_id", ""), primary_panel=primary_panel,
            source_networks=",".join(p.get("source_networks", [])),
            in_aadr=("yes" if ar else "no"),
            site=p.get("site", ""), locality=locality, country=country, lat=lat, lon=lon,
            date_raw=p.get("date", ""), mean_ce=p.get("mean_ce", ""),
            birth_early=b_rec.get("early", ""), birth_late=b_rec.get("late", ""),
            date_method=date_method, direct_c14=direct_c14,
            aadr_group=aadr_group, publication=pub, doi=doi,
            skeletal_code=skel_code, skeletal_element=skel_elem,
            age_at_death_raw=age_raw, age_class=age_cls, age_min_yr=age_min, age_max_yr=age_max,
            sex_pedigree=sex_ped, sex_aadr=sex_aadr,
            y_branch=lin_y.get(gid, (0, "", False))[1], mt_branch=lin_mt.get(gid, (0, "", False))[1],
            family_raw=fam_raw, attribution_tier=tier,
            has_measured_link=("yes" if gid in adj else "no"),
        ))

    write_tsv(out / "unified_historical_profiles.tsv", profile_rows)
    cov_rows = []
    for pname in sorted(panel_cov):
        c = panel_cov[pname]
        n = c["total"]
        cov_rows.append(dict(
            panel=pname, n_people=n, in_aadr=c["in_aadr"],
            has_country=c["country"], has_lat=c["lat"], has_culture_group=c["aadr_group"],
            has_publication=c["pub"], has_skeletal_code=c["skel_code"],
            has_age_at_death=c["age_class"], has_family_raw=c["fam_raw"],
            has_pedigree_sex=c["sex_ped"], missing_pedigree_sex=n - c["sex_ped"],
        ))
    write_tsv(out / "profile_field_coverage.tsv", cov_rows)

    # ------------------------------------------------------------------
    # MODULE A1: Zero-Compute Parent-Child Metadata & Anomaly Audit
    # ------------------------------------------------------------------
    mid_to_gids: dict[str, list[str]] = defaultdict(list)
    for gid, p in people.items():
        if p.get("master_id"):
            mid_to_gids[p["master_id"]].append(gid)

    raw_claims: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for gid, ar in aadr_in_net.items():
        fam = ar[31].strip()
        if not fam or fam in ("..", "n/a"):
            continue
        for tok in fam.split(","):
            m = ROLE_PAIR_RE.search(tok.strip())
            if not m:
                continue
            r1, r2, m1, m2 = m.group(1).lower(), m.group(2).lower(), m.group(3).strip(), m.group(4).strip()
            if r1 in PARENT_WORDS and r2 in CHILD_WORDS:
                p_mid, c_mid, p_role, c_role = m1, m2, r1, r2
            elif r1 in CHILD_WORDS and r2 in PARENT_WORDS:
                p_mid, c_mid, p_role, c_role = m2, m1, r2, r1
            else:
                continue
            pgs, cgs = mid_to_gids.get(p_mid, []), mid_to_gids.get(c_mid, [])
            if len(pgs) != 1 or len(cgs) != 1 or pgs[0] == cgs[0]:
                continue
            pg, cg = pgs[0], cgs[0]
            pk = tuple(sorted((pg, cg)))
            raw_claims[pk].append(dict(
                reported_on=gid, stated_parent=pg, stated_child=cg,
                parent_role=p_role, child_role=c_role, token=tok.strip(),
            ))

    # Also capture any already-directed parent_child arms from pedigrees.jsonl (incl. non-AADR)
    for pk, arm in arms.items():
        if arm["evidence"] == "parent_child" and pk not in raw_claims:
            pg = arm["parent"] if arm["parent"] in pk else pk[0]
            cg = pk[1] if pg == pk[0] else pk[0]
            raw_claims[pk].append(dict(
                reported_on="pedigrees.jsonl", stated_parent=pg, stated_child=cg,
                parent_role="parent", child_role="child", token=arm["source"][:90],
            ))

    prof_by_gid = {r["genetic_id"]: r for r in profile_rows}
    audit_rows: list[dict] = []
    queue_rows: list[dict] = []
    for pk in sorted(raw_claims):
        claims = raw_claims[pk]
        dirs = {(c["stated_parent"], c["stated_child"], c["parent_role"], c["child_role"]) for c in claims}
        parent_ids = {c["stated_parent"] for c in claims}
        self_contradictory = len(parent_ids) > 1
        # Pick canonical claim (first sorted)
        c0 = sorted(claims, key=lambda x: (x["stated_parent"], x["reported_on"]))[0]
        pg, cg, pr, cr = c0["stated_parent"], c0["stated_child"], c0["parent_role"], c0["child_role"]
        pp, cp = prof_by_gid[pg], prof_by_gid[cg]
        ps_ped, cs_ped = pp["sex_pedigree"] or "?", cp["sex_pedigree"] or "?"
        ps_aadr = pp["sex_aadr"] if pp["sex_aadr"] in ("M", "F") else ps_ped
        cs_aadr = cp["sex_aadr"] if cp["sex_aadr"] in ("M", "F") else cs_ped
        ps_eff = ps_aadr if ps_aadr in ("M", "F") else ps_ped
        cs_eff = cs_aadr if cs_aadr in ("M", "F") else cs_ped

        # Check exact vs reversed-order sex fit
        def _sex_fits(role: str, sx: str) -> bool:
            if role in ("mother", "daughter"):
                return sx == "F"
            if role in ("father", "son"):
                return sx == "M"
            return True

        fwd_sex_ok = _sex_fits(pr, ps_eff) and _sex_fits(cr, cs_eff)
        rev_sex_ok = (not fwd_sex_ok) and _sex_fits(pr, cs_eff) and _sex_fits(cr, ps_eff)

        # Evaluate uniparentals under stated direction (and reversed if reversed sex matches!)
        eval_p, eval_c = (cg, pg) if rev_sex_ok else (pg, cg)
        eval_pr, eval_cr = pr, cr
        ep_mt = lin_mt.get(eval_p, (0, None, False))[1]
        ec_mt = lin_mt.get(eval_c, (0, None, False))[1]
        ep_y = lin_y.get(eval_p, (0, None, False))[1]
        ec_y = lin_y.get(eval_c, (0, None, False))[1]
        ep_s = prof_by_gid[eval_p]["sex_aadr"] if prof_by_gid[eval_p]["sex_aadr"] in ("M", "F") else (births.get(eval_p, {}).get("sex", "?"))
        ec_s = prof_by_gid[eval_c]["sex_aadr"] if prof_by_gid[eval_c]["sex_aadr"] in ("M", "F") else (births.get(eval_c, {}).get("sex", "?"))

        mt_status = "na"
        if eval_pr == "mother" or ep_s == "F":
            mt_status = check_lineage_compat("mt", ep_mt, ec_mt, tree_parent)
        y_status = "na"
        if (eval_pr == "father" or ep_s == "M") and (eval_cr == "son" or ec_s == "M"):
            y_status = check_lineage_compat("Y", ep_y, ec_y, tree_parent)

        # Birth date check
        bp, bc = births.get(eval_p), births.get(eval_c)
        date_status = "ok"
        if bp and bc:
            if bp["early"] > bc["late"] - 12:
                date_status = "date_inverted"
        else:
            date_status = "incomplete"

        # Osteological age-at-death check: parent dying as infant/under-12 is impossible;
        # also flag whether same-sex pairs have independent orientation beyond AADR string order!
        age_flag = ""
        ep_age_cls = prof_by_gid[eval_p]["age_class"]
        ec_age_cls = prof_by_gid[eval_c]["age_class"]
        ep_age_max = float(prof_by_gid[eval_p]["age_max_yr"]) if prof_by_gid[eval_p]["age_max_yr"] else None
        ec_age_max = float(prof_by_gid[eval_c]["age_max_yr"]) if prof_by_gid[eval_c]["age_max_yr"] else None
        ep_impossible_parent = (ep_age_cls == "infant") or (ep_age_cls == "subadult" and ep_age_max is not None and ep_age_max < 12.0)
        ec_impossible_parent = (ec_age_cls == "infant") or (ec_age_cls == "subadult" and ec_age_max is not None and ec_age_max < 12.0)
        if ep_age_cls == "infant":
            age_flag = "parent_died_infant"
        elif ep_age_cls == "subadult" and ep_age_max is not None and ep_age_max < 12.0:
            age_flag = "parent_died_under_12"

        is_same_sex = (ep_s in ("M", "F") and ep_s == ec_s)
        if not is_same_sex and ep_s in ("M", "F") and ec_s in ("M", "F"):
            orient_status = "opposite_sex_uniquely_oriented"
        elif is_same_sex:
            if ep_impossible_parent or date_status == "date_inverted":
                orient_status = "same_sex_inverted_by_age_or_date"
            elif ec_impossible_parent or (bp and bc and bc["early"] > bp["late"] - 12):
                orient_status = "same_sex_supported_by_age_or_date"
            else:
                orient_status = "same_sex_needs_paper_or_trio_orientation"
        else:
            orient_status = "sex_incomplete"

        arm = arms.get(pk)
        arm_ev = arm["evidence"] if arm else "none"
        arm_parent = arm["parent"] if arm else "none"
        has_link = "yes" if pk in link_pairs else "no"
        missing_ped_sex = (ps_ped == "?") or (cs_ped == "?")

        flags = []
        if arm_ev == "hold":
            flags.append("HELD_PAIR")
        if self_contradictory:
            flags.append("SELF_CONTRADICTORY_AADR")
        if rev_sex_ok:
            flags.append("REVERSED_AADR_ORDER_CANDIDATE")
        elif not fwd_sex_ok:
            flags.append("SEX_ROLE_MISMATCH")
        if missing_ped_sex and (ps_eff in ("M", "F") and cs_eff in ("M", "F")):
            flags.append("MISSING_SEX_IN_PEDIGREES")
        if mt_status.startswith("conflict"):
            flags.append(f"MT_CONFLICT({ep_mt}_vs_{ec_mt})")
        if y_status.startswith("conflict"):
            flags.append(f"Y_CONFLICT({ep_y}_vs_{ec_y})")
        if date_status == "date_inverted":
            flags.append("DATE_INVERTED")
        if age_flag:
            flags.append(age_flag)

        if "HELD_PAIR" in flags:
            bucket = "BLOCKED_HELD"
        elif any(f.startswith(("MT_CONFLICT", "Y_CONFLICT")) for f in flags):
            bucket = "UNIPARENTAL_CONFLICT_REVIEW"
        elif "SELF_CONTRADICTORY_AADR" in flags:
            bucket = "SELF_CONTRADICTORY_REVIEW"
        elif "REVERSED_AADR_ORDER_CANDIDATE" in flags:
            bucket = "REVERSED_AADR_ORDER_CANDIDATE"
        elif "SEX_ROLE_MISMATCH" in flags or "DATE_INVERTED" in flags or age_flag:
            bucket = "BIOLOGICAL_ANOMALY_REVIEW"
        elif arm_ev == "parent_child" and arm_parent == eval_p:
            bucket = "ALREADY_DIRECTED_CLEAN"
        elif "MISSING_SEX_IN_PEDIGREES" in flags:
            bucket = "CLEAN_NEEDS_PEDIGREE_SEX_SYNC"
        else:
            bucket = "CLEAN_READY_FOR_COMPUTE"

        row_out = dict(
            pair_a=pk[0], pair_b=pk[1],
            stated_parent=pg, stated_child=cg, parent_role=pr, child_role=cr,
            effective_parent=eval_p, effective_child=eval_c,
            primary_panel=pp["primary_panel"], site=pp["site"], aadr_group=pp["aadr_group"],
            publication=pp["publication"],
            parent_sex_ped=ps_ped, parent_sex_aadr=ps_aadr, child_sex_ped=cs_ped, child_sex_aadr=cs_aadr,
            parent_age=pp["age_at_death_raw"], child_age=cp["age_at_death_raw"],
            mt_compat=mt_status, parent_mt=ep_mt or "", child_mt=ec_mt or "",
            y_compat=y_status, parent_y=ep_y or "", child_y=ec_y or "",
            date_status=date_status, orientation_status=orient_status,
            has_measured_link=has_link, current_arm_evidence=arm_ev, current_arm_parent=arm_parent,
            n_aadr_claims=len(claims), audit_bucket=bucket, flags=";".join(flags),
            raw_tokens=" | ".join(sorted({c["token"] for c in claims})),
        )
        audit_rows.append(row_out)

        if bucket not in ("BLOCKED_HELD", "ALREADY_DIRECTED_CLEAN"):
            priority = (
                "P1_clean_upgrade" if bucket in ("CLEAN_READY_FOR_COMPUTE", "CLEAN_NEEDS_PEDIGREE_SEX_SYNC")
                else "P2_reversed_order_verify" if bucket == "REVERSED_AADR_ORDER_CANDIDATE"
                else "P3_anomaly_audit"
            )
            queue_rows.append(dict(
                priority=priority, audit_bucket=bucket,
                pair_a=pk[0], pair_b=pk[1],
                proposed_parent=eval_p, proposed_child=eval_c,
                parent_role=pr, child_role=cr,
                primary_panel=pp["primary_panel"], site=pp["site"],
                has_measured_link=has_link, current_arm_evidence=arm_ev,
                orientation_status=orient_status,
                flags=";".join(flags),
                required_compute="adaptive_kinship.first_degree_review (+compare_copies/paper orientation if same-sex)",
            ))

    write_tsv(out / "parent_child_metadata_audit.tsv", audit_rows)
    queue_rows.sort(key=lambda r: (r["priority"], r["primary_panel"], r["pair_a"], r["pair_b"]))
    write_tsv(out / "compute_queue_first_degree.tsv", queue_rows)

    # ------------------------------------------------------------------
    # MODULE A3: Flagship Connected Components Dossier Queue (>= 5 people)
    # ------------------------------------------------------------------
    seen_nodes: set[str] = set()
    comps: list[list[str]] = []
    for node in sorted(adj):
        if node in seen_nodes:
            continue
        q = [node]
        seen_nodes.add(node)
        comp = []
        while q:
            u = q.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in seen_nodes:
                    seen_nodes.add(v)
                    q.append(v)
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), sorted(c)[0]))

    pc_by_node: dict[str, int] = Counter()
    for r in audit_rows:
        pc_by_node[r["pair_a"]] += 1
        pc_by_node[r["pair_b"]] += 1

    comp_rows: list[dict] = []
    for idx, comp in enumerate(comps, 1):
        if len(comp) < 5:
            continue
        cset = set(comp)
        sites = Counter(prof_by_gid[u]["site"] or "?" for u in comp)
        countries = Counter(prof_by_gid[u]["country"] or "?" for u in comp)
        grps = Counter(prof_by_gid[u]["aadr_group"] for u in comp if prof_by_gid[u]["aadr_group"])
        pubs = Counter(prof_by_gid[u]["publication"] for u in comp if prof_by_gid[u]["publication"])
        panels = Counter(prof_by_gid[u]["primary_panel"] for u in comp)
        ces = [float(prof_by_gid[u]["mean_ce"]) for u in comp if prof_by_gid[u]["mean_ce"] not in ("", None)]
        n_edges = sum(1 for a, b in link_pairs if a in cset and b in cset)
        n_xsite = sum(1 for a, b in link_pairs if a in cset and b in cset and prof_by_gid[a]["site"] != prof_by_gid[b]["site"])
        n_pc = sum(1 for r in audit_rows if r["pair_a"] in cset and r["pair_b"] in cset)
        n_ages = sum(1 for u in comp if prof_by_gid[u]["age_class"])
        comp_rows.append(dict(
            rank=idx, n_people=len(comp), n_linked_pairs=n_edges, n_sites=len(sites),
            n_cross_site_pairs=n_xsite,
            min_ce=int(round(min(ces))) if ces else "", max_ce=int(round(max(ces))) if ces else "",
            top_country=countries.most_common(1)[0][0],
            top_site=sites.most_common(1)[0][0],
            top_culture_group=grps.most_common(1)[0][0] if grps else "",
            top_panel=panels.most_common(1)[0][0],
            top_publication=pubs.most_common(1)[0][0] if pubs else "",
            n_aadr_parent_child_pairs=n_pc, n_with_age_at_death=n_ages,
            anchor_ids=",".join(sorted(comp)[:5]),
        ))
    write_tsv(out / "top_components_dossier_queue.tsv", comp_rows)

    # ------------------------------------------------------------------
    # MODULE B1: Out-of-Network Historical-Era (>=1200 BCE) AADR Inventory
    # ------------------------------------------------------------------
    for row in aadr_rows_raw:
        gid = row[0].strip()
        try:
            dmean = float(row[10])
        except ValueError:
            continue
        if dmean <= 0:
            continue
        ce = 1950.0 - dmean
        if ce < -1200.0:
            continue
        try:
            snps = int(row[26])
        except ValueError:
            snps = 0
        if snps < 20000 or not row[47].strip().upper().startswith("PASS"):
            continue
        mid = row[2].strip()
        sk = row[3].strip()
        loc = row[15].strip()
        if mid in aadr_all_mids_in_net:
            status = "duplicate_master_id_already_in_network"
        elif (loc, sk) in aadr_all_skels_in_net:
            status = "same_site_skeletal_code_in_network"
        else:
            status = "unscreened_historical_candidate"
        era = (
            "Iron_Age" if ce < 0 else
            "Roman_LateAntique" if ce < 500 else
            "Medieval" if ce < 1500 else
            "Early_Modern"
        )
        out_hist_rows.append(dict(
            genetic_id=gid, master_id=mid, era=era, mean_ce=int(round(ce)),
            country=row[16].strip(), locality=loc, aadr_group=row[14].strip(),
            publication=row[6].strip(), doi=row[7].strip(),
            snps_1240k=snps, sex=row[30].strip(), y=row[34].strip(), mt=row[38].strip(),
            skeletal_code=sk, age_at_death=row[13].strip(), family_raw=row[31].strip(),
            intake_status=status,
        ))
    out_hist_rows.sort(key=lambda r: (r["intake_status"], r["era"], r["country"], r["publication"], r["genetic_id"]))
    write_tsv(out / "out_of_network_historical_aadr.tsv", out_hist_rows)

    # Print concise summary
    b_cnt = Counter(r["audit_bucket"] for r in audit_rows)
    o_cnt = Counter(r["intake_status"] for r in out_hist_rows)
    print(f"Unified profiles: {len(profile_rows)} across {len(cov_rows)} panels")
    print(f"Parent-child metadata audit ({len(audit_rows)} pairs): {dict(b_cnt)}")
    print(f"Compute queue (first_degree_review): {len(queue_rows)} pairs")
    print(f"Flagship components (>=5 people): {len(comp_rows)}")
    print(f"Out-of-network >=1200 BCE Pass >=20k AADR ({len(out_hist_rows)}): {dict(o_cnt)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
