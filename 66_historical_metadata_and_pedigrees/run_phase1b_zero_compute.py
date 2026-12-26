#!/usr/bin/env python3
"""Study 66 Phase 1B — Strictly Zero-Compute Forensic Audits, Graph Orientation,
ENA Dynastic Availability, and Flagship Cemetery Dossiers.

Reads only local metadata/JSONL/TSV files (<10 s) and lightweight ENA Portal API
study/run metadata (no genomic file downloads, no genotype matrix compute).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import io
import json
from pathlib import Path
import urllib.request

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def ena_get(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "adna-cross-site-kinship/study66"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return resp.read().decode("utf-8", errors="replace")


def query_ena_project(acc: str) -> dict:
    st_txt = ena_get(
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
        "&result=study&fields=study_accession,study_title,center_name,first_public&format=tsv"
    )
    st_rows = list(csv.DictReader(io.StringIO(st_txt), delimiter="\t"))
    rt_txt = ena_get(
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
        "&result=read_run&fields=run_accession,sample_accession,sample_alias,"
        "sample_title,experiment_title,library_strategy,submitted_format,"
        "submitted_bytes,fastq_bytes&format=tsv"
    )
    rows = list(csv.DictReader(io.StringIO(rt_txt), delimiter="\t"))
    sub_b = sum(sum(int(x) for x in r["submitted_bytes"].split(";") if x.isdigit()) for r in rows)
    fq_b = sum(sum(int(x) for x in r["fastq_bytes"].split(";") if x.isdigit()) for r in rows)
    fmts = sorted({r["submitted_format"] for r in rows if r["submitted_format"]})
    strats = sorted({r["library_strategy"] for r in rows if r["library_strategy"]})
    distinct_titles = len({r["sample_title"] for r in rows if r["sample_title"]})
    return {
        "study_title": st_rows[0]["study_title"] if st_rows else "",
        "first_public": st_rows[0]["first_public"] if st_rows else "",
        "n_runs": len(rows),
        "n_samples": len({r["sample_accession"] for r in rows}),
        "n_distinct_titles": distinct_titles,
        "submitted_gb": round(sub_b / (1024**3), 2),
        "fastq_gb": round(fq_b / (1024**3), 2),
        "submitted_formats": ",".join(fmts) if fmts else "FASTQ_only",
        "library_strategies": ",".join(strats),
        "rows": rows,
    }


def build_birth_date_typo_audit(
    profs: dict[str, dict[str, str]],
    births: dict[str, dict],
    aadr_rows: dict[str, list[str]],
) -> tuple[list[dict], set[str]]:
    out = []
    bad_ids = set()
    for pid, brec in sorted(births.items()):
        p = profs.get(pid)
        e, l = brec.get("early"), brec.get("late")
        if not p or not p["mean_ce"] or e is None or l is None:
            continue
        mce = float(p["mean_ce"])
        mid = 0.5 * (e + l)
        if abs(mid - mce) <= 400:
            continue
        bad_ids.add(pid)
        arow = aadr_rows.get(pid)
        full_date = arow[12] if arow and len(arow) > 12 else p["date_raw"]
        bp_val = arow[10] if arow and len(arow) > 10 else ""
        grp = p["aadr_group"]
        pub = p["publication"]
        if pid == "C4776.AG":
            cls = "AADR_CALBCE_EXTRA_DIGIT_TYPO"
            fix = "2456-2298 calBCE (-2456..-2298 CE); birth (-2556, -2298)"
            note = "3890+-20 BP calibrates to 2456-2298 calBCE; AADR text wrote 24562-2298 calBCE."
        elif pid == "I16251.AG":
            cls = "AADR_MEAN_BP_ERROR_TEXT_CORRECT"
            fix = "500-50 BCE (mean ~ -275 CE / ~2225 BP); pedigrees birth (-600, -50) is correct"
            note = "Group ID Albania_Cinamak_IA matches full_date 500-50 BCE; AADR Date mean BP=525 (+1425 CE) is erroneous."
        elif pid == "IMA001.AG":
            cls = "AADR_MEAN_BP_DROPPED_DIGIT_TEXT_CORRECT"
            fix = "50 BCE - 150 CE (mean ~ +50 CE / ~1900 BP); birth (-150, 150)"
            note = "Group ID Russia_XiongnuPeriod matches 50 BCE - 150 CE; AADR wrote BP=900 (+1050 CE) instead of 1900 BP."
        elif pid == "PCA0156.SG":
            cls = "AADR_TEXT_VS_BP_CONFLICT_NEEDS_PAPER_CHECK"
            fix = "Verify Stolarek 2023 date (Group Poland_IA vs BP=1000 / 850-1050 BCE)"
            note = "Ascending string 850-1050 BCE conflicts with BP=1000 (+950 CE) and Group ID Poland_IA; inspect source table."
        else:
            cls = "AADR_FULL_DATE_BCE_FOR_CE_TYPO"
            # flip sign of ascending BCE string
            fix = full_date.replace("BCE", "CE") + f" (matches AADR mean_ce={int(mce)} CE)"
            note = (
                f"Ascending '{full_date}' is a BCE-for-CE typo contradicting AADR mean_ce={int(mce)} CE "
                f"and {grp}; corrupted pedigrees.jsonl birth interval ({e}, {l}) by ~1,400+ yr."
            )
        out.append({
            "genetic_id": pid,
            "primary_panel": p["primary_panel"],
            "site": p["site"],
            "aadr_group": grp,
            "publication": pub,
            "aadr_date_bp": bp_val,
            "aadr_mean_ce": int(mce),
            "aadr_full_date": full_date,
            "pedigrees_birth_early": e,
            "pedigrees_birth_late": l,
            "pedigrees_birth_source": brec.get("source", ""),
            "error_class": cls,
            "recommended_fix": fix,
            "diagnosis": note,
        })
    return out, bad_ids


def build_anomaly_resolution(
    aud: list[dict[str, str]],
    profs: dict[str, dict[str, str]],
    pair_segs: dict[tuple[str, str], list[float]],
    arms: dict[tuple[str, str], dict],
    bad_birth_ids: set[str],
    samesex_by_pair: dict[tuple[str, str], dict],
) -> list[dict]:
    flagged = [
        r for r in aud
        if r["audit_bucket"] in (
            "UNIPARENTAL_CONFLICT_REVIEW",
            "SELF_CONTRADICTORY_REVIEW",
            "BIOLOGICAL_ANOMALY_REVIEW",
            "BLOCKED_HELD",
        )
    ]
    rows = []
    for r in flagged:
        u, v = r["stated_parent"], r["stated_child"]
        pair = tuple(sorted((u, v)))
        segs = pair_segs.get(pair, [])
        arm = arms.get(pair)
        bucket = r["audit_bucket"]
        flags = r["flags"]

        # Default fields
        resolved_parent = "pending_phase2"
        resolved_child = "pending_phase2"
        resolved_role = f"{r['parent_role']}-{r['child_role']}"
        root_cause = ""
        evidence_basis = ""
        phase2_action = ""

        if pair == ("I18695.AG", "I21827.AG"):
            resolved_parent, resolved_child = "I21827.AG", "I18695.AG"
            resolved_role = "father-daughter"
            root_cause = "AADR_ROLE_AND_DIRECTION_TYPO_FATHER_DAUGHTER_AS_MOTHER_SON"
            evidence_basis = (
                "Gelabert et al. Nat Hum Behav 2024 reports I21827 (M, 45-49 yrs) as father of "
                "I18695 (F, 31-40 yrs); AADR wrote mother-son:I18695:I21827, creating a spurious "
                "MT_CONFLICT(K1a24 vs K1a1) since fathers do not transmit mtDNA."
            )
            phase2_action = "Verify parent_child via first_degree_review, then promote I21827.AG -> I18695.AG (father-daughter)."
        elif pair == ("LAK002.AG", "LAK009.AG"):
            resolved_parent, resolved_child = "LAK002.AG", "LAK009.AG"
            resolved_role = "father-son"
            root_cause = "AADR_AUTO_Y_CALLER_ERROR_ON_LAK009"
            evidence_basis = (
                "Authoritative 2022_Gretzinger_AngloSaxons.janno calls BOTH LAK002 (422-538 calCE) and "
                "LAK009 (400-600 CE) as Y=I1a2 (with LAK009+LAK014 full siblings, both mt=K1a1b2a1a, children of LAK002); "
                "AADR v66.p1 auto YFull 12.03 miscalled LAK009.AG (835k SNPs) as R-S16185 despite confirmed 1st-deg autosomal link."
            )
            phase2_action = "Audit LAK009.AG Y-SNPs in 2M/BAM + run first_degree_review; add verified supplemental Y=I1a2 call before promoting LAK002.AG -> LAK009.AG."
        elif pair == ("I14782.AG", "I14784.SG"):
            resolved_parent, resolved_child = "I14782.AG", "I14784.SG"
            resolved_role = "father-son"
            root_cause = "AADR_AUTO_Y_TERMINAL_SUBCLADE_SPLIT"
            evidence_basis = (
                "Both carry identical Y ISOGG branch E1b1b1b2a1a1a1a1f1a~ (LCA=E-S9747, distance 2 vs 2 on YFull 14); "
                "1240K I14782.AG (766k) vs shotgun I14784.SG (865k) split on shallow terminal SNPs (E-FTA62411 vs E-BY69481). "
                "Sibling triangle with I14789.AG (father-daughter of I14782; sibling of I14784) uniquely locks I14782 -> I14784."
            )
            phase2_action = "Verify shared derived E-S9747 Y-SNPs + first_degree_review; promote I14782.AG -> I14784.SG."
        elif pair == ("I10565.AG", "I6712.AG"):
            resolved_parent, resolved_child = "I10565.AG", "I6712.AG"
            resolved_role = "mother-son"
            root_cause = "AADR_DUPLICATE_CONFLICTING_TOKENS"
            evidence_basis = (
                "AADR lists both mother-son:I6712:I10565 (reversed order) and mother-daughter:I10565:I6712 (wrong child sex). "
                "Molecular sex (I10565=F, I6712=M) + exact shared mt=T2c1a2 uniquely determine I10565.AG (mother) -> I6712.AG (son)."
            )
            phase2_action = "Verify parent_child via first_degree_review, then promote I10565.AG -> I6712.AG."
        elif pair == ("MGS016.AG", "MGS314.AG"):
            resolved_parent, resolved_child = "MGS016.AG", "MGS314.AG"
            resolved_role = "mother-son"
            root_cause = "AADR_STRAY_INVERTED_TOKEN_DAUGHTER_FATHER"
            evidence_basis = (
                "AADR lists both mother-son:MGS016:MGS314 and daughter-father:MGS016:MGS314. "
                "Mendelian sibling proof: MGS314 is full brother/sibling of MGS021 and MGS141, both children of mother MGS016 "
                "(and father MGS036, Y=G-Y142023/G-Y12277/G-L1264); therefore MGS016 is unambiguously mother of MGS314."
            )
            phase2_action = "Verify parent_child via first_degree_review, then promote MGS016.AG -> MGS314.AG."
        elif pair == ("RISE1162.SG", "RISE1170.SG"):
            resolved_parent, resolved_child = "RISE1170.SG", "RISE1162.SG"
            resolved_role = "mother-son"
            root_cause = "AADR_SWAPPED_SON_DAUGHTER_LABELS_KOSZYCE"
            evidence_basis = (
                "AADR labeled RISE1162 (M, Y=I-FT384000, mt=K1a1b1e) as 'daughter' and sister RISE1164 (F, mt=K1a1b1e) as 'son' "
                "of mother RISE1170.SG (F, mt=K1a1b1e) in Schroeder PNAS 2019 Koszyce-3 mass grave."
            )
            phase2_action = "Verify parent_child via first_degree_review, then promote RISE1170.SG -> RISE1162.SG (mother-son)."
        elif pair == ("RISE1164.SG", "RISE1170.SG"):
            resolved_parent, resolved_child = "RISE1170.SG", "RISE1164.SG"
            resolved_role = "mother-daughter"
            root_cause = "AADR_SWAPPED_SON_DAUGHTER_LABELS_KOSZYCE"
            evidence_basis = (
                "Companion swap to RISE1162: RISE1164.SG is F (mt=K1a1b1e), full sibling of RISE1162.SG (M), "
                "and biological daughter of RISE1170.SG (F, mt=K1a1b1e); already shares 278 cM screen_segment."
            )
            phase2_action = "Verify parent_child via first_degree_review, then promote RISE1170.SG -> RISE1164.SG (mother-daughter)."
        elif pair == ("LEU014.AG", "LEU02651.AG"):
            resolved_parent, resolved_child = "LEU014.AG", "LEU02651.AG"
            resolved_role = "mother-child"
            root_cause = "CHILD_MOLECULAR_SEX_U_IN_AADR"
            evidence_basis = (
                "LEU014.AG (F, 48 yrs, mt=U5b2b2) and co-parent LEU053.AG (M, 45-50 yrs) are parents of 5 siblings including "
                "7-10 yr child LEU02651.AG (AADR molecular sex=U despite 745k SNPs, triggering SEX_ROLE_MISMATCH on 'son')."
            )
            phase2_action = "Verify parent_child via first_degree_review + check LEU02651 X/Y ratio; promote LEU014.AG -> LEU02651.AG."
        elif pair == ("LEU02651.AG", "LEU053.AG"):
            resolved_parent, resolved_child = "LEU053.AG", "LEU02651.AG"
            resolved_role = "father-child"
            root_cause = "CHILD_MOLECULAR_SEX_U_IN_AADR"
            evidence_basis = (
                "Co-parent of LEU014.AG for 7-10 yr child LEU02651.AG (AADR sex=U; Penske Sci Rep 2024 Leubingen family)."
            )
            phase2_action = "Verify parent_child via first_degree_review + check LEU02651 sex; promote LEU053.AG -> LEU02651.AG."
        elif pair == ("KFJ017.AG", "KFJ043.AG"):
            resolved_parent, resolved_child = "HOLD_DEGREE_CHECK", "HOLD_DEGREE_CHECK"
            resolved_role = "probable_2nd_deg_grandmother_grandson_mislabeled"
            root_cause = "AADR_DEGREE_AND_ROLE_ERROR_PLUS_MISSING_PEDIGREE_SEX"
            evidence_basis = (
                "KFJ043.AG (F, 66-75 yrs, mt=D4e5b, jewish-owned with sex='?') is mother of KFJ020.AG (M, 37-43 yrs, mt=D4e5b), "
                "who with KFJ009.AG (F, mt=C4a1a4) is father of siblings KFJ017/KFJ012/KFJ022/KFJ040 (all mt=C4a1a4). "
                "KFJ043 is 2.0d (paternal grandmother) to KFJ012/KFJ022/KFJ040 yet AADR wrote 1.0d father-son:KFJ017:KFJ043 "
                "(impossible sex and likely 2.0d grandmother-grandson misannotated as 1.0d; pair has 0 measured links in d161a081)."
            )
            phase2_action = "Do NOT promote; run first_degree_review + verify Gnecchi-Ruscone 2024 KFJ pedigree and fix KFJ043 sex='F'."
        elif pair == ("RKF038.AG", "RKF235.AG"):
            resolved_parent, resolved_child = "RKF235.AG_candidate_mother", "RKF038.AG_candidate_son"
            resolved_role = "mother-son_pending_mt_and_paper_check"
            root_cause = "AADR_SEX_ROLE_TYPO_AND_LOW_COV_MT_DISCREPANCY"
            evidence_basis = (
                "RKF235.AG (F, 24-39 yrs, 214k SNPs) is 1.0d to three brothers RKF038 (4-5y), RKF118 (24-29y), RKF156 (11-14y) "
                "and UNRELATED to their father RKF152 (45-55y), indicating mother of the sibship, whereas AADR mislabeled "
                "father-son:RKF038:RKF235 and father-daughter:RKF118:RKF235. Caveat: AADR masks RKF235 mt as n/a (<2x), "
                "while Poseidon janno lists U8b vs K1a1a2 on RKF038/RKF118."
            )
            phase2_action = "Check Gnecchi-Ruscone 2024 RKF pedigree + run first_degree_review and verify RKF235 mtDNA coverage/consensus before promotion."
        elif pair == ("ldo048.SG", "ldo249.SG"):
            resolved_parent, resolved_child = "BLOCKED_HELD", "BLOCKED_HELD"
            resolved_role = "father-daughter_blocked_by_identity_hold"
            root_cause = "ROMAN_IBERIA_IDENTITY_HOLD_PLUS_AADR_ROLE_INVERSION"
            evidence_basis = (
                "Active fail-closed hold in pedigrees.jsonl ('roman_iberia/Identity hold on 22-autosome duplicate check'). "
                "Additionally, AADR wrote son-mother:ldo048:ldo249 making 4-6 yr girl ldo249.SG mother of young adult male ldo048.SG "
                "(while ldo249 is 2.0d to ldo048's brothers ldo038/ldo160, implying father->daughter if not a cross-contaminated sample)."
            )
            phase2_action = "Keep BLOCKED under roman_iberia identity hold; audit raw p0/contamination in Phase 2 before ever lifting hold."
        elif "DATE_INVERTED" in flags and (u in bad_birth_ids or v in bad_birth_ids):
            bad_ep = v if v in bad_birth_ids else u
            ss_rec = samesex_by_pair.get(pair)
            if ss_rec and ss_rec["orientation_tier"] == "TIER1_AIRTIGHT_ORIENTED":
                resolved_parent = ss_rec["resolved_parent"]
                resolved_child = ss_rec["resolved_child"]
                ss_note = (
                    f" Tier-1 Mendelian orientation independently locks {resolved_parent} -> {resolved_child} "
                    f"({ss_rec['tier1_evidence']})."
                )
                p2_note = (
                    f"Fix {bad_ep} birth interval in pedigrees.jsonl; verify parent_child via first_degree_review, "
                    f"then promote {resolved_parent} -> {resolved_child}."
                )
            else:
                resolved_parent, resolved_child = "pending_samesex_orientation", "pending_samesex_orientation"
                ss_note = " True generation direction requires Gnecchi-Ruscone 2024 pedigree table or Phase 2 compare_copies."
                p2_note = f"Fix {bad_ep} birth interval in pedigrees.jsonl; orient via paper pedigree / compare_copies + first_degree_review."
            resolved_role = f"{r['parent_role']}-{r['child_role']}"
            root_cause = "UPSTREAM_AADR_BCE_FOR_CE_DATE_TYPO"
            evidence_basis = (
                f"Spurious DATE_INVERTED caused entirely by AADR full_date BCE-for-CE typo on {bad_ep} "
                f"(recorded as 550-800 BCE instead of 550-800 CE, creating birth interval -900..-550 in pedigrees.jsonl)."
                + ss_note
            )
            phase2_action = p2_note
        elif "parent_died_infant" in flags or "parent_died_under_12" in flags:
            resolved_parent, resolved_child = v, u
            resolved_role = f"{r['parent_role']}-{r['child_role']}"
            root_cause = "AADR_ALPHABETICAL_SORT_INVERSION_SAME_SEX"
            evidence_basis = (
                f"AADR sorted {u}:{v} alphabetically, placing subadult/infant {u} ({r['parent_age']}) in the parent slot "
                f"and adult {v} ({r['child_age']}) in the child slot. Osteological age uniquely inverts direction to {v} -> {u} "
                f"(uniparental check: mt={r['mt_compat']}, y={r['y_compat']})."
            )
            phase2_action = f"Verify parent_child via first_degree_review, then promote {v} -> {u}."
        else:
            root_cause = "UNCLASSIFIED_REVIEW"
            evidence_basis = f"Flags: {flags}"
            phase2_action = "Manual review in Phase 2."

        rows.append({
            "pair_a": r["pair_a"],
            "pair_b": r["pair_b"],
            "audit_bucket": bucket,
            "aadr_stated_parent": u,
            "aadr_stated_child": v,
            "aadr_role": f"{r['parent_role']}-{r['child_role']}",
            "parent_sex_aadr": r["parent_sex_aadr"],
            "child_sex_aadr": r["child_sex_aadr"],
            "parent_age": r["parent_age"],
            "child_age": r["child_age"],
            "mt_compat": r["mt_compat"],
            "y_compat": r["y_compat"],
            "measured_ibd_cm": round(sum(segs), 1),
            "current_arm": f"{arm.get('evidence')}({arm.get('parent')})" if arm else "NONE",
            "flags": flags,
            "root_cause": root_cause,
            "resolved_parent": resolved_parent,
            "resolved_child": resolved_child,
            "resolved_role": resolved_role,
            "evidence_basis": evidence_basis,
            "phase2_action": phase2_action,
        })
    return rows


def build_samesex_graph_orientation(
    aud: list[dict[str, str]],
    profs: dict[str, dict[str, str]],
    births: dict[str, dict],
    bad_birth_ids: set[str],
    pair_segs: dict[tuple[str, str], list[float]],
) -> list[dict]:
    # Build master_id -> gid mapping
    m2g = defaultdict(list)
    for gid, p in profs.items():
        m2g[p["master_id"]].append(gid)
        m2g[gid].append(gid)

    def res(tok: str) -> str | None:
        if tok in profs:
            return tok
        c = m2g.get(tok, [])
        return c[0] if c else None

    # Parse full AADR degree graph (1.0d, siblings, 2.0d, 2.5d, 3.0d)
    sibs = defaultdict(set)
    deg1 = defaultdict(set)
    deg2 = defaultdict(set)
    any_rel = defaultdict(set)
    for gid, p in profs.items():
        fam = p["family_raw"]
        if not fam or fam in ("..", "n/a"):
            continue
        for item in fam.split(","):
            parts = item.strip().split(":")
            if len(parts) < 3:
                continue
            rel = parts[0].strip()
            a, b = res(parts[1].strip()), res(parts[2].strip())
            if not a or not b or a == b:
                continue
            any_rel[a].add(b)
            any_rel[b].add(a)
            if rel.startswith("1.0d"):
                deg1[a].add(b)
                deg1[b].add(a)
                if any(w in rel for w in ("sibling", "brother", "sister")):
                    sibs[a].add(b)
                    sibs[b].add(a)
            elif rel.startswith("2.0d"):
                deg2[a].add(b)
                deg2[b].add(a)
    for (a, b) in pair_segs:
        any_rel[a].add(b)
        any_rel[b].add(a)

    # Uniquely oriented opposite-sex parents (excluding conflicted / held / unresolved)
    opp_mother = defaultdict(set)
    opp_father = defaultdict(set)
    for r in aud:
        if r["audit_bucket"] in ("UNIPARENTAL_CONFLICT_REVIEW", "SELF_CONTRADICTORY_REVIEW", "BLOCKED_HELD"):
            continue
        if "SEX_ROLE_MISMATCH" in r["flags"] and r["audit_bucket"] != "REVERSED_AADR_ORDER_CANDIDATE":
            continue
        par, ch = r["effective_parent"], r["effective_child"]
        ps, cs = profs[par]["sex_aadr"], profs[ch]["sex_aadr"]
        if ps != cs and ps in ("M", "F") and cs in ("M", "F"):
            if ps == "F":
                opp_mother[ch].add(par)
            else:
                opp_father[ch].add(par)
    # Add forensically resolved opposite-sex parents (MGS016->MGS314, I10565->I6712, I21827->I18695, RISE1170->RISE1162)
    opp_mother["MGS314.AG"].add("MGS016.AG")
    opp_mother["I6712.AG"].add("I10565.AG")
    opp_father["I18695.AG"].add("I21827.AG")
    opp_mother["RISE1162.SG"].add("RISE1170.SG")

    same_sex = [
        r for r in aud
        if r["parent_sex_aadr"] == r["child_sex_aadr"] and r["parent_sex_aadr"] in ("M", "F")
    ]
    rows = []
    for r in same_sex:
        u, v = r["stated_parent"], r["stated_child"]
        su = r["parent_sex_aadr"]
        opp_map = opp_mother if su == "M" else opp_father

        tier1_ev: list[tuple[str, str]] = []  # airtight logical/biological rules
        tier2_ev: list[tuple[str, str]] = []  # co-parent absence-of-link heuristic

        # Rule 1A: Grandparent 2nd-degree (P is opp-sex parent of X, and P is 2.0d with Y => X -> Y)
        # Rule 1B: Sibling opposite-sex child (Y is known opp-sex parent of full sibling S of X => Y -> X)
        for x, y in ((u, v), (v, u)):
            for P in sorted(opp_map.get(x, set())):
                if P == y:
                    continue
                if y in deg2.get(P, set()):
                    tier1_ev.append((f"{x}->{y}", f"grandparent_2d({P}_parent_of_{x}_and_2d_{y})"))
                elif y not in any_rel.get(P, set()):
                    tier2_ev.append((f"{y}->{x}", f"coparent_no_rel({P}_unrelated_to_{y}_child_{x})"))
            for S in sorted(sibs.get(x, set())):
                if S == y:
                    continue
                if (su == "M" and y in opp_father.get(S, set())) or (su == "F" and y in opp_mother.get(S, set())):
                    tier1_ev.append((f"{y}->{x}", f"sibling_opp_child({y}_parent_of_sib_{S})"))

        # Rule 1C: Osteological age (child <= 12 yrs cannot be parent of adult)
        for par_cand, ch_cand in ((u, v), (v, u)):
            p_max = profs[par_cand]["age_max_yr"]
            c_cls = profs[ch_cand]["age_class"]
            if p_max and float(p_max) <= 12 and c_cls in (
                "young_adult", "middle_adult", "older_adult", "adult_unspecified"
            ):
                tier1_ev.append((
                    f"{ch_cand}->{par_cand}",
                    f"osteology_age({par_cand}<=12y,{ch_cand}={c_cls})",
                ))

        # Rule 1D: Non-overlapping birth bounds (ONLY if neither endpoint has a flagged birth-date typo!)
        if u not in bad_birth_ids and v not in bad_birth_ids:
            bu, bv = births.get(u), births.get(v)
            if bu and bv and bu.get("early") is not None and bu.get("late") is not None and bv.get("early") is not None and bv.get("late") is not None:
                u_ok = bu["early"] <= bv["late"] - 12
                v_ok = bv["early"] <= bu["late"] - 12
                if u_ok and not v_ok:
                    tier1_ev.append((f"{u}->{v}", f"c14_birth({bu['early']}..{bu['late']}_vs_{bv['early']}..{bv['late']})"))
                elif v_ok and not u_ok:
                    tier1_ev.append((f"{v}->{u}", f"c14_birth({bv['early']}..{bv['late']}_vs_{bu['early']}..{bu['late']})"))

        rows.append({
            "pair_a": r["pair_a"],
            "pair_b": r["pair_b"],
            "sex": su,
            "aadr_stated_parent": u,
            "aadr_stated_child": v,
            "audit_bucket": r["audit_bucket"],
            "site": r["site"],
            "publication": r["publication"],
            "_tier1_ev": tier1_ev,
            "_tier2_ev": tier2_ev,
        })

    # Rule 1E (Same-sex sibship parent): if X has same-sex PC links to Y1 and Y2 who are 1.0d siblings,
    # then X must be the parent of both Y1 and Y2 (a person cannot have two biological fathers/mothers).
    ss_adj = defaultdict(set)
    row_by_pair = {}
    for item in rows:
        a, b = item["aadr_stated_parent"], item["aadr_stated_child"]
        pair = tuple(sorted((a, b)))
        row_by_pair[pair] = item
        ss_adj[a].add(b)
        ss_adj[b].add(a)

    for x, nbs in ss_adj.items():
        if len(nbs) < 2:
            continue
        nb_list = sorted(nbs)
        for i in range(len(nb_list)):
            for j in range(i + 1, len(nb_list)):
                y1, y2 = nb_list[i], nb_list[j]
                if y2 in sibs.get(y1, set()):
                    for y, sib_other in ((y1, y2), (y2, y1)):
                        item = row_by_pair[tuple(sorted((x, y)))]
                        item["_tier1_ev"].append(
                            (f"{x}->{y}", f"same_sex_sibship_parent({x}_pc_to_sibs_{y}_and_{sib_other})")
                        )

    # Rule 1G (Iterative unique same-sex parent propagation): once P -> X is Tier-1 uniquely proven,
    # any other same-sex PC neighbor Z != P of X must be X -> Z (at most 1 biological father/mother).
    changed = True
    while changed:
        changed = False
        proven_parent_of: dict[str, set[str]] = defaultdict(set)
        for item in rows:
            t1_dirs = {d for d, _ in item["_tier1_ev"]}
            if len(t1_dirs) == 1:
                p_id, c_id = next(iter(t1_dirs)).split("->")
                proven_parent_of[c_id].add(p_id)
        for x, parents in list(proven_parent_of.items()):
            if len(parents) != 1:
                continue
            p_id = next(iter(parents))
            for z in sorted(ss_adj.get(x, set())):
                if z == p_id:
                    continue
                item = row_by_pair[tuple(sorted((x, z)))]
                ev_str = f"unique_parent_prop({p_id}_is_parent_of_{x}_so_{x}_parent_of_{z})"
                if (f"{x}->{z}", ev_str) not in item["_tier1_ev"]:
                    item["_tier1_ev"].append((f"{x}->{z}", ev_str))
                    changed = True

    final_rows = []
    for item in rows:
        u, v = item["aadr_stated_parent"], item["aadr_stated_child"]
        tier1_ev = item.pop("_tier1_ev")
        tier2_ev = item.pop("_tier2_ev")
        t1_dirs = {d for d, _ in tier1_ev}
        t2_dirs = {d for d, _ in tier2_ev}

        if len(t1_dirs) == 1:
            d = next(iter(t1_dirs))
            rp, rc = d.split("->")
            status = "TIER1_AIRTIGHT_ORIENTED"
            match_aadr = "matches_aadr" if rp == u else "INVERTS_AADR"
        elif len(t1_dirs) > 1:
            rp, rc = "", ""
            status = "TIER1_CONFLICT_REVIEW"
            match_aadr = "conflict"
        elif len(t2_dirs) == 1:
            d = next(iter(t2_dirs))
            rp, rc = d.split("->")
            status = "TIER2_COPARENT_HYPOTHESIS"
            match_aadr = "matches_aadr" if rp == u else "INVERTS_AADR"
        elif len(t2_dirs) > 1:
            rp, rc = "", ""
            status = "TIER2_BOTH_HAVE_OPPOSITE_PARENTS"
            match_aadr = "ambiguous"
        else:
            rp, rc = "", ""
            status = "UNORIENTED_NEEDS_PAPER_OR_COPY"
            match_aadr = "unoriented"

        item.update({
            "orientation_tier": status,
            "vs_aadr_order": match_aadr,
            "resolved_parent": rp,
            "resolved_child": rc,
            "tier1_evidence": "; ".join(dict.fromkeys(e for _, e in tier1_ev)),
            "tier2_evidence": "; ".join(dict.fromkeys(e for _, e in tier2_ev)),
        })
        final_rows.append(item)
    return final_rows


def build_missing_pedigree_sex_audit(
    profs: dict[str, dict[str, str]],
    births: dict[str, dict],
    aadr_rows: dict[str, list[str]],
) -> list[dict]:
    rows = []
    for pid in sorted(profs):
        brec = births.get(pid)
        if brec is not None and brec.get("sex") in ("M", "F"):
            continue
        p = profs[pid]
        arow = aadr_rows.get(pid)
        aadr_sex = arow[30] if arow and len(arow) > 30 else p.get("sex_aadr", "")
        has_birth = brec is not None
        ped_sex = brec.get("sex", "") if has_birth else "MISSING_BIRTH_RECORD"
        if not has_birth and aadr_sex in ("M", "F"):
            cat = "missing_birth_record_recoverable_M_F"
            rec_sex = aadr_sex
        elif not has_birth:
            cat = "missing_birth_record_aadr_U"
            rec_sex = "?"
        elif aadr_sex in ("M", "F"):
            cat = "birth_sex_q_recoverable_M_F"
            rec_sex = aadr_sex
        elif aadr_sex and any(k in aadr_sex.upper() for k in ("XXY", "XYY", "XXX", "XO", "ANEU")):
            cat = "audited_sex_chromosome_aneuploidy"
            rec_sex = "?"
        else:
            cat = "genuinely_unknown_U"
            rec_sex = "?"
        rows.append({
            "genetic_id": pid,
            "primary_panel": p.get("primary_panel", ""),
            "source_networks": p.get("source_networks", ""),
            "site": p.get("site", ""),
            "country": p.get("country", ""),
            "publication": p.get("publication", ""),
            "has_pedigrees_birth_record": "yes" if has_birth else "no",
            "pedigrees_sex": ped_sex,
            "aadr_molecular_sex": aadr_sex,
            "audit_category": cat,
            "recommended_pedigrees_sex": rec_sex,
            "pedigrees_birth_source": brec.get("source", "") if has_birth else "",
        })
    return rows


def build_external_dynastic_availability(
    aadr_rows_list: list[list[str]],
    profs: dict[str, dict[str, str]],
    fetch_ena: bool,
) -> list[dict]:
    # Verified ENA projects (queried live when fetch_ena=True)
    ena_specs = [
        {
            "cohort_name": "Piast Dynasty (Poland, 10th-16th c. CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB78346",
            "publication": "Figlerowicz et al. Nature Communications 2026",
            "doi": "10.1038/s41467-026-71457-1",
            "attribution_tier": "Tier 1 / Tier 3",
            "phase2_focal_scope": "Select high-coverage WGS/WGE Piast royal burials (subset of 65 individuals; 66 WGS + 92 WGE + 100 Y-cap runs) rather than full 279 GB archive; deduplicate vs slavic_period.",
        },
        {
            "cohort_name": "Arpad Dynasty & Szekesfehervar Royal Basilica WGS (Hungary, 11th-14th c. CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB96153",
            "publication": "Kovacs / Varga et al. iScience 2026",
            "doi": "10.1016/j.isci.2026.116365",
            "attribution_tier": "Tier 1 / Tier 3",
            "phase2_focal_scope": "5 shotgun BAMs (HUF-1, MBE-C1, SZKB58F, SZKB686F, SZKB277); note SZKB277 alone is 60.5 GB (other 4 total 34.9 GB). Carries R-ARP5 royal kinship incl. King Bela II.",
        },
        {
            "cohort_name": "King Bela III & Arpad Y-Phylogeny Study (Hungary, 12th c. CE)",
            "source_type": "external_ENA",
            "accession": "PRJNA490697",
            "publication": "Nagy et al. EJHG 2020",
            "doi": "10.1038/s41431-020-0683-z",
            "attribution_tier": "Tier 1",
            "phase2_focal_scope": "Only 9/217 runs are ancient Hungarian remains (HU3B=King Bela III, HU3G, HU4H, HU52-55, HU109, HUAA; ~0.25 GB FASTQ total; 208 runs are modern controls). Y-targeted/low-pass; pair with PRJEB96153 WGS.",
        },
        {
            "cohort_name": "Bela, Duke of Macso (Hungary/Rurikid-Arpad, c. 1245-1272 CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB92396",
            "publication": "Hajdu / Szecsenyi-Nagy et al. FSI Genetics 2025",
            "doi": "10.1016/j.fsigen.2025.103381",
            "attribution_tier": "Tier 1",
            "phase2_focal_scope": "HIGH-PRIORITY TINY PILOT: 1 Targeted-Capture BAM+BAI (BPDOM01, ERR15338521, 0.30 GB). Bridges BOTH Arpad (maternal) and Rurikid (paternal) royal lines.",
        },
        {
            "cohort_name": "Hunyadi / Corvinus Family (Hungary/Croatia, 15th-16th c. CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB47418",
            "publication": "Varga et al. Heliyon 2022",
            "doi": "10.1016/j.heliyon.2022.e11731",
            "attribution_tier": "Tier 1",
            "phase2_focal_scope": "2 WGS BAM+BAI runs (John Corvinus ERR6804289 23.10 GB; Christophorus Corvinus ERR6798748 10.34 GB; 33.45 GB total). Father-son positive control.",
        },
        {
            "cohort_name": "Bishop Peder Winstrup & Grandchild (Lund, Sweden, 1679 CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB43107",
            "publication": "Krzewinska et al. JAS Reports 2021",
            "doi": "10.1016/j.jasrep.2021.102939",
            "attribution_tier": "Tier 1",
            "phase2_focal_scope": "HIGH-PRIORITY SMALL PILOT: 2 WGS BAM+BAI runs (win001 1.98 GB, win002 1.79 GB; 3.77 GB total). Named 2nd-degree grandfather-grandson positive control.",
        },
        {
            "cohort_name": "Bishop Peder Winstrup Deep Re-Sequencing (Lund, Sweden, 1679 CE)",
            "source_type": "external_ENA",
            "accession": "PRJEB71912",
            "publication": "Krzewinska et al. Heritage 2024",
            "doi": "10.3390/heritage7020027",
            "attribution_tier": "Tier 1",
            "phase2_focal_scope": "18 raw WGS FASTQ runs (55.08 GB); deep re-sequencing resolving maternal-line grandson via daughter Anna Maria von Bohnen. Optional follow-up only if PRJEB43107 3.77 GB BAMs lack coverage.",
        },
    ]

    rows = []
    for sp in ena_specs:
        if fetch_ena:
            info = query_ena_project(sp["accession"])
        else:
            raise RuntimeError("--fetch-ena required to populate live ENA metadata")
        rows.append({
            "cohort_name": sp["cohort_name"],
            "source_type": sp["source_type"],
            "accession": sp["accession"],
            "publication": sp["publication"],
            "doi": sp["doi"],
            "attribution_tier": sp["attribution_tier"],
            "n_runs_or_rows": info["n_runs"],
            "n_samples_or_pass20k": info["n_distinct_titles"] if sp["accession"] == "PRJEB78346" else info["n_samples"],
            "in_network_now": 0,
            "submitted_gb": info["submitted_gb"],
            "fastq_gb": info["fastq_gb"],
            "formats": info["submitted_formats"],
            "first_public": info["first_public"],
            "phase2_focal_scope": sp["phase2_focal_scope"],
        })

    # Rurikids (Zhur et al. 2023) — no open PRJNA/PRJEB BioProject indexed
    rows.append({
        "cohort_name": "Rurikid Dynasty — Prince Dmitry Alexandrovich (Rus', 13th c. CE)",
        "source_type": "external_no_open_ENA",
        "accession": "NONE_INDEXED_IN_ENA_SRA",
        "publication": "Zhur et al. Acta Naturae 2023",
        "doi": "10.32607/actanaturae.23425",
        "attribution_tier": "Tier 1 / Tier 2",
        "n_runs_or_rows": 0,
        "n_samples_or_pass20k": 0,
        "in_network_now": 0,
        "submitted_gb": 0.0,
        "fastq_gb": 0.0,
        "formats": "institutional_only",
        "first_public": "2023",
        "phase2_focal_scope": "No open ENA/SRA BioProject found; use public PRJEB92396 (Bela, Duke of Macso, 0.30 GB) as the open Rurikid paternal anchor unless raw reads are deposited publicly.",
    })

    # In-AADR historical-era targets (already on disk in AADR v66.p1, zero download!)
    buckets = defaultdict(list)
    for r in aadr_rows_list:
        blob = " ".join([r[0], r[6], r[14], r[15], r[16]]).lower()
        if "beethoven" in blob:
            buckets["beethoven"].append(r)
        if "pompeii" in blob or ("pilli" in blob and "2024" in blob):
            buckets["pompeii"].append(r)
        if "catoctin" in blob:
            buckets["catoctin"].append(r)
        if "sandoval-velesco" in blob or "saint helena" in blob or "st helena" in blob or "rupert's valley" in blob:
            if "sandoval" in blob or "st helena" in blob or "saint helena" in blob:
                buckets["saint_helena"].append(r)
        if "maróti" in blob or "maroti" in blob:
            buckets["early_arpadian"].append(r)

    aadr_specs = [
        (
            "beethoven",
            "Ludwig van Beethoven authenticated hair locks (1770-1827 CE)",
            "Begg et al. Curr Biol 2023",
            "10.1016/j.cub.2023.02.041",
            "Tier 2",
            "Already in AADR v66.p1 (zero download; {in_net}/{n_p20} Pass>=20k currently in network): beethoven.SG (1.10M SNPs, Questionable ANGSD=[0.024,0.035], Y=I-FT396000, mt=H1b1+16362) and beethoven_d.SG (33k SNPs, Pass, _d damage-restricted, sex=U). Confirm ethical/consent suitability before screening.",
        ),
        (
            "pompeii",
            "Pompeii 79 CE eruption casts (Italy)",
            "Pilli et al. Curr Biol 2024; Scorrano et al. Sci Rep 2022",
            "10.1016/j.cub.2024.10.007",
            "Tier 3",
            "Already in genetic-networks ({in_net}/{n_p20} Pass>=20k in roman_italy; 0 unscreened remaining in AADR v66.p1).",
        ),
        (
            "catoctin",
            "Catoctin Furnace African American ironworkers (Maryland, 1774-1850 CE)",
            "Harney et al. Science 2023",
            "10.1126/science.ade4995",
            "Tier 3",
            "Already in genetic-networks ({in_net}/{n_p20} Pass>=20k in americas; remaining 2 AADR rows are duplicate Master IDs, 0 unscreened remaining).",
        ),
        (
            "saint_helena",
            "Saint Helena Liberated Africans — Rupert's Valley (1840-1872 CE)",
            "Sandoval-Velasco et al. AJHG 2023",
            "10.1016/j.ajhg.2023.08.001",
            "Tier 3",
            "All Pass>=20k already in genetic-networks ({in_net}/{n_p20} in sub_saharan_africa); remaining 17 AADR rows fail automated QC (CRITICAL).",
        ),
        (
            "early_arpadian",
            "Hungarian Conquerors & Early Arpadian Period (9th-11th c. CE)",
            "Maroti et al. Curr Biol 2022",
            "10.1016/j.cub.2022.04.093",
            "Tier 3",
            "Already in genetic-networks ({in_net}/{n_p20} Pass>=20k, primarily 185 in carpathian_migration); all 20 remaining non-duplicate rows are _d.SG damage-restricted libraries already excluded in Study 37 (0 standard libraries unscreened).",
        ),
    ]
    for key, name, pub, doi, tier, scope_tmpl in aadr_specs:
        items = buckets[key]
        p20 = [r for r in items if r[47].startswith("Pass") and r[26].isdigit() and int(r[26]) >= 20000]
        in_net = sum(1 for r in items if r[0] in profs)
        scope = scope_tmpl.format(in_net=in_net, n_p20=len(p20))
        rows.append({
            "cohort_name": name,
            "source_type": "in_AADR_v66p1_on_disk",
            "accession": "AADR_v66.p1",
            "publication": pub,
            "doi": doi,
            "attribution_tier": tier,
            "n_runs_or_rows": len(items),
            "n_samples_or_pass20k": len(p20),
            "in_network_now": in_net,
            "submitted_gb": 0.0,
            "fastq_gb": 0.0,
            "formats": "AADR_1240K_2M_geno",
            "first_public": "in_AADR_v66.p1",
            "phase2_focal_scope": scope,
        })
    return rows


def build_flagship_dossiers_tsv(
    net_dir: Path,
    profs: dict[str, dict[str, str]],
    aud: list[dict[str, str]],
) -> list[dict]:
    obs_y, obs_mt = {}, {}
    with (net_dir / "context/merged/lineages.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "observation" and rec.get("branch"):
                if rec.get("system") == "Y":
                    obs_y[rec["person"]] = rec["branch"]
                elif rec.get("system") == "mt":
                    obs_mt[rec["person"]] = rec["branch"]

    adj = defaultdict(set)
    pair_cm = defaultdict(float)
    with (net_dir / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "link":
                a, b = sorted((rec["a"], rec["b"]))
                adj[a].add(b)
                adj[b].add(a)
                pair_cm[(a, b)] += float(rec["span"][4]) - float(rec["span"][3])

    visited = set()
    comps = []
    for node in adj:
        if node in visited:
            continue
        q = [node]
        visited.add(node)
        comp = []
        while q:
            u = q.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), sorted(c)[0]))

    pc_pairs = {tuple(sorted((r["pair_a"], r["pair_b"]))) for r in aud}

    # Top 12 distinct flagship archaeological networks (collapsing duplicate Niederwunsch #7 & Rakoczifalva #8/#14/#15 into notes)
    selected = [
        (1, "Modling & Csokorgasse (Vienna Basin Avar)", "Largest pedigree in release; spans 2 Vienna Basin cemeteries with 16 cross-site links."),
        (2, "Rakoczifalva-Bagi-foldek (Great Hungarian Plain Avar)", "Companion components #8 (n=25), #14 (n=13), #15 (n=13) belong to the same cemetery."),
        (3, "Leobersdorf (Lower Austria Avar)", "Eastern-ancestry patrilineal Avar community (47/48 typed males Y=C-F3830/C-F11330)."),
        (4, "Niederwunsch (Saxony-Anhalt Medieval Slavic/Germanic)", "Companion component #7 (n=25) sits at the same cemetery; 100% typed males R1a-M458/Z280."),
        (5, "Guam Latte Period (Mariana Islands)", "Severe maternal founder signal (29/30 mt=E2a) paired with O-BY164485 paternal dominance."),
        (6, "Medieval European Jewish Network (Erfurt-Norwich-Tarrega)", "Pan-European cross-site diaspora component spanning Germany, England, and Catalonia (32 cross-site pairs)."),
        (9, "Hallstatt Jura Elite Tumuli (Les Moidons-Parancot-Camp du Chateau)", "Iron Age France multi-site elite burial network (22/35 pairs cross-site; includes 1 XXY individual)."),
        (10, "Koszyce-3 Globular Amphora Mass Grave (+ Ksiaznice-2, Sandomierz-78)", "Single-patriline Neolithic massacre burial (9/9 males I-FT384000) linked to 2 neighboring Polish sites."),
        (11, "Polgar-Basatanya (Hungarian Copper Age Bodrogkeresztur)", "Classic Eneolithic cemetery with mixed I2a/C-V20 patrilines and H/H7 maternal diversity."),
        (12, "Aghitu-3 Hellenistic Cave (Syunik, Armenia)", "Patrilineal Armenian highland kin cluster (11/11 males R1b-Z2103/R1b1a1b1b, 10 distinct mt branches)."),
        (13, "Sigatoka Sand Dunes (Fiji, 345-650 CE)", "Polynesian-motif maternal cluster (13/14 mt=B4a1a1*) from classic Pacific coastal dune burials."),
        (16, "Berel-Tasmola-Shilikty-Altai Steppe Network (Kazakhstan & China)", "Broadest geographic multi-site cluster (8 sites across Kazakhstan & Xinjiang, 15/18 pairs cross-site)."),
    ]

    rows = []
    for dossier_idx, (rk, title, note) in enumerate(selected, 1):
        comp = comps[rk - 1]
        cset = set(comp)
        cpairs = [p for p in pair_cm if p[0] in cset and p[1] in cset]
        sites = Counter(profs[p]["site"] or "(site_unlabeled)" for p in comp if p in profs)
        countries = Counter(profs[p]["country"] or "(unlabeled)" for p in comp if p in profs)
        pubs = Counter(profs[p]["publication"] for p in comp if p in profs and profs[p]["publication"])
        dois = Counter(profs[p]["doi"] for p in comp if p in profs and profs[p]["doi"] and profs[p]["doi"] != "..")
        sexes = Counter(profs[p]["sex_aadr"] or profs[p]["sex_pedigree"] for p in comp if p in profs)
        n_age = sum(1 for p in comp if p in profs and profs[p]["age_class"] not in ("", "morph_sex_only"))
        ys = Counter(obs_y[p] for p in comp if p in obs_y)
        mts = Counter(obs_mt[p] for p in comp if p in obs_mt)
        ces = [int(float(profs[p]["mean_ce"])) for p in comp if p in profs and profs[p]["mean_ce"]]
        xsite = sum(1 for a, b in cpairs if profs.get(a, {}).get("site") != profs.get(b, {}).get("site"))
        n_pc = sum(1 for a, b in pc_pairs if a in cset and b in cset)
        rows.append({
            "dossier_rank": dossier_idx,
            "component_rank_d161a081": rk,
            "flagship_name": title,
            "n_people": len(comp),
            "n_linked_pairs": len(cpairs),
            "n_sites": len(sites),
            "n_cross_site_pairs": xsite,
            "date_min_ce": min(ces) if ces else "",
            "date_max_ce": max(ces) if ces else "",
            "countries": "; ".join(f"{k}({v})" for k, v in countries.most_common()),
            "sites_breakdown": "; ".join(f"{k}({v})" for k, v in sites.most_common(6)),
            "sex_breakdown": "; ".join(f"{k}:{v}" for k, v in sexes.most_common()),
            "n_with_osteological_age": n_age,
            "n_aadr_parent_child_pairs": n_pc,
            "n_y_typed": sum(ys.values()),
            "n_y_distinct": len(ys),
            "top_y_lineages": "; ".join(f"{k}({v})" for k, v in ys.most_common(4)),
            "n_mt_typed": sum(mts.values()),
            "n_mt_distinct": len(mts),
            "top_mt_lineages": "; ".join(f"{k}({v})" for k, v in mts.most_common(4)),
            "publications": "; ".join(f"{k}({v})" for k, v in pubs.most_common(3)),
            "dois": "; ".join(k for k, _ in dois.most_common(3)),
            "highlights": note,
        })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr-anno", required=True, help="Path to read-only v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--net-dir", required=True, help="Path to genetic-networks/current")
    ap.add_argument("--fetch-ena", action="store_true", help="Query ENA Portal API for live run/byte metadata")
    args = ap.parse_args()

    net_dir = Path(args.net_dir)
    aadr_path = Path(args.aadr_anno)

    profs = {r["genetic_id"]: r for r in read_tsv(OUT / "unified_historical_profiles.tsv")}
    aud = read_tsv(OUT / "parent_child_metadata_audit.tsv")

    # Load AADR rows
    aadr_by_id: dict[str, list[str]] = {}
    aadr_list: list[list[str]] = []
    with aadr_path.open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for row in rd:
            if len(row) < 48:
                continue
            aadr_list.append(row)
            aadr_by_id[row[0]] = row

    # Load pedigrees.jsonl births & arms + merged.jsonl links
    births: dict[str, dict] = {}
    arms: dict[tuple[str, str], dict] = {}
    with (net_dir / "context/merged/pedigrees.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "birth":
                births[rec["person"]] = rec
            elif rec.get("kind") == "arm":
                arms[tuple(sorted((rec["a"], rec["b"])))] = rec

    pair_segs: dict[tuple[str, str], list[float]] = defaultdict(list)
    with (net_dir / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "link":
                pair = tuple(sorted((rec["a"], rec["b"])))
                pair_segs[pair].append(float(rec["span"][4]) - float(rec["span"][3]))

    # 1. Birth date typo audit
    birth_typos, bad_birth_ids = build_birth_date_typo_audit(profs, births, aadr_by_id)
    write_tsv(OUT / "birth_date_typo_audit.tsv", list(birth_typos[0].keys()), birth_typos)

    # 2. Same-sex zero-compute graph orientation (194 pairs) — compute first so Tier-1 feeds anomaly resolution
    samesex = build_samesex_graph_orientation(aud, profs, births, bad_birth_ids, pair_segs)
    write_tsv(OUT / "samesex_graph_orientation.tsv", list(samesex[0].keys()), samesex)
    samesex_by_pair = {tuple(sorted((r["pair_a"], r["pair_b"]))): r for r in samesex}

    # 3. Forensic anomaly resolution (29 flagged pairs)
    anom = build_anomaly_resolution(aud, profs, pair_segs, arms, bad_birth_ids, samesex_by_pair)
    write_tsv(OUT / "anomaly_resolution.tsv", list(anom[0].keys()), anom)

    # 4. Missing pedigree sex audit (927 rows)
    miss_sex = build_missing_pedigree_sex_audit(profs, births, aadr_by_id)
    write_tsv(OUT / "missing_pedigree_sex_audit.tsv", list(miss_sex[0].keys()), miss_sex)

    # 5. External dynastic & in-AADR historical availability (13 rows)
    dyn = build_external_dynastic_availability(aadr_list, profs, fetch_ena=args.fetch_ena)
    write_tsv(OUT / "external_dynastic_availability.tsv", list(dyn[0].keys()), dyn)

    # 6. Top 12 distinct flagship cemetery dossiers TSV
    flag = build_flagship_dossiers_tsv(net_dir, profs, aud)
    write_tsv(OUT / "flagship_cemetery_dossiers.tsv", list(flag[0].keys()), flag)

    # Summary stdout
    print(f"1. birth_date_typo_audit.tsv: {len(birth_typos)} rows", Counter(r["error_class"] for r in birth_typos))
    print(f"2. anomaly_resolution.tsv: {len(anom)} rows", Counter(r["root_cause"] for r in anom))
    print(f"3. samesex_graph_orientation.tsv: {len(samesex)} rows", Counter((r["orientation_tier"], r["vs_aadr_order"]) for r in samesex))
    print(f"4. missing_pedigree_sex_audit.tsv: {len(miss_sex)} rows", Counter(r["audit_category"] for r in miss_sex))
    print(f"5. external_dynastic_availability.tsv: {len(dyn)} rows")
    print(f"6. flagship_cemetery_dossiers.tsv: {len(flag)} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
