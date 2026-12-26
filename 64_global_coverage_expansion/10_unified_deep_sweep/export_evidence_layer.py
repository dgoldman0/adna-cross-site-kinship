#!/usr/bin/env python3
"""Export Study 64 Wave 5 (64_global_coverage_expansion/10_unified_deep_sweep)
locally audited cross-panel reunion, cross-site bridges, within-site pedigree
merges/rescues, and confirmed cross-library bleed/duplicate holds as a
canonical-registry-v1 role=evidence layer (`outputs/evidence_layer.jsonl`,
map_id=grch37_1240k_std), alongside a complete 356-pair disposition table
(`outputs/final_disposition.tsv`).

All measured link coordinates come strictly from regional ancestry-matched
local-peer Stage-2 4-way pHMM tracts (`>= 12 cM`, `0/135`-null on both all-SNP
and transversion channels) in `outputs/local_sensitivity/local_sensitivity_tracts.tsv`,
requiring dual-pool survival whenever both a regional non-minus pool and a tight
local all-UDG pool were evaluated.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


# 17 extreme-drift / diachronic founder-pocket pairs excluded completely
DRIFT_POCKET_EXCLUDE: dict[tuple[str, str], str] = {
    ("I13886.AG", "JpKo13.SG"): "jomon_founder_drift_98pct_llr_drop",
    ("I13883.AG", "NAG019.AG.SG"): "jomon_founder_drift_98pct_llr_drop",
    ("I13884.AG", "JpKo13.SG"): "jomon_founder_drift_98pct_llr_drop",
    ("I13884.AG", "JpKo2.SG"): "jomon_founder_drift_98pct_llr_drop",
    ("JpHi01.SG", "TYJ001.AG.SG"): "jomon_founder_drift_local_collapse_0cm",
    ("OAK013.AG", "flo011.SG"): "cape_lsa_hg_pocket_drift_baseline",
    ("OAK010.AG", "flo011.SG"): "cape_lsa_hg_pocket_drift_baseline",
    ("GMGM1.SG", "L5209.AG.SG"): "tarim_emba_pocket_drift_baseline",
    ("MH6.SG", "WPAH4.SG"): "cape_york_australia_drift_local_collapse_0cm",
    ("MH8.SG", "WPAH4.SG"): "cape_york_australia_drift_local_collapse_0cm",
    ("MH6.SG", "MH8.SG"): "cape_york_australia_pocket_drift_baseline",
    ("KMT002.SG", "M0831.SG"): "kamchatka_paleosiberian_drift_local_collapse_0cm",
    ("KMT001.SG", "KMT003.SG"): "kamchatka_paleosiberian_drift_local_collapse_0cm",
    ("KMT002.SG", "KMT003.SG"): "kamchatka_paleosiberian_pocket_drift_nonoverlap_c14",
    ("M0831.SG", "M9984.SG"): "okhotsk_paleosiberian_pocket_drift_baseline",
    ("I1190.AG", "I3356.AG"): "boismana2_diachronic_657yr_pocket_drift",
    ("I1206.AG", "I14819.AG"): "boismana2_diachronic_953yr_pocket_drift",
}

# 7 dual-pool positive pairs withheld from measured links (retained as arm-only lead/recorded)
WITHHELD_ARM_ONLY: dict[tuple[str, str], tuple[str, str]] = {
    ("EBA1.SG", "NEO900.SG"): (
        "lead",
        "Study 64 Wave 5 withheld cross-site lead (Grigor'yevka-2 x Sjauke-1 173.2 km, 126.7 cM chr3 on Siberia/Steppe peers; withheld due to asymmetric 2/6-3/6 substitution balance and low-coverage UDG=minus reference bias)",
    ),
    ("I6829.AG", "NEO77.SG"): (
        "lead",
        "Study 64 Wave 5 withheld cross-site lead (Borovyanka-17 x Okunevo burials 85.4 km, 124.6 cM chr15 on Siberia/Steppe peers; withheld due to 271 yr contextual-vs-C14 gap, 61k SNP overlap, 4/6 substitution balance, and WSHG/Botai background)",
    ),
    ("I11048.AG.TW", "I20305.AG"): (
        "lead",
        "Study 64 Wave 5 Seima-Turbino cross-site lead (Rostovka x Tatarka-Hill 1,210.5 km, 24.4 cM non-minus / 40.9 cM Siberia-allUDG chr3, trios +62.0/+31.7 TV; withheld from measured links due to uniform r_all=0.928-0.931 across all four Tatarka-Hill relatives and 4/6 substitution balance; prime Stage-3 diploid BAM candidate)",
    ),
    ("KK1.SG", "NEO281.SG"): (
        "lead",
        "Study 64 Wave 5 Mesolithic CHG within-site lead (Kotias Klde, Georgia, 259.0 cM on pre-4500 BCE Caucasus/ME peers, identical 8723+-35 vs 8728+-27 BP C14 and mtDNA H13c; withheld due to n=1 external CHG peer identifiability limit)",
    ),
    ("NE30.AG", "NE4.AG"): (
        "lead",
        "Study 64 Wave 5 Early Holocene Amur within-site lead (Zhaodong, Heilongjiang, 618.7 cM on Far East/NE China peers; withheld due to 520 BP / 300 yr non-overlapping Songhua River C14 gap and Early Holocene Amur drift)",
    ),
    ("I10998.AG", "I20305.AG"): (
        "recorded",
        "Study 64 Wave 5 Tatarka-Hill pair (AADR 2.5d, 40.1 cM non-minus -> 0.0 cM on local_baikal_fareast_alludg; already linked in pedigree via I20549.AG, retained as arm-only recorded)",
    ),
    ("I20547.AG", "I20549.AG"): (
        "lead",
        "Study 64 Wave 5 Tatarka-Hill lead (70.6 cM non-minus -> 0.0 cM on local_baikal_fareast_alludg, trio +23.4 TV; retained as arm-only lead)",
    ),
}

# 4 confirmed flat genome-wide cross-library bleed / duplicate holds (T0_identity_audit)
HOLD_SPECS: list[tuple[str, str, str]] = [
    (
        "BSB004.AG",
        "KLK002.AG",
        "Study 64 Wave 5 unannotated cross-panel cross-library bleed hold (iron_age_kazakhstan Bisoba 500-200 BCE 0.053x x central_asia_bmac_steppe Kayalyk-Mausoleum 700-1100 CE 1.04x, both Gnecchi-RusconeKrauseSciAdv2021 ENA:PRJEB42930, 1,791 km & ~1,000 yr apart; flat 22-chr p0=0.1020 [0.65x baseline], genome sub=0.6953, 0.0 cM 4-way IBD, GK=onlyAB_1 22/22 TV LOCO)",
    ),
    (
        "BQ4623.AG",
        "BQ4625.AG",
        "Study 64 Wave 5 within-site cross-library bleed hold (BeiQian, LiuFuNatComm2025, 1.13x vs 0.047x PROVISIONAL_PASS 24x coverage ratio; flat 22-chr p0=0.0926 [0.60x baseline], genome sub=0.6875, 0.0 cM 4-way IBD, GK=onlyAB_1 22/22 TV LOCO; upgrades Study 64 surface lead)",
    ),
    (
        "M21.TW",
        "M24_Wd.TW",
        "Study 64 Wave 5 within-site cross-library bleed hold (Wadian, FangWangCellRep2025, 0.044x vs 0.088x; flat 22-chr p0=0.0909 [0.59x baseline], genome sub=0.6659, 0.0 cM 4-way IBD, GK=onlyAB_1 22/22 TV LOCO)",
    ),
    (
        "NAG012.AG.SG",
        "NAG038.AG.SG",
        "Study 64 Wave 5 within-site opposite-sex bleed/wrong-BAM hold (Nagabaka, RobbeetsNingNature2021, M x F, both AADR-flagged 'possible wrong bam'; flat genome sub=0.6605, 0.0 cM 4-way IBD, GK=onlyAB_1 22/22 TV LOCO; upgrades Study 64 surface lead)",
    ),
]


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def choose_canonical_pool(pk: tuple[str, str], gr: dict, nm_rows: list[dict], au_rows: list[dict]) -> dict:
    """Pick the tightest ancestry-matched qualifying regional pool for tract coordinates.
    Prefer the tighter local all-UDG pool when the non-minus pool borrowed distant panels
    (Sub-Saharan Africa vs Swahili Coast, Shandong BeiQian vs Tibet/SE Asia, Baikal/Far East
    vs Steppe, South Caucasus ss.minus vs Middle East/Lake Sevan); otherwise use primary non-minus.
    """
    a, b = pk
    pa, pb = gr["panels_a"], gr["panels_b"]
    sa = gr["site_a"]
    if au_rows:
        au = au_rows[0]
        if "sub_saharan_africa" in (pa, pb):
            return au
        if "east_asia_plains_ne_jp_kr" in (pa, pb) and sa == "BeiQian":
            return au
        if au["local_pool"] == "local_baikal_fareast_alludg" and any(
            k in sa for k in ("Shamanka", "Glazkovo", "Ust'-Ida", "Ust'-Belaya", "Zhigalovo", "Makrushyno", "Kamenka-2", "Devil's-Gate")
        ):
            return au
        if au["local_pool"] == "local_caucasus_alludg" and (a.endswith("_ss") or b.endswith("_ss")):
            return au
        if au["local_pool"] == "local_tibet_sw_alludg" and sa in ("Qulongsazha", "Zongri", "Gebusailu", "Kyang", "Mebrak Tomb", "Xingyi", "Jinlianshan", "Jiangxifen"):
            # Compare total_4way_12cm: take the more conservative (smaller) qualifying pool
            if nm_rows and float(au["total_4way_12cm"]) <= float(nm_rows[0]["total_4way_12cm"]):
                return au
    return nm_rows[0] if nm_rows else au_rows[0]


def ref_prefix_for(gr: dict) -> str:
    tier = gr["tier"]
    tvg = gr["any_tv_guard"] == "1"
    if tier == "T1_xpanel_seams":
        return "study64/xpanel_reunion"
    if tier in ("T2_s64_parked_xsite", "T3_s64_new_global_xsite"):
        return "study64/cross_site_udg_minus" if tvg else "study64/cross_site"
    if tier == "T4_s64_wsite_merges":
        return "study64/within_site_merge_udg_minus" if tvg else "study64/within_site_merge"
    return "study64/within_site_rescue_udg_minus" if tvg else "study64/within_site_rescue"


def build_arm_source(pk: tuple[str, str], gr: dict, chosen: dict, nm: dict | None, au: dict | None, trio_notes: dict[tuple[str, str], list[str]]) -> str:
    tier = gr["tier"]
    a, b = pk
    sa, sb = gr["site_a"], gr["site_b"]
    km = float(gr["km"]) if gr["km"] not in ("", "NA") else 0.0
    gap = gr["gap_yr"]
    cm = float(chosen["total_4way_12cm"])
    nt = chosen["n_tracts_4way"]
    pool = chosen["local_pool"]
    b6 = chosen["common_4way_sub_both6"]
    loco = chosen["loco_tv"]
    aadr = gr["aadr_rel"]

    if tier == "T1_xpanel_seams":
        kind_desc = f"cross-panel same-site reunion ({gr['panels_a']} x {gr['panels_b']}, {sa})"
    elif tier in ("T2_s64_parked_xsite", "T3_s64_new_global_xsite"):
        kind_desc = f"cross-site bridge ({sa} x {sb}, {km:.1f} km)"
    elif tier == "T4_s64_wsite_merges":
        kind_desc = f"within-site component merge ({sa})"
    else:
        kind_desc = f"within-site rescue ({sa})"

    notes = [f"{cm:.1f} cM 4-way across {nt} zero-null tract(s) on {pool} peers", f"{b6}/6 sub", f"{loco} TV LOCO"]
    if nm and au and nm["local_pool"] != au["local_pool"]:
        other = nm if chosen is au else au
        notes.append(f"dual-pool replicated ({float(other['total_4way_12cm']):.1f} cM on {other['local_pool']})")
    if aadr:
        notes.append(f"AADR/Poseidon {aadr}")
    if pk in trio_notes:
        notes.append("trio " + "; ".join(trio_notes[pk][:2]))

    # Domain-specific date/publication provenance annotations
    if sa == "Qulongsazha":
        notes.append("AADR contextual phase split 450-200 BCE vs 250-450 CE across 1st/2nd-deg kin")
    elif sa == "Xingyi":
        if any(x.startswith(("XingyiM19", "XingyiM2.", "XingyiM3.", "XingyiM5.")) for x in pk):
            notes.append("contemporary 1900-1450 calBCE (AADR v66.p1 BCE/BP conversion typo)")
        else:
            notes.append("WangFuScience2025 published Xingyi M11/M12/M14 pedigree (Yuxi lakeside FRE offset)")
    elif pk == ("I7336.AG", "NEO229.SG"):
        notes.append("same site Ust'-Belaya Irkutsk Oblast (AADR NEO229 Chukotka coordinate mixup)")
    elif pk == ("DA340.SG", "DA341.SG"):
        notes.append("Lake Baikal freshwater reservoir C14 offset")
    elif pk == ("I3260.AG", "I6900.AG"):
        notes.append("AADR 1.0d parent-offspring across 116 yr C14 tail")
    elif pk == ("THL002.SG", "YPN030.SG") or pk == ("THL002.SG", "YPN001.SG") or pk == ("THL002.SG", "YPN021.SG"):
        notes.append("CarlhoffKrauseNatComm2023 Mae Hong Son Log Coffin inter-valley network")
    elif pk == ("RISE516.SG", "RISE662.AG"):
        notes.append("shared mtDNA H6a1b")
    elif pk == ("STB001.AG", "mak026.SG"):
        notes.append("shared mtDNA C4")
    if gr["any_tv_guard"] == "1":
        notes.append("UDG=minus/tv-guarded")

    return f"Study 64 Wave 5 {kind_desc} ({'; '.join(notes)})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks/current")
    ap.add_argument("--out", type=Path, default=OUT / "evidence_layer.jsonl")
    ap.add_argument("--disposition-out", type=Path, default=OUT / "final_disposition.tsv")
    args = ap.parse_args()

    # Load registry state
    people: dict[str, dict] = {}
    existing_links: set[tuple[str, str]] = set()
    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            people[r["id"]] = r
        elif r.get("kind") == "link":
            existing_links.add(tuple(sorted((r["a"], r["b"]))))

    mem = {r["id"]: r for r in read_tsv(args.registry / "membership.tsv")}
    existing_arms: dict[tuple[str, str], dict] = {}
    existing_holds: set[tuple[str, str]] = set()
    for line in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "arm":
            pk = tuple(sorted((r["a"], r["b"])))
            existing_arms[pk] = r
            if r["evidence"] == "hold":
                existing_holds.add(pk)

    # Load Stage-2 global, local sensitivity, and trios
    g_rows = read_tsv(OUT / "stage2/stage2_global_summary.tsv")
    g_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in g_rows}

    l_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in read_tsv(OUT / "local_sensitivity/local_sensitivity_summary.tsv"):
        l_by_pair[tuple(sorted((r["a"], r["b"])))].append(r)

    tracts_by_key: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for r in read_tsv(OUT / "local_sensitivity/local_sensitivity_tracts.tsv"):
        if r.get("source") != "4way_phmm":
            continue
        if float(r["length_cm"]) < 12.0:
            continue
        if int(r["null_le_pair_all"]) != 0 or int(r["null_le_pair_tv"]) != 0:
            continue
        a, b = sorted((r["a"], r["b"]))
        tracts_by_key[(r["local_pool"], a, b)].append(r)
    for k in tracts_by_key:
        tracts_by_key[k].sort(key=lambda x: (int(x["chrom"]), int(x["start_bp"])))

    # Map TV trio gains to constituent pairs
    trio_notes: dict[tuple[str, str], list[str]] = defaultdict(list)
    for tr in read_tsv(OUT / "trios/trios_summary.tsv"):
        if tr["markers"] != "tv":
            continue
        m = tr["members"].split(",")
        gain = float(tr["gain_over_single_pair"])
        if gain < 4.0:
            continue
        cstr = f"centers {tr['centres_within_2ll']}" if tr["centres_within_2ll"] != "none" else tr["top_templates"].split(",")[0]
        tag = f"{tr['label']} ({cstr}, {gain:+.1f} TV)"
        for i in range(3):
            for j in range(i + 1, 3):
                trio_notes[tuple(sorted((m[i], m[j])))].append(tag)

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 64 Wave 5 41-panel global coverage expansion cross-panel reunion, cross-site bridges, pedigree merges, rescues, and bleed holds",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    seen_spans: set[tuple] = set()
    arm_map: dict[tuple[str, str], tuple[str, str, int]] = {}
    disposition_rows: list[dict] = []

    # Process all 356 Stage-2 targets into disposition ledger + evidence layer
    promoted_by_tier: Counter = Counter()
    disp_counts: Counter = Counter()

    hold_lookup = {tuple(sorted((a, b))): src for a, b, src in HOLD_SPECS}

    for gr in g_rows:
        a, b = sorted((gr["a"], gr["b"]))
        pk = (a, b)
        tier = gr["tier"]
        lrs = l_by_pair.get(pk, [])
        nm = [r for r in lrs if r["pool_mode"] == "non_minus"]
        au = [r for r in lrs if r["pool_mode"] == "all_udg"]

        if pk in hold_lookup:
            assert pk not in existing_links, f"Hold crosses existing link: {pk}"
            assert pk not in existing_holds, f"Already held: {pk}"
            for who in pk:
                assert who in people and not people[who]["reserved"], f"Invalid hold endpoint {who}"
                touched_people.add(who)
            arm_map[pk] = ("hold", hold_lookup[pk], int(gr["ov_all"]))
            disp = "hold_emitted"
            chosen_pool, local_cm, local_tracts, reason = "", "0", "0", "confirmed_flat_bleed_or_duplicate"
        elif pk in DRIFT_POCKET_EXCLUDE:
            disp = "excluded_founder_drift"
            best = au[0] if au else (nm[0] if nm else None)
            chosen_pool = best["local_pool"] if best else ""
            local_cm = best["total_4way_12cm"] if best else "0"
            local_tracts = best["n_tracts_4way"] if best else "0"
            reason = DRIFT_POCKET_EXCLUDE[pk]
        elif pk in WITHHELD_ARM_ONLY:
            ev, src = WITHHELD_ARM_ONLY[pk]
            best = au[0] if au else nm[0]
            # Keep existing arm untouched if already identical evidence class; emit lead if new
            if pk not in existing_arms:
                for who in pk:
                    assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
                    touched_people.add(who)
                arm_map[pk] = (ev, src, int(best["ov_all"]))
            disp = f"withheld_arm_only_{ev}"
            chosen_pool = best["local_pool"]
            local_cm = best["total_4way_12cm"]
            local_tracts = best["n_tracts_4way"]
            reason = src
        else:
            ok_nm = any(
                float(r["total_4way_12cm"] or 0) >= 12.0
                and int(r["zero_null_tracts_all"] or 0) > 0
                and int(r["zero_null_tracts_tv"] or 0) > 0
                for r in nm
            )
            ok_au = (not au) or any(
                float(r["total_4way_12cm"] or 0) >= 12.0
                and int(r["zero_null_tracts_all"] or 0) > 0
                and int(r["zero_null_tracts_tv"] or 0) > 0
                for r in au
            )
            if lrs and ok_nm and ok_au:
                chosen = choose_canonical_pool(pk, gr, nm, au)
                ts = tracts_by_key.get((chosen["local_pool"], a, b), [])
                assert ts, f"No >=12 cM 0/135-null tracts for {pk} in {chosen['local_pool']}"
                assert pk not in existing_holds and pk not in hold_lookup, f"Held pair {pk}"
                assert pk not in existing_links, f"Already linked in merged.jsonl: {pk}"
                for who in pk:
                    assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
                    cur_map = mem[who].get("map_id", "")
                    assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
                    touched_people.add(who)
                prefix = ref_prefix_for(gr)
                for idx, tr in enumerate(ts, 1):
                    chrom = int(tr["chrom"])
                    sbp, ebp = int(tr["start_bp"]), int(tr["end_bp"])
                    scm, ecm = norm_cm(tr["start_cm"]), norm_cm(tr["end_cm"])
                    assert 0 < sbp < ebp and float(scm) < float(ecm), f"Bad span {pk}: {tr}"
                    key = (a, b, chrom, sbp, ebp, scm, ecm)
                    if key in seen_spans:
                        continue
                    seen_spans.add(key)
                    link_rows.append(dict(
                        kind="link", a=a, b=b,
                        span=[chrom, sbp, ebp, scm, ecm],
                        ref=f"{prefix}/{a}_{b}_c{chrom}_t{idx}",
                    ))
                arm_src = build_arm_source(pk, gr, chosen, nm[0] if nm else None, au[0] if au else None, trio_notes)
                arm_map[pk] = ("screen_segment", arm_src, int(chosen["ov_all"]))
                promoted_by_tier[tier] += 1
                disp = "promoted_measured_link"
                chosen_pool = chosen["local_pool"]
                local_cm = chosen["total_4way_12cm"]
                local_tracts = str(len(ts))
                reason = f"dual_pool_0null_12cm_{chosen_pool}"
            elif float(gr["total_4way_cm"] or 0) > 0:
                disp = "excluded_local_peer_collapse"
                best = au[0] if au else (nm[0] if nm else None)
                chosen_pool = best["local_pool"] if best else ""
                local_cm = best["total_4way_12cm"] if best else "0"
                local_tracts = best["n_tracts_4way"] if best else "0"
                reason = "collapsed_under_regional_or_local_alludg_peers"
            else:
                disp = "null_global_0cm"
                chosen_pool, local_cm, local_tracts = "", "0", "0"
                reason = "0cm_global_stage2_4way"

        disp_counts[disp] += 1
        disposition_rows.append(dict(
            tier=tier, a=a, b=b,
            panels_a=gr["panels_a"], panels_b=gr["panels_b"],
            site_a=gr["site_a"], site_b=gr["site_b"],
            km=gr["km"], gap_yr=gr["gap_yr"], any_tv_guard=gr["any_tv_guard"],
            global_4way_cm=gr["total_4way_cm"],
            disposition=disp,
            canonical_local_pool=chosen_pool,
            local_4way_12cm=local_cm,
            local_zero_null_tracts=local_tracts,
            existing_arm=existing_arms[pk]["evidence"] if pk in existing_arms else "",
            reason=reason,
        ))

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows = []
    for (a, b), (ev, src, mk) in sorted(arm_map.items()):
        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence=ev, copy="unknown",
            markers=mk, parent="unknown", detection=None, source=src,
        ))

    records = [header, *check_rows, *link_rows, *arm_rows]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")
    write_tsv(args.disposition_out, disposition_rows)

    n_pairs = len({(r["a"], r["b"]) for r in link_rows})
    n_holds = sum(1 for r in arm_rows if r["evidence"] == "hold")
    n_ss = sum(1 for r in arm_rows if r["evidence"] == "screen_segment")
    n_upgrades = sum(1 for (a, b), (ev, _, _) in arm_map.items() if (a, b) in existing_arms)
    print(f"Wrote {args.out}:")
    print(f"  person_check: {len(check_rows)}")
    print(f"  measured links: {len(link_rows)} tracts across {n_pairs} pairs ({dict(promoted_by_tier)})")
    print(f"  arms: {len(arm_rows)} total ({n_ss} screen_segment, {n_holds} hold; {n_upgrades} upgrade existing surface-pass lead/recorded arms)")
    print(f"Dispositions across {len(disposition_rows)} Stage-2 targets: {dict(disp_counts)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
