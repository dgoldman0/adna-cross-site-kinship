#!/usr/bin/env python3
"""Export Study 66 Track B Stage-2 locally audited within-site rescues, pedigree merges,
and Chograyskiy Yamnaya cross-panel bridges as a canonical-registry-v1 role=evidence layer
(`outputs/track_b_stage2/evidence_layer.jsonl`, map_id=grch37_1240k_std), alongside a
complete 59-pair disposition table (`outputs/track_b_stage2/final_disposition.tsv`).

All measured link coordinates come strictly from regional ancestry-matched local-peer
Stage-2 4-way pHMM tracts (`>= 12 cM`, `0/135`-null on both all-SNP and transversion
channels) in `outputs/track_b_stage2/local_sensitivity_tracts.tsv`, requiring dual-pool
survival whenever both a regional non-minus pool and a tight all-UDG pool were evaluated.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
S2_OUT = HERE / "outputs" / "track_b_stage2"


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


def choose_canonical_pool(pk: tuple[str, str], nm_rows: list[dict], au_rows: list[dict]) -> dict:
    """Select the tightest conservative qualifying local pool for tract coordinates.
    - For Chograyskiy Yamnaya bridges (`I32872.TW`), prefer `local_pontic_yamnaya_tight`
      (30/30 Pontic-Volga Steppe BA peers, more conservative chr2 span on `I6703.SG`).
    - For Nordic/Faroe (`VK237.SG x VK244.SG`), prefer `local_nordic_nw_eur_nm`
      (non-minus NW/Iron Age Europe peers, more conservative 114.61 cM vs 166.94 cM).
    - For Balkans/Hallstatt (`Dolge njive`), use `local_balkans_hallstatt_nm`.
    """
    if "I32872.TW" in pk and au_rows:
        return au_rows[0]
    return nm_rows[0] if nm_rows else au_rows[0]


def ref_prefix_for(tg: str) -> str:
    if tg == "T1_lmeu_parked_wsite":
        return "study66_track_b/within_site_merge_udg_minus"
    if tg == "T2_bkia_parked_wsite":
        return "study66_track_b/within_site_rescue"
    if tg == "T5_chograyskiy_yamnaya_date_audit":
        return "study66_track_b/cross_panel_yamnaya_bridge"
    return "study66_track_b/validated_link"


def build_arm_source(
    pk: tuple[str, str],
    gr: dict,
    chosen: dict,
    nm: dict | None,
    au: dict | None,
    tracts_n: int,
    tracts_cm: float,
    trio_notes: dict[tuple[str, str], list[str]],
    people_meta: dict[str, dict],
) -> str:
    tg = gr["target_group"]
    a, b = pk
    sa = people_meta.get(a, {}).get("site", "")
    sb = people_meta.get(b, {}).get("site", "")
    pool = chosen["local_pool"]
    b6 = chosen["common_4way_sub_both6"]
    loco = chosen["loco_tv"]

    if tg == "T1_lmeu_parked_wsite":
        kind_desc = f"within-site pedigree merge ({sa}, Faroe Islands Sandoy Church 2, shared Y=R-Z283)"
    elif tg == "T2_bkia_parked_wsite":
        kind_desc = f"compressed-site Hallstatt tumulus rescue ({sa}, Slovenia)"
    elif tg == "T5_chograyskiy_yamnaya_date_audit":
        kind_desc = f"cross-panel Yamnaya/Catacomb bridge ({sa} x {sb}; AADR v66.p1 I32872.TW Genetic:IBD-to-modern 500-2000 CE misattribution audit)"
    else:
        kind_desc = f"Stage-2 link ({sa} x {sb})"

    notes = [
        f"{tracts_cm:.2f} cM 4-way across {tracts_n} zero-null tract(s) on {pool} peers",
        f"{b6}/6 sub",
        f"GK {chosen['gk_best_tv']} ({chosen['gk_llr_tv']} TV)",
        f"{loco} TV LOCO",
    ]
    if nm and au and nm["local_pool"] != au["local_pool"]:
        other = nm if chosen is au else au
        notes.append(f"dual-pool replicated ({float(other['total_4way_12cm']):.2f} cM on {other['local_pool']})")
    if pk in trio_notes:
        notes.append("trio " + "; ".join(trio_notes[pk][:2]))

    if pk == ("VK237.SG", "VK244.SG"):
        notes.append("merges VK237-VK239 and VK241-VK244 Sandoy families; UDG=minus/tv-guarded")
    elif "I32872.TW" in pk:
        notes.append("I32872.TW Chograyskiy 5 kurgan 5 burial 1 carries Yamnaya Y=R-M12149 and mt=I1b; Lazaridis 2025 EBA Yamnaya context ~2800 BCE")

    return f"Study 66 Track B {kind_desc} ({'; '.join(notes)})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks/current")
    ap.add_argument("--panel-jsonl", type=Path, action="append", required=True, help="New Track B panel.jsonl files")
    ap.add_argument("--evidence-jsonl", type=Path, action="append", required=True, help="New Track B evidence.jsonl files")
    ap.add_argument("--out", type=Path, default=S2_OUT / "evidence_layer.jsonl")
    ap.add_argument("--disposition-out", type=Path, default=S2_OUT / "final_disposition.tsv")
    args = ap.parse_args()

    # Load existing 41-panel registry + both new Track B panels
    people: dict[str, dict] = {}
    existing_links: set[tuple[str, str]] = set()
    panel_of: dict[str, str] = {}

    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            people[r["id"]] = r
        elif r.get("kind") == "link":
            existing_links.add(tuple(sorted((r["a"], r["b"]))))

    mem = {r["id"]: r for r in read_tsv(args.registry / "membership.tsv")}
    for pid, mr in mem.items():
        panel_of[pid] = (mr.get("roots") or mr.get("networks") or "").split(",")[0]

    for ppath in args.panel_jsonl:
        pname = ppath.parent.parent.name
        if pname == "track_b_late_medieval_europe":
            pname = "late_medieval_early_modern_europe"
        elif pname == "track_b_balkans_adriatic_ia":
            pname = "balkans_adriatic_ia"
        for line in ppath.open(encoding="utf-8"):
            r = json.loads(line)
            if r.get("kind") == "person":
                assert r["id"] not in people, f"Duplicate person across registry and Track B: {r['id']}"
                people[r["id"]] = r
                panel_of[r["id"]] = pname
            elif r.get("kind") == "link":
                existing_links.add(tuple(sorted((r["a"], r["b"]))))

    existing_arms: dict[tuple[str, str], dict] = {}
    existing_holds: set[tuple[str, str]] = set()
    for line in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "arm":
            pk = tuple(sorted((r["a"], r["b"])))
            existing_arms[pk] = r
            if r["evidence"] == "hold":
                existing_holds.add(pk)
    for epath in args.evidence_jsonl:
        for line in epath.open(encoding="utf-8"):
            r = json.loads(line)
            if r.get("kind") == "arm":
                pk = tuple(sorted((r["a"], r["b"])))
                existing_arms[pk] = r
                if r["evidence"] == "hold":
                    existing_holds.add(pk)

    # Load global Stage-2, local sensitivity, and trio outputs
    g_rows = read_tsv(S2_OUT / "stage2_global_summary.tsv")
    l_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in read_tsv(S2_OUT / "local_sensitivity_summary.tsv"):
        l_by_pair[tuple(sorted((r["a"], r["b"])))].append(r)

    tracts_by_key: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for r in read_tsv(S2_OUT / "local_sensitivity_tracts.tsv"):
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

    trio_notes: dict[tuple[str, str], list[str]] = defaultdict(list)
    for tr in read_tsv(S2_OUT / "local_sensitivity_trios.tsv"):
        if tr["markers"] != "tv":
            continue
        gain = float(tr["gain_over_single_pair"])
        if gain < 4.0:
            continue
        m = tr["members"].split(",")
        cstr = f"centre {tr['centres_within_2ll']}" if tr["centres_within_2ll"] != "none" else tr["top_templates"].split(",")[0]
        tag = f"{tr['label']} ({cstr}, {gain:+.1f} TV)"
        for i in range(3):
            for j in range(i + 1, 3):
                trio_notes[tuple(sorted((m[i], m[j])))].append(tag)

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 66 Track B 43-panel Stage-2 local-peer rescues, Faroe Islands Sandoy pedigree merge, and Chograyskiy Yamnaya cross-panel bridges",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    seen_spans: set[tuple] = set()
    arm_map: dict[tuple[str, str], tuple[str, str, int]] = {}
    disposition_rows: list[dict] = []
    disp_counts: Counter = Counter()
    promoted_by_group: Counter = Counter()

    for gr in g_rows:
        a, b = sorted((gr["a"], gr["b"]))
        pk = (a, b)
        tg = gr["target_group"]
        lrs = l_by_pair.get(pk, [])
        nm = [r for r in lrs if r["pool_mode"] == "non_minus"]
        au = [r for r in lrs if r["pool_mode"] == "all_udg"]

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

        if pk in existing_links:
            # Track B2 Winstrup control already linked in late_medieval_early_modern_europe surface panel
            chosen = choose_canonical_pool(pk, nm, au)
            ts = tracts_by_key.get((chosen["local_pool"], a, b), [])
            disp = "control_already_surface_linked"
            chosen_pool = chosen["local_pool"]
            local_cm = f"{sum(float(t['length_cm']) for t in ts):.2f}"
            local_tracts = str(len(ts))
            reason = f"track_b2_positive_control_corroborated_{chosen_pool}"
        elif lrs and ok_nm and ok_au:
            chosen = choose_canonical_pool(pk, nm, au)
            ts = tracts_by_key.get((chosen["local_pool"], a, b), [])
            assert ts, f"No >=12 cM 0/135-null both-channel tracts for {pk} in {chosen['local_pool']}"
            assert pk not in existing_holds, f"Held pair {pk}"
            for who in pk:
                assert who in people and not people[who].get("reserved", False), f"Invalid endpoint {who}"
                cur_map = mem.get(who, {}).get("map_id", "")
                assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
                touched_people.add(who)
            prefix = ref_prefix_for(tg)
            emitted_cm = 0.0
            for idx, tr in enumerate(ts, 1):
                chrom = int(tr["chrom"])
                sbp, ebp = int(tr["start_bp"]), int(tr["end_bp"])
                scm, ecm = norm_cm(tr["start_cm"]), norm_cm(tr["end_cm"])
                assert 0 < sbp < ebp and float(scm) < float(ecm), f"Bad span {pk}: {tr}"
                key = (a, b, chrom, sbp, ebp, scm, ecm)
                if key in seen_spans:
                    continue
                seen_spans.add(key)
                emitted_cm += float(ecm) - float(scm)
                link_rows.append(dict(
                    kind="link", a=a, b=b,
                    span=[chrom, sbp, ebp, scm, ecm],
                    ref=f"{prefix}/{a}_{b}_c{chrom}_t{idx}",
                ))
            arm_src = build_arm_source(
                pk, gr, chosen,
                nm[0] if nm else None, au[0] if au else None,
                len(ts), emitted_cm, trio_notes, people,
            )
            arm_map[pk] = ("screen_segment", arm_src, int(chosen["ov_all"]))
            promoted_by_group[tg] += 1
            disp = "promoted_measured_link"
            chosen_pool = chosen["local_pool"]
            local_cm = f"{emitted_cm:.2f}"
            local_tracts = str(len(ts))
            reason = f"dual_pool_0null_12cm_{chosen_pool}"
        elif float(gr["total_4way_cm"] or 0) > 0:
            disp = "excluded_local_peer_collapse"
            best = au[0] if au else (nm[0] if nm else None)
            chosen_pool = best["local_pool"] if best else ""
            local_cm = best["total_4way_12cm"] if best else "0"
            local_tracts = best["n_tracts_4way"] if best else "0"
            reason = "collapsed_under_regional_or_local_peers"
        else:
            disp = "null_global_0cm"
            chosen_pool, local_cm, local_tracts = "", "0", "0"
            reason = "0cm_global_stage2_4way"

        disp_counts[disp] += 1
        disposition_rows.append(dict(
            target_group=tg,
            a=a, b=b,
            panel_a=panel_of.get(a, ""),
            panel_b=panel_of.get(b, ""),
            site_a=people.get(a, {}).get("site", ""),
            site_b=people.get(b, {}).get("site", ""),
            global_4way_cm=gr["total_4way_cm"],
            disposition=disp,
            canonical_local_pool=chosen_pool,
            local_4way_12cm_both0null=local_cm,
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
    n_upgrades = sum(1 for pk in arm_map if pk in existing_arms)
    print(f"Wrote {args.out}:")
    print(f"  person_check: {len(check_rows)}")
    print(f"  measured links: {len(link_rows)} zero-null tracts across {n_pairs} pairs ({dict(promoted_by_group)})")
    print(f"  arms: {len(arm_rows)} screen_segment ({n_upgrades} upgrade existing Track B surface recorded/lead arms)")
    print(f"Dispositions across {len(disposition_rows)} Stage-2 targets: {dict(disp_counts)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
