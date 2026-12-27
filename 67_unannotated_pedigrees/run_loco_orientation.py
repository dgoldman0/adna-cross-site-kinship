#!/usr/bin/env python3
"""Study 67 Phase 4A — Parallel 22-Chromosome LOCO Pedigree Comparisons (`genetic_kinship 0.2.3`).

Evaluates explicit unconfounded 3-person pedigrees (including `c_unrelated`, `parent_3rd_deg`,
and `all_three_full_sibs` guards) across:
  1. Every verified parent-child pair (global41 strong + trackb43 strong + Phase 3 ROH-masked flips)
     that shares a connected component with at least one genotyped 3rd relative (up to 3 closest
     relatives per pair).
  2. Every `unstable_prediction` dense-family hold and `check_identity` pair (e.g. KFJ, Catoctin,
     Shum Laka, Mtwapa, Gross Fredenwalde, Tochak McGrath) with at least one 3rd relative.

Uses the unified 43-panel (13,948-profile) bundle + prescreen embedding so all 43 panels
(including Track B Dolge njive and Sandoy Church 2) run on one consistent peer-selection manifold.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import time

import numpy as np

TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def unconfounded_pc_pedigrees(a: str, b: str, c: str) -> list:
    from genetic_kinship.experimental import Pedigree

    return [
        # 1st-degree core
        Pedigree(f"coparents_of_{b}", ((a, b), (c, b))),
        Pedigree(f"coparents_of_{a}", ((b, a), (c, a))),
        Pedigree(f"parent_sibs_{a}", ((a, b), (a, c), ("X", b), ("X", c))),
        Pedigree(f"parent_sibs_{b}", ((b, a), (b, c), ("X", a), ("X", c))),
        Pedigree(f"half_sibs_of_{a}", ((a, b), (a, c))),
        Pedigree(f"half_sibs_of_{b}", ((b, a), (b, c))),
        Pedigree(f"avuncular_{a}_parent", (("X", a), ("Y", a), ("X", c), ("Y", c), (a, b))),
        Pedigree(f"avuncular_{b}_parent", (("X", b), ("Y", b), ("X", c), ("Y", c), (b, a))),
        Pedigree(f"grand_mid_{a}", ((b, a), (a, c))),
        Pedigree(f"grand_mid_{b}", ((a, b), (b, c))),
        # Separate-side 2nd and 3rd degree to child's OTHER parent
        Pedigree(f"sep_2_{b}_child", ((a, b), ("U1", b), (c, "U1"))),
        Pedigree(f"sep_2_{a}_child", ((b, a), ("U1", a), (c, "U1"))),
        Pedigree(f"sep_3_{b}_child", ((a, b), ("U1", b), ("U2", "U1"), (c, "U2"))),
        Pedigree(f"sep_3_{a}_child", ((b, a), ("U1", a), ("U2", "U1"), (c, "U2"))),
        # 2nd-degree on parent side
        Pedigree(f"branch_1_2_{a}_parent", ((a, b), (a, "U1"), ("U1", c))),
        Pedigree(f"branch_1_2_{b}_parent", ((b, a), (b, "U1"), ("U1", c))),
        Pedigree(f"grand_1_2_{a}_mid", ((b, a), (a, "U1"), ("U1", c))),
        Pedigree(f"grand_1_2_{b}_mid", ((a, b), (b, "U1"), ("U1", c))),
        Pedigree(f"grand_2_1_{a}_mid", ((c, "U1"), ("U1", a), (a, b))),
        Pedigree(f"grand_2_1_{b}_mid", ((c, "U1"), ("U1", b), (b, a))),
        # 3rd-degree on parent side (guard against spurious sep_3)
        Pedigree(f"parent_3rd_{a}_parent", ((a, b), ("G1", a), ("G1", "U1"), ("U1", "U2"), ("U2", c))),
        Pedigree(f"parent_3rd_{b}_parent", ((b, a), ("G1", b), ("G1", "U1"), ("U1", "U2"), ("U2", c))),
        # Full-sibling & unrelated guards
        Pedigree("all_three_full_sibs", (("X", a), ("Y", a), ("X", b), ("Y", b), ("X", c), ("Y", c))),
        Pedigree("c_unrelated", ((a, b),)),
    ]


def hold_resolution_pedigrees(a: str, b: str, c: str) -> list:
    """Explicit PC vs Full-Sib vs 2nd-Degree models for unstable_prediction / check_identity holds."""
    from genetic_kinship.experimental import Pedigree

    return [
        # (a, b) are parent-child
        Pedigree(f"coparents_of_{b}", ((a, b), (c, b))),
        Pedigree(f"coparents_of_{a}", ((b, a), (c, a))),
        Pedigree(f"parent_sibs_{a}", ((a, b), (a, c), ("X", b), ("X", c))),
        Pedigree(f"parent_sibs_{b}", ((b, a), (b, c), ("X", a), ("X", c))),
        Pedigree(f"half_sibs_of_{a}", ((a, b), (a, c))),
        Pedigree(f"half_sibs_of_{b}", ((b, a), (b, c))),
        Pedigree(f"avuncular_{a}_parent", (("X", a), ("Y", a), ("X", c), ("Y", c), (a, b))),
        Pedigree(f"avuncular_{b}_parent", (("X", b), ("Y", b), ("X", c), ("Y", c), (b, a))),
        Pedigree(f"grand_mid_{a}", ((b, a), (a, c))),
        Pedigree(f"grand_mid_{b}", ((a, b), (b, c))),
        Pedigree("pc_c_unrelated", ((a, b),)),
        # (a, b) are full siblings
        Pedigree("ab_fullsib_c_parent", ((c, a), (c, b), ("X", a), ("X", b))),
        Pedigree("ab_fullsib_c_child_of_a", (("X", a), ("Y", a), ("X", b), ("Y", b), (a, c))),
        Pedigree("ab_fullsib_c_child_of_b", (("X", a), ("Y", a), ("X", b), ("Y", b), (b, c))),
        Pedigree("all_three_full_sibs", (("X", a), ("Y", a), ("X", b), ("Y", b), ("X", c), ("Y", c))),
        Pedigree("ab_fullsib_c_unrelated", (("X", a), ("Y", a), ("X", b), ("Y", b))),
        # (a, b) are 2nd-degree (half-sibs / avuncular / grandparent)
        Pedigree("ab_grand_via_c", ((a, c), (c, b))),
        Pedigree("ab_halfsib_via_c", ((c, a), (c, b))),
        Pedigree("ab_avunc_a_uncle_via_c", (("X", a), ("Y", a), ("X", c), ("Y", c), (c, b))),
        Pedigree("ab_avunc_b_uncle_via_c", (("X", b), ("Y", b), ("X", c), ("Y", c), (c, a))),
        Pedigree("ab_2nd_c_unrelated", (("U", a), ("U", b))),
    ]


def infer_direction(a: str, b: str, status: str, pref: str) -> tuple[str, str]:
    if status != "stable_preference" or not pref:
        return ("", "")
    if pref.startswith("coparents_of_"):
        ch = pref[len("coparents_of_"):]
        return (b if ch == a else a, ch)
    if pref.startswith("parent_sibs_"):
        par = pref[len("parent_sibs_"):]
        return (par, b if par == a else a)
    if pref.startswith("half_sibs_of_"):
        par = pref[len("half_sibs_of_"):]
        return (par, b if par == a else a)
    if pref.startswith("avuncular_") and pref.endswith("_parent"):
        par = pref[len("avuncular_"):-len("_parent")]
        return (par, b if par == a else a)
    if pref.startswith("sep_2_") and pref.endswith("_child"):
        ch = pref[len("sep_2_"):-len("_child")]
        return (b if ch == a else a, ch)
    if pref.startswith("sep_3_") and pref.endswith("_child"):
        ch = pref[len("sep_3_"):-len("_child")]
        return (b if ch == a else a, ch)
    if pref.startswith("branch_1_2_") and pref.endswith("_parent"):
        par = pref[len("branch_1_2_"):-len("_parent")]
        return (par, b if par == a else a)
    if pref.startswith("parent_3rd_") and pref.endswith("_parent"):
        par = pref[len("parent_3rd_"):-len("_parent")]
        return (par, b if par == a else a)
    return ("", "")


# Global worker state (initialized once per worker via fork or initializer)
_G_STATE: dict = {}


def _init_worker(bundle_str: str, emb_str: str, k_peers: int) -> None:
    bundle = Path(bundle_str)
    with (bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        panel_rows = list(csv.DictReader(f, delimiter="\t"))
    gid_map = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}
    with np.load(emb_str, allow_pickle=False) as z:
        emb = np.asarray(z["embedding"], dtype=np.float32)
        n_called = np.asarray(z["n_called"], dtype=np.int32)
    chrs, cms, bps, tv = [], [], [], []
    with (bundle / "markers.snp").open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chrs.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            tv.append((p[4].upper(), p[5].upper()) in TV_PAIRS)
    z = np.load(bundle / "panel.npz", allow_pickle=False)
    packed = z["packed_mat"]
    _G_STATE.update(
        panel_rows=panel_rows, gid_map=gid_map, emb=emb, n_called=n_called,
        chrs_a=np.array(chrs, dtype=np.int32), cms_a=np.array(cms, dtype=np.float64),
        bps_a=np.array(bps, dtype=np.int32), tv_a=np.array(tv, dtype=bool),
        nsnp=len(chrs), packed=packed, k_peers=k_peers,
    )


def _unpack(idxs: list[int]) -> np.ndarray:
    packed = _G_STATE["packed"]
    nsnp = _G_STATE["nsnp"]
    sub = packed[idxs]
    out = np.empty((len(idxs), sub.shape[1] * 4), dtype=np.uint8)
    for k, sh in enumerate((6, 4, 2, 0)):
        out[:, k::4] = (sub >> sh) & 3
    out = out[:, :nsnp]
    return np.where(out == 2, 1, np.where(out == 0, 0, 2)).astype(np.int8)


def _select_peers(tidxs: list[int], k: int = 30) -> list[int]:
    emb = _G_STATE["emb"]
    n_called = _G_STATE["n_called"]
    panel_rows = _G_STATE["panel_rows"]
    tset = set(tidxs)
    centroid = emb[tidxs].mean(axis=0)
    order = np.argsort(np.sum((emb - centroid[None, :]) ** 2, axis=1))
    # Gather candidate pool of isolated high-coverage peers, then enforce unrelatedness by direct p0 check
    for min_snps, excl_tv in ((200_000, True), (100_000, True), (50_000, False)):
        cand = []
        for idx in order.tolist():
            if idx in tset or int(n_called[idx]) < min_snps:
                continue
            rr = panel_rows[idx]
            if rr.get("cohort_role") == "connected":
                continue
            if excl_tv and rr.get("tv_only_guard") == "1":
                continue
            cand.append(idx)
            if len(cand) >= max(k * 2, 60):
                break
        if len(cand) < 15:
            continue
        # Fast direct mismatch screen against targets (drop any peer with p0 < 0.88 * median)
        G_t = _unpack(tidxs)
        G_c = _unpack(cand)
        # Compute mean mismatch rate of each candidate against targets
        rates = []
        for ci in range(len(cand)):
            gc = G_c[ci]
            rs = []
            for ti in range(len(tidxs)):
                gt = G_t[ti]
                ok = (gc != 2) & (gt != 2)
                if ok.sum() >= 5000:
                    rs.append(float((gc[ok] != gt[ok]).mean()))
            rates.append(min(rs) if rs else 1.0)
        med = float(np.median(rates)) if rates else 0.25
        thr = 0.88 * med
        sel = [cand[ci] for ci in range(len(cand)) if rates[ci] >= thr][:k]
        if len(sel) >= 15:
            return sel
    return cand[:k]


def _run_job(job: tuple[str, str, str, str, str, str]) -> dict:
    from genetic_kinship.experimental import Comparison
    from genetic_kinship.reporting import assess

    grp, a, b, c, rel_tag, note = job
    gid_map = _G_STATE["gid_map"]
    people = (a, b, c)
    tidxs = [gid_map[m] for m in people]
    pidxs = _select_peers(tidxs, k=_G_STATE["k_peers"])
    G_all = _unpack(tidxs + pidxs)
    G_t, G_p = G_all[:3], G_all[3:]
    ones = (G_p == 1).sum(axis=0).astype(np.int32)
    zeros = (G_p == 0).sum(axis=0).astype(np.int32)
    data = dict(
        people=people, marker_stage="unspaced",
        chrom=_G_STATE["chrs_a"], cm=_G_STATE["cms_a"], bp=_G_STATE["bps_a"],
        ones=ones, zeros=zeros, calls=G_t.T, tv=_G_STATE["tv_a"],
    )
    peds = unconfounded_pc_pedigrees(a, b, c) if grp == "PC_ORIENT" else hold_resolution_pedigrees(a, b, c)
    comp = Comparison(people, peds)
    fits, _ = comp.fit(data)
    rep = assess(fits)
    par, ch = infer_direction(a, b, rep.status, rep.preference or "")
    return dict(
        group=grp, pair_a=a, pair_b=b, third_rel=c, third_rel_tag=rel_tag, note=note,
        refs=len(pidxs),
        status=rep.status, preference=rep.preference or "",
        inferred_parent=par, inferred_child=ch,
        all_status=rep.all.status, all_leaders=",".join(rep.all.leaders),
        all_retained=",".join(rep.all.retained),
        all_gap="" if rep.all.gap is None else round(float(rep.all.gap), 2),
        all_loco_changes=len(rep.all.changes),
        tv_status=rep.tv.status, tv_leaders=",".join(rep.tv.leaders),
        tv_retained=",".join(rep.tv.retained),
        tv_gap="" if rep.tv.gap is None else round(float(rep.tv.gap), 2),
        tv_loco_changes=len(rep.tv.changes),
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path, help="43-panel merged bundle (13,948 profiles)")
    ap.add_argument("--embedding", required=True, type=Path, help="43-panel prescreen embedding.npz")
    ap.add_argument("--registry", required=True, type=Path, help="genetic-networks release 0974284a")
    ap.add_argument("--global41-tsv", required=True, type=Path)
    ap.add_argument("--trackb43-tsv", required=True, type=Path)
    ap.add_argument("--roh-review-tsv", required=True, type=Path)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--k-peers", type=int, default=30)
    ap.add_argument("--max-thirds-per-pair", type=int, default=3)
    args = ap.parse_args()

    t0 = time.monotonic()
    with (args.bundle / "panel.tsv").open(encoding="utf-8", newline="") as f:
        gid_set = {r["genetic_id"] for r in csv.DictReader(f, delimiter="\t")}

    # Load connected-graph adjacency from merged.jsonl + pedigrees.jsonl + Study 67 strong PC/SIB
    adj: dict[str, dict[str, int]] = defaultdict(dict)  # node -> neighbor -> priority (1=PC/SIB/dirPC, 2=link, 3=arm)
    def add_edge(u: str, v: str, prio: int) -> None:
        if u == v or u not in gid_set or v not in gid_set:
            return
        if prio < adj[u].get(v, 99):
            adj[u][v] = prio
        if prio < adj[v].get(u, 99):
            adj[v][u] = prio

    with (args.registry / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "link":
                add_edge(o["a"], o["b"], 2)

    held = set()
    with (args.registry / "context" / "merged" / "pedigrees.jsonl").open(encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "arm":
                p = tuple(sorted((o["a"], o["b"])))
                ev = o.get("evidence", "")
                if ev == "hold":
                    held.add(p)
                elif ev == "parent_child":
                    add_edge(o["a"], o["b"], 1)
                elif ev in ("recorded", "screen_segment"):
                    add_edge(o["a"], o["b"], 3)

    # Collect ROH-masked verdicts
    roh_flips: dict[tuple[str, str], dict] = {}
    if args.roh_review_tsv.is_file():
        with args.roh_review_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                roh_flips[(r["pair_a"], r["pair_b"])] = r

    pc_targets: dict[tuple[str, str], str] = {}
    hold_targets: dict[tuple[str, str], str] = {}

    for fn, is_tb in ((args.global41_tsv, False), (args.trackb43_tsv, True)):
        with fn.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["queue_category"].startswith("CALIB_"):
                    continue
                p = (r["pair_a"], r["pair_b"])
                if p in held or p[0] not in gid_set or p[1] not in gid_set:
                    continue
                v = r["autosomal_verdict"]
                mv = r.get("masked_verdict", "") if is_tb else roh_flips.get(p, {}).get("masked_verdict", "")
                is_pc = False
                is_sib = False
                note = ""
                if r["all_status"] == "conditional" and r["tv_status"] == "conditional":
                    da, dt = float(r["all_delta"]), float(r["tv_delta"])
                    if da < -2.3 and dt < -2.3:
                        is_pc = True
                        note = "strong_pc"
                    elif v == "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE":
                        is_pc = True
                        note = "tv_strong_pc"
                if not is_pc and mv in ("PC_SUPPORTED_STRONG_BOTH", "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE"):
                    is_pc = True
                    note = f"roh_masked_{mv}"
                if not is_pc and (v == "SIBLINGS_SUPPORTED_WITH_IBD2" or mv == "SIBLINGS_SUPPORTED_WITH_IBD2"):
                    is_sib = True
                if is_pc:
                    pc_targets[p] = note
                    add_edge(p[0], p[1], 1)
                elif is_sib:
                    add_edge(p[0], p[1], 1)
                elif "unstable_prediction" in v or "check_identity" in v:
                    hold_targets[p] = f"{v}|{r['queue_category']}"
                    add_edge(p[0], p[1], 2)
                elif v in ("PC_SUPPORTED_WEAK_BOTH", "AMBIGUOUS_WEAK") and not is_pc and (
                    r["queue_category"] in ("AADR_UNSEEN_EXPLICIT_PC", "AADR_GENERIC_1D")
                    or (r["all_status"] == "conditional" and float(r["all_delta"]) < -1.0)
                ):
                    # Also run LOCO on weak/ambiguous PC candidates that have a 3rd relative!
                    hold_targets[p] = f"{v}|{r['queue_category']}"
                    add_edge(p[0], p[1], 2)

    # Build deduplicated trio jobs
    jobs: list[tuple[str, str, str, str, str, str]] = []
    for grp, tmap in (("PC_ORIENT", pc_targets), ("HOLD_RESOLVE", hold_targets)):
        for (a, b), note in sorted(tmap.items()):
            # Rank 3rd relatives C: common neighbors of BOTH a and b first (prio sum lowest!), then direct prio-1 neighbors of either
            cand_c = (set(adj[a]) | set(adj[b])) - {a, b}
            if not cand_c:
                continue
            scored = []
            for c in cand_c:
                in_a = adj[a].get(c, 99)
                in_b = adj[b].get(c, 99)
                both = 0 if (in_a < 99 and in_b < 99) else 1
                best_p = min(in_a, in_b)
                sum_p = in_a + in_b
                tag = f"both_p{in_a}_{in_b}" if both == 0 else (f"a_p{in_a}" if in_a < 99 else f"b_p{in_b}")
                scored.append((both, best_p, sum_p, c, tag))
            scored.sort()
            # Ensure diversity: take up to max_thirds_per_pair, preferring both-side + one from a + one from b if available
            picked = []
            picked_ids = set()
            for item in scored:
                if len(picked) >= args.max_thirds_per_pair:
                    break
                if item[3] not in picked_ids:
                    picked.append((item[3], item[4]))
                    picked_ids.add(item[3])
            for c, tag in picked:
                jobs.append((grp, a, b, c, tag, note))

    print(
        f"[0.0s] Planned {len(jobs)} 22-chr LOCO comparisons across "
        f"{len(pc_targets)} PC pairs ({sum(1 for j in jobs if j[0]=='PC_ORIENT')} trios) + "
        f"{len(hold_targets)} hold/weak pairs ({sum(1 for j in jobs if j[0]=='HOLD_RESOLVE')} trios) "
        f"using {args.workers} workers",
        flush=True,
    )

    out_rows = []
    with ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_worker,
        initargs=(str(args.bundle), str(args.embedding), args.k_peers),
    ) as ex:
        futs = [ex.submit(_run_job, j) for j in jobs]
        done = 0
        for fut in as_completed(futs):
            out_rows.append(fut.result())
            done += 1
            if done % 50 == 0 or done == len(jobs):
                print(f"  [{time.monotonic()-t0:.1f}s] LOCO {done}/{len(jobs)} done", flush=True)

    out_rows.sort(key=lambda r: (r["group"], r["pair_a"], r["pair_b"], r["third_rel"]))
    write_tsv(args.out_tsv, out_rows)
    print(f"\n[{time.monotonic()-t0:.1f}s] DONE: wrote {len(out_rows)} LOCO rows to {args.out_tsv}", flush=True)
    for grp in ("PC_ORIENT", "HOLD_RESOLVE"):
        sub = [r for r in out_rows if r["group"] == grp]
        st = Counter(r["status"] for r in sub)
        n_dir = len({(r["pair_a"], r["pair_b"]) for r in sub if r["inferred_parent"]})
        print(f"  [{grp}] total_trios={len(sub)}, status={dict(st)}, unique_pairs_with_stable_dir={n_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
