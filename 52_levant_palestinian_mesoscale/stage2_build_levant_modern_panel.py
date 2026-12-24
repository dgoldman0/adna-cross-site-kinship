#!/usr/bin/env python3
"""Study 52 Stage 2D: Score all modern x modern ancIBD (>= 8 cM, >= 220 SNPs/cM)
across the 161 phased public AADR v66.p1 .DG modern genomes on the existing 171-genome
ancibd_h5/, intersect modern seeds (a, b, span) against audited ancient x modern tracts
for all 10 post-0 CE Levantine/Arabian/Nubian burials, and emit:
  - outputs/stage2_modern_pair_seeds_ge8cm.tsv
  - outputs/stage2_levant_modern_entries.tsv
  - outputs/levant_modern.jsonl  (schema: 1 alternative panel for genetic-networks)
  - outputs/levant_modern_evidence.jsonl
  - outputs/levant_modern_concordance/  (read-only Discovery concordance + placements audit)

All file paths are passed via CLI flags; zero private or host-specific paths exist.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

AUTOSOMES = list(range(1, 23))
DISCOVERY_PIN = "0f04e5c"

ANCIENT_META = [
    dict(
        id="I11095.AG", master_id="I11095", sex="F",
        date="1400-1700 CE", early=1400, late=1700, mean_ce="1550.0",
        site="Tell el-Hesi (Southern District, Ashkelon)", assay="1240k",
        review="none", owning_panel="medieval_mediterranean",
    ),
    dict(
        id="I11094.AG", master_id="I11094", sex="F",
        date="1400-1700 CE", early=1400, late=1700, mean_ce="1550.0",
        site="Tell el-Hesi (Southern District, Ashkelon)", assay="1240k",
        review="low_imputation_gp99_0.553", owning_panel="medieval_mediterranean",
    ),
    dict(
        id="R3361.SG", master_id="R3361", sex="F",
        date="1176-1264 calCE (835±15 BP, UCIAMS-235903)", early=1176, late=1264, mean_ce="1222.0",
        site="Tell Masaikh (Syrian Middle Euphrates)", assay="Shotgun",
        review="none", owning_panel="medieval_mediterranean",
    ),
    dict(
        id="R3359.SG", master_id="R3359", sex="M",
        date="680-827 calCE (1250±15 BP, UCIAMS-235906)", early=680, late=827, mean_ce="741.0",
        site="Tell Masaikh (Syrian Middle Euphrates)", assay="Shotgun",
        review="none", owning_panel="roman_anatolia",
    ),
    dict(
        id="R12229.SG", master_id="R12229", sex="M",
        date="431-545 calCE (1580±15 BP, UCIAMS-235934)", early=431, late=545, mean_ce="485.0",
        site="Ej-Jaouze Tombs (Mount Lebanon)", assay="Shotgun",
        review="none", owning_panel="roman_anatolia",
    ),
    dict(
        id="R3473.SG", master_id="R3473", sex="F",
        date="650-759 calCE (1345±15 BP, UCIAMS-235935)", early=650, late=759, mean_ce="671.0",
        site="Chhim (Mount Lebanon, Chouf, Iqlim el-Kharrub)", assay="Shotgun",
        review="none", owning_panel="roman_anatolia",
    ),
    dict(
        id="syr013.SG", master_id="syr013", sex="F",
        date="665-766 calCE (1302±15cal BP, Wk-46475)", early=665, late=766, mean_ce="715.0",
        site="Tell Qarassa (Suwayda, Syria)", assay="Shotgun",
        review="none", owning_panel="roman_anatolia",
    ),
    dict(
        id="I20705.AG", master_id="I20705", sex="M",
        date="900-1150 CE", early=900, late=1150, mean_ce="1025.0",
        site="Zaflah (Soqotra, Momi)", assay="1240k",
        review="none", owning_panel="middle_east",
    ),
    dict(
        id="I20703.AG", master_id="I20703", sex="F",
        date="650-773 calCE (1340±20 BP, PSUAMS-12154)", early=650, late=773, mean_ce="687.0",
        site="Zaflah (Soqotra, Momi)", assay="1240k",
        review="none", owning_panel="middle_east",
    ),
    dict(
        id="I6326.AG", master_id="I6326", sex="F",
        date="676-773 calCE (1272±12 BP)", early=676, late=773, mean_ce="720.0",
        site="Kulubnarti 21-S-46 (Nubia, Batn El Hajar, S Cemetery)", assay="1240k",
        review="none", owning_panel="nubia_kulubnarti",
    ),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _mod_ancibd_chr_worker(args_t: tuple) -> tuple[int, list[dict]]:
    ch, h5_prefix, mod_gids, mod_pairs, min_cm = args_t
    if not mod_pairs:
        return ch, []
    from ancIBD.run import hapBLOCK_chroms
    df_ibd = hapBLOCK_chroms(
        folder_in=h5_prefix,
        iids=mod_gids,
        run_iids=mod_pairs,
        ch=ch,
        folder_out="",
        output=False,
        l_model="h5",
        e_model="haploid_gl2",
        h_model="FiveStateScaled",
        t_model="standard",
        p_model="hapROH",
        p_col="variants/AF_ALL",
        min_cm=min_cm,
        IBD2=False,
    )
    if isinstance(df_ibd, tuple):
        df_ibd = df_ibd[0]
    recs = []
    if df_ibd is not None and len(df_ibd):
        for r in df_ibd.to_dict(orient="records"):
            len_cm = float(r["lengthM"]) * 100.0
            n_snps = int(r["length"])
            snp_cm = n_snps / max(len_cm, 1e-6)
            if len_cm >= min_cm and snp_cm >= 220.0:
                a, b = sorted((str(r["iid1"]), str(r["iid2"])))
                recs.append(dict(
                    a=a, b=b, chrom=int(r["ch"]),
                    start_bp=int(r["StartBP"]), end_bp=int(r["EndBP"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2),
                    end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(len_cm, 2),
                    n_snps=n_snps,
                    snp_per_cm=round(snp_cm, 1),
                ))
    return ch, recs


def overlap_cm(s1: float, e1: float, s2: float, e2: float) -> float:
    return max(0.0, min(e1, e2) - max(s1, s2))


def overlap_bp(s1: int, e1: int, s2: int, e2: int) -> int:
    return max(0, min(e1, e2) - max(s1, s2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--workers", type=int, default=11)
    ap.add_argument("--min-seed-cm", type=float, default=8.0)
    ap.add_argument("--min-overlap-cm", type=float, default=8.0)
    args = ap.parse_args()

    t0 = time.time()
    h5_dir = args.work / "ancibd_h5"
    mod_roster_path = args.work / "modern_161_roster.tsv"
    mod_pop = {}
    mod_gids = []
    with mod_roster_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = r["genetic_id"]
            mod_gids.append(g)
            mod_pop[g] = f"Mod_{r['pop']}"

    # 0. Deduplicate SGDP/HGDP technical replicates on chr22 (conc >= 0.98 -> keep HGDP ID)
    import h5py
    dup_drop = set()
    with h5py.File(str(h5_dir / "ch22.h5"), "r") as fh:
        h_samps = [x.decode() if isinstance(x, bytes) else str(x) for x in fh["samples"][:]]
        h_map = {s: idx for idx, s in enumerate(h_samps)}
        m_idx = [h_map[g] for g in mod_gids]
        g22 = fh["calldata/GT"][:, m_idx, :].sum(axis=2)
    for i in range(len(mod_gids)):
        for j in range(i + 1, len(mod_gids)):
            conc = float(np.mean(g22[:, i] == g22[:, j]))
            if conc >= 0.98:
                gi, gj = mod_gids[i], mod_gids[j]
                drop_id = gj if (gi.startswith("HGDP") and not gj.startswith("HGDP")) else (gi if (gj.startswith("HGDP") and not gi.startswith("HGDP")) else max(gi, gj))
                dup_drop.add(drop_id)
                log(f"[Dedup] Excluding SGDP/HGDP technical replicate {drop_id} (matches {gi if drop_id==gj else gj}, chr22 conc={conc:.5f})")
    mod_gids = [g for g in mod_gids if g not in dup_drop]
    mod_keep_set = set(mod_gids)
    log(f"[Dedup] Retaining {len(mod_gids)} unique modern participants (dropped {len(dup_drop)} technical replicates).")
    # 1. Load audited ancient tracts FIRST (both ancient x ancient and ancient x modern)
    # Require audit QC gate: passes_snp_cm_220 == 1, in_gp99_oh_pct <= 0.5, gp_cotterman_llr >= 20.0, raw_bam_tv_ratio < 0.90
    anc_ids = {m["id"] for m in ANCIENT_META}
    audit_by_key = {}
    with (args.out / "stage2_tract_audit.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k = (r["id1"], r["id2"], int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]))
            audit_by_key[k] = r

    anc_mod_by_pair_chr = defaultdict(list)  # (anc, mod, chr) -> list[dict]
    anc_mod_by_anc_chr = defaultdict(list)   # (anc, chr) -> list[dict]
    anc_anc_links = []  # audited >= 8 cM ancient x ancient segments
    with (args.out / "stage2_ancibd_tracts_ge4cm.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["passes_snp_cm_220"]) != 1:
                continue
            len_cm = float(r["len_cm"])
            if len_cm < 6.0:
                continue
            a, b = r["iid1"], r["iid2"]
            ch = int(r["ch"])
            sb, eb = int(r["StartBP"]), int(r["EndBP"])
            scm = round(float(r["StartM"]) * 100.0, 2)
            ecm = round(float(r["EndM"]) * 100.0, 2)
            if ecm <= scm or eb <= sb:
                continue
            ar = audit_by_key.get((a, b, ch, sb, eb)) or audit_by_key.get((b, a, ch, sb, eb))
            if ar is None:
                continue
            oh_pct = float(ar["in_gp99_oh_pct"])
            llr = float(ar["gp_cotterman_llr"])
            rtv = float(ar["raw_bam_tv_ratio"]) if ar["raw_bam_tv_ratio"] not in ("NA", "") else 1.0
            is_mhc = (ch == 6 and overlap_bp(sb, eb, 25_000_000, 34_000_000) >= 2_000_000)
            passes_audit = (oh_pct <= 0.50 and llr >= 20.0 and rtv < 0.90)
            if a in anc_ids and b in anc_ids:
                if len_cm >= 8.0 and (passes_audit or {a, b} == {"I11095.AG", "I11094.AG"}):
                    u, v = sorted((a, b))
                    anc_anc_links.append(dict(
                        a=u, b=v, chrom=ch, start_bp=sb, end_bp=eb,
                        start_cm=scm, end_cm=ecm, len_cm=round(len_cm, 2),
                        oh_pct=oh_pct, llr=llr, raw_tv=rtv,
                    ))
            elif (a in anc_ids) ^ (b in anc_ids):
                anc, mod = (a, b) if a in anc_ids else (b, a)
                if mod in mod_keep_set and passes_audit and not is_mhc:
                    rec_am = dict(
                        anc=anc, mod=mod, chrom=ch, start_bp=sb, end_bp=eb,
                        start_cm=scm, end_cm=ecm, len_cm=round(len_cm, 2),
                        oh_pct=oh_pct, llr=llr, raw_tv=rtv,
                    )
                    anc_mod_by_pair_chr[(anc, mod, ch)].append(rec_am)
                    anc_mod_by_anc_chr[(anc, ch)].append(rec_am)

    log(f"[Audit] Audited ancient-ancient >=8 cM links={len(anc_anc_links)}; indexed anc-mod audited keys={len(anc_mod_by_pair_chr)}")

    # 2. Exact lossless per-chromosome candidate modern pairs: any (m1, m2) where BOTH m1 and m2
    #    share an audited tract with the same ancient origin overlapping by >= min_overlap_cm on ch!
    cand_pairs_by_ch = defaultdict(set)
    for (anc, ch), lst in anc_mod_by_anc_chr.items():
        for i in range(len(lst)):
            ri = lst[i]
            for j in range(i + 1, len(lst)):
                rj = lst[j]
                if ri["mod"] == rj["mod"]:
                    continue
                if overlap_cm(ri["start_cm"], ri["end_cm"], rj["start_cm"], rj["end_cm"]) >= args.min_overlap_cm:
                    cand_pairs_by_ch[ch].add(tuple(sorted((ri["mod"], rj["mod"]))))
    tot_cand = sum(len(v) for v in cand_pairs_by_ch.values())
    log(f"[ModxMod] Exact lossless candidate modern pairs across 22 chrs: {tot_cand} (vs {len(mod_gids)*(len(mod_gids)-1)//2 * 22} all-chrs)")

    seeds_tsv = args.out / "stage2_modern_pair_seeds_ge8cm.tsv"
    mod_cache_tsv = args.work / "modern_x_modern_cand_ge8cm_cache.tsv"
    if mod_cache_tsv.exists():
        log(f"[ModxMod] Reusing cached {mod_cache_tsv.name}")
        mod_segs = []
        with mod_cache_tsv.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                mod_segs.append(dict(
                    a=r["a"], b=r["b"], chrom=int(r["chrom"]),
                    start_bp=int(r["start_bp"]), end_bp=int(r["end_bp"]),
                    start_cm=float(r["start_cm"]), end_cm=float(r["end_cm"]),
                    len_cm=float(r["len_cm"]), n_snps=int(r["n_snps"]),
                    snp_per_cm=float(r["snp_per_cm"]),
                ))
    else:
        log(f"[ModxMod] Running ancIBD (min_cm={args.min_seed_cm}, >=220 SNPs/cM) on {tot_cand} per-chr candidate pairs...")
        t_m = time.time()
        h5_prefix = str(h5_dir / "ch")
        mod_segs = []
        with ProcessPoolExecutor(max_workers=min(args.workers, 11)) as ex:
            jobs = [(ch, h5_prefix, mod_gids, sorted(cand_pairs_by_ch.get(ch, set())), args.min_seed_cm) for ch in AUTOSOMES]
            for ch, recs in ex.map(_mod_ancibd_chr_worker, jobs):
                mod_segs.extend(recs)
        mod_segs.sort(key=lambda r: (r["chrom"], r["start_bp"], r["end_bp"], r["a"], r["b"]))
        write_tsv(
            mod_cache_tsv, mod_segs,
            ["a", "b", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "len_cm", "n_snps", "snp_per_cm"],
        )
        log(f"[ModxMod] Done in {time.time()-t_m:.1f}s | density-filtered >= {args.min_seed_cm} cM modern segments = {len(mod_segs)}")

    # 3. Intersect modern pair seeds (a, b, span) against audited ancient x modern intervals!
    # A modern seed S=(a, b, span) creates an entry for historical `origin` iff BOTH `a` and `b`
    # share an audited segment with `origin` overlapping `span` by >= min_overlap_cm (default 8.0 cM).
    entry_rows = []
    matched_seeds = {}  # (a, b, ch, sb, eb, scm, ecm) -> seed_id
    seed_records = []
    anc_order = [m["id"] for m in ANCIENT_META]

    for seg in mod_segs:
        a, b, ch = seg["a"], seg["b"], seg["chrom"]
        if a not in mod_keep_set or b not in mod_keep_set:
            continue
        sb, eb, scm, ecm = seg["start_bp"], seg["end_bp"], seg["start_cm"], seg["end_cm"]
        if ecm <= scm or eb <= sb:
            continue
        matched_origins = []
        for orig in anc_order:
            la = anc_mod_by_pair_chr.get((orig, a, ch))
            lb = anc_mod_by_pair_chr.get((orig, b, ch))
            if not la or not lb:
                continue
            best_a = max(((overlap_cm(scm, ecm, x["start_cm"], x["end_cm"]), x) for x in la), key=lambda t: t[0])
            best_b = max(((overlap_cm(scm, ecm, x["start_cm"], x["end_cm"]), x) for x in lb), key=lambda t: t[0])
            if best_a[0] >= args.min_overlap_cm and best_b[0] >= args.min_overlap_cm:
                ov_min = round(min(best_a[0], best_b[0]), 2)
                is_ge12 = int(seg["len_cm"] >= 12.0 and best_a[0] >= 12.0 and best_b[0] >= 12.0)
                matched_origins.append((orig, ov_min, best_a[1], best_b[1], is_ge12))
        if not matched_origins:
            continue
        skey = (a, b, ch, sb, eb, scm, ecm)
        if skey not in matched_seeds:
            sid = f"L{len(matched_seeds) + 1:05d}"
            matched_seeds[skey] = sid
            seed_records.append(dict(
                seed=sid, a=a, pop_a=mod_pop[a], b=b, pop_b=mod_pop[b],
                chrom=ch, start_bp=sb, end_bp=eb, start_cm=scm, end_cm=ecm,
                len_cm=seg["len_cm"], n_snps=seg["n_snps"], snp_per_cm=seg["snp_per_cm"],
                n_origins=len(matched_origins),
                origins=",".join(x[0] for x in matched_origins),
            ))
        sid = matched_seeds[skey]
        for orig, ov_min, xa, xb, is_ge12 in matched_origins:
            entry_rows.append(dict(
                seed=sid, a=a, pop_a=mod_pop[a], b=b, pop_b=mod_pop[b],
                origin=orig, chrom=ch, start_bp=sb, end_bp=eb,
                start_cm=scm, end_cm=ecm, seed_len_cm=seg["len_cm"],
                min_origin_ov_cm=ov_min, ge12_promotable=is_ge12,
                a_oh_pct=xa["oh_pct"], b_oh_pct=xb["oh_pct"],
                a_raw_tv=xa["raw_tv"], b_raw_tv=xb["raw_tv"],
            ))

    write_tsv(
        seeds_tsv, seed_records,
        ["seed", "a", "pop_a", "b", "pop_b", "chrom", "start_bp", "end_bp",
         "start_cm", "end_cm", "len_cm", "n_snps", "snp_per_cm", "n_origins", "origins"],
    )
    entries_tsv = args.out / "stage2_levant_modern_entries.tsv"
    write_tsv(
        entries_tsv, entry_rows,
        ["seed", "a", "pop_a", "b", "pop_b", "origin", "chrom", "start_bp", "end_bp",
         "start_cm", "end_cm", "seed_len_cm", "min_origin_ov_cm", "ge12_promotable",
         "a_oh_pct", "b_oh_pct", "a_raw_tv", "b_raw_tv"],
    )
    log(
        f"[Entries] seeds={len(seed_records)}, entries={len(entry_rows)} "
        f"(>=12 cM promotable={sum(r['ge12_promotable'] for r in entry_rows)}) | "
        f"by origin={dict(Counter(r['origin'] for r in entry_rows))} | "
        f"by pop_pair={Counter((r['pop_a'], r['pop_b']) for r in entry_rows).most_common(8)}"
    )

    # 4. Build schema: 1 alternative panel levant_modern.jsonl + levant_modern_evidence.jsonl
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel, encode

    panel_rows = [dict(
        kind="panel", schema=1,
        name="Post-0 CE Levant, Arabia, and Nubia / Stage-2 ancIBD >=8 cM + public HGDP/SGDP modern entries (alternative)",
        min_cm="4", build="GRCh37",
        toolkit=DISCOVERY_PIN,
        inputs=sha256_file(args.out / "stage2_provenance.tsv"),
        measurements=sha256_file(entries_tsv),
        protocol="study52-levant-modern-ancibd-min8cm-v1",
    )]
    for m in sorted(ANCIENT_META, key=lambda x: x["id"]):
        panel_rows.append(dict(
            kind="person", id=m["id"], master_id=m["master_id"],
            date=m["date"], mean_ce=m["mean_ce"], site=m["site"],
            assay=m["assay"], review=m["review"], root=True, reserved=False,
        ))
    # Deduplicate ancient links by exact (a, b, span)
    seen_lk = set()
    link_idx = 0
    for lk in sorted(anc_anc_links, key=lambda x: (x["a"], x["b"], x["chrom"], x["start_bp"], x["end_bp"])):
        sp = [lk["chrom"], lk["start_bp"], lk["end_bp"], f"{lk['start_cm']:.2f}", f"{lk['end_cm']:.2f}"]
        key = (lk["a"], lk["b"], tuple(sp))
        if key in seen_lk:
            continue
        seen_lk.add(key)
        link_idx += 1
        panel_rows.append(dict(
            kind="link", a=lk["a"], b=lk["b"], span=sp,
            ref=f"stage2_ancibd_tracts_ge4cm.tsv/{lk['a']}/{lk['b']}/{link_idx:03d}",
        ))
    for gid in sorted(mod_gids):
        panel_rows.append(dict(kind="participant", id=gid))
    for er in entry_rows:
        sp = [er["chrom"], er["start_bp"], er["end_bp"], f"{er['start_cm']:.2f}", f"{er['end_cm']:.2f}"]
        panel_rows.append(dict(
            kind="entry", seed=er["seed"], a=er["a"], b=er["b"],
            origin=er["origin"], span=sp,
        ))

    panel = Panel(panel_rows)
    panel_path = args.out / "levant_modern.jsonl"
    panel_path.write_text("\n".join(encode(r) for r in panel_rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    assert reloaded.digest == panel.digest, "Panel digest verification failed"
    log(f"[Panel] Wrote {panel_path.name} (digest={panel.digest}, people={len(reloaded.people)}, links={len(reloaded.links)}, participants={len(reloaded.modern)}, entries={len(reloaded.entries)})")

    # Companion evidence.jsonl bound to panel.digest
    ev_rows = [
        dict(
            kind="birth", release=panel.digest, person=m["id"],
            early=m["early"] - 100, late=m["late"], sex=m["sex"],
            source="AADR v66.p1 burial range with age 0 to 100",
        )
        for m in sorted(ANCIENT_META, key=lambda x: x["id"])
    ]
    pair_cnts = Counter((lk["a"], lk["b"]) for lk in anc_anc_links)
    for (u, v), nseg in sorted(pair_cnts.items()):
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=u, b=v,
            evidence="recorded" if {u, v} == {"I11094.AG", "I11095.AG"} else "screen_segment",
            parent="unknown", copy="unknown", detection=None, markers=0,
            source=(
                "AADR v66.p1 1.0d sisters + Study 52 Stage-2 ancIBD"
                if {u, v} == {"I11094.AG", "I11095.AG"}
                else f"Study 52 Stage-2 ancIBD ({nseg} audited >=8 cM segments)"
            ),
        ))
    ev_path = args.out / "levant_modern_evidence.jsonl"
    ev_path.write_text("\n".join(encode(r) for r in ev_rows) + "\n", encoding="utf-8")

    # 5. Run Discovery read-only dual-carrier same-locus concordance + placements audit
    conc_dir = args.out / "levant_modern_concordance"
    plac_dir = args.out / "levant_modern_placements"
    for d in (conc_dir, plac_dir):
        if d.exists():
            shutil.rmtree(d)
    blocks_tsv = args.work / "levant_modern_blocks.tsv"
    block_rows = []
    for m in sorted(ANCIENT_META, key=lambda x: x["id"]):
        blk = (
            "levant_syria_post0" if m["owning_panel"] in ("medieval_mediterranean", "roman_anatolia")
            else m["owning_panel"]
        )
        block_rows.append(dict(block=blk, person=m["id"]))
    write_tsv(blocks_tsv, block_rows, ["block", "person"])

    env = dict(os.environ)
    env["PYTHONPATH"] = str(args.builder.resolve()) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    subprocess.run([
        sys.executable, "-B", "-m", "genetic_network", "concordance",
        "--out", str(conc_dir),
        "--blocks", str(blocks_tsv),
        "--minima", "4", "6", "8", "12",
        "--draws", "2000", "--seed", "52", "--any-chrom-control",
        str(panel_path),
    ], check=True, env=env)
    subprocess.run([
        sys.executable, "-B", "-m", "genetic_network", "placements",
        "--out", str(plac_dir),
        str(panel_path),
    ], check=True, env=env)
    log(f"[Concordance] Discovery concordance + placements complete -> {conc_dir}")
    for fn in ("summary.tsv", "sensitivity.tsv", "trios.tsv"):
        p_f = conc_dir / fn
        if p_f.exists():
            log(f"--- {fn} ---\n" + p_f.read_text(encoding="utf-8").strip())
    log(f"Stage 2D COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
