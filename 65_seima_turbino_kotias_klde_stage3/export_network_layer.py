#!/usr/bin/env python3
"""Export Study 65 Stage-3 diploid outputs for `genetic-networks` (`canonical-registry-v1`,
`map_id = grch37_1240k_std`):
  1. `outputs/stage3_small_deme_ne_calibration.tsv` — discrete-generation Wright-Fisher
     coalescent MLE Ne from raw-BAM hapROH + expected 4-pair unrelated small-deme IBD
     (>=4/8/12/16 cM) and temporal-separation controls for both Lead 1 and Lead 2.
  2. `outputs/inputs.tsv` — public AADR v66.p1 and ENA/AWS sequencing input ledger with
     verified sizes, accessions, DOIs, and SHA-256 checksums.
  3. `outputs/evidence_layer.jsonl` — diploid GLIMPSE2/ancIBD (>=12 cM, >=220 SNPs/cM)
     measured links across the three high-coverage Tatarka-Hill individuals (`I10998.AG`,
     `I20305.AG`, `I20549.AG`; newly promoting `I10998.AG x I20305.AG` from recorded arm
     to measured diploid link while refining the two Study 64 pseudo-haploid edges).
     Withholds `I20547.AG` (below 70% chr3_GP99 floor), `I11048.AG.TW x Tatarka-Hill`
     (below the 3,280.4 km Chuiya `I20528` ceiling of 85.95 cM >=12 cM), and
     `KK1.SG x NEO281.SG` (39.38 cM >=12 cM inside Ne=407 Mesolithic CHG expectation,
     unbiased DP>=6 phi_KING=+0.0098 ALL / -0.0188 TV, 1 MT coding diff).
  4. `outputs/supplemental_lineages.tsv` — canonical 21-column BAM-recovered mtDNA call
     attaching `I10998.AG -> C4b1` (`ERR14936915`, 579.4x, 98.58% >=2x, Q=0.9649,
     0/16,252 diffs vs `I20305.AG` sharing private `16390A`).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
LEAD1 = OUT / "lead1"
LEAD2 = OUT / "lead2"

CHR_M = np.array([
    2.86, 2.69, 2.23, 2.15, 2.04, 1.92, 1.87, 1.68, 1.66, 1.81,
    1.58, 1.75, 1.26, 1.20, 1.42, 1.34, 1.28, 1.18, 1.08, 1.08, 0.63, 0.74,
], dtype=np.float64)
T_ARR = np.arange(1, 800, dtype=np.float64)[:, None]
C_ARR = CHR_M[None, :]

PAIR_SPECS: list[tuple[str, str, str, str, str, int]] = [
    (
        "I10998 x I20305", "I10998.AG", "I20305.AG",
        "study65/tatarka_hill_diploid",
        "Study 65 Stage-3 diploid GLIMPSE2/ancIBD within-site rescue (Tatarka-Hill, Zeng et al. Nature 2025 PRJEB86428; 316.86 cM >=12 cM across 16 tracts on 11 autosomes [307.86 cM non-ROH], 485.26 cM >=8 cM, max 38.69 cM chr17, 151.92 cM >=20 cM, 40/55,643 GP99 OH; ancIBD_chrX 20.59 cM; raw-BAM R_tv 0.7931->0.5974, >=2x TV IBS0 10.97%->4.19%; 3.7x above 3,280.4 km Chuiya I20528 Yakutia_LNBA founder ceiling [85.95 cM >=12 cM] and 1.9x above Ne=205 small-deme expectation; BAM-recovered I10998 mtDNA C4b1 [579.4x] matches I20305 C4b1 with 0/16,252 diffs sharing private 16390A; promotes AADR 2.5d recorded arm to measured diploid links)",
        411657,
    ),
    (
        "I20305 x I20549", "I20305.AG", "I20549.AG",
        "study65/tatarka_hill_diploid",
        "Study 65 Stage-3 diploid GLIMPSE2/ancIBD within-site refinement (Tatarka-Hill, Zeng et al. Nature 2025 PRJEB86428; 363.49 cM >=12 cM across 20 tracts on 14 autosomes [331.60 cM non-ROH], 500.95 cM >=8 cM, max 48.77 cM, 112.62 cM >=20 cM, 5/69,217 GP99 OH; ancIBD_chrX 33.60 cM; raw-BAM R_tv 0.7866->0.5863, >=2x TV IBS0 10.25%->4.23%; 4.2x above Chuiya I20528 Yakutia_LNBA founder ceiling; refines Study 64 4-way pseudo-haploid rescue)",
        479512,
    ),
    (
        "I10998 x I20549", "I10998.AG", "I20549.AG",
        "study65/tatarka_hill_diploid",
        "Study 65 Stage-3 diploid GLIMPSE2/ancIBD within-site refinement (Tatarka-Hill, Zeng et al. Nature 2025 PRJEB86428; 294.45 cM >=12 cM across 16 tracts on 12 autosomes [280.56 cM non-ROH], 463.91 cM >=8 cM, max 30.22 cM, 113.57 cM >=20 cM, 20/64,970 GP99 OH; ancIBD_chrX 20.72 cM; raw-BAM R_tv 0.7857->0.5946, >=2x TV IBS0 9.02%->2.45%; 3.4x above Chuiya I20528 Yakutia_LNBA founder ceiling; refines Study 64 4-way pseudo-haploid rescue)",
        503563,
    ),
]

SUPP_COLUMNS = [
    "genetic_id", "master_id", "system", "assay", "method", "branch",
    "tree", "version", "resolution", "support", "flags",
    "source_accession", "source_run", "source_sha256",
    "build", "orientation", "supporting_ref", "conflicting_ref",
    "missing_ref", "callable_ref", "qc_tier",
]

STUDY_CITATIONS = {
    "PRJEB86428": "ENA:PRJEB86428 doi:10.1038/s41586-025-09189-3 (Zeng et al. Nature 2025)",
    "PRJEB11364": "ENA:PRJEB11364 doi:10.1038/ncomms9912 (Jones et al. Nat Commun 2015)",
    "PRJEB64656": "ENA:PRJEB64656 doi:10.1038/s41586-023-06865-0 (Allentoft et al. Nature 2024)",
}


def encode(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def norm_cm(val: str) -> str:
    v = max(0.0, float(val))
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return s if s else "0"


def exp_blocks(ne: float, l_min: float, l_max: float = 10.0, t_min: int = 3, t_shift: float = 0.0) -> tuple[float, float]:
    t = T_ARR[t_min - 1:, :]
    p = 1.0 / (2.0 * ne)
    wt = ((1.0 - p) ** (t - t_min)) * p
    r = 2.0 * t + t_shift
    n_lo = np.where(C_ARR > l_min, (1.0 + r * (C_ARR - l_min)) * np.exp(-r * l_min), 0.0)
    s_lo = np.where(C_ARR > l_min, (C_ARR + r * l_min * (C_ARR - l_min)) * np.exp(-r * l_min), 0.0)
    n_hi = np.where(C_ARR > l_max, (1.0 + r * (C_ARR - l_max)) * np.exp(-r * l_max), 0.0)
    s_hi = np.where(C_ARR > l_max, (C_ARR + r * l_max * (C_ARR - l_max)) * np.exp(-r * l_max), 0.0)
    return float(np.sum(wt * (n_lo - n_hi))), float(np.sum(wt * (s_lo - s_hi))) * 100.0


def fit_ne_haproh(seg_rows: list[dict], samples: list[str], t_min: int = 3) -> tuple[float, float, float, list[int]]:
    bins = [(0.04, 0.08), (0.08, 0.12), (0.12, 0.20), (0.20, 10.0)]
    obs = [0, 0, 0, 0]
    samp_set = set(samples)
    for r in seg_rows:
        if r["sample_id"] not in samp_set:
            continue
        lm = float(r["len_cm"]) / 100.0
        for i, (lo, hi) in enumerate(bins):
            if lo <= lm < hi:
                obs[i] += 1
                break
    n_ind = len(samples)

    def nll(ne: float) -> float:
        ll = 0.0
        for i, (lo, hi) in enumerate(bins):
            mu = max(n_ind * exp_blocks(ne, lo, hi, t_min=t_min)[0], 1e-12)
            ll += obs[i] * math.log(mu) - mu
        return -ll

    res = minimize_scalar(nll, bounds=(50.0, 20000.0), method="bounded")
    grid = np.geomspace(50.0, 20000.0, 300)
    vals = np.array([nll(float(g)) for g in grid])
    ci = grid[vals <= res.fun + 1.92]
    return float(res.x), float(ci[0]), float(ci[-1]), obs


def build_small_deme_ne_table(out_path: Path) -> list[dict]:
    seg1 = list(csv.DictReader((LEAD1 / "stage3_raw_haproh_segments.tsv").open(encoding="utf-8", newline=""), delimiter="\t"))
    seg2 = list(csv.DictReader((LEAD2 / "stage3_raw_haproh_segments.tsv").open(encoding="utf-8", newline=""), delimiter="\t"))

    specs = [
        ("lead1", "I32545_Rostovka", seg1, ["I32545"], 0.0, "Focal Rostovka grave 5"),
        ("lead1", "Tatarka_Hill_4ind", seg1, ["I20305", "I20549", "I10998", "I20547"], 0.0, "Focal Tatarka-Hill pedigree (4 individuals)"),
        ("lead1", "Rostovka_plus_Tatarka_5ind", seg1, ["I32545", "I20305", "I20549", "I10998", "I20547"], 0.0, "Combined Yakutia_LNBA focal set"),
        ("lead1", "I20528_Chuiya_SakhaBA", seg1, ["I20528"], 0.0, "3,280.4 km Yakutia_LNBA negative control (empirical ceiling 85.95 cM >=12 cM)"),
        ("lead1", "I20309_SosnoviyMys2_Glazkovo", seg1, ["I20309"], 0.0, "Irkutsk Glazkovo negative control"),
        ("lead1", "I23448_Ogonyok_Belkachi", seg1, ["I23448"], 0.0, "Sakha Belkachi negative control"),
        ("lead2", "KK1_KotiasMeso", seg2, ["KK1"], 0.0, "Kotias Klde Mesolithic focal (12.4x WGS)"),
        ("lead2", "NEO281_KotiasMeso", seg2, ["NEO281"], 0.0, "Kotias Klde Mesolithic focal (4.0x WGS)"),
        ("lead2", "KK1_plus_NEO281_KotiasMeso", seg2, ["KK1", "NEO281"], 0.0, "Joint Kotias Klde Mesolithic CHG deme (dt=0 gens)"),
        ("lead2", "KK1_plus_NEO281_dt100yr", seg2, ["KK1", "NEO281"], 3.5, "Joint Kotias Klde Mesolithic CHG deme with 100-yr (3.5-gen) separation"),
        ("lead2", "KK1_plus_NEO281_vs_SATP_dt3600yr", seg2, ["KK1", "NEO281"], 125.0, "Temporal separation control (~3,600 yr / 125 gens to SATP)"),
        ("lead2", "KK1_plus_NEO281_vs_NEO283_dt15800yr", seg2, ["KK1", "NEO281"], 550.0, "Temporal separation control (~15,800 yr / 550 gens to NEO283)"),
        ("lead2", "SATP_SatsurbliaUP", seg2, ["SATP"], 0.0, "Satsurblia Late UP control (1.05x WGS)"),
        ("lead2", "NEO283_KotiasUP", seg2, ["NEO283"], 0.0, "Kotias Klde UP same-cave control (0.73x WGS)"),
        ("lead2", "All4_CHG_UP", seg2, ["KK1", "NEO281", "SATP", "NEO283"], 0.0, "All four Georgian CHG/UP genomes pooled"),
    ]
    rows = []
    for lead, group, segs, samps, t_shift, note in specs:
        ne, ci_lo, ci_hi, obs = fit_ne_haproh(segs, samps, t_min=3)
        e4 = exp_blocks(ne, 0.04, t_min=4, t_shift=t_shift)
        e8 = exp_blocks(ne, 0.08, t_min=4, t_shift=t_shift)
        e12 = exp_blocks(ne, 0.12, t_min=4, t_shift=t_shift)
        e16 = exp_blocks(ne, 0.16, t_min=4, t_shift=t_shift)
        lam12 = 4.0 * e12[0]
        p_ge3 = 1.0 - sum(math.exp(-lam12) * (lam12 ** k) / math.factorial(k) for k in range(3))
        p_ge4 = 1.0 - sum(math.exp(-lam12) * (lam12 ** k) / math.factorial(k) for k in range(4))
        rows.append(dict(
            lead=lead, group=group, n_individuals=len(samps),
            roh_n_4_8=obs[0], roh_n_8_12=obs[1], roh_n_12_20=obs[2], roh_n_ge20=obs[3],
            mle_ne=round(ne, 1), ci95_ne_lo=round(ci_lo, 1), ci95_ne_hi=round(ci_hi, 1),
            t_shift_gens=t_shift,
            exp_4pair_sum4_cm=round(4.0 * e4[1], 1),
            exp_4pair_sum8_cm=round(4.0 * e8[1], 1), exp_4pair_n8=round(4.0 * e8[0], 2),
            exp_4pair_sum12_cm=round(4.0 * e12[1], 1), exp_4pair_n12=round(4.0 * e12[0], 2),
            exp_4pair_sum16_cm=round(4.0 * e16[1], 1), exp_4pair_n16=round(4.0 * e16[0], 2),
            prob_n12_ge3=round(p_ge3, 4), prob_n12_ge4=round(p_ge4, 4),
            notes=note,
        ))
    with out_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


def build_inputs_tsv(out_path: Path) -> list[dict]:
    rows = [
        dict(
            input_id="v66.p1_1240K.aadr.PUB.anno",
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes="13443726",
            sha256="4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a",
            notes="Public AADR v66.p1 annotation table (identity, sex, uniparentals, dates, published family relations)",
        ),
        dict(
            input_id="v66.p1_2M_compatibility.aadr.patch.PUB.snp",
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes="78342453",
            sha256="8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
            notes="1,243,531 autosomal GRCh37 SNP map",
        ),
        dict(
            input_id="v66.p1_2M_compatibility.aadr.patch.PUB.ind",
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes="1017856",
            sha256="90f4afa19115bcbacc65ad5c4cf149a80cf8b9cd7d622cf0591da64ff0e3fe8b",
            notes="AADR v66.p1 2M individual index",
        ),
    ]
    for prov_path in (LEAD1 / "stage3_provenance.tsv", LEAD2 / "stage3_provenance.tsv"):
        with prov_path.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cit = STUDY_CITATIONS[r["study"]]
                rows.append(dict(
                    input_id=f"{r['run_accession']}_{r['sample_id']}",
                    public_source_accession=f"{cit} [{r['source']}]",
                    size_bytes=r["size_bytes"],
                    sha256=r["sha256"],
                    notes=f"{r['lead']} {r['role']} ({r['genetic_id']}); md5={r['md5']}; {r['n_contigs']} contigs; {r['url']}",
                ))
    with out_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["input_id", "public_source_accession", "size_bytes", "sha256", "notes"],
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True,
                    help="Path to genetic-networks release directory (e.g. current)")
    ap.add_argument("--out-evidence", type=Path, default=OUT / "evidence_layer.jsonl")
    ap.add_argument("--out-supplemental", type=Path, default=OUT / "supplemental_lineages.tsv")
    ap.add_argument("--out-ne", type=Path, default=OUT / "stage3_small_deme_ne_calibration.tsv")
    ap.add_argument("--out-inputs", type=Path, default=OUT / "inputs.tsv")
    args = ap.parse_args()

    ne_rows = build_small_deme_ne_table(args.out_ne)
    inp_rows = build_inputs_tsv(args.out_inputs)

    people: dict[str, dict] = {}
    for ln in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(ln)
        if r.get("kind") == "person":
            people[r["id"]] = r

    mem = {
        r["id"]: r
        for r in csv.DictReader((args.registry / "membership.tsv").open(encoding="utf-8"), delimiter="\t")
    }
    holds: set[tuple[str, str]] = set()
    for ln in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(ln)
        if r.get("kind") == "arm" and r.get("evidence") == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    with (LEAD1 / "stage3_ibd_tracts.tsv").open(encoding="utf-8", newline="") as f:
        ibd_rows = list(csv.DictReader(f, delimiter="\t"))

    header = dict(
        kind="evidence_layer",
        schema=1,
        name="Study 65 Stage-3 diploid GLIMPSE2/ancIBD (>=12 cM) Tatarka-Hill pedigree rescue and Seima-Turbino / Kotias Klde resolution",
        build="GRCh37",
        min_cm="4",
        map_id="grch37_1240k_std",
    )

    touched_people: set[str] = set()
    link_rows: list[dict] = []
    arm_rows: list[dict] = []
    seen_spans: set[tuple] = set()

    for pair_key, a_raw, b_raw, ref_prefix, arm_src, markers in PAIR_SPECS:
        a, b = sorted((a_raw, b_raw))
        assert (a, b) not in holds, f"Held pair {(a, b)}"
        for who in (a, b):
            assert who in people and not people[who]["reserved"], f"Invalid endpoint {who}"
            cur_map = mem[who].get("map_id", "")
            assert cur_map in ("", "grch37_1240k_std"), f"Map conflict {cur_map!r} on {who}"
            touched_people.add(who)

        tracts = [
            r for r in ibd_rows
            if r["pair"] == pair_key
            and r["engine"] == "ancIBD_v0.8"
            and r["chrom"] != "X"
            and float(r["len_cm"]) >= 12.0
            and float(r["snps_per_cm"]) >= 220.0
        ]
        tracts.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"])))
        assert tracts, f"No qualifying >=12 cM tracts for {pair_key}"

        for idx, r in enumerate(tracts, 1):
            ch = int(r["chrom"])
            sbp, ebp = int(r["start_bp"]), int(r["end_bp"])
            scm, ecm = norm_cm(r["start_cm"]), norm_cm(r["end_cm"])
            assert 1 <= ch <= 22 and 0 < sbp < ebp and float(scm) < float(ecm)
            assert float(ecm) - float(scm) >= 12.0 - 0.02
            k = (a, b, ch, sbp, ebp, scm, ecm)
            assert k not in seen_spans, f"Duplicate span {k}"
            seen_spans.add(k)
            link_rows.append(dict(
                kind="link", a=a, b=b,
                span=[ch, sbp, ebp, scm, ecm],
                ref=f"{ref_prefix}/{a}_{b}_c{ch}_t{idx}",
            ))

        arm_rows.append(dict(
            kind="arm", a=a, b=b, evidence="screen_segment", copy="unknown",
            markers=markers, parent="unknown", detection=None, source=arm_src,
        ))

    check_rows = []
    for who in sorted(touched_people):
        p = people[who]
        row = dict(kind="person_check", id=who, assay=p["assay"])
        if p.get("master_id"):
            row["master_id"] = p["master_id"]
        check_rows.append(row)

    arm_rows.sort(key=lambda r: (r["a"], r["b"]))
    records = [header, *check_rows, *link_rows, *arm_rows]
    args.out_evidence.parent.mkdir(parents=True, exist_ok=True)
    args.out_evidence.write_text("".join(encode(r) + "\n" for r in records), encoding="utf-8")

    # Export canonical 21-column supplemental mtDNA table for blank-archive I10998.AG (C4b1)
    mt_path = LEAD1 / "stage3_mt_haplogrep3.tsv"
    mt_sha = hashlib.sha256(mt_path.read_bytes()).hexdigest()
    mt_rows = {
        r["sample_id"]: r
        for r in csv.DictReader(mt_path.open(encoding="utf-8", newline=""), delimiter="\t")
    }
    i10998_mt = mt_rows["I10998"]
    assert i10998_mt["hg3_haplogroup"] == "C4b1"
    i10998_p = people["I10998.AG"]
    assert i10998_p["master_id"] == "I10998" and i10998_p["assay"] == "1240k"
    n_tot = int(i10998_mt["n_polys"])
    rem_items = [x for x in i10998_mt["remaining_polys"].split(")") if x.strip()]
    n_rem = len(rem_items)
    n_found = n_tot - n_rem
    n_not_found = len([x for x in i10998_mt["not_found_polys"].split() if x.strip()])
    assert n_found == 38 and n_rem == 2 and n_not_found == 2

    supp_rows = [
        dict(
            genetic_id="I10998.AG",
            master_id="I10998",
            system="mt",
            assay=i10998_p["assay"],
            method="markers",
            branch=i10998_mt["hg3_haplogroup"],
            tree="PhyloTree",
            version="17.3",
            resolution="NUMT-masked BAM consensus (HaploGrep 3 phylotree-rcrs@17.3; 0/16,252 clean diffs vs I20305.AG C4b1 sharing private 16390A)",
            support="supported",
            flags="[]",
            source_accession="PRJEB86428 doi:10.1038/s41586-025-09189-3 (Study 65 lead1/stage3_mt_haplogrep3.tsv)",
            source_run="ERR14936915",
            source_sha256=mt_sha,
            build="rCRS",
            orientation="forward",
            supporting_ref=f"stage3_mt_haplogrep3.tsv:I10998:found_polys({n_found})",
            conflicting_ref=f"stage3_mt_haplogrep3.tsv:I10998:remaining_polys({n_rem})",
            missing_ref=f"stage3_mt_haplogrep3.tsv:I10998:not_found_polys({n_not_found})",
            callable_ref=(
                f"stage3_mt_haplogrep3.tsv:I10998:pct_ge2x={i10998_mt['mt_cov_ge2_pct']}%;"
                f"reads={i10998_mt['mt_reads']};cov={i10998_mt['mt_mean_depth']}x;qual={i10998_mt['hg3_quality']}"
            ),
            qc_tier="HIGH",
        )
    ]
    with args.out_supplemental.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SUPP_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(supp_rows)

    n_pairs = len({(r["a"], r["b"]) for r in link_rows})
    print(f"Wrote {args.out_ne}: {len(ne_rows)} small-deme Ne calibration rows")
    print(f"Wrote {args.out_inputs}: {len(inp_rows)} public input rows")
    print(
        f"Wrote {args.out_evidence}: {len(check_rows)} person_check, {len(link_rows)} links "
        f"across {n_pairs} pairs, {len(arm_rows)} arms"
    )
    print(f"Wrote {args.out_supplemental}: {len(supp_rows)} supplemental mtDNA row (I10998.AG -> C4b1)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
