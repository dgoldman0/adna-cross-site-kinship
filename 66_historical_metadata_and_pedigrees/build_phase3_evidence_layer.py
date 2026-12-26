#!/usr/bin/env python3
"""Study 66 Phase 3 — Build strict Tier-1 `evidence_layer.jsonl`, `birth_date_overrides.tsv`,
`supplemental_lineages.tsv` (LAK009.AG direct BAM YFull I-Z58), and `inputs.tsv`.

Generates:
  1. `outputs/evidence_layer.jsonl`: `canonical-registry-v1` `role: evidence` layer
     promoting the 384 strict Tier-1 directed `parent_child` arms (`PROMOTE_DIRECTED_PC`)
     from `outputs/module_a1_final_disposition.tsv`, with `person_check` assertions for
     all 509 endpoint individuals and zero new coordinate `link` rows (leaving all
     coordinate `map_id` memberships unchanged).
  2. `outputs/birth_date_overrides.tsv`: audited 15-row correction table for upstream
     AADR v66.p1 calendar-date typos (`outputs/birth_date_typo_audit.tsv`), formatted
     for release-bound Discovery `--dates` overrides.
  3. `outputs/supplemental_lineages.tsv`: canonical 21-column BAM-recovered Y-DNA
     supplemental table for `LAK009.AG` (`ENA:PRJEB54899` / `ERR10036376`), confirming
     `I-Z58` (`YFull 12.03`) matching father `LAK002.AG` and refuting AADR's erroneous
     auto-Y call `R-S16185`.
  4. `outputs/inputs.tsv`: SHA-256 provenance manifest for Study 66's public inputs.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def read_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def encode_json(obj: dict) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# Audited calendar corrections for all 15 upstream AADR v66.p1 date typos
# (including PCA0156.SG confirmed Poland_Markowice_MA 850-1050 CE in Stolarek et al. Genome Biol 2023).
DATE_OVERRIDES: list[dict[str, str]] = [
    dict(person="C4265.AG.SG", kind="burial", early="950", late="1050", age_min="0", age_max="100",
         primary_panel="xinjiang", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: AADR BCE-for-CE typo (950-1050 CE; BP=950, mean_ce=1000)"),
    dict(person="C4776.AG", kind="burial", early="-2456", late="-2298", age_min="0", age_max="100",
         primary_panel="east_asia_tibet_sw", error_class="AADR_CALBCE_EXTRA_DIGIT_TYPO",
         source="Study 66 birth_date_typo_audit: AADR extra-digit typo 24562->2456 calBCE (3890+-20 BP, mean_ce=-2383)"),
    dict(person="I16251.AG", kind="burial", early="-500", late="-50", age_min="0", age_max="100",
         primary_panel="medieval_mediterranean", error_class="AADR_MEAN_BP_ERROR_TEXT_CORRECT",
         source="Study 66 birth_date_typo_audit: AADR Date mean BP=525 typo; full text 500-50 BCE is authoritative"),
    dict(person="IMA001.AG", kind="burial", early="-50", late="150", age_min="0", age_max="100",
         primary_panel="siberia_far_east", error_class="AADR_MEAN_BP_DROPPED_DIGIT_TEXT_CORRECT",
         source="Study 66 birth_date_typo_audit: AADR Date mean BP=900 dropped-digit typo; full text 50 BCE - 150 CE is authoritative"),
    dict(person="PCA0156.SG", kind="burial", early="850", late="1050", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Stolarek et al. Genome Biol 2023 Poland_Markowice_MA 850-1050 CE (AADR BCE-for-CE typo)"),
    dict(person="PCA0426.SG", kind="burial", early="1000", late="1200", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: AADR BCE-for-CE typo (1000-1200 CE; BP=850, mean_ce=1100)"),
    dict(person="RKC012.AG", kind="burial", early="650", late="800", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 650-800 CE (AADR BCE-for-CE typo)"),
    dict(person="RKC021.AG", kind="burial", early="650", late="800", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 650-800 CE (AADR BCE-for-CE typo)"),
    dict(person="RKC033.AG", kind="burial", early="650", late="800", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 650-800 CE (AADR BCE-for-CE typo)"),
    dict(person="RKC038.AG", kind="burial", early="650", late="800", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 650-800 CE (AADR BCE-for-CE typo)"),
    dict(person="RKF071.AG", kind="burial", early="550", late="650", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 550-650 CE (AADR BCE-for-CE typo)"),
    dict(person="RKF074.AG", kind="burial", early="600", late="650", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 600-650 CE (AADR BCE-for-CE typo)"),
    dict(person="RKF148.AG", kind="burial", early="600", late="650", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 600-650 CE (AADR BCE-for-CE typo)"),
    dict(person="RKF152.AG", kind="burial", early="650", late="800", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 650-800 CE (AADR BCE-for-CE typo)"),
    dict(person="RKF172.AG", kind="burial", early="550", late="650", age_min="0", age_max="100",
         primary_panel="carpathian_migration", error_class="AADR_FULL_DATE_BCE_FOR_CE_TYPO",
         source="Study 66 birth_date_typo_audit: Gnecchi-Ruscone Nature 2024 Rakoczifalva Avar 550-650 CE (AADR BCE-for-CE typo)"),
]


def main() -> int:
    profs = {r["genetic_id"]: r for r in read_tsv("unified_historical_profiles.tsv")}
    disp = read_tsv("module_a1_final_disposition.tsv")
    p2a = {
        tuple(sorted((r["pair_a"], r["pair_b"]))): r
        for r in read_tsv("phase2a_first_degree_global.tsv")
        if r["pair_kind"] == "audited_pc"
    }
    btypos = read_tsv("birth_date_typo_audit.tsv")

    promoted = [r for r in disp if r["phase3_action"] == "PROMOTE_DIRECTED_PC"]
    assert len(promoted) == 384, f"Expected 384 strict Tier-1 promoted pairs, got {len(promoted)}"

    people_ids = sorted({r["pair_a"] for r in promoted} | {r["pair_b"] for r in promoted})

    header = {
        "kind": "evidence_layer",
        "schema": 1,
        "name": "Study 66 Module A1 strict Tier-1 directed parent-child pedigrees (n=384)",
        "build": "GRCh37",
        "min_cm": "4",
        "map_id": "grch37_1240k_std",
    }
    lines = [encode_json(header)]

    for gid in people_ids:
        lines.append(encode_json({
            "kind": "person_check",
            "id": gid,
            "master_id": profs[gid]["master_id"],
        }))

    for r in sorted(promoted, key=lambda x: (x["pair_a"], x["pair_b"])):
        a, b = r["pair_a"], r["pair_b"]
        assert a < b
        par = r["final_parent"]
        assert par in (a, b)
        ov = int(p2a[(a, b)]["raw_ov_all"])
        assert ov >= 0
        src = f"Study 66 Module A1 ({r['autosomal_tier']}; {r['orientation_tier']})"
        lines.append(encode_json({
            "kind": "arm",
            "a": a,
            "b": b,
            "evidence": "parent_child",
            "parent": par,
            "copy": "unknown",
            "markers": ov,
            "detection": None,
            "source": src,
        }))

    ev_path = OUT / "evidence_layer.jsonl"
    ev_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Verify exact 1:1 coverage with birth_date_typo_audit.tsv
    audit_ids = {r["genetic_id"] for r in btypos}
    ov_ids = {r["person"] for r in DATE_OVERRIDES}
    assert audit_ids == ov_ids, f"Date override mismatch: {audit_ids ^ ov_ids}"
    write_tsv(
        OUT / "birth_date_overrides.tsv",
        sorted(DATE_OVERRIDES, key=lambda r: r["person"]),
        ["person", "kind", "early", "late", "age_min", "age_max", "primary_panel", "error_class", "source"],
    )

    # 3. Canonical 21-column supplemental_lineages.tsv for LAK009.AG (direct BAM YFull I-Z58)
    lak_path = read_tsv("lak009_yfull_path.tsv")
    lak_sum = json.loads((OUT / "lak009_yfull_summary.json").read_text(encoding="utf-8"))
    z58_rows = [r for r in lak_path if r["role"] == "path" and int(r["depth"]) <= 16]
    assert z58_rows and z58_rows[-1]["branch"] == "I-Z58"
    path_total = sum(int(r["n_snps_total"]) for r in z58_rows)
    path_cov = sum(int(r["n_snps_cov"]) for r in z58_rows)
    path_der = sum(int(r["n_der_snps"]) for r in z58_rows)
    path_anc = sum(int(r["n_anc_snps"]) for r in z58_rows)
    path_der_tv = sum(int(r["n_der_tv"]) for r in z58_rows)
    path_der_r = sum(int(r["der_reads"]) for r in z58_rows)
    path_anc_r = sum(int(r["anc_reads"]) for r in z58_rows)
    path_uncov = path_total - path_cov
    z58_tip = z58_rows[-1]
    assert int(z58_tip["n_der_snps"]) == 1 and int(z58_tip["der_reads"]) == 2 and int(z58_tip["anc_reads"]) == 0
    lak_prof = profs["LAK009.AG"]
    assert lak_prof["master_id"] == "LAK009" and lak_prof["primary_panel"] == "medieval_nw_europe"

    err10036376_sha256 = "9104329634ea7092e1ff661c7deb4846925df066fddab7289cf1a9c5747ff5aa"
    supp_cols = [
        "genetic_id", "master_id", "system", "assay", "method", "branch",
        "tree", "version", "resolution", "support", "flags",
        "source_accession", "source_run", "source_sha256",
        "build", "orientation", "supporting_ref", "conflicting_ref",
        "missing_ref", "callable_ref", "qc_tier",
    ]
    supp_rows = [{
        "genetic_id": "LAK009.AG",
        "master_id": lak_prof["master_id"],
        "system": "Y",
        "assay": "1240k",
        "method": "markers",
        "branch": "I-Z58",
        "tree": "YFull",
        "version": "12.03",
        "resolution": (
            "Direct BAM YFull pileup (GRCh37; I-Z58 confirmed on S244/Z58[2] + I-L121[2/2 TV,11r] + "
            "I1[59/61,202r] + I[66/67,212r]; refutes AADR auto-Y R-S16185 [0/50 R1, 0/16 R1b, 0/2 R-S16185]; "
            "single-read downstream L1450/Y3560[1] left conservative at I-Z58)"
        ),
        "support": "supported",
        "flags": "[]",
        "source_accession": "ENA:PRJEB54899 doi:10.1038/s41586-022-05247-2 (Study 66 lak009_yfull_path.tsv)",
        "source_run": "ERR10036376",
        "source_sha256": err10036376_sha256,
        "build": "GRCh37",
        "orientation": "forward",
        "supporting_ref": (
            f"lak009_yfull_path.tsv:LAK009.AG:der_snps={path_der};der_tv={path_der_tv};"
            f"der_reads={path_der_r};tip_der=1;tip_reads=2;I_L121_tv=2/2(11r);I1_der=59/61(202r)"
        ),
        "conflicting_ref": (
            f"lak009_yfull_path.tsv:LAK009.AG:path_anc_snps={path_anc};path_anc_reads={path_anc_r};"
            "R1_anc=50/50(198r);R1b_anc=16/16(35r);R_S16185_anc=2/2(9r)"
        ),
        "missing_ref": f"lak009_yfull_path.tsv:LAK009.AG:path_uncovered={path_uncov}",
        "callable_ref": (
            f"lak009_yfull_path.tsv:LAK009.AG:path_cov={path_cov}/{path_total};"
            f"yfull_covered={lak_sum['yfull_snps_covered']}/{lak_sum['yfull_snps_tested']};"
            f"mq30_rmdup_chry_reads={lak_sum['mq30_reads_scanned']};chry_cov_mean=2.68x"
        ),
        "qc_tier": "HIGH",
    }]
    write_tsv(OUT / "supplemental_lineages.tsv", supp_rows, supp_cols)

    # 4. Provenance inputs manifest
    inputs_rows = [
        dict(
            input_id="v66.p1_1240K.aadr.PUB.anno",
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            sha256="4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a",
            notes="Public AADR v66.p1 annotation table (read-only)",
        ),
        dict(
            input_id="genetic-networks/releases/d161a081/checksums.tsv",
            public_source_accession="genetic-networks canonical-registry-v1 release d161a081",
            sha256="d161a081d1996c69996ca11a00ab9d09109cf79f7b9546dd69ac3633483f0ad3",
            notes="Base 41-panel + 8-evidence-layer release audited by Study 66 Module A1",
        ),
        dict(
            input_id="ERR10036376.bam",
            public_source_accession="ENA:PRJEB54899 doi:10.1038/s41586-022-05247-2 (LAK009.A0101 uBAM, ENA MD5 33167e169c5621e1ce7a9c5a5947d0db)",
            sha256=err10036376_sha256,
            notes="22,165,863 unaligned 1240K reads; aligned to hs37d5 (bwa mem prefilter + bwa aln -l 1024 -n 0.01, MQ>=30, rmdup=100,639 chrY reads)",
        ),
    ]
    write_tsv(OUT / "inputs.tsv", inputs_rows, ["input_id", "public_source_accession", "sha256", "notes"])

    print(
        f"Wrote {ev_path.name} ({len(people_ids)} person_check, {len(promoted)} directed parent_child arms), "
        f"birth_date_overrides.tsv ({len(DATE_OVERRIDES)} overrides), "
        f"supplemental_lineages.tsv (1 row: LAK009.AG I-Z58, {path_der} der SNPs / {path_der_tv} TV / {path_der_r} reads), "
        f"and inputs.tsv ({len(inputs_rows)} inputs)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
