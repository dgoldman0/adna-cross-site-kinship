# Study 66 — Historical Metadata Unification, Directed Pedigree Audit & Named Historical Genomes (`66_historical_metadata_and_pedigrees`)

## Status & Takeaway (Phase 1 Zero-Compute Audit Complete; Phase 2 Compute Paused)

Phase 1 completes the pre-registered design ([DESIGN.md](DESIGN.md)), persistent tracker ([PROGRESS.md](PROGRESS.md)), and zero-compute metadata audit across all `13,713` profiles in `genetic-networks` release `d161a081` without running any genotype-matrix or remote compute (paused pending concurrent toolkit speed optimizations).

Three concrete findings emerged before touching a single genotype file:

1. **`AADR v66.p1` `Family relations` frequently sorts `ID1:ID2` alphabetically rather than parent-first — making naive string-order parsing unsafe:** Across `452` parsed parent–child pairs inside the network ([outputs/parent_child_metadata_audit.tsv](outputs/parent_child_metadata_audit.tsv)), **`47`** opposite-sex pairs have `ID1` and `ID2` inverted relative to their molecular sexes (and all `26/26` testable reversed `mother-son` pairs show exact mtDNA concordance once reversed, with `0` conflicts). Equally important, **`17`** same-sex pairs (`father-son` / `mother-daughter`, predominantly in Hungarian Avar *Rákóczifalva* and *KFJ*) flag impossible `parent_died_infant`, `parent_died_under_12`, or `DATE_INVERTED` orders under raw AADR string order. Accordingly, our pre-registered promotion rule prohibits orienting same-sex parent–child pairs (`146` pairs currently needing external orientation) from AADR string order alone without osteological age-at-death, non-overlapping radiocarbon bounds, source-paper pedigree tables, or 3-way copy constraints.
2. **Metadata-only screening immediately isolates `3` uniparental transmission conflicts, `2` self-contradictory AADR pairs, `1` held pair, and `927` missing `pedigrees.jsonl` sex labels:**
   - Uniparental conflicts quarantined for Phase 2 review: `LAK002.AG × LAK009.AG` (*England_Saxon*, stated `father-son`, Y-DNA `I-Z58` vs. `R-S16185`), `I14782.AG × I14784.SG` (*Turkey_MBA*, stated `father-son`, `E-FTA62411` vs. `E-BY69481`), and `I18695.AG × I21827.AG` (*Hungary_MN_AVK*, stated `mother-son`, mtDNA `K1a24` vs. `K1a1`).
   - Self-contradictory AADR rows on opposite endpoints: `I10565.AG × I6712.AG` (*Afanasievo*) and `MGS016.AG × MGS314.AG` (*Mödling* Avar).
   - Held pair fail-closed blocked: `ldo249.SG × ldo048.SG` (*roman_iberia* hold + `parent_died_under_12`).
   - `433` non-held, non-directed pairs sit ready in [outputs/compute_queue_first_degree.tsv](outputs/compute_queue_first_degree.tsv) for Phase 2 `adaptive_kinship.first_degree_review`.
3. **Unified profile inventory, flagship components & historical-era coverage gaps are fully mapped:**
   - [outputs/unified_historical_profiles.tsv](outputs/unified_historical_profiles.tsv) and [outputs/profile_field_coverage.tsv](outputs/profile_field_coverage.tsv) unify all `13,713` canonical profiles across `41` panels (`12,292` AADR + `1,421` non-AADR; `2,824` osteological ages parsed; `927` missing `pedigrees.jsonl` `sex` entries inventoried).
   - [outputs/top_components_dossier_queue.tsv](outputs/top_components_dossier_queue.tsv) ranks `104` connected components with `>= 5` people for historical dossier curation.
   - [outputs/out_of_network_historical_aadr.tsv](outputs/out_of_network_historical_aadr.tsv) catalogs `871` remaining `>= 1200 BCE` `Pass >= 20k` AADR genomes (`186` duplicate Master IDs already represented in-network; `685` genuinely unscreened historical candidates led by *Wang/Hofmanová 2025* Austria Avar [`104`], *Barrie 2024* Medieval/Early Modern Denmark [`66`], *Maróti 2022* Early Árpádian Hungary [`20`], *Gnecchi-Ruscone 2024* Hungarian Avar [`21`], and *Gyuris 2025* Medieval Russia [`19`]), complementing the external public dynastic queue (`PRJEB78346` Piast Dynasty, `PRJNA490697` Árpád / King Béla III, Hunyadi, Rurikids, `PRJEB43107`/`PRJEB71912` Bishop Peder Winstrup) in [DESIGN.md](DESIGN.md).

## Phase 1 Audit Summary

| Parent–Child Audit Bucket | Pairs | Orientation Breakdown | Phase 2 Action |
|---|---:|---|---|
| `CLEAN_READY_FOR_COMPUTE` | `349` | `183` opp-sex; `29` same-sex age/date-backed; `137` same-sex needing paper/trio orientation | `first_degree_review` (+ orientation check for `137`) |
| `REVERSED_AADR_ORDER_CANDIDATE` | `47` | `47` opp-sex (`26/26` testable mtDNA exact under reversed direction) | `first_degree_review` + paper confirmation of reversed order |
| `BIOLOGICAL_ANOMALY_REVIEW` | `23` | `17` same-sex inverted by infant/under-12 age or date; `3` opp-sex; `1` same-sex; `2` sex-incomplete | Paper + `first_degree_review` anomaly resolution |
| `ALREADY_DIRECTED_CLEAN` | `18` | `12` opp-sex; `6` same-sex | Already directed `parent_child` in `pedigrees.jsonl` |
| `CLEAN_NEEDS_PEDIGREE_SEX_SYNC` | `9` | `7` opp-sex; `1` same-sex age/date; `1` same-sex unoriented | Sync missing `sex` in `pedigrees.jsonl` + `first_degree_review` |
| `UNIPARENTAL_CONFLICT_REVIEW` | `3` | `LAK002×LAK009`, `I14782×I14784`, `I18695×I21827` | Quarantine; audit raw Y/mt + autosomal `first_degree_review` |
| `SELF_CONTRADICTORY_REVIEW` | `2` | `I10565×I6712`, `MGS016×MGS314` | Resolve contradictory AADR rows against source papers |
| `BLOCKED_HELD` | `1` | `ldo249.SG × ldo048.SG` | Fail-closed blocked (active `hold` in `roman_iberia`) |

## Verification

Run `python3 66_historical_metadata_and_pedigrees/verify.py` to validate all six Phase 1 TSVs, exact row invariants, fail-closed hold blocking, and zero hardcoded private paths.
