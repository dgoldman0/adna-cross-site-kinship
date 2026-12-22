# Study 32 Design — Roman and Visigothic Iberia Cross-Site Kinship, Lucena Reference Contrasts, and Release Integrity Audit (`32_roman_iberia/`)

## Research Scope

This study integrates the newly released `Carrión et al. Cell 2026` Roman and Visigothic Iberian dataset (`doi:10.7910/DVN/GWLYLA`, `doi:10.1016/j.cell.2026.09.052`, `243` rows on `1,233,013` autosomal/sex `1240k` SNPs) with all passing Roman, Late Antique, and Early Medieval Iberian burials in `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, `-200` to `1000 CE`, `Spain` and `Portugal`) to conduct three pre-registered public analyses:

1. **Part 1 — Roman and Visigothic Iberia Cross-Site Kinship Network (`~290–300` focal individuals across `40+` sites):**
   - Evaluates all within-site and cross-site pairs using the `03_adaptive_kinship` framework (`adaptive.cross_fit`, `apply_quality`, `regional_fit`, `20`-seed marker-priority stability with forward/reverse pair-schedule replay, and window ref/alt balance) on both a primary `focal + Mediterranean reference` fit (`Iberia_IA`, `Italy_Imperial_Rome`, `WestAnatolia_Roman_Byzantine`) and an independent `focal_only` sensitivity fit.
   - Benchmarks recovery against all published `Carrión et al. 2026` family clusters (including the `18`-member `Coracho Basilica Family A` in Lucena, Córdoba and the `~570 km` cross-site `Blanes × L'Hostalot-Ildum Family A` pair `I22103 × I23273`) and all documented `AADR v66.p1` Roman/Late Antique Iberian relative pairs.
   - Hunts for unrecorded within-site and cross-site biological relatives across the merged `Carrión 2026 + AADR v66.p1` Iberian corpus, applying strict duplicate-skeleton guards, scoped distant-kinship auditing (`4`-way `fwd/rev × all/TV` un-gated Stage-2 pHMM `>= 12 cM`, `22`-chromosome LOCO jackknife, `pedigree_model` spans, `6`-class substitution audits), unordered `152`-history joint trios (`Genetic Kinship 0.2.1`) on connected clusters, and cross-panel uniparental lineage checks against the live `9`-panel `genetic-networks` release (`cdffac3f...`).
2. **Part 2 — Lucena (`Cortijo Coracho Basilica`, `400–540 CE`) Eastern Mediterranean `f4` Symmetry Benchmark:**
   - Evaluates the `13` family-pruned Lucena burials (`I35949` representing `Coracho Basilica Family A`, plus `12` unrelated Lucena burials) against `19` Iron Age Iberians (`Iberia_IA`), `24` Roman/Byzantine western Anatolians (`WestAnatolia_Roman_Byzantine`), and `7` Imperial Italians (`4` Levant-shifted `R42, R70, R1547, R1550` vs. `3` Anatolia/Caucasus-shifted `R67, R68, R1551`) across `~1,150k` autosomal `1240k` SNPs (`5 cM` weighted block jackknife, all SNPs and transversions, leave-one-individual-out omissions, and release-version sensitivity subsets).
3. **Part 3 — Forensic Release-versus-Publication and ENA BAM Audit (`Carrión et al. 2026` & `I36197` / `ERR18053091`):**
   - Audits autosomal SNP call counts across all `243` individuals in `Roman_Visigoth_Iberia.geno` against published counts in `Table S1A` (`mmc3.xlsx`), flagging any library whose released coverage exceeds its published marker count by `>= 1.5×`.
   - Audits the smallest retained Lucena ENA alignment (`I36197.bam`, `ERR18053091`) directly at all `1,233,013` `1240k` positions via `samtools mpileup`, measuring exact BAM coverage versus released genotype calls and high-quality transversion concordance/discordance.

## Pre-Registered Inclusion Rules, Controls, and Guards

- **Focal inclusion (`32_roman_iberia`):**
  - From `Carrión et al. 2026` (`Roman_Visigoth_Iberia.{geno,snp,ind}` + `Table S1A`): all `Roman_Visigoth` (non-excluded) individuals with `>= 50,000` actual autosomal `1240k` genotype calls, retaining all published kinship members (`>= 50k` calls) so positive controls are never dropped.
  - From `AADR v66.p1`: all `ASSESSMENT == PASS`, non-damage-restricted (`not _d`), `Spain` or `Portugal` burials with mean date `-200` to `1000 CE` and `>= 50,000` autosomal `1240k` calls.
  - **Strict cross-release deduplication:** Whenever a `Master ID` appears in both `Carrión 2026` (including `_enhanced` suffixes such as `I4055_enhanced`, `I12030_enhanced`, `I12032_enhanced`, `I12033_enhanced`, `I12164_enhanced`, `I3583_enhanced`, plus `I18198`, `I12031`) and `AADR v66.p1`, retain the single highest-coverage representation and record the exact cross-release genotype concordance in `outputs/release_audit.tsv`.
- **Identity & duplicate-skeleton hold:** Every pair undergoes a `22`-autosome normalized mismatch audit (`identity.tsv`); pairs with `observed < 22` chromosomes or `maximum <= 0.65` are placed on `identity_hold` before biological interpretation.
- **Discovery & validation gates:**
  - Ordinary adaptive trigger: `ratio <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`, reproducible `>= 11/20` marker-priority votes in forward and reverse schedule replay, both-allele (`ref`/`alt`) window balance, and chronological compatibility (`date_gap_yr <= 180`).
  - Cross-site candidate review (`>= 10 km`): any focal–focal pair with `z >= 3.5` and `z_tv >= 2.0` enters stability and full forensic auditing (`4`-way Stage-2 pHMM, `22`-chr LOCO, `pedigree_model`, `6`-class substitutions).
  - Scoped distant-kinship review (`03_adaptive_kinship/followup/` rules): within-site (`< 10 km`, `overlap >= 100k`, `z >= 2.5`, `z_tv >= 2.0`) and open-triangle cluster-closing edges (`A–C` sharing a flagged neighbor `B`).
- **Registry portability:** Export standalone `outputs/panel.jsonl` (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`) and `outputs/evidence.jsonl` exclusively for qualifying ordinary pairs passing all identity, stability, both-allele, and date gates (keeping distant research leads and held duplicates outside `panel.jsonl`).
- **Identifiability bounds:** Single-SNP `f4` contrasts at Lucena measure relative allele sharing against the chosen reference groups and do not assign individual birthplaces or community identity. Pseudo-haploid kinship detection attenuates below `~100k` overlapping SNPs and beyond fourth–fifth degree relatedness.

## Execution Notes

- `AADR v66.p1` `2M` compatibility (`1,243,531` SNPs) intersects `Carrión et al. 2026` (`1,233,013` `1240k` SNPs) at `711,580` exact-allele positions (`0` allele flips), which serves as the unified autosomal kinship and Lucena `f4` marker grid (`643,679` jointly polymorphic positions on the narrow contrast; `540,211` on the broad contrast).
- `I27836` is absent from `AADR v66.p1`, so the `Iberia_IA` reference group comprises the `18` present `Iberia_IA` burials.
- Cross-release genotype concordance is recorded in `outputs/cross_release_concordance.tsv`, the `I36197.bam` (`ERR18053091`) pileup uses single-pass `pysam` over all `1,150,639` autosomal `1240k` SNPs (`outputs/i36197_bam_audit.tsv`), `panel.jsonl` enforces `date_gap_yr == 0` matching Study 15 conventions, and the cross-panel lineage comparison runs against the current pinned `9`-panel release `90042b3ae9d3e817741ef9403e4c7defb685eb3bba69ca3a077390c905d51943` (`1,160` people).
