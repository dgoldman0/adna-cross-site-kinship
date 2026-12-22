# Study 34 Design — Roman and Late Antique Italy Cross-Site Kinship and Alpine Bridge (`34_roman_italy/`)

## Research Scope

This study analyzes all passing Roman, Late Antique, and Early Medieval burials from Italy in public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, `-200` to `1000 CE`, `>= 50,000` autosomal `1240k` SNPs) alongside contemporaneous Roman and Early Medieval Gaul (`France`, `-200` to `1000 CE`) and established Mediterranean background groups (`WestAnatolia_Roman_Byzantine`, `Iberia_IA`) to bridge the western (`32_roman_iberia/`) and eastern (`04_eastern_mediterranean/`) wings of the Mediterranean corridor:

1. **Part 1 — Roman and Late Antique Italy Cross-Site Kinship Network (`189` Italian burials across `43` sites):**
   - Evaluates all within-site and cross-site pairs using the `03_adaptive_kinship` framework (`adaptive.cross_fit`, `apply_quality`, `regional_fit`, `20`-seed marker-priority stability with forward/reverse pair-schedule replay, and window ref/alt balance) under both a primary `main` fit (`187` focal Italian burials + `2` Italian `med_anchor` burials already present in the live `mediterranean` panel + `36` Roman/Early Medieval Gaul burials + `24` Roman/Byzantine western Anatolians + `18` Iron Age Iberians = `267` genomes) and a pure Italian `focal_only` sensitivity fit (`189` genomes).
   - Benchmarks recovery against all `AADR v66.p1` documented Italian relative pairs across Collegno (`Amorim et al. 2018`), Corona Moltana (`Marcus et al. 2020`), Lilybaeum (`Ringbauer et al. 2025`), Sant'Imbenia (`Antonio et al. 2024`), Tarquinia (`Posth et al. 2021`), and Venosa (`Posth et al. 2021`).
   - Screens for unannotated within-site, intra-peninsular, Sicily/Sardinia maritime, and trans-Alpine (`Italy × Gaul`) biological relatives, applying `22`-autosome identity holds, scoped distant-kinship auditing (`4`-way `fwd/rev × all/TV` ungated Stage-2 pHMM `>= 12 cM`, `22`-chromosome LOCO jackknife, `pedigree_model` spans, `6`-class substitution audits), and unordered `152`-history joint trios (`Genetic Kinship 0.2.1`) across connected clusters.
2. **Part 2 — Registry Portability & Cross-Panel Lineage Integration:**
   - Exports standalone `outputs/panel.jsonl` (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`) and `outputs/evidence.jsonl` exclusively for the `187` focal Italian burials (`group == "focal"`), keeping the `2` Italian individuals already assigned to the live `mediterranean` regional panel (`R68.SG`, `VEN015.AG`) as `group == "med_anchor"` (scored in full in Study 34, excluded from `panel.jsonl` to preserve regional panel disjointness) and matching `review` strings for the `27` individuals shared exclusively with the `jewish` comparison background.
   - Compares all focal Y-chromosome and mtDNA placements against the live `10`-panel `genetic-networks` release (`5baabc1682f1870c73314012cdc4ab30120ff16dcfc6704e9db0b835a8a817d9`, `1,447` people, including `roman_iberia`) and extends `outputs/trees.tsv` for direct registry integration.

## Pre-Registered Inclusion Rules, Controls, and Guards

- **Italy inclusion (`189` unique `Master ID`s):**
  - Source: `AADR v66.p1` `2M` compatibility panel (`v66.p1_1240K.aadr.PUB.anno` + `v66.p1_2M_compatibility.aadr.patch.PUB.{ind,snp}` + `2M.geno.zst`).
  - Criteria: `Political Entity == "Italy"`, mean date `-200` to `1000 CE`, `is_pass` (`Pass`, `PROVISIONAL_PASS`, `MERGE_PASS`), non-damage-restricted (`not _d`), and `>= 50,000` autosomal `1240k` SNPs. When multiple libraries share a `Master ID`, retain the single highest-coverage passing representation.
  - Regional disjointness split: `R68` (`R68.SG`, ANAS necropolis) and `VEN015` (`VEN015.AG`, Venosa) are already primary members of the live `mediterranean` regional panel and are labeled `med_anchor` (`2` burials); the remaining `187` Italian burials form `focal`.
- **Contemporaneous bridge & background groups (`78` unique `Master ID`s):**
  - `ref_gaul`: `Political Entity == "France"`, mean date `-200` to `1000 CE`, `is_pass`, non-damage-restricted, `>= 50,000` autosomal `1240k` SNPs (`36` burials) — serves both as western European adaptive background and as a direct Alpine cross-border kinship screen (`focal_gaul`).
  - `ref_west_anatolia`: `24` Roman/Byzantine western Anatolians (`WEST_ANATOLIA_IDS`, identical to Study 32).
  - `ref_iberia_ia`: `18` Iron Age Iberians (`IBERIA_IA_IDS` present in `AADR v66.p1`, identical to Study 32).
- **Identity & duplicate-skeleton hold:** Every pair undergoes a `22`-autosome normalized mismatch audit (`identity.tsv`); pairs with `observed < 22` chromosomes or `maximum <= 0.65` are placed on `identity_hold` before biological interpretation.
- **Discovery & validation gates:**
  - Ordinary adaptive trigger: `ratio <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`, reproducible `>= 11/20` marker-priority votes in forward and reverse schedule replay, both-allele (`ref`/`alt`) window balance, and chronological compatibility (`date_gap_yr == 0` for `panel.jsonl` export, matching Studies 15 and 32).
  - Cross-site (`>= 10 km`) & cross-border (`Italy × Gaul`) candidate review: any pair with `z >= 3.5` and `z_tv >= 2.0` enters 20-seed stability and full distant-kinship auditing (`4`-way Stage-2 pHMM, `22`-chr LOCO, `pedigree_model`, `6`-class substitutions).
  - Scoped within-site distant review: within-site (`< 10 km`, `overlap >= 100k`, `z >= 2.5`, `z_tv >= 2.0`) and open-triangle cluster-closing edges (`A–C` sharing a triggered neighbor `B`).
- **Identifiability bounds:** Pseudo-haploid adaptive screening attenuates below `~100k` overlapping SNPs and beyond fourth–fifth degree relatedness. Uniparental haplotype sharing indicates shared paternal or maternal ancestry across potentially many centuries and is not by itself evidence of close autosomal kinship.
