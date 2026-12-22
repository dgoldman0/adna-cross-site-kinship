# Study 04 — Roman and Byzantine Anatolia, Levant, and North Africa Cross-Site Kinship (`04_eastern_mediterranean/anatolia/`)

## Research Scope

This study executes Phase 3 of the contiguous Roman and Late Antique Mediterranean corridor (`200 BCE–1000 CE`), connecting `04_eastern_mediterranean/balkans/` eastward across Roman and Byzantine Anatolia (`Turkey`), Roman and Byzantine Levant (`Lebanon`, `Syria`), and Roman North Africa (`Algeria`) using public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, `2M` compatibility panel):

1. **Part 1 — Full Roman & Byzantine Anatolia, Levant, and North Africa Adaptive Kinship Network (`82` burials across `24` sites):**
   - Evaluates all within-site and cross-site pairs among all passing, non-damage-restricted `-200..1000 CE` burials (`>= 50,000` autosomal `1240k` SNPs) from Turkey (`62`), Lebanon (`14`), Algeria (`3`), and Syria (`3`) under both a primary `main` fit (`82` East Med/North Africa + Bronze/Iron Age Levant background + `Iberia_IA` + Roman/Early Med Gaul) and an internal `focal_only` sensitivity fit (`82` East Med/North Africa only).
   - Benchmarks recovery against all `AADR v66.p1` documented relative pairs in the window, including the `İznik-Basilica` trio (`I8366, I8367, I8368`, Lazaridis et al. 2022), `Samantaş` (`I20264 × I20265`), `Ej-Jaouze Tombs` (`R12229 × R12233`, `R12245 × R12246`, Antonio et al. 2024), and `Qornet ed-Deir` (`QED-2 × QED-7`, `med_anchor`, Haber et al. 2020), while screening for unannotated within-site and cross-site relatives across Anatolia, the Levant, and North Africa.
2. **Part 2 — Registry Portability & Cross-Panel Lineage Integration (`12`-Panel Release `a5cd5236...`):**
   - Preserves strict regional panel disjointness by scoring `3` burials already owned by `mediterranean` (`NEV021.AG`, `QED-2.SG`, `QED-7.SG`) as `group == "med_anchor"` (scored in full alongside focal burials, excluded from `panel.jsonl`), while matching exact `review` strings for the `12` profiles shared exclusively with the `jewish` comparison panel (`0` active links or pedigree arms in `jewish`).
   - Exports standalone `outputs/panel.jsonl` (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`) and `outputs/evidence.jsonl` exclusively for the `79` focal burials (`group == "focal"`).
   - Compares all `79` focal uniparental lineages against the live `12`-panel release (`a5cd5236...`, `1,765` people, including `roman_iberia`, `roman_italy`, and `roman_balkans`) and extends `04_eastern_mediterranean/balkans/outputs/trees.tsv` into `outputs/trees.tsv`.

## Pre-Registered Inclusion Rules, Controls, and Guards

- **East Med / North Africa inclusion (`82` unique `Master ID`s):**
  - Source: `AADR v66.p1` `2M` compatibility panel (`v66.p1_1240K.aadr.PUB.anno`, `v66.p1_2M_compatibility.aadr.patch.PUB.{ind,snp}`, `2M.geno.zst`).
  - Criteria: `Political Entity` in `{Turkey, Lebanon, Syria, Algeria, Tunisia, Egypt, Israel, Jordan, Cyprus, Libya, Morocco}`, mean date `-200` to `1000 CE`, `is_pass`, non-damage-restricted (`not _d`), and `>= 50,000` autosomal `1240k` SNPs, retaining the highest-coverage passing representation per `Master ID`.
  - Ownership split: `NEV021`, `QED-2`, `QED-7` (`med_anchor`, `3`); remaining `79` burials (`focal`). All `82` are scored together in `main` and `focal_only`.
- **Background reference groups:** `ref_levant_ba` (passing Bronze/Iron Age Israel/Jordan/Lebanon burials `-3000..-500 CE`, `>= 100k`), `ref_iberia_ia` (`16`), and `ref_gaul` (`36`).
- **Identity & duplicate-skeleton hold:** `22`-autosome normalized mismatch audit (`identity.tsv`); pairs with `observed < 22` or `maximum <= 0.65` enter `identity_hold`.
- **Discovery & validation gates:** Ordinary trigger `ratio <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`, `>= 11/20` forward and reverse marker-priority votes, both-allele (`ref`/`alt`) window balance, and `date_gap_yr == 0` for `panel.jsonl` export. Distant review audits local (`< 10 km`, `>= 100k`, `z >= 2.5`, `z_tv >= 2.0`), open triangles, and cross-site / missing-coordinate (`>= 10 km` or `km == NA`, `z >= 3.5`, `z_tv >= 2.0`) pairs with 4-way Stage-2 pHMM, `pedigree_model`, `Genetic Kinship 0.2.1` pairwise ladder, `22`-chr LOCO, and `6`-class substitutions.
- **Identifiability bounds:** Smaller regional sample density (`82` burials across `24` localities spanning Anatolia, the Levant, and North Africa) limits power to detect distant cross-site relatives and leaves single-site representation sparse; null cross-site counts reflect sampling sparsity as well as genuine absence of close kin.
