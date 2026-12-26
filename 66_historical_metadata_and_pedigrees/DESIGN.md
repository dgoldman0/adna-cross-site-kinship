# Study 66 — Historical Metadata Unification, Directed Pedigree Audit & Named Historical Genomes (`66_historical_metadata_and_pedigrees`)

## 1. Scientific Motivation & Execution Boundary

As of `genetic-networks` release `d161a081` (`41` primary panels + `8` `role: evidence` layers, `13,713` historical people across `2,999` sites and `120` countries), genetic coverage spans ~`81%` of `Pass >= 20k`-SNP ancient genomes in `AADR v66.p1` plus `1,421` newer non-AADR profiles, yet two major layers of historical information remain under-attached or unaudited:

1. **Track A — In-Network Historical Metadata & Directed Pedigree Enrichment (Data Already on Disk):**
   - `merged.jsonl` carries only minimal person fields (`id`, `master_id`, `site`, `date`, `mean_ce`, `assay`, `source_networks`), while rich archaeological cultures (`2,669` `Group ID`s), countries, coordinates, publications/DOIs, burial/tomb codes (`99.8%` of AADR rows), and osteological age-at-death (`2,824` in-network burials) remain scattered across heterogeneous per-panel `people.tsv` files or upstream `AADR v66.p1`.
   - `context/merged/pedigrees.jsonl` currently holds only `21` directed `parent_child` arms, while upstream `AADR v66.p1` records hundreds of explicit parent–child pairs (`mother`, `father`, `son`, `daughter`) where both individuals already sit in the network as undirected (`parent="unknown"`) arms or unattached rows. Preliminary metadata inspection already uncovered systematic **reversed-order AADR typos** (`role1-role2:ID1:ID2` inverted relative to molecular sex), **self-contradictory AADR rows**, **missing sex fields on shared profiles**, and **genuine uniparental transmission conflicts** (such as `father-son` pairs carrying unrelated Y clades).
   - Multi-generation cemetery networks already in the graph (`799` connected components led by `Mödling` `n=275`, `Rákóczifalva` `n=131`, `Leobersdorf` `n=81`, `Niederwünsch` `n=71`, `Guam Latte` `n=30`, `Erfurt/Jewish` `n=29`, `Hallstatt Jura` `n=22`, `Koszyce` `n=20`, and `199` cross-site linked pairs) lack structured historical/archaeological dossiers linking published pedigrees, burial status, and historical context.
2. **Track B — Historical-Era Coverage Gaps & Named Dynastic / Historical Genomes:**
   - Public `AADR v66.p1` still holds historical-era (`>= 1200 BCE`) `Pass >= 20k` genomes outside our `41` panels (including named/iconic studies such as `beethoven.SG`, plus Medieval, Iron Age, Roman, and Early Modern cohorts that need separation from already-collapsed duplicates).
   - Named European and global historical/dynastic aDNA datasets published outside `AADR v66.p1` (e.g., Piast Dynasty, Árpád / King Béla III, Hunyadi / Corvinus, Rurikid princes, Bishop Peder Winstrup) sit in public ENA/NCBI archives and require strict identity-attribution tiers and standard ingestion guardrails.

> **Compute Hold Boundary (Phase 1 vs. Phase 2):** Toolkit speed-improvement studies are running concurrently, so **Phase 1 is strictly zero-compute** (pure local metadata, JSONL, TSV, and lineage-tree auditing; `< 10 s` on laptop; zero genotype matrix or `geekom` compute). All genotype-dependent biological verifications (`adaptive_kinship.first_degree_review`, `genetic_kinship.compare_copies`, new-panel `Adaptive Kinship` screens, and raw-BAM ingestion) are queued cleanly in machine-readable TSVs for **Phase 2** once toolkit speedups land.

---

## 2. Pre-Registered Architecture & Work Modules

### Track A — In-Network Historical Enrichment & Pedigree Verification

#### Module A1: Directed `parent_child` & First-Degree Kin-Role Audit
- **Phase 1 (Zero-Compute Metadata Audit — Active Now):**
  - Parse every explicit parent–child and first-degree kin annotation across `AADR v66.p1` (`Family relations`) and non-AADR panel `people.tsv` / `pedigrees.jsonl` (`family`, `family_labels`, `source`).
  - Run five automated **metadata-only biological consistency tests** on every candidate pair `(parent, child)`:
    1. **Molecular sex concordance:** `mother -> F`, `father -> M`, `son -> M`, `daughter -> F`. Detect **reversed-order AADR typos** where `(sex(ID1), sex(ID2))` exactly matches `(role2, role1)` rather than `(role1, role2)`.
    2. **Self-consistency across reciprocal AADR rows:** Flag pairs where individual A's row and individual B's row contradict each other on role or direction (e.g., `I6712 × I10565`, `MGS016 × MGS314`).
    3. **Uniparental transmission compatibility (`projection.jsonl` + `trees.tsv`):**
       - `mother -> child` must show `exact` or `nested` (ancestor–descendant) mtDNA compatibility on `PhyloTree RSRS 17.2`; flag sister-clade or macro-clade conflicts (`UNIPARENTAL_CONFLICT_REVIEW`).
       - `father -> son` must show `exact` or `nested` Y-DNA compatibility on `Yleaf YFull 14` (via exact or audited crosswalk); flag conflicts (`UNIPARENTAL_CONFLICT_REVIEW`).
    4. **Chronology & osteological age-at-death check:** Compare `pedigrees.jsonl` `birth` bounds (`parent.early <= child.late - 12`) AND parsed osteological age-at-death (`AADR` col 13: infant/child/juvenile vs. older adult) to verify generational direction and detect impossible inversions.
    5. **Graph & hold status:** Check whether the pair already has a measured link in `merged.jsonl`, an existing `arm` in `pedigrees.jsonl`, or an active `hold` (held pairs are fail-closed blocked from promotion).
  - Emit `outputs/parent_child_metadata_audit.tsv` and `outputs/compute_queue_first_degree.tsv`.
- **Phase 2 (Compute-Gated Autosomal Verification — Queued):**
  - Run `adaptive_kinship.first_degree_review` (`IBS0` + `log_parent_child` vs. `log_siblings`) on every non-held candidate in `outputs/compute_queue_first_degree.tsv`.
  - Run `genetic_kinship.compare_copies` (`parent_child=True`) on multi-generation chains (`>= 3` people) and inspect any `REVERSED_AADR_ORDER_CANDIDATE`, `UNIPARENTAL_CONFLICT_REVIEW`, or `favored != "parent_child"` anomalies against source papers before deciding whether to promote, correct direction, retain as undirected `recorded`, or flag as non-biological/archive-error.
  - **Pre-registered promotion rule:** Promote an arm to directed `evidence: "parent_child"` ONLY when: (1) zero unresolved sex, uniparental, chronology, or hold conflicts remain; (2) autosomal `first_degree_review` supports `parent_child` over `siblings` (or paper-verified diploid/trio pedigree supports `parent_child` at low SNP overlap); and (3) direction (`parent`) is uniquely determined by **independent orientation evidence** — **never from `AADR` `ID1:ID2` string order alone**. Because Phase 1 showed that `AADR` `Family relations` frequently sorts `ID1:ID2` alphabetically (producing `47` sex-inverted opposite-sex strings plus `12` same-sex pairs where the first-listed "parent" died as an infant or child under 12), opposite-sex pairs orient via molecular sex + mtDNA, whereas **same-sex (`father-son`, `mother-daughter`) pairs require independent orientation from osteological age-at-death, non-overlapping radiocarbon birth bounds, source-paper pedigree tables, or 3-way pedigree/copy constraints** before setting `parent != "unknown"`.

#### Module A2: Unified Historical, Cultural & Osteological Companion Table
- **Phase 1 (Active Now):**
  - Build a lossless, canonical `13,713`-row historical profile inventory (`outputs/unified_historical_profiles.tsv`) and per-panel completeness audit (`outputs/profile_field_coverage.tsv`) unifying `merged.jsonl`, all `41` `context/*/people.tsv`, `pedigrees.jsonl` births, and `AADR v66.p1` (read-only):
    - `genetic_id`, `master_id`, `primary_panel`, `source_networks`, `site`, `locality`, `country`, `lat`, `lon`, `date_raw`, `mean_ce`, `birth_early`, `birth_late`, `date_method`, `direct_c14`, `aadr_group`, `publication`, `doi`, `skeletal_code`, `skeletal_element`, `age_at_death_raw`, `age_class`, `sex_pedigree`, `sex_aadr`, `family_raw`, `historical_attribution_tier`.
  - Parse osteological age-at-death strings (`infant`, `child`, `subadult/juvenile`, `young adult`, `middle adult`, `older adult`, numeric year ranges) into structured `age_class` and numeric `age_min_yr` / `age_max_yr` bounds so Phase 2 can optionally tighten `birth` intervals where direct radiocarbon dates and osteological age are both available.
- **Phase 3 (Schema Integration Proposal for `genetic-networks`):**
  - Evaluate attaching a single canonical `context/merged/historical_profiles.tsv` (additive, zero breaking changes to `merged.jsonl` `schema: 1`, SHA-256 verified against `AADR v66.p1` + panel `people.tsv`) plus fixing missing `sex` on shared `jewish`-owned profiles (`MGS*`, etc.) where AADR/panel sex is unambiguous.

#### Module A3: Flagship Cemetery & Multi-Site Dynasty Dossiers
- **Phase 1 (Active Now):**
  - Rank all `>= 5`-person connected components (`outputs/top_components_dossier_queue.tsv`) and cross-site clusters by size, geographic span, historical period, publication, and existing parent–child coverage.
- **Phase 2–3 (Curation):**
  - Curate structured, source-cited historical dossiers (cemetery historical context, published multi-generation family trees, social/grave-goods findings, and isotopically/genetically documented mobility) starting with the top medieval, classical, and prehistoric flagship networks (`Mödling`, `Rákóczifalva`, `Leobersdorf`, `Niederwünsch`, `Erfurt/Norwich/Tàrrega`, `Hallstatt Jura`, `Koszyce`, `Polgár`, `Berel/Tasmola`).

---

### Track B — Historical-Era Coverage Gaps & Named Dynastic / Historical Genomes

#### Module B1: Out-of-Network Historical-Era `AADR v66.p1` Audit
- **Phase 1 (Active Now):**
  - Catalog every `Pass >= 20k`-SNP ancient genome in `AADR v66.p1` with `mean_ce >= -1200` (Iron Age through Early Modern) not currently in `genetic-networks` (`outputs/out_of_network_historical_aadr.tsv`), separating:
    - Profiles already collapsed as duplicates of an in-network `Master ID` or `Skeletal code`,
    - Profiles belonging to previously audited/excluded cohorts, and
    - Genuinely unscreened historical-era cohorts (e.g., `beethoven.SG`, remaining Medieval/Iron Age/Roman/Early Modern Europe/Asia/Americas/Africa studies) queued for Phase 2 panel/evidence-layer intake.

#### Module B2: External Public Named Historical & Dynastic aDNA Intake Queue (Phase 2 — Compute-Gated)
All external named/dynastic datasets are pre-registered with strict **epistemic attribution tiers** (never conflating archaeological nicknames or dynastic cemetery context with genetically verified historical identity):

- **Tier 1 (`genetically_verified_named`):** Identity corroborated by documented historical pedigree + direct genetic/uniparental/autosomal kinship match across independent documented relatives (e.g., King Béla III + Árpád relatives; Johannes & Christophorus Corvinus; Bishop Peder Winstrup + grandchild; verified Piast dynastic pedigrees).
- **Tier 2 (`historically_attributed_named`):** Named individual from an inscribed tomb/archive/documented hair lock without multi-relative autosomal cross-verification in the same dataset (e.g., `beethoven.SG` authenticated hair locks; named single-burial historical figures).
- **Tier 3 (`dynastic_or_historical_cemetery_context`):** Unnamed individuals buried in a documented royal necropolis, cathedral ossuary, historical mass grave, or documented parish/estate cemetery (e.g., Székesfehérvár basilica ossuary, Płock Cathedral, Catoctin Furnace, Saint Helena, Pompeii casts, Erfurt/Norwich/Tàrrega Jewish cemeteries).
- **Tier 4 (`archaeological_nickname_only`):** Informal excavation label only (e.g., *Griffin Warrior*, *Royal Female Burial*); never presented as a historical proper name.

**Initial External Public Target Queue (Subject to Phase 2 ENA/Poseidon Size, License & BAM QC Audit before Download):**

| Target Cohort | Historical Scope | Primary Publication & DOI | Public Archive / Accession | Attribution Tier | Notes / Guardrails |
|---|---|---|---|---|---|
| **Piast Dynasty** (Poland, 10th–16th c. CE) | Medieval Polish royal/ducal necropolises (Płock Cathedral, etc.) | *Nature Communications* (2026) `doi:10.1038/s41467-026-71457-1` | ENA `PRJEB78346` (`ERS20610255–ERS20610512`) | Tier 1 / 3 | Check ENA BAM/FASTQ sizes & `Y = R1b-BY3549` before download; guard against `slavic_period` overlap |
| **Árpád Dynasty & Székesfehérvár Basilica** (Hungary, 12th–14th c. CE) | King Béla III + Royal Basilica ossuary | Nagy et al. *EJHG* (2020) `doi:10.1038/s41431-020-0683-z`; Varga et al. *Heliyon* (2023) `doi:10.1016/j.heliyon.2023.e13276` | NCBI `PRJNA490697` (+ check *Heliyon 2023* ENA accession) | Tier 1 / 3 | Verify public WGS availability & deduplicate against `carpathian_migration` (`Maróti 2022` Early Árpádian) |
| **Hunyadi / Corvinus Family** (Hungary/Croatia, 15th–16th c. CE) | Johannes & Christophorus Corvinus | Varga et al. *Heliyon* (2022) `doi:10.1016/j.heliyon.2022.e11731` | Verify ENA/SRA accession from paper supplement | Tier 1 | Father–son positive control (`I2a`/published lineages) |
| **Rurikid Dynasty** (Medieval Rus', 11th–14th c. CE) | Prince Dmitry Alexandrovich & Rurikid burials | Zhur et al. *Acta Naturae* (2023) | Verify ENA/SRA accession & public license | Tier 1 / 2 | Check SNP overlap & `N1a` Y-DNA concordance |
| **Bishop Peder Winstrup & Grandchild** (Lund, Sweden, 1679 CE) | Named 17th-c. Bishop of Lund + coffin burial | Krzewińska et al. *JAS Rep* (2021) / *Heritage* (2024) | ENA `PRJEB43107`, `PRJEB71912` (`ERS5752650–51`) | Tier 1 | 2nd-degree grandfather–grandson positive control |
| **Ludwig van Beethoven** (Bonn/Vienna, 1770–1827 CE) | Authenticated hair locks (`beethoven.SG`) | Begg et al. *Curr Biol* (2023) | Already in `AADR v66.p1` (`beethoven.SG`, `beethoven_d.SG`) | Tier 2 | Check `beethoven.SG` coverage vs. `beethoven_d.SG` (`33k`); verify usage/ethical terms before panel inclusion |

---

## 3. Repository Hygiene & Verification

- Zero private local paths appear in any script, design doc, or committed TSV; all external paths pass strictly via CLI flags.
- Phase 1 ships `run_metadata_audit.py` (pure metadata/JSONL/TSV inspection, `< 10 s`, zero heavy compute), tracked `outputs/*.tsv`, `PROGRESS.md`, and standalone `verify.py`.
- Heavy compute (Phase 2) remains explicitly paused until the user signals that toolkit speedups are complete and approves download/compute budgets per global rules.
