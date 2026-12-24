# Study 54 — Early Medieval Slavic Horizon & Migration Period Central/SE Europe (`2025_Gretzinger_SlavicPeriod`)

![Study 54 Summary](figures/slavic_period_summary.png)

## 1. Overview & Narrative Summary

Study 54 ingests, audits, and screens the public Poseidon `community-archive` `1240K` PLINK release **`2025_Gretzinger_SlavicPeriod`** (*Gretzinger et al., Nature 2025*, `doi:10.1038/s41586-025-09437-6`, `n = 590` individuals spanning `221–1553 CE` across Germany, Croatia, Poland, Ukraine, and Latvia; `0` rows present in `AADR v66.p1`). The cohort presents two distinct empirical challenges for paleogenomic kinship discovery: nearly every library (`585/590`, and `522/526` above our `20,000`-SNP floor) was sequenced without UDG treatment (`UDG = minus`), making transversion replication essential against cytosine-deamination artifacts; and the published `.janno` metadata records only `44` `identical` duplicate pairs while omitting the cemetery pedigrees reconstructed in the paper.

Screening all `526` scorable (`>= 20,000`-SNP) profiles against the `8,173` harmonized genomes of the `27`-panel `genetic-networks` release (`7a520ab9...`) on `704,921` uniform autosomal markers yields **`0` cross-panel duplicate skeletons** and **`0` cross-panel biological kinship links**. Both marginal cross-panel prescreen candidates (`BRC013_Brucken × I13128.AG` and `KRW009 × PCA0146.SG`) recede into unrelated background once paired with `UDG`-treated nearest peers (`0.0 cM` `4`-way IBD, genome-wide substitution median `1.001–1.018`, `Genetic Kinship` transversion `LLR = 0.0–2.0`).

Within the package itself, our `22`-autosome duplicate-skeleton guard identifies **`42` autosomal duplicate holds across `27` clusters** (`61` profiles collapsed to `27` highest-coverage primary representatives and `34` redundant replicates, leaving **`492` deduplicated unique individuals**). Comparing those autosomal holds against `.janno` `Relation_To = identical` uncovers three classes of archive metadata discrepancies:
1. **`7` unannotated autosomal duplicates** (`OBM030=OBM031`, `OBM032=OBM033`, `OBM043=OBM045`, `NDW126=NDW185`, `BBC024=BBC033` [missing triangle edge], plus sparse holds `BBC008=BBC018` and `NDW094=NDW177`), all matching in sex, mtDNA, and Y haplogroup where called.
2. **`4` refuted `.janno` `Relation_To = identical` typos pointing to unrelated individuals** (`p0 / baseline ≈ 1.00` across all `22` autosomes): `BBC033` (Bubi's cave, Croatia, male) ↔ `OBM004` (Obermöllern, Germany, female; site-prefix typo for `BBC004`), `NDW039` (male) ↔ `NDW106`/`NDW170` (identical female pair), and `NDW118` (female) ↔ `NDW131` (male; single-digit typo for `NDW018`). Retaining `OBM004` and `NDW039` preserves genuine members of multi-person cemetery families (`SP_C006` at Obermöllern and `SP_C001` at Niederwünsch).
3. **`4` autosomal-identical clusters carrying incompatible `.janno` mtDNA calls** (`NDW112/NDW161[H1c]/NDW163[W1e1]/NDW167[U2e2a1d]`, `NDW157[H2a2a1]/NDW178[H1b1+16362]`, `PC1004[H2a2a1]/PC1005[K1c1]`, and `RTW009[HV9a1a]/RTW010[H2a2a]`), alongside `1` inverted calendar interval (`PC2001` at Zbójecka, listed as `776..634 CE` with median `705`, normalized to `634–776 CE`). All affected representatives are flagged in `outputs/people.tsv` and `outputs/panel.jsonl`.

Running a regional `Adaptive Kinship` screen on the `492` deduplicated individuals plus `182` `UDG`-treated European anchors (`674` profiles total) in both **all-SNP (`main`, `543,471` sites)** and **independent pure transversion-only (`tv_only`, `105,471` TV sites)** modes recovers **`335` reviewed `12 cM` reproducible kinship links across `42` family clusters (`206` individuals)**—with `295` promoted from `main` (of which `288/295` also replicate as reproducible `12 cM` segments in `tv_only`, and `292/295` reach `tv_only Z >= 3.0`) plus **`40` pure-transversion `12 cM` links rescued inside Niederwünsch's dominant `R1a1a1b1a2b3a4a2~` patrilineage** (`SP_C001` / `SP_C002`), where `main`'s `3`-fold hierarchical tree (`2, 5, 6` leaves) had held those pairs out under cross-fold variance.

Consistent with Gretzinger et al.'s finding of heightened patrilocality and female inter-site IBD in the Slavic-period Elbe–Saale region, cemetery clustering jumps from `11%–23%` in the Migration Period sites (`Deersheim` `4/37`, `Brücken` `12/52`) to `68%–71%` in Slavic-period `Niederwünsch` (`108/158`) and `Steuden` (`22/31`), and **`2` cross-site female-exogamy pedigrees directly link Niederwünsch and Steuden (`7.2 km` apart)**:
- **`SP_C008` (`6` individuals, `I2a1a2b1a1` patrilineage):** `Adaptive Kinship 0.2.0` `first-degree` review favors `parent_child` across both `all` and `tv` markers (`20/20` draws, `22/22` LOCO) for `SDN009 (M) × SDN010 (F)` (`delta = -65.0 / -43.3`), `SDN008 (F) × SDN010 (F)` (`-20.7 / -9.4`), and `SDN009 (M) × SDN011 (F)` (`-57.4 / -38.6`), placing unrelated couple `SDN009 + SDN008` as parents of `SDN010` and paternal half-sister `SDN011` (`W1e1a`). Female **`NDW159`**—buried `7.2 km` away at Niederwünsch with `0` local relatives—connects directly to `SDN010` via a reproducible `chr5:81.86–93.86 cM` segment in **both** `main` (`18/20` votes, `both_alleles_excess = 1`) and pure `tv_only` (`15/20` votes), to `SDN011` via `chr2:33.16–45.16 cM` (`20/20` votes), and to `SDN009`, `SDN008`, and `SDN007` across `22/22` TV LOCO chromosomes in `Genetic Kinship`—a degree pattern consistent with `NDW159` being a granddaughter of `SDN008 + SDN009` (niece of `SDN010`) who moved from Steuden to Niederwünsch.
- **`SP_C010` (`5` individuals, `mt = I2a` matriline):** Father `SDN013 (M, U5b1e1)` connects at `1st`-degree to `SDN012 (F, I2a)` and `SDN014 (M, I2a)`, while `first-degree` review favors `siblings` for `SDN012 × SDN014` (`delta = +82.0 / +21.7`, `20/20` draws, `22/22` LOCO). Both full siblings connect at `2nd`-degree to `SDN022 (F, I2a)`, who in turn connects at `3rd`-degree to female **`NDW061 (F, I2a)`** at Niederwünsch (`0` local relatives; `Genetic Kinship onlyAB_3`, `LLR = 38.9 / 9.1`, `22/22` LOCO).

---

## 2. Pipeline Audit & Provenance Summary

| Metric | Value | Source |
|---|---|---|
| Raw Poseidon `.janno` rows (`2025_Gretzinger_SlavicPeriod` v1.0.0) | `590` (`585` `UDG = minus`) | `POSEIDON.yml` (`md5_ok` on all `6` payload files) |
| Excluded `< 20,000` SNPs (incl. `LAU001`, `19,206` SNPs) | `64` | [outputs/excluded.tsv](outputs/excluded.tsv) |
| Scorable `>= 20,000`-SNP profiles packed onto `2M_compatibility` | `526` (`711,580` direct SNPs, `0` hets) | [outputs/people.tsv](outputs/people.tsv) |
| Within-package autosomal duplicate holds (`27` clusters) | `42` (`35` annotated, `7` unannotated) | [outputs/identity.tsv](outputs/identity.tsv), [outputs/duplicate_clusters.tsv](outputs/duplicate_clusters.tsv) |
| Refuted `.janno` `Relation_To = identical` typo pairs | `4` (`OBM004`, `NDW039`, `NDW118` rescued) | [outputs/identity.tsv](outputs/identity.tsv) |
| Deduplicated unique focal individuals (`panel.jsonl`) | `492` (`0` ID/`master_id` collisions vs `27`-panel) | [outputs/panel.jsonl](outputs/panel.jsonl) |
| Cross-panel duplicates / biological kin vs `27`-panel (`8,173` profiles) | `0` / `0` | [outputs/cross_panel_and_stage2.tsv](outputs/cross_panel_and_stage2.tsv) |
| Promoted `12 cM` reproducible links (`panel.jsonl`) | `335` (`295` `main` + `40` `tv_only`-rescued) | [outputs/main_windows.tsv](outputs/main_windows.tsv), [outputs/tv_only_windows.tsv](outputs/tv_only_windows.tsv) |
| Evidence arms (`evidence.jsonl`) | `339` (`335` `screen_segment` + `4` Stage-2 cross-site `lead`) | [outputs/evidence.jsonl](outputs/evidence.jsonl) |
| Recovered family clusters (`clusters.tsv`) | `42` (`206` individuals; `2` cross-site clusters) | [outputs/clusters.tsv](outputs/clusters.tsv) |
| Monotonic `trees.tsv` extension (PhyloTree 17-FU1 mtDNA + YFull 14 crosswalk) | `5,721 → 5,804` (`+56` mt, `+27` Y nodes) | [outputs/trees.tsv](outputs/trees.tsv) |
| Audited `ISOGG v15.73 → YFull 14` Y-DNA crosswalk (`228` focal males) | `6` exact + `194` mapped (`170` 1-to-1 + `24` nested LCA) / `28` unmapped | [outputs/y_crosswalk_isogg1573.tsv](outputs/y_crosswalk_isogg1573.tsv) |
| Exact `<= 180 yr` cross-panel uniparental matches vs `27`-panel release | `2,294` (`702` Y across `42` branches, `1,592` mt across `134`, `1` dual-exact) | [outputs/uniparental_cross_panel.tsv](outputs/uniparental_cross_panel.tsv) |
| Portable `panel.jsonl` SHA-256 digest | `7fc2c5ffc12f81143d160a717ae2d10be8261f7f70e8ba459aae3bb0cf88d751` | [outputs/panel_summary.tsv](outputs/panel_summary.tsv) |

---

## 3. Cross-Panel & Cross-Site Stage-2 Validation (`outputs/cross_panel_and_stage2.tsv`)

| Pair | Scope | Sites (`km`) | Main `r` (`all / tv`) | Main `Z` (`all / tv`) | `12 cM` Window (`main` / `tv_only`) | `GK` Best (`all / tv`) | `GK` `LLR` (`all / tv`) | LOCO (`all / tv`) | Disposition |
|---|---|---|---:|---:|---|---|---:|---|---|
| `BRC013_Brucken × I13128.AG` | Cross-panel | Brücken ↔ Sicily | `0.9689 / 0.9504` | `3.01 / 3.00` | `none` / `none` | `onlyAB_4` / `unrelated` | `0.14 / 0.00` | `16/22` / `22/22` | Unrelated background |
| `KRW009 × PCA0146.SG` | Cross-panel | Korolivka ↔ Niemcza | `0.9721 / 0.9696` | `2.77 / 1.75` | `none` / `none` | `onlyAB_4` / `onlyAB_4` | `1.42 / 2.03` | `21/22` / `22/22` | Unrelated background |
| `NDW159 × SDN010` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.8558 / 0.8494` | `10.77 / 6.77` | `5:81.86–93.86` (`18/20`) / `5:81.86–93.86` (`15/20`) | `onlyAB_2` / `onlyAB_2` | `110.53 / 30.96` | `22/22` / `22/22` | Validated `12 cM` bridge (`panel.jsonl`) |
| `NDW159 × SDN011` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.9022 / 0.9160` | `7.50 / 3.86` | `2:33.16–45.16` (`20/20`) / `none` | `onlyAB_2` / `onlyAB_3` | `50.86 / 9.61` | `22/22` / `22/22` | Validated `12 cM` bridge (`panel.jsonl`) |
| `NDW159 × SDN009` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.8974 / 0.8865` | `7.97 / 5.30` | `none` / `none` | `onlyAB_2` / `onlyAB_2` | `49.30 / 21.40` | `22/22` / `22/22` | Validated Stage-2 lead (`evidence.jsonl`) |
| `NDW061 × SDN022` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.9427 / 0.9412` | `5.01 / 3.30` | `none` / `none` | `onlyAB_3` / `onlyAB_3` | `38.86 / 9.12` | `22/22` / `22/22` | Validated Stage-2 lead (`mt=I2a`, `evidence.jsonl`) |
| `NDW159 × SDN008` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.8828 / 0.8802` | `4.80 / 3.15` | `none` / `none` | `onlyAB_2` / `onlyAB_2` | `14.85 / 4.85` | `22/22` / `22/22` | Validated Stage-2 lead (`evidence.jsonl`) |
| `NDW159 × SDN007` | Cross-site | Niederwünsch ↔ Steuden (`7.2`) | `0.9306 / 0.9237` | `3.72 / 2.63` | `none` / `none` | `onlyAB_3` / `onlyAB_3` | `14.41 / 3.19` | `19/22` / `22/22` | Validated Stage-2 lead (`evidence.jsonl`) |

---

## 4. Follow-Up Audits: `ISOGG v15.73` Y Crosswalk, Joint Trios & Mega-Pedigree Fold Hold

### 4.1 Audited `ISOGG v15.73 → YFull 14` Crosswalk & `27`-Panel Lineage Sweep
Because Gretzinger et al.'s Methods explicitly pin `ISOGG v15.73` (`2020.07.11`), matching the verbatim `.janno` Y strings against Yleaf's `isogg_positions_hg19.txt` × `new_positions.txt` resolves **`194` of `228` focal males** onto SNP-named `YFull 14` clades (`170` unique 1-to-1 hg19-coordinate matches + `24` nested single-clade LCAs with `depth >= 5` and SNP suffixes, alongside `6` exact `y.json` observations and `28` conservatively unmapped multi-clade or absent strings) and extends [outputs/trees.tsv](outputs/trees.tsv) monotonically to `5,804` nodes (`+27` YFull branches). Key decoded lineages include Niederwünsch's dominant `R1a1a1b1a2b3a4a2~` patrilineage (`n = 23` → **`R-Y2608`**, `4/4` markers), Steuden's `I2a1a2b1a1` patrilineage (`n = 14`, including `SDN007/009/013/014` → **`I-CTS10228`**, `31/32` markers), `I2a1a2b1a1a` (`n = 7` → **`I-Y3120`**, `4/4`), and Croatian `J2b2a1a1a1b~` (`n = 9` → **`J-Y15058`**, `4/4`).

Projecting `200` Y placements (`6` exact + `194` crosswalk) and `413` PhyloTree mtDNA placements against the `7,865` placements of the `27`-panel release yields **`2,294` exact `<= 180 yr` cross-panel matches** (`702` Y across `42` branches, `1,592` mt across `134` branches, and `1` dual-exact pair `PDH004 × MGS311.AG` [`I-CTS10228` + `T2b`, autosomally unrelated]). Deep, single-external-carrier (`n_ext = 1`) Y matches trace two distinct historical horizons without close autosomal kinship:
- **Slavic-period East–West–South dispersal (`650–1200 CE`):** `R-YP593` (`depth = 39`, `SDN017` Steuden ↔ `PCA0169.SG` Łęgowo, Greater Poland), `R-Y2902` (`depth = 40`, `GRK014` Gródek ↔ `I32663.TW` Brusyany, Middle Volga), `R-L260` (`depth = 35`, `VEM054` Velim, Croatia ↔ `PCA0205.SG` Ląd, Greater Poland), and `R-Y5587` / `I-Y15505` (`VEM038` / `VEM008` Velim ↔ `MGS235.AG` / `MGS219.AG` Mödling, Austria), paralleled on mtDNA by `U5a2a1b` (`SDN036` ↔ `VK17.SG` Staraya Ladoga) and `HV0a1` (`NDW020` ↔ `VK254.SG` Gnezdovo).
- **Preceding Migration Period (`400–600 CE`):** Insular/North-Sea and Alamannic links from Brücken and Deersheim (`R-Z343` `BRC022 ↔ OAI013.AG` Oakington, `R-S1734` `BRC053 ↔ HAD006.SG` Hatherdene, `R-M222` `DRH026 ↔ VK545.SG` Dublin, `R-Z331` `BRC004 ↔ NIEcap3a.AG` Niederstotzingen) alongside Balkan/Sarmatian connections (`J-S8230` `BRC051 ↔ R3665.SG` Trogir, `E-Y3762` `BRC043 ↔ I15495.AG` Viminacium, `R-CTS1211` `GRK017 ↔ HVF-4_MNT` Fehértó, and Wielbark `Masłomęcz` mtDNA matches `U4b1a3a` / `W5a1a1`).

### 4.2 Joint Multi-Person `Genetic Kinship` Trios (`SP_C008` & `SP_C010`)
Evaluating `13` joint `152`-model unordered trios ([outputs/sp_c008_c010_trios.tsv](outputs/sp_c008_c010_trios.tsv)) with Slavic-period allele frequencies (`n = 342` unrelated peers) sharpens both Niederwünsch ↔ Steuden pedigrees on all-SNP and pure-transversion sites:
- **`SP_C008` (`SDN008`, `SDN009`, `SDN010`, `SDN011`, `SDN007`, `NDW159`):** `(SDN008, SDN009, SDN010)` selects **`ACB/separate_1_1`** as the sole model within `2 LL` (`w2 = 1`, margin `+20.01 LL` all / `+13.23 LL` TV), placing unrelated parents `SDN008 + SDN009` around daughter `SDN010`; `(SDN009, SDN010, SDN011)` centers `SDN009` on `descent_1_1/reverse_1_1` (`+10.82 / +7.96 LL` over `branches_1_1`). Crucially, `(SDN008, SDN009, NDW159)` favors **`BAC/separate_2_2`** on both all-SNP (`LLR = 50.94`) and transversions (`w2 = 2`, `LLR = 27.10`, `+2.90 LL` above `descent_3_2`), while `SDN007` (`I-CTS10228`) shows the parallel `2nd`-degree triangle to `SDN008`, `SDN009`, and `SDN010` (`BAC/separate_2_2` TV `LLR = 132.18`) and `3rd`-degree relatedness to `NDW159`—fitting a three-generation topology in which `SDN007` (buried at Steuden) and `NDW159` (buried at Niederwünsch) descend as `2nd`-degree relatives (e.g., grandson and granddaughter / first cousins) of the `SDN008 + SDN009` couple.
- **`SP_C010` (`SDN013`, `SDN012`, `SDN014`, `SDN022`, `NDW061`):** `(SDN013, SDN012, SDN014)` selects **`ABC/parent_siblings`** as the sole model within `2 LL` (`w2 = 1`, margin `+39.10 LL` all / `+13.99 LL` TV), placing father `SDN013` (`U5b1e1`, `I-CTS10228`) over full siblings `SDN012` (`F, I2a`) and `SDN014` (`M, I2a`, `I-CTS10228`); `(SDN012, SDN014, SDN022)` selects `ABC/siblings` (`w2 = 1` all, `+5.01 LL`), and both `(SDN012, SDN022, NDW061)` and `(SDN014, SDN022, NDW061)` center `SDN022` (`ACB`, `3_2` topology, TV `LLR = 138.35` and `262.95`) bridging the Steuden siblings to `NDW061` (`F, I2a`). Direct cross-cluster checks between `SP_C008` and `SP_C010` (`SDN009/SDN007 × SDN013/SDN014`, all carrying `I-CTS10228`) sit at unrelated autosomal baseline (`r = 0.986–0.997`, `z = 0.43–1.83`).

### 4.3 `Adaptive Kinship` Niederwünsch Mega-Pedigree Fold-Variance Diagnostic
Inspecting `fit.members`, `fit.predictions`, and `fit.reason` across all `53` `tv_only`-rescued Niederwünsch triggers ([outputs/niederwuensch_fold_diagnostic.tsv](outputs/niederwuensch_fold_diagnostic.tsv)) isolates why `main` missed them: on held-out folds `0` and `1`, core `R-Y2608` family members (`NDW068`, `NDW198`, `NDW197`, `NDW055`, `NDW086`, `NDW096`, `NDW019`, `NDW016`, `NDW043`, `NDW007`) assigned `0.83–1.00` weight to the broad Slavic cluster (`R0` / `R00`), whereas on **fold `2`** the recursive tree split **`16` pure Niederwünsch `R-Y2608` relatives into an isolated leaf (`R101`, `weight = 0.98–1.00`)**. Because `R101` comprised extended relatives rather than an independent sub-population, the fold-`2` expected mismatch rate dropped by `~7%–8.6%` (`ptp(predictions_all) = 0.073` median, `0.085` max vs. `0.06` cutoff), quarantining `33/53` pairs as `unstable_prediction` and depressing `main` `z` below `4.43` on the remaining `20/53` scored pairs.

### 4.4 Caveats & Standalone Status
- **mtDNA Replicate Discordance:** Because `4` autosomal-identical clusters carry incompatible `.janno` mtDNA strings across replicates (`NDW163`, `NDW157`, `PC1005`, `RTW010`), downstream lineage searches should treat mtDNA calls on those four representatives as flagged for review.
- **Standalone Status:** `outputs/panel.jsonl`, `outputs/evidence.jsonl`, `outputs/y_crosswalk_isogg1573.tsv`, and `outputs/trees.tsv` are exported as standalone offline-checked artifacts inside Study 54 ready for optional future integration into `genetic-networks`.

---

## 5. Reproduction & Offline Verification

```bash
# Offline verification of all tracked Study 54 outputs and public-data boundaries:
python3 -B 54_slavic_period/verify.py --builder /path/to/genetic-network-discovery

# Rebuild summary figure from tracked outputs:
python3 -B 54_slavic_period/make_figure.py
```

### Tracked Scripts & Artifacts
- [DESIGN.md](DESIGN.md) — Pre-registered cohort guardrails and `UDG = minus` transversion rules.
- [run_regional_screen.py](run_regional_screen.py) — Deduplication audit + regional `Adaptive Kinship` `main` and `tv_only` screens.
- [build_panel.py](build_panel.py) — Curated TSV assembly, standalone `panel.jsonl` / `evidence.jsonl` export, and monotonic PhyloTree `trees.tsv` extension.
- [audit_followups.py](audit_followups.py) — Audited `ISOGG v15.73 → YFull 14` crosswalk, `27`-panel uniparental sweep, and packaging of `SP_C008`/`SP_C010` trios and Niederwünsch fold diagnostic.
- [make_figure.py](make_figure.py) — Four-panel summary figure builder ([figures/slavic_period_summary.png](figures/slavic_period_summary.png)).
- [verify.py](verify.py) — Standalone offline audit suite.
