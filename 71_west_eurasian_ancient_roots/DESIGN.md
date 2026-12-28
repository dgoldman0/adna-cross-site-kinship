# Study 71 — Pre-Registered Design: West Eurasian Ancient Roots (`anatolia_levant_early_neolithic` & `europe_paleo_meso`)

Pre-registered before genotype extraction or kinship scoring in `71_west_eurasian_ancient_roots/`.

## 1. Objective & Scope

Close the remaining modern-human deep-time ("ancient roots") blind spot in the `43`-panel `genetic-networks` release (`81238c08...`, `13,955` historical profiles)—where non-West-Eurasian regions already include Paleolithic/Epipaleolithic roots while Europe and the Near East were built by later archaeological epochs—via two disjoint `canonical-registry-v1` `main` panels (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`), followed by one unified `45`-panel OOF-SVD seam sweep and ancestry-matched local-peer Stage-2 verification (`role: evidence`, if qualifying links pass all gates):

| Panel | Subfolder | Target Geographic & Temporal Scope (`AADR v66.p1`) | Approx. Unowned `>= 20k` |
|---|---|---|---:|
| **`anatolia_levant_early_neolithic`** | `01_anatolia_levant_early_neolithic/` | Unowned Turkey, Israel, Jordan, Lebanon, Syria, Palestine, Iran, Iraq, Cyprus with `mean_ce <= -5550` (`BP >= 7,500` — sits inside a `500`-yr empty gap `7,000–7,500 BP` separating Early/Middle/Late Neolithic from Chalcolithic): `Pınarbaşı`, `Natufians`, `PPNB/PPNC` (`'Ain Ghazal`), `Boncuklu`, `Barcın Höyük`, `Çatalhöyük`, `Çayönü`, `Nevalı Çori`, `Menteşe`, `Tell Kurdu`, `Belt Cave`, `Cyprus PPNB`. | `~185` |
| **`europe_paleo_meso`** | `02_europe_paleo_meso/` | (a) All unowned Europe + European Russia (`lon < 60°E`) modern humans with `mean_ce <= -5550` (`BP >= 7,500`): European Initial/Upper Paleolithic (`Zlatý kůň`, `Ranis`, `Bacho Kiro`, `Oase 1`, `Kostenki 14`, `Sunghir`, `Dolní Věstonice`/`Pavlov`, `Krems-Wachtberg`, `Goyet`, `El Mirón`, `Mura`), Late Glacial / WHG (`Villabruna`, `Bichon`, `Oberkassel`, `Cheddar Man`, `Loschbour`, `La Braña`, `Grotta dell'Uzzo`, `Iron Gates`, `Zvejnieki`, `Kanaljorden`, `Doggerland`), and contemporaneous earliest Balkan/Aegean Neolithic (`Malak-Preslavets`, `Dzhulyunitsa`, `Heraklion`, `Starčevo`); PLUS (b) unowned European Late Mesolithic hunter-gatherers (`-5550 < mean_ce <= -2550`, `4,500–7,500 BP`) strictly matching cultural HG labels (`Mesolithic|Ertebolle|Kongemose|Maglemose|Narva|Kunda|Swifterbant|_HG\b`, excluding `-oWHG` farmer outliers and BA/IA/CA/Yamnaya/Corded/BellBeaker/TRB groups) so `Zvejnieki`, `Hoëdic`, `Ertebølle`, and `Swifterbant` are not bisected. | `~335` |

### Explicit Exclusion of Archaic Hominins

Archaic hominins (Neanderthals, Denisovans, and `BP >= 50,000` / `mean_ce <= -48050` rows, excluding modern-human `DCP1` if in-region) are **strictly excluded** from both `main` panels. Archaic genomes sit `~550–700 kya` diverged, violate modern-human `1240K` OOF-SVD / IBD allele-frequency assumptions, lack any archaic pedigree in `AADR v66.p1`, and misfire on modern human `YFull 14` / `PhyloTree RSRS 17.2` trees.

## 2. Claims Under Test & Minimum Usable Evidence

1. **Within-site Neolithic & Mesolithic pedigrees (e.g., `Çatalhöyük`, `Barcın Höyük`, `Boncuklu`, `'Ain Ghazal`, `Iron Gates`, `Grotta dell'Uzzo`, `Zvejnieki`, `Hoëdic`, `Ertebølle`, `Malak-Preslavets`, `Kanaljorden`):**
   - *Claim:* Two contemporaneous (`date_gap <= 100 yr`) burials at the same site share recent genealogical descent identifiable above local ancestry and small-deme background.
   - *Minimum usable evidence (Surface `panel.jsonl`):* Reproducible `>= 12 cM` segment (`votes_fwd == votes_rev >= 11`, `window_fwd == window_rev`, `all_observed < all_expected`, `tv_observed < tv_expected`, `both_alleles_excess == 1`) with `trigger == 1` and `joint == 1` on `main` (Tier 1) or `tv_only` quarantine rescue (Tier 2), passing all coarse-leaf compression (`< 0.990`), small-pocket deep-time (`mean_ce < -6000`), and damage-restricted (`_d`) transversion guards.
2. **Deep Paleolithic (`> 12,000 BP`) & cross-site / cross-panel / date-gap (`> 100 yr`) / compressed-site leads (including `Ranis ↔ Zlatý kůň`, `Krems-Wachtberg`, `Dolní Věstonice`, `Sunghir`, `Natufians`, Iron Gates inter-site `Padina ↔ Vlasac ↔ Lepenski Vir`, and cross-panel seams to `central_europe_neolithic_ca`, `aegean_anatolia_ba`, `middle_east`, `pontic_volga_steppe_ba`):**
   - *Claim:* Pairwise sharing exceeds ancestry-matched local-peer background and small-deme coalescent expectation (`Study 65` `Kotias Klde` lesson: Mesolithic/Paleolithic hunter-gatherer bands with `Ne ~ 100–500` generate `30–100+ cM` of authentic `>= 12 cM` tracts among unrelated bandmates).
   - *Minimum usable evidence (Stage-2 `evidence_layer.jsonl` promotion):* Zero auto-promotion on the surface pass (`0` cross-site links and `0` `> 12,000 BP` Paleolithic links in `panel.jsonl`). Promotion into `evidence_layer.jsonl` requires ancestry-matched local-peer Stage-2 `4`-way pHMM (`>= 12 cM`, `0/135`-null on both all-SNP and TV channels), balanced `6`-class substitutions (`>= 5/6` or `6/6` unless documented `UDG = minus` with balanced TV classes), `22`-chromosome TV LOCO support (`Genetic Kinship` non-unrelated), compatible dates (or explicit reservoir/published reconciliation), and clear separation above local small-deme peer background (retaining caveated founder-bottleneck hits strictly as `lead` arms / review rows rather than graph links).

## 3. Cohort Hygiene, `_d` Fallback Guard, & Duplicate Controls

1. **Exact Genotype Grid & Provenance (`inputs.tsv`):**
   - Stream read-only from public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`; `2M.geno.zst`, `v66.p1_2M_compatibility.aadr.patch.PUB.{ind,snp}`, `v66.p1_1240K.aadr.PUB.anno`) onto the exact `1,243,531`-SNP `2M_compatibility` grid (`snp_sha256 = 8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`) with `het_profiles == 0`.
2. **Master ID Deduplication & Damage-Restricted (`_d`) Fallback Policy:**
   - Include `Pass`, `PROVISIONAL_PASS`, and `MERGE_PASS` ancient (`BP > 0`) profiles with `>= 20,000` autosomal `1240K` SNPs, strictly disjoint from all `13,955` profiles already owned in `genetic-networks/current` (`81238c08...`) by both `genetic_id` and `master_id`.
   - Prefer non-`_d` pseudo-haploid representatives (`non-_d > non-.DG > Pass > PROVISIONAL_PASS > MERGE_PASS > UDG-treated >= 100k > max snps_1240k`).
   - **Controlled `_d` fallback for iconic deep roots:** Because `~24` European Paleolithic/Mesolithic roots (including `Kostenki14_d.AG.BY.AA`, `Oase1_d.AG.BY.AA`, `GoyetQ-2_d.AG`, `Vestonice15_d.AG`, `Ranchot88_d.AG`, `Brillenhohle_d.AG`, `FRL006_d.AG`) and `2` Near East roots (`I2312_d.AG` Belt Cave, `I3121_d.AG` Ilıpınar) have NO passing non-`_d` representative in `AADR v66.p1`, allow `_d` **strictly as a fallback** when a `Master ID` has zero passing non-`_d` libraries `>= 20k` SNPs. Every `_d` fallback receives `tv_only_guard = 1` + `qc_flags += "damage_restricted_tv_only"`, is excluded from Stage-2 peer null pools (`--peer-exclude-col tv_only_guard=1`), and is **barred from all-SNP-only promotion** (must pass strict `tv_only` confirmation to qualify for any link).
3. **Mandatory `45`-Panel `22`-Autosome Duplicate-Skeleton Guard:**
   - Merge both packed cohorts with the live `43`-panel bundle (`13,955` profiles) and run `prescreen_global.py --uniform-bundle-mask --basis-col cohort_role=isolated` (rank `25`, kin-free isolated reference basis) plus `--identity-only` `22`-autosome checks.
   - Drop any confirmed cross-panel duplicate (`med <= 0.35`, OR `global hold` + `svd_r <= 0.58` on both all & TV, OR same-site low-coverage `med <= 0.50` across `>= 17` autosomes) into `excluded.tsv` and `identity.tsv`.
   - Collapse any confirmed same-sex within-cohort duplicate cluster to its highest-quality representative, logging replicate `mt`/`Y` discordances.
4. **Paired `main` + Pure `tv_only` `Adaptive Kinship` Surface Screens & Surface Promotion Rules:**
   - Run both `main` (all autosomal markers) and `tv_only` (strict transversions) with `20`-seed forward/reverse stability, `window_audit`, and per-site `within_site_baselines.tsv` coarse-leaf compression audit (`< 0.990`).
   - **Auto-promote ONLY strictly within-site (`geo == "within_site"`), contemporaneous (`date_gap <= 100 yr`), post-`12,000 BP` (`mean_ce >= -10050`) pairs** passing Tier 1 (`main`) or Tier 2 (`tv_only` quarantine rescue), subject to:
     - `small_pocket_guard`: any pair with `mean_ce < -6000` (`> 7,950 BP`) or an individual with a cross-site main trigger must show unmistakable close-kin depression (`ratio <= 0.85` AND `ratio_tv <= 0.85`) to auto-promote on the surface pass; otherwise park for Stage-2 local-peer validation.
     - `deep_paleo_guard`: any pair with `mean_ce < -10050` (`> 12,000 BP`, Paleolithic/Epipaleolithic) is **always parked** on the surface pass for Stage-2 local-peer + small-deme review.
     - `damage_restricted_guard`: any pair involving a `_d` fallback profile requires `tv_only` confirmation (`tv_confirmed_12cm`) to auto-promote; otherwise park.
     - `compressed_site_guard`: any site flagged `compressed_lt_099 == 1` requires `tv_only` confirmation (and `ratio <= site_median - 0.05` when dually compressed).
   - **Always park for Stage-2:** all cross-site pairs, all `date_gap > 100 yr` pairs, all `> 12,000 BP` pairs, all sub-`12 cM` genome-wide triggers, and all cross-panel `seam_leads.tsv` pairs.
   - **Positive controls:** Track recovery of all within-cohort `AADR Family relations` pairs (`aadr_family_edges.tsv`), emitting `recorded` arms for triggered controls without a `12 cM` segment.

## 4. Stage-2 Local-Peer Verification & Integration

1. **Global Seam & Parked-Lead Stage-2 Sweep (`03_stage2_verification/`):**
   - Extract all Study 71 parked focal leads (`distant_leads.tsv`), cross-panel `45`-panel OOF-SVD seam leads (`seam_leads.tsv`, `z_all >= 4.5` or `>= 3.5` with `<= 180 yr` Y/mt match, `z_tv >= 2.5`, `ov_all >= 20,000`, `ov_tv >= 4,000`), and key Paleolithic multi-individual clusters (`Ranis × Zlatý kůň`, `Krems-Wachtberg`, `Dolní Věstonice`, `Sunghir`, `Natufians`).
   - Run sharded `stage2_validate.py` (`--peer-exclude-col cohort_role=connected --peer-exclude-col tv_only_guard=1 --peer-min-ratio 0.94 --null-peers 15 --with-pedigree-model --with-genetic-kinship --loco`) on `geekom` (`<= 4` parallel shards, `OPENBLAS_NUM_THREADS=1`), followed by **regional ancestry-matched local-peer sensitivity pools** (e.g., Anatolia/Levant Neolithic pool, Iron Gates / Balkan Mesolithic–Neolithic pool, WHG / European Mesolithic pool, European Upper Paleolithic pool) and `peers.tsv` drift audits.
   - Export any strictly validated cross-site, cross-panel, or rescued within-site pairs (clearing local-peer `0/135`-null all + TV `>= 12 cM` tracts, substitution balance, TV LOCO, and small-deme checks) as `west_eurasian_roots_evidence` (`role: evidence`, `map_id: grch37_1240k_std`), while preserving negative/caveated/founder-bottleneck outcomes cleanly in `final_disposition.tsv` and review arms.
2. **Registry Integration & Verification:**
   - Chain monotonic `trees.tsv` (`Yleaf YFull 14` + `PhyloTree RSRS 17.2`) from `genetic-networks/current` (`7,006` nodes).
   - Register both `main` panels (plus `west_eurasian_roots_evidence` if non-empty) into `genetic-networks`, run `catalog.py --refresh`, `catalog.py --check`, `unittest`, and `verify.py` (`--all-lineages` on `geekom`), plus standalone offline `71_west_eurasian_ancient_roots/verify.py`.

## 5. Public-Data Boundary

Strictly public `AADR v66.p1` and public `genetic-networks` inputs only. No personal or private genomes or hardcoded private paths in committed files.
