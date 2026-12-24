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
| Monotonic `trees.tsv` extension (PhyloTree 17-FU1 mtDNA) | `5,721 → 5,777` (`+56` mt nodes; `0` Y relabels) | [outputs/trees.tsv](outputs/trees.tsv) |
| Portable `panel.jsonl` SHA-256 digest | `691cc567176ab1f4974dbac2fcbfc4b402f4a9c14f93c426e8a1faf54bbd8d58` | [outputs/panel_summary.tsv](outputs/panel_summary.tsv) |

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

## 4. Lineage Notes & Caveats

- **Mitochondrial DNA:** Gretzinger et al. called mitogenomes with `HaploGrep 2` (`PhyloTree 17-FU1`). Extending `trees.tsv` monotonically against `mt.xml` adds `56` exact PhyloTree branches (`5,721 → 5,777`), leaving `20` private-mutation `+pos` labels (`H+152`, `H1b1+16362`, etc.) unmapped. Because `4` autosomal-identical clusters carry incompatible `.janno` mtDNA strings across replicates (`NDW163`, `NDW157`, `PC1005`, `RTW010`), downstream lineage searches should treat mtDNA calls on those four representatives as flagged for review.
- **Y-Chromosome DNA:** Gretzinger et al. assigned Y haplogroups manually against `ISOGG v15.73` (`2019–2020`) without exporting defining Y-SNP markers in `.janno` (`11` exact matches to `y.json`; `247` pure ISOGG paths such as `R1a1a1b1a2b3a4a2~` and `I2a1a2b1a1`). Following the Study 51 `b0f0666` projection contract, raw ISOGG labels are preserved verbatim in `outputs/people.tsv` without unverified relabeling.
- **Standalone Status:** `outputs/panel.jsonl`, `outputs/evidence.jsonl`, and `outputs/trees.tsv` are exported as standalone offline-checked artifacts inside Study 54 ready for optional future integration into `genetic-networks`.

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
- [build_panel.py](build_panel.py) — Curated TSV assembly, standalone `panel.jsonl` / `evidence.jsonl` export, and monotonic `trees.tsv` extension.
- [make_figure.py](make_figure.py) — Four-panel summary figure builder ([figures/slavic_period_summary.png](figures/slavic_period_summary.png)).
- [verify.py](verify.py) — Standalone offline audit suite.
