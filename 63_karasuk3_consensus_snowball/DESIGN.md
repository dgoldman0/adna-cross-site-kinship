# Study 63 — True-Diploid Consensus-Template Snowball from the Karasuk-3 Afanasievo Nuclear Family (`63_karasuk3_consensus_snowball`)

## 1. Scientific Motivation & Pre-Registered Question

Earlier-to-even-earlier backward haplotype snowballing from imputed medieval Jewish loci into Roman-era and earlier cohorts previously yielded zero externally validated cross-era tracts (Studies 05, 06, 18, and 22 in companion historical-network benchmarks), leaving open whether ancient-to-earlier consensus scanning fails generally or failed specifically under sparse imputed seed coverage and wide millennium-scale population gaps.

Here we test the complementary regime using **true un-imputed diploid ancient genomes** already stored in public `AADR v66.p1` (`2M.geno.zst`, zero BAM downloads) across a tight founder-migration horizon: the four-person **Karasuk-3 Afanasievo nuclear family** from Khakassia (`~2757–2529 BCE`), scanned via `genetic-network-discovery/tools/experimental/scan_consensus.py` (commit `d0c1919` / `36c6c4c`) against both unpaneled Afanasievo burials and the full `32`-panel `genetic-networks` catalog (`11,503` genotyped historical profiles spanning the Neolithic through the Early Modern period).

---

## 2. True-Diploid Seed Family & Mendelian Phasing Scheme

All four Karasuk-3 `.DG` genomes (`I3950.DG` father `27.5×`, `I3388.DG` mother `11.5×`, `I3949.DG` son 1 `27.1×`, `I6714.DG` son 2 `22.7×`) carry native `0/1/2` diploid genotypes on the `AADR v66.p1` `2M_compatibility` grid (`1,243,531` markers). Before template generation (`prepare_karasuk3.py`), we enforce three hard QC checks:

1. **Autosomal call rate & heterozygosity:** Native diploid call rates `>= 90%` and realistic autosomal heterozygosity (`14%–16%`), separating true `.DG` diploids from pseudo-haploid `.SG`/`.AG` records (`0%` heterozygosity).
2. **Polarity concordance against `.SG` replicates:** `>= 99.5%` homozygote allele concordance between each `.DG` profile and its matching `.SG` record (`I3950.SG`, `I3388.SG`, `I3949.SG`, `I6714.SG`).
3. **Mendelian pedigree consistency:** Parent–offspring autosomal opposite-homozygote (OH) rate `< 0.5%`, full-sibling OH rate `~1%`, and unrelated parent–parent OH rate `~4%`.

Across autosomes `1–22`, `build_loci.py` tiles `8 cM` windows (`4 cM` step, `>= 200` autosomal SNPs/window) into Mendelian-phased single-copy consensus templates:
- For each window and parent (`PAT` dated `-2757.0 CE`, `MAT` dated `-2700.0 CE`), informative sites where the focal parent is heterozygous (`1`) and the other parent is homozygous (`0` or `2`) test whether both sons inherited the same parental haplotype (`>= 20` informative sites and `< 5%` discordance between `I3949.DG` and `I6714.DG`).
- Shared parental windows merge into a `3`-carrier template (`PAT_BOTH` / `MAT_BOTH`); discordant windows emit separate `2`-carrier templates (`PAT_S1` + `PAT_S2` or `MAT_S1` + `MAT_S2`), yielding `2,762` phased loci (`2,744` valid templates passing carrier-conflict and forced-site gates).

---

## 3. Two-Arm Evaluation Design & Hotspot / Euchromatic Gates

1. **Arm A — Within-Afanasievo positive control & unpaneled network (`53` targets):** All unique passing `>= 20,000`-SNP Afanasievo and Karasuk-3 pseudo-haploid profiles in `AADR v66.p1` not already owned by the `32`-panel network and excluding the four seed skeletons (`52` candidates across Russia, China/Xinjiang, and Mongolia plus **`I3951.SG`**, the annotated Karasuk-3 paternal grandmother / `1st`-degree mother of `I3950.DG`, scored as a built-in positive control for paternal-vs-maternal specificity).
2. **Arm B — Full `32`-panel global scan (`11,503` targets across `6` parallel chromosome shards):** The synchronized `32`-panel `genetic-networks` bundle (`ca634257` / `c78b7e05`, `0` raw heterozygotes, complete `mean_ce` and `date_range` backfilled from `panel.jsonl`), scored with Steppe-matched reference allele frequencies computed across all `813` `pontic_volga_steppe_ba` profiles (`--af-col owning_panel=pontic_volga_steppe_ba`).
3. **Scanner parameters (`scan_consensus.py`):** Alternating `250 kb` physical-block two-half replication (`min_af = 0.05`, `max_af = 0.95`, `min_n_half = 25`, `min_tv_half = 5`, `min_z_half = 2.5`, `min_ztv_half = 0.0`), `2 cM` continuity bins, `15 cM` flanking HMM, `5 Mb` OH padding, `direction = all`, and `target_het_policy = fractional`.
4. **Euchromatic hotspot & physical-span audit (`analyze_results.py`):** Any `(chrom, start_cm, end_cm, side)` window accumulating `> 5` `continuous_all_carrier` hits across `11,503` profiles (flagging shared ancient background blocks or pericentromeric hotspots such as `chr20:48–68 cM`) or spanning `> 20 Mb` physically per `8 cM` window is logged in `outputs/arm_b_hotspot_audit.tsv` and excluded from primary enrichment, merged tracts, and multi-chromosome tallies.

---

## 4. Interpretive Scope & Repository Hygiene

- **Founder-bottleneck haplotypes rather than close pedigrees:** Yamnaya and Afanasievo populations share a sharp founder bottleneck separated by roughly `10–15` generations (`~300–450` years). Clean `8–16 cM` pseudo-haploid consensus hits track shared founder-lineage segments rather than specific close genealogical degrees, and remain unverified leads pending targeted Stage-3 diploid (`GLIMPSE2` / `ancIBD` / raw-BAM) follow-up. Accordingly, this pilot exports **no** `evidence_layer.jsonl` into `genetic-networks`.
- **Public-data boundary:** All inputs derive strictly from public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`) and the public `32`-panel `genetic-networks` release. All scripts take file paths via CLI arguments, with zero private paths or personal genomes in tracked files.
