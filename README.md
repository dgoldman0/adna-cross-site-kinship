# Ancient DNA Cross-Site Kinship & Haplotype Discovery (`adna-cross-site-kinship`)

A standalone public paleogenomic research repository for cross-study kinship detection, multi-person pedigree reconstruction, curation auditing, ancient-to-modern continuity, and autosomal haplotype benchmarking across public ancient DNA archives (`AADR v66.p1`, Poseidon community archives, and public ENA/SRA alignments).

Standard paleogenomic pipelines typically restrict kinship analysis to single excavations and require relatively high sequencing depth (`~1.0×` capture or `~0.25×` shotgun) for phased IBD calling, leaving cross-study genealogies, sparse or `UDG = minus` libraries, and underrepresented regions unevenly screened. This repository combines imputation-free, structure-adjusted screening with targeted raw-BAM diploid validation, graph-level pedigree reconciliation, and controlled benchmarks of local autosomal patterns.

## Documentation & Ecosystem

| Resource | Role |
|---|---|
| [`STUDIES.md`](STUDIES.md) | Thematic index, chronological study log (`01`–`92`), and planned queue |
| [`PATTERN_ANCESTRY.md`](PATTERN_ANCESTRY.md) & [`PATTERN_METHODS.md`](PATTERN_METHODS.md) | Synthesis and reproduction guide for autosomal pattern, mini-Y, and imputation benchmarks |
| [`paper2/README.md`](paper2/README.md) & [`paper2/HISTORICAL_FINDS.md`](paper2/HISTORICAL_FINDS.md) | Cross-study manuscript synthesis, empirical baseline, and thematic historical findings |
| [`genetic-network-discovery`](https://github.com/dgoldman0/genetic-network-discovery) | Core Python/C/ROCm libraries (`adaptive-kinship`, `genetic-kinship`, `genetic-network-discovery`) and cohort-packing / OOF-SVD / Stage-2 tools |
| [`genetic-networks`](https://github.com/dgoldman0/genetic-networks) | Versioned portable panels, evidence layers, lineage trees, and verified shared genotype bundle bindings |
| [`genetic-pattern-atlas`](https://github.com/dgoldman0/genetic-pattern-atlas) | Frozen autosomal pattern catalog (`atlas-catalog`), diploid audits, and recognition models |

## Current Public Atlas Scope

All published panels and cross-panel evidence layers are registered in `genetic-networks` under `canonical-registry-v1` and `pair-support-v1` (current release `5b5f6c49`):

- **Historical network coverage:** `45` disjoint primary `GRCh37` panels and `13` evidence layers covering `14,475` ancient individuals (`13,051` from `AADR v66.p1` and `1,424` from Poseidon, Cell, and ENA releases) across `124` countries and `3,218` sites, with `7,706` measured chromosome segments linking `3,885` pairs (`202` cross-site).
- **Pedigree & uniparental graph:** `7,502` pedigree records including `878` parent–child pairs (`670` directed, `208` undirected), `506` full-sibling pairs, `39` audited identity holds, and `14,549` Y-chromosome and mitochondrial placements across `7,031` reference tree nodes.
- **Ancient-to-modern & pattern benchmarks:** A deduplicated `3,121`-genome unrelated modern `.DG` mesoscale benchmark (`105` strata) alongside frozen `atlas-catalog` evaluations separating Holocene regional lineage markers from deep Out-of-Africa cold-spot cores, diploid-imputation phase limits, and sparse-pedigree parent-of-origin performance.
- **Shared genotype bundle:** Cross-panel studies read the verified 45-panel bundle maintained by `genetic-networks` ([`GENOTYPES.md`](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md)), selected by explicit registry collection and merge-manifest SHA-256 digests via `genotype_bundle.py`, while each study retains its own source pins for exact replay.

## Analysis Workflow

The study designs describe how coverage affects the choice of methods. The cross-site kinship screens use three stages.

1. **Ingestion & Identity Hygiene:** Harmonizes `AADR v66.p1` (`2M` autosomal grid) with `GRCh37` `1240K` Poseidon packages (`trident` / `pack_panel.py`), runs bidirectional `22`-autosome duplicate-skeleton guards (`p0 / baseline <= 0.65`) within and across studies, audits cross-consortium `.DG` replicates and `UDG = minus` damage balance, and reconciles calendar dates, coordinates, and uniparental calls.
2. **Stage 1–2 — Imputation-Free Screening & Pedigree Orientation:** Runs structure-adjusted regional screens (`Adaptive Kinship 0.5.0`) and kin-free reference-basis out-of-fold SVD prescreens (`prescreen_global.py`), followed by `20`-seed marker stability, transversion-gated `4`-way pHMM consensus, `6`-class substitution balance, `22`-chromosome LOCO jackknifes, ancestry-matched `30`-peer null calibration (`stage2_validate.py`), multi-person pseudo-haploid likelihood models (`Genetic Kinship`), and `hapROH --roh` masking for parent–child vs. sibling separation.
3. **Stage 3 — Targeted Raw-BAM Diploid Validation:** On pivotal cross-site or ancient-to-modern leads with public ENA/SRA alignments, runs `GLIMPSE2_phase_avx512` diploid imputation (`1000G Phase 3` `1240K` panel), phased `ancIBD`, unphased `GP`-Cotterman IBD1/IBD2 calling, imputation-free raw-BAM `IBS0` checks, male `chrX` contamination audits, and `Yleaf`/`HaploGrep3` uniparental calls.

## Core Methodological Constraints

Interpretation across the repository is governed by five empirical boundaries documented in [`STUDIES.md`](STUDIES.md) and [`PATTERN_ANCESTRY.md`](PATTERN_ANCESTRY.md):

- **Damage gating vs. sparse sensitivity:** Pure transversion screens suppress `UDG = minus` deamination artifacts but lose power on low-overlap close kin; studies pair all-SNP and transversion scans and separate reproducible `>= 12 cM` segment links from genome-wide leads.
- **Pedigree symmetry & parental ROH:** Without jointly observed markers phasing across a hub individual, lineal descent and two separate parental paths remain likelihood-equivalent unless additional relatives, dates, or uniparentals break the tie; unmasked parental ROH mimics sibling IBD2 in pseudo-haploid first-degree calls and requires `hapROH --roh` masking.
- **Small-deme founder bottlenecks:** Island, foraging, and bottlenecked cohorts produce long shared tracts among non-pedigree strangers, requiring ancestry-matched local peers and diploid ROH tiers before inferring recent family kinship.
- **Archive metadata & reservoir offsets:** Public compendiums retain inverted parent–child order, study-specific mtDNA corruption, coordinate offsets, and date typos, while freshwater and marine dietary reservoirs can shift accurate radiocarbon dates by `100–400` years.
- **Operating scope of autosomal patterns:** Linked single-chromosome patterns persist at the chromosome-copy scale (`S0_copy`), supplying error-resistant parent-of-origin tags in sparse pedigrees, localized `< 1 cM` tract detection under error, and kin-shared copy leverage once structural, pre-LGM, and African outgroup gates separate Holocene regional markers from deep Out-of-Africa cold-spot cores (which modern-reference `GLIMPSE2` imputation preferentially recovers). Unlinked multi-chromosome constellations track passive Mendelian segregation across offspring—supporting sibship-pooled reconstruction of sparse or absent parents—and separate marriage-bounded enclaves from transitioning mixed settlements and regional pools, while uniparentals, IBD, and genome-wide variants (`PC1..PC10`, `AllRare + CommonTV`) remain primary for kinship, residence bias, migration direction, and blind single-burial attribution.

## Repository Layout & Verification

Start with the [study index](STUDIES.md). Most completed studies keep these files together in the numbered directory or a subdirectory for the population under study.

- `DESIGN.md` — cohort rules, controls and decision thresholds.
- `README.md` — takeaway-first results summary and limits.
- `outputs/` — tracked TSVs, `inputs.tsv` SHA-256 provenance manifests, and exported `panel.jsonl` / `evidence_layer.jsonl` artifacts.
- `figures/` — summary PNG/PDF (and interactive HTML where applicable) figures.
- `verify.py` — standalone offline regression suite checking output hashes, input pins, invariants, and absence of private paths (`python3 -BS <study>/verify.py`).
- `reproduce.sh` — environment-parameterized end-to-end reproduction script (in newer studies).


Study 14 has separate records for [Armenia](14_south_caucasus/armenia/DESIGN.md) ([tables](14_south_caucasus/armenia/outputs/), [check](14_south_caucasus/armenia/verify.py)) and [Lake Sevan](14_south_caucasus/lake_sevan/DESIGN.md) ([tables](14_south_caucasus/lake_sevan/outputs/), [check](14_south_caucasus/lake_sevan/verify.py)). For Study 17 use the [Swahili Coast design](17_east_africa/swahili_coast/DESIGN.md), [tables](17_east_africa/swahili_coast/outputs/) and [check](17_east_africa/swahili_coast/verify.py). Study 16 contains a [proposed Swat Valley comparison](16_south_asia/swat_valley/README.md). Studies 68 and 69 remain deferred.

Run `python3 -BS verify_findings.py` from the repository root to [recount the cross-study comparisons](verify_findings.py) in Studies 37, 52, 57, 63, 70, 73–76, 88 and 91–92. This supplements the individual study checks. The [chromosome 15 rankings](52_levant_palestinian_mesoscale/README.md#chromosome-15) and [imputation denominators](92_deep_core_population_probes/README.md#imputation-coverage) require separate archives.
Large genotype archives, BAMs, and temporary caches remain outside Git in `work/` directories.

## Data Policy & License

All analyses rely exclusively on public ancient and modern genomic archives (`AADR v66.p1`, Poseidon `community-archive`, public ENA/SRA accessions, `1000 Genomes Phase 3`, UCSC `hg19ToHg38`) recorded with SHA-256 checksums in each study's `outputs/inputs.tsv`. No personal or private genomic data are stored or referenced in this repository.

Code is licensed under the [MIT License](LICENSE). Derived tables, portable panels, figures, manuscripts, and documentation are licensed under [CC BY 4.0](LICENSE-DATA). Upstream public archives remain subject to their original terms and citations.
