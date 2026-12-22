# Substudy 15A — Xiongnu-Period Mongolia (`15_eurasian_steppe/xiongnu_mongolia`)

**Main result.** Across `77` quality-passing Xiongnu-period Mongolian burials in public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`), the adaptive kinship screen recovered all `10` of `10` archive-annotated internal family controls (`10/10` triggered across all three reference fits; `10/10` reproducible on `main` and `wider`, `9/10` on `external`) with `0` duplicate-skeleton identity holds, and surfaced four additional biological kinship findings unannotated in AADR `v66.p1`:

1. **`AST001 × SKT009` (`Atsyn-Gol` × `Salkhityn-Am`, `13.55 km`):** the unannotated sixth cross-site edge completing the four-person `mtDNA I1a` clan (`{AST001, SKT003, SKT009, SKT010}`; `z = 14.98`, `z_tv = 9.88`, `20/20` forward and reverse votes, `417.1 cM` across 6 four-way pHMM intervals, `onlyAB_2` LLR `317.9` all / `98.2` TV under the 30-peer nearest-ancestry bank).
2. **`CHN016 × I6232` (`Ulaangom`, `0.0 km`, `Jeong et al. 2020` × `Wang et al. 2021`):** a cross-study pair buried in the same grave (`Grave #48`, Individual #7 and Burial 6) sharing paternal `Y = Q-Y145452` (`z = 9.29`, `z_tv = 7.65`, `20/20` forward and reverse votes, `207.0 cM` across 6 four-way intervals, `onlyAB_3` LLR `119.3` all / `104.3` TV under nearest-ancestry peers), extending `CHN016 × I7028` (`1.5d`) into a three-person `Ulaangom` family cluster (`MN_C03`).
3. **`ATS001 × DA39` (`Atsyn-Am` × `IKh-Tamir / Gol Mod 2`, `348.37 km`, `Jeong et al. 2020` × `Damgaard et al. 2018`):** an independent non-imputed replication of a long-distance elite Xiongnu kinship link previously reported via imputed IBD in *Gnecchi-Ruscone et al. (2025, PNAS)* (absent from AADR `v66.p1`). Sitting just above the `0.95` ordinary ratio ceiling (`ratio = 0.9588`, `z = 6.36`, `z_tv = 5.86`), it passed `20/20` forward and reverse stability across all three fits (`4` baseline segments across chromosomes 4, 5, and 15), carried `70.9 cM` across two chromosome-5 four-way intervals (`6/6` substitution classes with both-alleles excess), and retained `324.0 cM` (`all`) / `248.0 cM` (`TV`) and `onlyAB_3` (`LLR = 85.8` all / `45.8` TV) after matching to the 30 nearest-ancestry Mongolian peers (`genome_tv = 0.9943`).
4. **`I6356 × I7022` (`Ulaangom`, `0.0 km`, `Wang et al. 2021`):** a scoped distant-kinship lead (`Grave #58 Burial 2` × `Grave #11 Burial 7`; `Q-YP1102` / `Q-L712`, `C4a1a3` / `C4a1a+195`) with a `21.86 cM` four-way interval on chromosome 2 (`2:217.54–239.40`), `onlyAB_4` (`LLR = 40.4` all / `16.8` TV), `22/22` leave-one-chromosome-out (LOCO) stability, and no genome-wide mismatch depression (`genome_tv = 1.0535`) under nearest-ancestry matching.

By contrast, two undated `Ulaanzuukh` pairs (`ULN006 × ULN007` and `ULN007 × ULN010`, labeled `Mongolia_Sukhbaatar_MLBA_XiongnuPeriod_LateMedieval` with wide `1650 BCE – 1350 CE` context bounds) triggered `onlyAB_4` under the mixed Xiongnu reference bank (`LLR = 24.3` and `52.2`) but had `0.0 cM` four-way pHMM support and uniform `0.93` genome-wide depression, collapsing to `unrelated` (`0.0 / 0.0`) and `LLR = 9.0 / 2.3 TV` (`genome_tv = 1.004–1.008`) under the 30-peer nearest-ancestry bank—illustrating why localized four-way IBD and matched-ancestry baselines are required before calling distant kinship in heterogeneous steppe panels.

---

## 1. Cohort & Sensitivity Fits

Cohort definition follows [`DESIGN.md`](DESIGN.md) (`1700 <= BP <= 2300` or `"xiongnu"` in `Group ID`, `Assessment = Pass`, `>= 10,000` autosomal SNPs, non-damage-restricted primary row per `Master ID`). Twenty candidate assays were logged in [`outputs/excluded.tsv`](outputs/excluded.tsv) (`DA41.SG` `CRITICAL`, `DA41_d.SG` damage-restricted, `CHN007.AG` and `I6231.AG` `Questionable`, plus low-coverage or superseded entries).

| Fit | People (`focal`) | Scored pairs | Focal triggered | Focal reproducible | Cross-site triggers | AADR controls (`10`) | Table |
|---|---:|---:|---:|---:|---:|---:|---|
| `main` (Xiongnu Mongolia) | 77 (`77`) | 2,900 | 12 | 12 | 3 | 10/10 (`10/10` repro) | [`main_leads.tsv`](outputs/main_leads.tsv) |
| `wider` (`+32` wider Mongolia) | 109 (`77`) | 5,847 | 12 | 12 | 3 | 10/10 (`10/10` repro) | [`wider_leads.tsv`](outputs/wider_leads.tsv) |
| `external` (`+23` Altai/Tuva/Transbaikal) | 100 (`77`) | 4,911 | 12 | 11 | 3 | 10/10 (`9/10` repro) | [`external_leads.tsv`](outputs/external_leads.tsv) |

On `external`, `CHN016 × I7028` (`17,699` SNPs) still triggered (`z = 15.43`, `joint = 1`) with `9/20` forward and reverse votes (`< 11/20` threshold). Zero identity holds occurred across all pairs (`outputs/identity.tsv` logs only the documented `1.0d` `F × M` pair `JAA001 × JAG001` as `close_usable`, `min = 0.6515`, `max = 0.7472`).

---

## 2. Ordinary Triggered Pairs & Boundary Cross-Site Replication

| Pair | Sites (`km`) | AADR | Overlap (`TV`) | Ratio (`TV`) | `z` (`z_tv`) | Votes (fwd/rev) | Both alleles | `pm` all (`TV`) cM | Notes |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `JAA001 × JAG001` | Jargalantyn-Khondii (`0.0`) | `1.0d` | 327,220 (`62,399`) | 0.7555 (`0.7440`) | 36.52 (`28.37`) | 20/20 | 1 | 3,255.5 (`1,606.5`) | `MN_C05`; `panel.jsonl` link |
| `BUR003 × TMI001` | Burkhan-Tolgoi (`0.0`) | `1.0d` | 140,005 (`26,545`) | 0.7162 (`0.7124`) | 33.94 (`24.75`) | 20/20 | 1 | 2,587.0 (`68.5`) | `MN_C02`; `mt = J2b1a2a`; `panel.jsonl` link |
| `SKT002 × SKT006` | Salkhityn-Am (`0.0`) | `1.0d` | 121,031 (`22,747`) | 0.7516 (`0.7406`) | 32.44 (`20.89`) | 20/20 | 1 | 2,054.0 (`25.0`) | `MN_C06`; `mt = G2a1e`; `panel.jsonl` link |
| `AST001 × SKT003` | Atsyn-Gol × Salkhityn-Am (`13.6`) | `2.0d` | 106,690 (`19,904`) | 0.7685 (`0.7517`) | 29.61 (`19.04`) | 20/20 | 1 | 2,359.0 (`0.0`) | `MN_C01`; `mt = I1a`; `panel.jsonl` link |
| `SKT009 × SKT010` | Salkhityn-Am (`0.0`) | `2.0d` | 86,582 (`16,655`) | 0.7992 (`0.7609`) | 24.60 (`17.17`) | 20/20 | 1 | 1,544.5 (`0.0`) | `MN_C01`; `mt = I1a`; `panel.jsonl` link |
| `SKT003 × SKT010` | Salkhityn-Am (`0.0`) | `2.0d` | 43,978 (`8,329`) | 0.7863 (`0.7764`) | 21.78 (`11.92`) | 20/20 | 1 | 368.5 (`0.0`) | `MN_C01`; `mt = I1a`; `panel.jsonl` link |
| `AST001 × SKT010` | Atsyn-Gol × Salkhityn-Am (`13.6`) | `2.0d` | 47,360 (`9,046`) | 0.8026 (`0.7819`) | 20.56 (`12.03`) | 20/20 | 1 | 320.0 (`0.0`) | `MN_C01`; `mt = I1a`; `panel.jsonl` link |
| `TUH001 × TUH002` | Burkhan-Tolgoi (`0.0`) | `2.5d` | 395,377 (`76,254`) | 0.8890 (`0.8911`) | 16.94 (`12.86`) | 20/20 | 1 | 1,438.5 (`562.0`) | `MN_C07`; `mt = B5a2a1a`; `panel.jsonl` link |
| `SKT003 × SKT009` | Salkhityn-Am (`0.0`) | `2.5d` | 194,421 (`36,653`) | 0.8835 (`0.8706`) | 16.52 (`12.43`) | 18/18 | 1 | 1,301.0 (`55.5`) | `MN_C01`; `mt = I1a`; `panel.jsonl` link |
| `CHN016 × I7028` | Ulaangom (`0.0`) | `1.5d` | 17,205 (`3,218`) | 0.7852 (`0.7741`) | 15.48 (`7.67`) | 16/16 | 0 | 0.0 (`0.0`) | `MN_C03`; sparse 95-SNP window (`evidence.jsonl` recorded) |
| **`AST001 × SKT009`** | **Atsyn-Gol × Salkhityn-Am (`13.6`)** | **`-`** | **211,969 (`39,938`)** | **0.8954 (`0.8999`)** | **14.98 (`9.88`)** | **20/20** | **1** | **1,253.5 (`120.0`)** | **`MN_C01`; `mt = I1a`; unrecorded in AADR; `panel.jsonl` link** |
| **`CHN016 × I6232`** | **Ulaangom (`0.0`)** | **`-`** | **436,479 (`85,068`)** | **0.9397 (`0.9371`)** | **9.29 (`7.65`)** | **20/20** | **1** | **716.5 (`586.0`)** | **`MN_C03`; Grave #48 cross-study; `Y = Q-Y145452`; `panel.jsonl` link** |
| *`ATS001 × DA39`* | *Atsyn-Am × IKh-Tamir (`348.4`)* | *`-`* | *463,075 (`96,738`)* | *0.9588 (`0.9527`)* | *6.36 (`5.86`)* | *20/20* | *1* | *324.0 (`248.0`)* | *Boundary (`ratio > 0.95`); replicates Gnecchi-Ruscone et al. 2025 PNAS* |

---

## 3. Scoped Distant-Kinship Review & Ancestry-Matched Audits

Four focal pairs met the pre-registered scoped nomination rules (`outputs/distant_leads.tsv`): three local within-site pairs (`I6356 × I7022`, `ULN006 × ULN007`, `ULN007 × ULN010`) and one open-triangle edge (`I6232 × I7028` at `Ulaangom`, `15,661` overlap, `onlyAB_3` `LLR = 15.9 / 4.1 TV`, too sparse for localized segments). Combined with the boundary cross-site pair `ATS001 × DA39` and the two unrecorded ordinary leads, all six Mongolia audit targets were evaluated under both `regional_outside` (`n = 55`) and `nearest_ancestry_30` (`n = 30` closest-ancestry outside peers by mean transversion mismatch) in [`../outputs/targeted_audits.tsv`](../outputs/targeted_audits.tsv):

| Pair | 4-way cM (`segs`) | `genome_tv` (reg → near30) | `4way_tv` (near30) | `gk` best (`LLR all / TV`, near30) | LOCO (near30) | Classification |
|---|---:|---:|---:|---|---:|---|
| `AST001 × SKT009` | 417.1 (`6`) | 0.943 → 0.957 | 0.760 (`6/6` both) | `onlyAB_2` (`317.9 / 98.2`) | 22 / 22 | Reproducible cross-site clan edge |
| `CHN016 × I6232` | 207.0 (`6`) | 0.963 → 0.981 | 0.739 (`6/6` both) | `onlyAB_3` (`119.3 / 104.3`) | 22 / 22 | Reproducible Grave #48 cross-study link |
| `ATS001 × DA39` | 70.9 (`2`) | 0.921 → 0.994 | 0.602 (`6/6` both) | `onlyAB_3` (`85.8 / 45.8`) | 19 / 19 | Cross-site (`348 km`) replication of PNAS 2025 |
| `I6356 × I7022` | 21.9 (`1`) | 0.996 → 1.054 | 0.886 (`4/6` both) | `onlyAB_4` (`40.4 / 16.8`) | 22 / 22 | Distant-kinship lead (`Ulaangom`) |
| `ULN006 × ULN007` | 0.0 (`0`) | 0.930 → 1.004 | NA | `unrelated` (`0.0 / 0.0`) | 20 / 10 | **Rejected:** ancestry stratification (`MLBA` undated) |
| `ULN007 × ULN010` | 0.0 (`0`) | 0.932 → 1.008 | NA | `onlyAB_4` (`9.0 / 2.3`) | 21 / 21 | **Rejected:** ancestry stratification (`MLBA` undated) |

---

## 4. Unordered 152-History Trios & Panel Export

`Genetic Kinship 0.2.1` (`fit_unordered_trio`, `outputs/trios.tsv` and `outputs/trio_centres.tsv`) was run on every connected `>= 3`-person cluster:

- **`MN_C01` (`{AST001, SKT003, SKT009, SKT010}`, `Atsyn-Gol` × `Salkhityn-Am`, all `mtDNA I1a`):**
  - `{AST001, SKT003, SKT010}` uniquely peaks at **`AST001:parent_siblings`** (`all = 895.53`, next centre loses `20.59`; `tv = 404.74`, next centre loses `8.60`).
  - Both `{AST001, SKT009, SKT010}` and `{SKT003, SKT009, SKT010}` uniquely place **`SKT010`** at the centre (`SKT010:branches_1_1`, next centre loses `39.4–63.0` all / `22.4–37.0` TV; gain over best single-pair history `+327.9` to `+334.7` all).
  - `{AST001, SKT003, SKT009}` favours **`SKT003`** as centre (`branches_1_2 / descent_1_2 / reverse_1_2`, next centre loses `4.9` all / `22.9` TV).
- **`MN_C03` (`{CHN016, I6232, I7028}`, `Ulaangom`):** supports joint three-way kinship over any single-pair history (`gain = +33.49` all / `+24.84` TV), placing `CHN016` at the centre on all markers (`branches_3_1`, next centre `I7028` loses `4.85`) and tying `CHN016` and `I7028` within `0.58` log-likelihood units on transversions.
- **`MN_C08` (`{ULN006, ULN007, ULN010}`, `Ulaanzuukh`):** included automatically in `clusters.tsv` from the un-gated regional `genetic_kinship` pass (`gain = +12.2` all / `+10.6` TV) and explicitly flagged as rejected above once four-way pHMM (`0.0 cM`) and nearest-ancestry matching are applied.

Standalone registry artifacts: [`outputs/panel.jsonl`](outputs/panel.jsonl) (`77` people, `11` measured links passing all quality gates including `both_alleles_excess = 1` and `date_gap_yr = 0`, digest `8dd1b1aa6a5ac377d9a751c045d5cf60b49fe8b5a6a83ae9b451750abf9e0799`) and [`outputs/evidence.jsonl`](outputs/evidence.jsonl) (`77` birth records, `12` arm records retaining `CHN016 × I7028` as `recorded`).

---

## 5. Comparison Against the 1,000-Person 7-Panel Collection

Comparing all `77` focal burials (`0` already in `genetic-networks/current`) against the `1,000`-person 7-panel collection (`dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11`, [`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)) returned `660` matches with `min_birth_gap <= 180 yr` (`64` exact: `3` Y-DNA, `61` mtDNA). The three exact contemporaneous Y-DNA matches are:

- `BUR003` (`MN_C02`, `Burkhan-Tolgoi`) ↔ `SMV002.AG` (`jewish` comparator, Shmakovo, Kurgan Oblast): **`Y = R-Y52`** (`gap = 0 yr`).
- `UGU006` (`Uguumur-Uul`) ↔ `I14824.AG` (`jewish` comparator, Zeytinliada, Anatolia): **`Y = J-Z2331`** (`gap = 0 yr`).
- `UGU005` (`Uguumur-Uul`) ↔ `C3333.AG` (`xinjiang`, G218, Yili Valley): **`Y = R-Z93`** (`gap = 91 yr`).
