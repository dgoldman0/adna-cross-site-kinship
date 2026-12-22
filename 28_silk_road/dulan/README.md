# Dulan Wayan Reservoir, Qinghai (`28_silk_road/dulan/`)

**`BB2005.SG` (`658–775 calCE`, male, `Y = O-F20067`, `mt = D4j1b`) and `BB2011.SG` (`605–665 calCE`, female, `mt = M9a1b1`) show consistent second-degree kinship across all three independent reference panels, 20-seed marker-priority checks, 22-chromosome leave-one-chromosome-out (LOCO) jackknifes on both all markers and transversions, six-class substitution audits, and all eight three-person `genetic_kinship.fit_trio` tests.** Neither `AADR v66.p1` (`Family relations = ..`) nor the original publication (*Zhu et al. 2022, iScience*, `doi:10.1016/j.isci.2022.105636`, which ran `lcMLkin` and reported no relationships closer than second-degree) annotated this pair.

[People](outputs/people.tsv) · [Excluded](outputs/excluded.tsv) · [Recorded controls](outputs/relationships.tsv) · [Identity check](outputs/identity.tsv) · [Main pairs](outputs/main_pairs.tsv) · [Nepal pairs](outputs/nepal_pairs.tsv) · [North China pairs](outputs/north_china_pairs.tsv) · [Chromosome audit](outputs/chrom_audit.tsv) · [Trios](outputs/trios.tsv) · [LOCO jackknife](outputs/followup_loco.tsv) · [Reference sensitivity](outputs/followup_ref_sensitivity.tsv) · [Substitution audit](outputs/followup_substitutions.tsv) · [Orientation check](outputs/followup_orientation.tsv) · [Portable panel](outputs/panel.jsonl)

## Sample & identity audit

All 10 published Tubo-period Wayan Reservoir burials (`BB2004.SG`–`BB2013.SG`, `17,041–562,875` SNPs on 1240K, all `Pass` with no archive warnings) entered the primary screen (`45` within-site pairs), paired separately with three independent public reference panels:
- `main`: `113` ancient Tibetan Plateau & Qinghai genomes (`China_Tibet_*`, `China_Qinghai_*`, excluding Dulan; `24` documented AADR positive-control pairs).
- `nepal`: `29` ancient Himalayan Nepal genomes (`5` documented AADR positive-control pairs).
- `north_china`: `20` ancient Northern China / Yellow River genomes (`0` internal controls).

On the 22-autosome identity audit ([`outputs/identity.tsv`](outputs/identity.tsv)), all 45 Dulan pairs were `usable`. For **`BB2005 × BB2011`**, all 22 autosomes were observed with per-chromosome normalized ratios spanning **`0.661` to `1.074`**—weighing against a duplicate or re-sequenced skeleton. Among references, the identity check flagged one Nepal pair (`Suila × U1`, `min = 0.435`, `max = 0.522` across all 22 autosomes) and placed it on `identity_hold`.

## Adaptive screen, positive controls & 20-seed stability

| Fit | Controls triggered / scored | Controls reproducible (`>= 11/20`) | `BB2005 × BB2011` overlap (all / TV) | Ratio (all / TV) | `z` / `z_tv` | Rank by `z` | Baseline coincident span | Priority votes (`>= 11/20`) | Density votes | Disposition |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---|
| `main` (`tibet_qinghai`) | **24 / 24** | **24 / 24** | `21,962 / 4,438` | `0.8437 / 0.8424` | `12.36 / 6.34` | 24 / 7,472 | `chr11:32.99–115.59 cM` | **19 / 20** (`chr11:33.23–45.23`) | 20 / 20 | `segment` (`stable`) |
| `nepal` (`nepal_himalaya`) | **4 / 5** (`L1×L2` `z=4.29`) | **4 / 5** | `22,216 / 4,739` | `0.8455 / 0.8495` | `12.94 / 6.72` | 6 / 728 | `chr11:15.30–112.58 cM` | **12 / 20** (`chr11:19.56–31.56`) | 20 / 20 | `segment` (`stable`) |
| `north_china` | — | — | `19,781 / 4,361` | `0.8435 / 0.8557` | `13.14 / 6.40` | **1 / 418** | none | NA | NA | `genome` |

No other Dulan pair (`44/45`) and no Dulan × reference pair triggered the adaptive screen in any fit (next highest Dulan pair: `BB2009 × BB2012` at `z = 3.06 / z_tv = 2.30` on `4,400` shared SNPs). The [scheduling replay](outputs/followup_orientation.tsv) repeated one pair per fit. Changing the order of one pair leaves its markers unchanged. The 19 and 12 votes each come from 20 draws.

## Deep follow-up robustness checks (`followup_*.tsv`)

1. **22-chromosome LOCO jackknife ([`outputs/followup_loco.tsv`](outputs/followup_loco.tsv)):** Under the `tibet_qinghai` (`n = 97`) single-allele allele-frequency panel, **`onlyAB_2` (second-degree) ranks first on 22 of 22 chromosome omissions on all markers** (`LLR = +144.84` to `+170.85`; margin over `onlyAB_1` = `+35.96` to `+48.06`, margin over `onlyAB_3` = `+10.96` to `+13.83`) **and on 22 of 22 chromosome omissions on transversions-before-spacing** (`LLR = +40.17` to `+50.18`; margin over `onlyAB_1` = `+1.22` to `+7.70`, margin over `onlyAB_3` = `+7.67` to `+9.87`). Omitting chromosome 11 still leaves `onlyAB_2` ahead at `LLR = +144.95` (all) and `+41.33` (TV), indicating a multi-chromosome second-degree signal rather than a single-locus artifact.
2. **Three-reference allele-frequency sensitivity ([`outputs/followup_ref_sensitivity.tsv`](outputs/followup_ref_sensitivity.tsv)):** `onlyAB_2` wins on both ancestry-matched highland references: `tibet_qinghai` (`n = 97`, `12,616 / 3,748` sites: `onlyAB_2 = +169.53` all / `+48.76` TV, margins `+46.14 / +6.20` over `onlyAB_1` and `+13.12 / +9.12` over `onlyAB_3`) and `nepal_himalaya` (`n = 24`, `10,994 / 3,316` sites: `onlyAB_2 = +174.27` all / `+44.26` TV, margins `+48.36 / +4.68` over `onlyAB_1` and `+13.46 / +9.73` over `onlyAB_3`). Under the small lowland `north_china` panel (`n = 20`, leaving only `2,697` / `717` sites with reference depth `>= 14`), `onlyAB_1` and `onlyAB_2` sit within `1.0` LLR unit (`+47.59` vs. `+46.73` all; `+11.38` vs. `+10.45` TV), illustrating how an under-matched lowland reference slightly inflates apparent closeness.
3. **Six-substitution-class & ref/alt audit ([`outputs/followup_substitutions.tsv`](outputs/followup_substitutions.tsv)):** Genome-wide against `tibet_qinghai`, both transition classes (`C/T = 0.8359`, `A/G = 0.8609`, both alleles positive) closely track the major transversion classes (`A/C = 0.8534`, `A/T = 0.8377`, `G/T = 0.8278`, all with `both_alleles = 1`; low-heterozygosity `C/G` has `121.0 vs. 125.43`, ratio `0.9647`). On `chr11`, all four transversion classes drop below `0.65` with positive excess on both alleles (`A/C = 0.4758`, `A/T = 0.6450`, `C/G = 0.1797`, `G/T = 0.6151`; `C/T = 0.6700`, `A/G = 0.8877`), and outside `chr11` transitions (`C/T = 0.8448`, `A/G = 0.8594`) align with transversions (`A/C = 0.8715`, `A/T = 0.8437`, `G/T = 0.8388`).

## Per-chromosome single-allele & both-allele audit

At `~15k` thinned single-allele markers (`0.02 cM` spacing), `pedigree_model.infer` at its default `cost = 10` per segment (calibrated for ~500k-SNP Pacific genomes) called `0` segments ([`outputs/pedigree_measures.tsv`](outputs/pedigree_measures.tsv)), consistent with Study 7's coverage floor. Direct per-chromosome single-allele LLR and reference/alternate excess matching against the `97` single-allele Tibetan/Qinghai reference representatives ([`outputs/chrom_audit.tsv`](outputs/chrom_audit.tsv)) show mosaic excess sharing on **both alleles** across **both all markers and transversions**:

| Chromosome | Best ALL span (`cM`) | `ALL maxLLR` | `all d00 / d11` | `TV maxLLR` | `tv d00 / d11` |
|---:|---|---:|---|---:|---|
| `chr11` | `0.0–135.5` (`n = 1,959`) | **+36.57** | `+57.4 / +37.3` | **+9.96** | `+12.9 / +15.2` |
| `chr01` | `4.0–259.0` (`n = 3,474`) | **+32.27** | `+54.6 / +52.0` | **+5.26** | `+7.1 / +21.8` |
| `chr12` | `14.0–172.0` (`n = 1,961`) | **+25.71** | `+41.5 / +55.9` | **+5.53** | `+6.0 / +5.0` |
| `chr08` | `43.5–165.0` (`n = 1,952`) | **+22.74** | `+30.6 / +30.3` | **+4.08** | `+2.9 / +4.8` |
| `chr03` | `26.5–140.5` (`n = 1,701`) | **+22.08** | `+35.2 / +30.9` | **+12.82** | `+14.0 / +2.6` |
| `chr10` | `10.5–116.5` (`n = 1,435`) | **+19.68** | `+15.9 / +31.2` | **+5.39** | `+2.2 / +11.8` |
| `chr22` | `1.5–73.5` (`n = 812`) | **+15.81** | `+18.0 / +13.1` | **+6.18** | `+9.3 / +2.7` |

*(Note: in the narrow `60`-site consensus slice `chr11:33.23–45.23 cM` in [`outputs/main_windows.tsv`](outputs/main_windows.tsv), `all_observed = 9.0 < 15.04` and `tv_observed = 2.0 < 4.05`, while `r11` sat `-0.31` below panel-wide expectation; both the adjacent `96`-site `nepal` consensus window `chr11:19.56–31.56 cM` [`r00 = +1.41, r11 = +4.71`] and the full `chr11` span [`+57.4 / +37.3` all; `+12.9 / +15.2` TV] show positive excess on both alleles.)*

## Joint three-person pedigree check (`genetic_kinship.fit_trio`)

Testing all eight remaining Dulan burials alongside `(BB2005, BB2011)` across all 70 trio histories ([`outputs/trios.tsv`](outputs/trios.tsv)):
- **`onlyAB_2` (second-degree kinship between `BB2005` and `BB2011`)** wins or ties as the best `onlyAB` history in **8 of 8** trios on both marker maps: `LLR = +63.38` to `+168.49` on all markers (`0.05 cM` spaced) and **`LLR = +30.89` to `+48.88`** on transversions-before-spacing.
- **No third burial joins the family consistently:** `BB2004`, `BB2009`, and `BB2012` exceed `+2.0` over `onlyAB_2` on all markers only (`0.0–0.4` on TV), while `BB2006` exceeds `+2.0` on TV only (`0.0` on all markers).

## Genealogical & archaeological interpretation

`BB2011.SG` (`605–665 calCE`, female, `mt = M9a1b1`) and `BB2005.SG` (`658–775 calCE`, male, `Y = O-F20067`, `mt = D4j1b`) carry distinct mitochondrial haplogroups, which weighs against mother–son, full siblings, and maternal grandmother–grandson. Together with the `~60–75` year offset between their calibrated radiocarbon midpoints (`642 CE` vs. `718 CE`), the evidence favors a **paternal grandmother–grandson** relationship, while leaving **paternal aunt–nephew** or **paternal half-siblings** open under overlapping tails of their radiocarbon intervals.

## Registry lineage comparison & portable panel

Against the 837-person archived registry release ([`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)), `50` compatible uniparental matches emerged (`33` within `180` years; `2` exact within `180` years, both basal `mt = D4` in `BB2004.SG` matching Austrian Early Medieval Avar burials `LEO020.AG` and `LEO139.AG` carrying `D4+195`). The [portable panel](outputs/panel.jsonl) and [companion evidence](outputs/evidence.jsonl) preserve the original results for BB2005 and BB2011. The original test replayed the same marker draws in a different pair order.

In the [subsequent marker direction test](../../29_regional_followup/README.md), the main fit retained a common 12-centimorgan window on chromosome 11. The strongest windows received 19 of 20 votes from the left and 18 from the right. With Nepal references the strongest windows received 12 and 9 votes respectively, below the required 11 votes from each end.
