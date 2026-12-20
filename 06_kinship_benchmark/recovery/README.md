# Which relatives reached the shortlist?

**Both rankings filled every pooled shortlist with archive-listed relatives.** In the Vienna Basin the adaptive and PLINK lists shared only two pairs, yet all 25 pairs on each list were recorded first-degree relatives. Our segment check kept all 25 on the adaptive list and 18 on PLINK’s list. All seven losses had passed our own genome-wide detector as well. The adaptive ranking selected pairs with enough shared markers for our follow-up more consistently. These results give no evidence of greater initial recovery at 25 slots.

The [registered comparison](DESIGN.md) used 94 people from six Swedish tombs and 570 from three Austrian cemeteries. We fitted the populations separately and repeated each fit by site wherever the method allowed. The inputs were coded and the predictions locked before joining them to the family records. Some individual examples were visible in the papers during preparation. Treat this as an exploratory comparison of recovery. Shared use of the host excludes speed comparisons. The Hungarian panel and the experiment with independent reviewers remain separate.

## Equal review capacity

Each method ranked the same eligible pairs. The adaptive ranking used the regional score. PLINK ranked the proportion of observed alleles that differed. READv2 divided that same fraction by a common median and produced the same ordered shortlist as PLINK in all seven fits with eligible pairs. Its own relationship classifications are a separate test. Each ranking sent up to 25 pairs to the same 12-centimorgan segment test, with no replacements.

| Pooled population | Ranking | Archive-listed in first 25 | Listed after segment check | Median shared markers |
|---|---|---:|---:|---:|
| Falbygden | Adaptive | 25 | 25 | 111,960 |
| Falbygden | PLINK | 25 | 24 | 87,600 |
| Vienna Basin | Adaptive | 25 | 25 | 327,739 |
| Vienna Basin | PLINK | 25 | 18 | 100,278 |

The Swedish lists shared 19 pairs. One additional adaptive selection was second degree in the archive and first degree in the source table. The [prespecified combined controls](outputs/controls.tsv) exclude disagreements. On that definition Sweden scored 24 versus 25 before follow-up and 24 versus 24 afterwards. In Vienna both control definitions give the same shortlist counts. The [paired counts](outputs/contrasts.tsv), [shortlists](outputs/shortlists.tsv) and [overlap diagnostics](outputs/shortlist_diagnostics.tsv) preserve the distinctions.

The rankings also sampled the cemeteries differently. In the [pooled Vienna fit](outputs/breakdown.tsv), 23 adaptive selections came from Mödling and two from Csokorgasse. PLINK selected nine from Mödling, fifteen from Leobersdorf and one from Csokorgasse. Neither ranking put an inter-cemetery pair in its first 25. A search for connections between settlements needs evaluation beyond that list.

### Where the segment check lost relatives

All seven lost Vienna pairs had only 5,352–10,837 jointly observed markers. READv2 called each one first degree. Our ordinary detector also flagged each one, but none had a qualifying interval on both marker sets before resampling. The smallest overlap on the adaptive list was 236,787 markers. The single Swedish loss followed the same sequence at 13,964 markers.

We checked this pattern after unsealing across **all** archive-listed first-degree pairs in Vienna. Every scorable pair received the segment test, irrespective of either ranking. The last column counts a recurring interval in at least 11 of 20 marker selections.

| Shared markers | Listed pairs | Scorable pairs | Adaptive flags | Stable segments |
|---|---:|---:|---:|---:|
| 3,000–19,999 | 82 | 75 | 64 | 4 |
| 20,000–99,999 | 129 | 101 | 82 | 67 |
| 100,000 or more | 171 | 152 | 140 | 147 |

The [archive counts by degree and overlap](outputs/archive_groups.tsv) show why a missing segment is weak evidence against close kinship in sparse data. The difference between 4 of 75 and 147 of 152 describes an association. Coverage, ancestry and family composition vary together. No new cutoff was fitted.

## How many recorded relationships did each detector recover?

The primary control set includes unambiguous first- through third-degree calls from the archive or the published analysis. It excludes unresolved and conflicting degrees. The archive comparison uses every pair with a unique degree in the archive, regardless of the publication's estimate. Method columns give **recorded pairs recovered**. The number of alerts in parentheses includes all calls sent forward by that detector.

| Population and control set | Controls | Scorable by both | Adaptive flags | READv2 calls | Wider route with stable segment | Every scorable pair tested for a stable segment |
|---|---:|---:|---:|---:|---:|---:|
| Sweden, combined | 667 | 528 | 70 (79) | 150 (195) | 81 | 87 |
| Sweden, archive | 101 | 100 | 74 (79) | 100 (195) | 75 | 75 |
| Vienna, combined | 3,536 | 3,251 | 987 (1,018) | 2,996 (3,917) | 923 | 1,036 |
| Vienna, archive | 3,454 | 3,223 | 978 (1,018) | 2,944 (3,917) | 947 | 1,060 |

READv2 recovered more relatives while raising more alerts. Restricting the combined controls to the same scorable pairs leaves 138 versus 70 recoveries in Sweden and 2,731 versus 987 in Vienna. In Vienna the ordinary adaptive detector found three combined controls missed by READv2. The wider route followed by segment testing retained 13 combined controls missed by READv2. These comparisons count a degree-one through degree-three alert as recovery. READv2 matched the exact archive degree for 377 of 382 first-degree Vienna pairs and 29 of 30 Swedish pairs. The adaptive detector supplies no degree estimate.

**Cross-site performance.** Both detectors found all three Swedish archive pairs across tombs. In Vienna all 45 inter-cemetery controls were scorable. READv2 found 35, the ordinary detector 19 and the wider filter 38. The shared check retained the same 17 documented pairs from READv2 and the wider route. The latter also retained 14 unlisted pairs. The automatic background rule retained 17 documented and 12 unlisted pairs. An unlisted alert remains unresolved. [Cross-site counts](outputs/locations.tsv) and [paired recoveries](outputs/contrasts.tsv) preserve the difference between routing and segment evidence.

**Local fits.** [Adding local results](outputs/refit.tsv) to pooled predictions raised exhaustive stable recovery from 87 to 89 combined controls in Sweden and from 1,036 to 1,131 in Vienna. Of the 95 added Vienna pairs, 53 lacked an eligible pooled score and 42 had been eligible. Hjelmars rör retained only 644 markers in its 12-person fit, so the adaptive method could score none of the 66 pairs locally. Pooling made 55 scorable. The [three smaller tombs](outputs/fits.tsv) contributed to the pooled fit only. An unavailable result counts as an abstention.

## Limits of the relationship records

In [Seersholm et al.](https://doi.org/10.1038/s41586-024-07651-2), the published [Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11291285.1/41586_2024_7651_MOESM4_ESM.xlsx) supplied 580 Swedish pairs absent from the archive control list. Of these, 479 involved at least one individual below 0.1× sequence depth. In a post-release check, 422 of the 580 reported degrees fell outside the ranges implied by the paper’s midpoint rule applied to the displayed relatedness coefficient. We allowed 0.005 for rounding and used the more permissive lower bound of 0.0625 for third degree. The discrepancy remains unexplained. The [source audit](outputs/swedish_labels.tsv) preserves the original classifications. The raw combined Swedish denominator is unsuitable for estimating pedigree sensitivity. Among the 87 pairs with matching degrees in both sources, READv2 flagged 87 and our detector flagged 68.

In [Wang et al.](https://doi.org/10.1038/s41586-024-08418-5), the Austrian KIN table covers within-site comparisons. The archive supplies the individually identified cross-site controls. We omitted 19 potential identity or commingling cases and 36 additional people flagged for contamination above 5% before scoring. One Swedish archive identity spanned multiple source individuals and was also omitted. A remaining Austrian [READv2 identity warning](outputs/identity_warnings.tsv) rests on just 166 shared markers including 37 transversions. It was outside the adaptive comparison and receives no biological interpretation.

The archive and publication estimates share samples and may reuse evidence. Neither provides known negatives. Related pairs share people, and repeated fits share observations. The exercise measures recovery of these records and does not establish false-positive rates, discovery of new relatives or general superiority across populations.

## Reading the records

[Reproduction instructions](REPRODUCE.md) give the public sources, environments, file checks and commands. The [pair accounting](outputs/recovery.tsv) includes the full alert totals and unresolved categories. [Breakdowns](outputs/breakdown.tsv) show site combinations, dates, overlap, abstentions and native READv2 categories. [Omissions](outputs/omissions.tsv) exclude each site's pairs in turn without rerunning the detector.

Panel prefixes S and V denote Sweden and Vienna. Suffix 0 denotes pooling. Numbered sites follow the [inventory order](assemble.py) from Frälsegården through Holma and Mödling through Csokorgasse. L combines local fits, P restricts pooled predictions to the same local opportunities, and U counts the union once per pair. Only the pooled and individual fits have their own review budgets. READv2 codes −1 and −2 denote an uncertain third-degree call and an identity warning, respectively. The script reserves −3 for missing information and 0 for a native unrelated call.
