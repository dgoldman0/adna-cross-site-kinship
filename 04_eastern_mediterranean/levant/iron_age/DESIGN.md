# Does extending the Levant sample into the Iron Age change the network?

## Evidence known before scoring

The [earlier study](../bronze_age/README.md) included everyone passing its
rules with archive means 2000–1200 BCE. The [merged comparison](../../../24_beniamin_noratus/merged/README.md)
at `dac05b3` found that the maternal label of the Ashkelon infant ASH2-3,
I1, contains I1c1a, reported for I18481 from Noratus. The pair already
failed the autosomal screen. The archive metadata, sample counts and
published family and lineage labels are known. Tests of those same people
are follow-up analyses, with no claim of independent replication.

## Five additions

Apply the [same geographic and assay rules](../bronze_age/DESIGN.md)
to [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) means strictly later
than 1200 BCE through 900 BCE inclusive. Use the four hashed archive files
on the 2M compatibility map. In Israel, Jordan, Lebanon and Syria retain
Pass, Provisional_Pass or Merge_Pass prefixes, at least 50,000 autosomal
1240K markers, no damage-only records and one assay per individual by
decreasing coverage then ID. Record all exclusions. Expect ASH008, ASH087,
ASH135, I4517 and I2201. Keep ASH066 excluded under the original quality
rule. Check master IDs, assays, localities, skeletons, sex, libraries,
family records, mitochondrial and Y labels. Distinguish calendar estimates
from archaeological periods. Record overlapping ranges, gaps up to 100,
101 to 280 and longer gaps in calendar years as in Study 24. The limits
guide interpretation and never select results.

* Add the five to a separate Eastern Mediterranean panel. Preserve the
  80 people, starting roles, all source intervals and family records.
  Add no links from labels or unconfirmed screens. Preserve both Beniamin
  holds. Leave the primary registry and earlier results unchanged.
* Test all ten new pairs and the five people against the 832 distinct
  historical people in the Study 24 union. The primary local fit uses the
  original 68 and the five additions. Test the eight published local
  family pairs separately, including the four sibling pairs. Use local
  family representatives from Study 4. For sensitivity and wider coverage
  use the four Study 24 fits, each with the same added five. Retain the
  regional family selections in these fits. Include all 12 published
  Armenian controls and both disputed pairs in each. Prefer the local
  fit for the 350 local comparisons, the Mediterranean fit for comparisons
  with the Armenian sample and Study 24's original group for everyone
  else. Keep all alternate fits separately. Report the seven Study 24
  people together. Reserve the same six absent Tàrrega assays and the
  same damage-restricted assay as unavailable in the autosomal comparison.
* Compare direct maternal and Y labels and eligible nested branches on the
  [Study 21 trees](../../../21_lineage_branches/README.md). Retain
  flags, unavailable observations and unresolved labels. Require the
  same archive policy for the additional Armenian and Iron Age profiles.
  Keep warning-bearing calls outside accepted matches. Report separate
  counts for date-compatible and remote matches.

Use the [regional scanner](../../../20_middle_east/score.py) and the same
[comparison rules](../../../24_beniamin_noratus/merged/DESIGN.md). Screen
identity over 22 autosomes first. Hold missing chromosomes and uniformly
low differences with normalized maximum at most 0.65. Review new alerts
before scoring. The previous Pacific holds and Liarsang-Bon twins are
known. Stop on any additional scanner identity warning. Omit chromosome
18 from genetic discovery. Require a stable three-rotation model, 3,000
shared markers, 600 transversions and positive sharing in both allele
orientations on each set. Retain all genome-wide leads with mismatch
at most 95% of expectation and standardized deficits at least 4.43
overall and 2 on transversions. Record independently whether a shared
12-centimorgan window recurs in at least 11 of 20 priority selections,
the density controls and the effect of omitting that chromosome. Retain
weaker balanced results at 1.5 and 0.5 and isolated windows separately.
Check original sample and family tables for candidates before any novelty
claim. Test sensitivity by reversing tasks and replaying extraction.
Failure of controls limits negative evidence. The fits reuse the same
genomes and cannot establish a pedigree, migration or absence of kin.

## Maternal comparison

Use the complete public alignments of the [Ashkelon infant](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609216/)
(ERR3134231, both library aliases) and the [Noratus man](https://doi.org/10.1126/science.abm4247)
(ERR10043705, dedicated mitochondrial capture). Check ENA sample identities,
sizes and MD5 plus local SHA-256. Use one-based coordinates on the revised
Cambridge Reference Sequence (NC_012920.1), checking alignment names,
lengths and reference agreement. Read the pinned Study 21 PhyloTree build
17. Assess I1 then every substitution on the direct path I1c, I1c1 and
I1c1a. Record the 455 insertion separately if callable. Check alternate
immediate I1 daughter branches for contradictory evidence. Compare the
two mitochondrial sequences at all mutually callable substitutions too.
Use the reported Noratus branch as a positive control and known I1 sites
as internal checks. A passing control on the same specimen can establish
recoverability, not independent validation of the published call.

Exclude unmapped, secondary, supplementary, duplicate and failed reads.
Require mapping and base qualities of at least 30. Count one fragment
per aligned endpoint pair and orientation across reads, discarding
discordant bases within a group. Require at least three fragments with
at least 80% agreement after trimming three bases from each end, then
repeat with five bases trimmed. Report untrimmed support, strand counts
and all missing sites. Require agreement under both trims for a robust
base. Separate transitions from transversions. Inspect strand balance
and report whether discordances persist with both orientations represented.
Do not assign a finer branch from absence of reads. Require at least
two supported derived substitutions at each successive level and no
supported contradiction for a positive refinement. One conflicting
marker merits review. Multiple robust ancestral calls at a level argue
against descent down that branch. Report any finer label as provisional
when transversions are uninformative. No mitochondrial match alone can
identify close family or establish a place or date of origin.

Compact source downloads should total about 20 MB. Allow 4–12 minutes
of compute for the regional fits and replay with no more than 12
low-priority workers, one numerical thread each, and under 5 GB of
temporary space. The mitochondrial counts use streaming reads.

## Follow-up after the primary mitochondrial counts

In the dedicated Noratus mitochondrial alignment, 6359G met both
quality checks but 6267 showed G, where the registered tree lists
G6267A. The Ashkelon alignment had too few observations to call either
site. Inspect the public nuclear capture of the same Noratus library
(ERR10042921) for mitochondrial reads. Check the ENA index and byte
ranges and require a complete count against its mitochondrial index.
Use the same base, fragment and trimming rules for all eight target
substitutions. Treat this as a technical check of the reported sequence.
The captures may share molecules. Do not pool the observations. If no
mitochondrial reads exist in this capture report that limitation.

For reversions only, interpret the exclamation mark on the pinned
tree as undoing the named mutation. Check against the
[Build 17 mutation list](https://www.familytreedna.com/mtDNA-Haplogroup-Mutations.aspx).
In particular the returned base is C at 16311 and G at 16391. This
affects the upstream I1 and alternative I1d annotations. None of the
eight target sites is a reversion. Keep the registered branch criteria
unchanged.
