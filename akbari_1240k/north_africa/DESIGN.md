# Akbari comparisons with North Africa

Two questions arose from the [completed screen](../screen/README.md).
Do the five Carthage matches persist against other Punic burials? Does
the concentration of weaker leads to prehistoric North Africa reflect a
broader genetic affinity among people given the same regional and date
labels? The original scores, dates, coverage, control identities and group
counts are known. The following choices precede the new comparisons.

## Shared observations

Use the joint screen in commit `c104b2b` with its original
[collection, genotype bundle and tool pins](../screen/outputs/inputs.tsv).
Verify the registered bundle ending in `d2c33` and the saved joint roster,
marker map, calls, embedding, adjusted ratios and overlap arrays. Preserve
all [identity exclusions](../README.md#identity-review-before-joint-use),
including the 55 capture holds. Exclude renewed review pairs from inference
and their members from peer pools. Keep all 704,968 observed autosomal
positions on the historical GRCh37 map and the original 137,825
transversions. Use no imputation. Review specimen codes, sex, mitochondrial
calls, reported dates, source methods, quality warnings and previous
family records separately from genetic ranking.

## Carthage

Enumerate all 14 Carthage profiles against the 34 captures labeled `SE`
at 2,500 years before 1950 and the fifth lead’s capture, `I35168.TW`.
Count adequate overlap at 20,000 calls including 4,000 transversions.
Retain the original nominations without choosing new cutoffs. Compare
each of the five captures with all five historical endpoints in the
[queue](../../STUDIES.md#proposed--queued-studies). The other 20 pairings
control for reuse of the same samples. Their status as nonleads makes
this a specificity check conditional on selection.

Use unrelated historical reference profiles labeled `Tunisia_Punic*`
from Carthage and Kerkouane. Exclude all five historical endpoints and
`I24215.AG.TW` given the [extended family](../../36_punic_greek_med/README.md).
Repeat the five nominated comparisons with the authors’ unrelated
`SE` 2,500 group, excluding the nominated captures. This sensitivity
check makes no assumption about their burial sites. Include the recorded
Kerkouane mother and daughter `I24494.AG` and `R11780.SG` and the recorded
second-degree comparison `I24193.AG` with `I24494.AG` in both runs.
Require the mother–daughter control to pass before interpreting a positive
run. Failures do not rule out real relationships.

## The southwest group and the Maghreb

Keep the full 161 captures labeled `SW` at 1,200 years before 1950 for
the inventory. Enumerate their comparisons with all screened Moroccan,
Tunisian, Algerian and Libyan profiles and the Canary Island profiles
in the Maghreb panel. Test all 85 nominated pairs involving 19 captures
and 15 prehistoric references against the remaining unrelated southwest
captures at this date. Use the Lucena parent and child `I35804.TW` and
`I37209.TW` as a technical positive control. These peers represent one
side of each comparison. Sparse data, untreated libraries and the lack
of contemporaneous mainland references limit the interpretation.

For population comparisons use all unrelated, damage-treated Twist
captures in this southwest group. Prune any remaining pairs in the
strict three-screen [intersection](../screen/outputs/shared.tsv) by
retaining the highest transversion coverage first, breaking ties by ID.
Keep those with at least 30,000 observed transversions. Compare nominated
and remaining people on the same sites. This contrast is descriptive
because the nominations used the whole genome.

Test for a more general signal by ranking these people afresh on odd
autosomes and evaluating them on even ones, then reversing the split.
Rank by mean allele product (person minus southwest group) times
(15 discovery references minus Iberia). Keep the same number as the
eligible nominees. Compare the selected and remaining people on the
other chromosomes by the mean of (selected minus remaining) times
(reference A minus reference B). Positive values favor A. The two primary
contrasts compare Roman Algeria and the Canary Islands separately against
Iberia. Also compare each with Italy, the Iron Age Levant and Nubia,
and compare those three alternatives against Iberia. Use transversions
first and repeat the original grouping on all markers. These tests reuse
individuals and related populations. The splits check sensitivity to
marker choice, without supplying independent replication.

Use the three Sitifis profiles for Roman Algeria. For the Canaries use
the Maghreb panel’s `CAN.` and `gun` samples with at least 8,000
transversions, excluding `gun008.SG` because of the reported
[Gran Canaria match](../../47_north_africa/README.md). Repeat the two
primary contrasts without the most influential selected person and
with each reference person omitted in turn wherever possible. Use
singletons in the original historical basis with at least 30,000
transversions for Iberia (Spain and Portugal excluding the islands),
Italy and Nubia (Sudan), 400–1000 CE by reported mean, and the Levant
(Israel and Lebanon, 1200–1 BCE). Remove identity review counterparts.
Check that Roman Algeria and the Canaries show shared affinity relative
to Italy and Iberia as a positive control.

Give each observed position equal weight and require at least one
observation per reference group and half of each southwest group.
Require 10,000 usable sites and all 11 chromosomes per test half. Report
delete-one-chromosome jackknife errors, effect signs and site counts.
Call the broader affinity supported only if both primary contrasts and
the positive control exceed three jackknife errors on transversions,
both directions of the split favor each primary reference, and no single
tested omission reverses either full contrast. Treat the threshold as
a descriptive stability rule. Do not infer a country of origin, an
ancestry percentage, movement or a historical community from this test.

## Pair assessment

Use Discovery Stage 2 with the saved joint coordinates and adjusted
ratios. Select up to 20 peers per pair with at least 200,000 calls,
no damage flag, no review counterpart and mutual and endpoint ratios
at least 0.94. Require 15 for the 135 interval comparisons. Use the
[original numerical rule](../screen/README.md#evidence-and-reproduction)
including both directions on all markers and transversions, six-class
audit, 12 cM floor, no equally strong peer comparison and a non-null
transversion model stable on 22 chromosome omissions. Report actual
peer composition. Require overlapping passing physical spans on the
same chromosome in both Carthage runs for local support. Compare with
the previous global intervals where available. Keep genome-wide leads,
interval support, model choices and the source review separate.
No relationship degree, direction, novelty or registry change follows
from these tests alone.

## Exploratory check prompted by the Nubian comparison

The original population tests also favored the Kulubnarti sample from
Nubia over Iberia. Could a shift along that comparison alone account
for the excess sharing with both western references? This question
arose after the primary results. Keep it separate from their decision rule.

On transversions, divide the Nubian and Iberian references into alternating
halves in descending order of coverage, breaking ties by identifier.
Let A and B denote the two disjoint estimates of the Nubia minus Iberia
allele frequency difference. Let D be the southwest group difference and
W the difference between a western reference and the Iberian half in A.
On sites observed for every term, calculate the residual
`mean(D W) − mean(D A) × mean(B W) / mean(B A)`. Each product uses
disjoint people. Reverse the halves and repeat for Sitifis and the
Canaries, then repeat without the island record of unknown locality
(`CAN.005.SG`). Keep the original coverage floors, require a positive
denominator in each chromosome omission and recompute the entire
residual in each jackknife replicate. Check a synthetic proportional
shift and an added independent signal.

A positive residual above three jackknife errors in both orientations
would suggest additional sharing with that western reference. Smaller
residuals leave the explanation open. Kulubnarti represents one community.
Even a poor fit cannot establish which other populations contributed
or identify where the southwest individuals lived.

## Exploratory kinship within the southwest group

Do close relatives occur within the group even where the only evidence
connecting it to prehistoric North Africa is population affinity?
The original nominations and the rankings from both chromosome halves
are known. The internal interval tests described here are pending.

Take the 19 nominees and anyone among the top 17 in both rankings.
The latter criterion adds `I39667.TW`. Include every group connected
to these people in the strict three-screen intersection and test all
pairs within each group. This gives six strict leads and one additional
pair, `I39661.TW` with `I39680.TW`, who both match `I45658.TW`. Their
own comparison met the primary threshold in all three screens.
Keep this seventh comparison separate when reporting recovery.

Use the same overlap, identity, peer, interval and chromosome omission
rules as above. Remove all members of the selected groups from the
southwest peer pool and repeat the Lucena positive control. Interpret
the result only if that control passes. Check the mitochondrial labels
and the authors’ unrelated subset separately. These comparisons can
support kinship within a group even if its members' locations remain
unknown. They cannot establish a pedigree or locate an African ancestor.
