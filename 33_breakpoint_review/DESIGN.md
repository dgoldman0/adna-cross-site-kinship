# Study 33. Can a change in matching partners be resolved?

## Decision before scoring

A review starts with an interval and people worth comparing. A partner
change, continuity on one parental copy and a crossover in a particular
generation are three different claims. Test how well the first two can
be distinguished from public single-allele observations. Keep the third
outside this experiment. Run a study-local adapter to the frozen Genetic
Kinship copy scores. Preserve the tools, network, classifications, previous
leads and discovery thresholds. A missing segment cannot cancel a lead.

The family assignments and the rankings and age recovery in Studies 30
and 31 are known. This prospective comparison uses fresh simulations.
It conditions on the people and region supplied for review. It cannot
estimate the rate of spurious discoveries in a genome-wide search.

## Frozen inputs

Use the Study 31 public AADR v66.p1 map, single-allele extraction, masks,
release, eligibility and holds. Check the four archive hashes and assay
row identities. Require unique master identifiers and assays, distinct
known skeletal codes within site, and exclude all held or damage-restricted
people. Preserve every pair hold from the 22-autosome check, including
close relatives. Use all 72 distinct three- and four-person keys in
Study 31's review, preferring the regional row where both exist. Keep
sparse, chromosome-end and map-flagged items in the denominator. Use
sorted people, with the first three for the partner test. Reuse a person's
call mask, never their alleles, as the synthetic target. Half-open windows
use the original genetic map in centimorgans (cM).

Use all eligible members of the represented panels outside the targets'
regional family blocks as the frequency bank, taking one per block in
master identifier order and excluding held comparisons with targets.
Require at least 14 observed outside calls and two of each allele. Use
the toolkit's half-count estimate. This pools backgrounds for mixed
panels. Draw independent founder alleles at those frequencies and sample
one copy per person and site. These favorable controls omit linkage,
population mismatch and uncertainty in the supplied map. The stress
condition removes alternate usable markers and flips each observed
allele independently with probability 0.01. Keep transitions and
transversions distinct for replication.

## Hidden partner changes

Take the 24 cM window centered on the review core, allowing missing
observations beyond chromosome ends. Use all jointly observed positions
in the triple. In 40 trials per case, key and condition, draw the hidden
center uniformly within 3 cM of the midpoint. Fit without the center.
Use the following controls.

* No sharing, a continuous match to one partner, or one common copy
  throughout are constant controls.
* A direct left-to-right change has a single boundary. In a gap of 1
  or 4 cM neither partner matches in the middle. In a 1 or 4 cM overlap
  both match the same copy there. In a separate 4 cM overlap they
  match opposite copies. Outside the middle just one partner matches.
* Hide the middle 8 cM in a direct change. A 1 cM gap and a 1 cM
  overlap inside that hole have the same observable inputs. Require
  abstention. A numerical optimum in the hole supplies no location.
* Without overlap, changing the focal copy on the right gives identical
  probabilities under independent unphased sampling. Verify this for
  every call pattern. As a positive control tag the observed focal allele
  by parental origin on both outer 6 cM stretches. Test both same and
  opposite origins with correct tags, and without them. A tag is
  additional simulated information.

Use the toolkit's local three-person assignments on a 0.25 cM grid.
Fit constant states, both directions of a direct change, and two
boundaries with neither, one common copy or opposite copies between.
Require at least 4 cM per outer flank and 0.5 cM between two cuts.
Maximize the sum of transition log scores, charging four units per
boundary. Repeat at two and eight. Freeze the best locations for
each explanation before checking transversions. Also report unfiltered
winners. For a specific call require a two-unit lead over the next
explanation, stability to both costs, positive transversion margin over
the other fitted explanations at the primary cost, and no internal
gap over 2 cM or empty stretch over 2 cM at either end. Use a
separate no-change category across the constant models. Check the
left/right reversal with the partners interchanged. Scores combine
correlated evidence in real data and are diagnostic.

Count exact shape, false single changes, unresolved cases and correct
shape with every boundary within 0.5 cM. Report 0.25 cM as a stricter
check. A proposed routine location call needs at least 80% correct
within 0.5 cM per changing class and at most 10% spurious single
changes per other class in both conditions, counting abstentions
against recovery. Never claim a parental side from unlabelled disjoint
matches.

## Participant roles and real controls

For each four-person mask, simulate a parent and child, a relative
sharing the transmission and another carrying either that transmission
or the child's other copy. Run 40 of each type and condition, compare
the toolkit's 45 assignments in both orders of the additional people,
and compare their union after aligning roles. Record changes in the
best common-copy margin and its sign. Require exact invariance up to
numerical rounding for an interchangeable role. Count the distinct
likelihoods. Check coefficients by independent enumeration and the
adapter against the actual toolkit API.

Use every oriented Study 30 parent–child record with both people
eligible and the pair outside holds. Report exclusions. Biological
parent and child share a transmitted copy throughout an autosome
even when that copy combines the parent's two homologues. Examine
complete disjoint 24 cM windows from zero, for each autosome. Compare
continuous sharing and no sharing against a loss, gain or internal
gap, using the same cut grid, penalty and replication rule. Report
per-pair counts, low information, apparent interruptions and support
for continuous sharing. Keep the distinction between a contradiction
and an unresolved comparison. These are documented relationships,
not truth labels for the crossover locations. Use no new discoveries
or kinship classifications.

## Reconstruction and selection for dating

Give the analysis an intact 8 cM core and the proposed carriers. Hide
the remaining copy assignments out to 24 cM on each side. In independent
training and evaluation batches of 100 trials per age, condition and key,
generate a founder 6 or 24 generations before the oldest birth. Use
Study 31 birth distributions, 28 years per generation, independent
exponential crossover distances down each branch and side. In stress
vary generation length from 24 to 32 years and share half the basal
path of the first two people as in Study 31. Use the actual joint
call masks. Carriers leave the set at their first crossover. Below
two carriers no shared copy is identifiable.

Fit nested carrier sets outward in 0.5 cM bins. Compare a model that
allows subsets to survive with one that keeps everyone until a single
common endpoint. Score jointly observed sites under one shared copy
among the remaining carriers. Use the best path, allowing loss only,
with a four-unit cost per change and no charge for the known core.
Measure exact membership at bin centers, averaging separately over
bins with and without observable sharing and weighting those two
rates equally. Count recovery when only a proper subset remains.
Repeat on transversions alone. Empty bins give no evidence. Check
permutation invariance and known exact paths.

For a separate dating diagnostic, use mean reconstructed shared
distance over all pairs and both sides (truncated at 24 cM). Fit
the median decision threshold on balanced training trials per
key and condition. Longer distances favor the younger class. Split
ties evenly. Report both recalls and balanced accuracy on fresh
trials. Keep the Study 31 requirement of 80% balanced accuracy and
70% recall per age under both conditions. A passing simulation cannot
date a historical sample.

Freeze two rankings by stress training performance, one for exact
membership and one for age discrimination. Compare their first 12
items with the first 12 by Study 31 information score, carrier count
then pair strength, and deterministic hash order, all restricted to
the same 72 keys. Break ties by key. Compare evaluation scores with
the same reconstruction method for all lists. Also check the date
lists against the earlier Study 31 stress accuracy as a separate
descriptive comparison. A gain must reach five percentage points over
each baseline on the corresponding stress outcome, remain positive
in ordinary conditions and, for dating, yield two more qualifying
items than each baseline. Overlapping groups and sites preclude
treating the keys as independent historical replicates.

## Reproduction

Record source digests, software revision, exclusions, counts and
decision tables. Freeze the selections before evaluating them.
Repeat with a different task order and compare compact numerical
results. Verify the summaries offline. Keep individual genotypes
and large intermediates out of version control.
