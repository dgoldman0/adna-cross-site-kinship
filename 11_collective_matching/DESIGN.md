# Can DNA sharing with several relatives identify a missing family connection?

[Study 10](../10_dated_networks/README.md) supplied both sides of each
break in a network. In three of eleven cases a single person's remaining
sharing ranked in the upper 5% against matched substitutes on all three
marker sets. The three breaks involving several people on each side came
from one family and had at most three substitutes. Here the search must
choose the family. The earlier results and individual examples are known.
This is a registered retrospective comparison on existing measurements.

## People and evidence

Use the 120 [Pacific primaries](../02_pacific/network/README.md) from
the Allen Ancient DNA Resource v66.p1 (doi:10.7910/DVN/FFIDCW). Require
unique master and skeletal identifiers, the original assay and quality
checks, locality, sex, lineage and date fields, and all 7,140 usable
identity checks with observations on every autosome. Stop on an unresolved
identity or a uniformly duplicate-like chromosome profile. Reconcile all
110 in-panel relationships with the archive annotations and the existing
review of Liu et al. Table S33, including the brothers linked through their
mother. Include the recorded pair without a qualifying stretch. Never use
inferred frequency-reference groups to build or rank candidate families.
Require exactly one observation per unordered pair and scan. Keep measured
zeros. Preserve earlier genome-wide leads and segment results separately.

## One family per search

1. In turn withhold each person, then each of the 110 recorded pairs as
   a two-person query. A pair's internal relationship is given. Remove
   every link involving either query member. Rebuild connected components
   among all remaining people on the same island. Offer every component
   of two or more people without selecting by coverage, date or DNA score.
2. Only for assessment, label a component as a target if a withheld link
   joins the query to a member. Several targets can count. Include a search
   in recovery if it has a target and at least one competing non-target.
   Keep queries with no recorded external link, only isolated relatives,
   or no competition in the census. For comparison with Study 10 also
   take the smaller side of each of its 14 eligible breaks as a query,
   using its original 109-link graph. Report these separately.
3. Use the total length in centimorgans (cM) of segments at least 8 cM
   long for every query member against every family member. Rank families
   by their **largest single total** as the baseline. The primary collective
   score is the **mean after removing the largest total** from each family.
   Compare the untrimmed mean as well. For a localized alternative, average
   the best two totals with distinct family members, requiring different
   query members whenever there are at least two. For two-sided searches
   also remove both people in the maximum and average the remaining cells.
   Resolve equal maxima for deletion by ascending unordered pair IDs.
4. Give each rule one review slot. Split credit equally among tied leading
   families, including all-zero ties. Report unique successes, paired gains
   and losses against the maximum, expected successes and the expectation
   under a uniform random choice. Separate one-person and two-person
   queries. Also weight each original connected component equally and
   report results by island. A family choice need not identify the
   documented pair. Check the strongest pair's own label separately.
5. Count the subset where **no** comparison to **any** target appears in
   either the earlier pooled or late adaptive trigger table. A successful
   choice here recovers an opportunity missed by those screens. Incremental
   recovery over the exhaustive single-pair search requires a unique
   collective target winner and no target among the baseline winners.
   Count reverse losses by the same rule. Repeat every ranking independently
   with transitions alone and transversions alone. Report which gains select
   the same target throughout. Each scan deletes its own best comparison.
   The subsets share specimens. They test sensitivity to marker choice.

## Background competition

Record how often an unlisted family beats or ties the best target after
searching every family. Then repeat the entire search with substitutes
matched on island, marker count within a factor of 1.25 and mean burial date
within 200 years per person. Use unlinked individuals for single queries
and other recorded pairs for two-person queries. Exclude the original
component and its conservative frequency-reference groups from the
substitutes. Take at most one substitute per conservative group, preferring
the smallest summed absolute log marker ratio and then identifiers.

For a substitute, omit candidate families containing any member of its own
recorded component or conservative groups. Require that every target and
at least one rival remain. Compare the best score across those families
with the original best target score, including equality. Record the number
of available families and the fraction of searches that equal or exceed
the target. Average the fractions across queries with substitutes, giving
each query one vote. Report missing comparisons and how many queries have
at least 19 substitutes, the minimum for resolving the upper 5% including
the query. Do not combine islands to increase precision. This comparison
can lose alternatives when a substitute comes from a competing family.

These estimates measure competing evidence under local population sharing.
Unrecorded kin, coverage, family size and background can all contribute.
No unlisted family is a verified negative. The negative error rate and the
causal effect of population background are unidentified. Large components
generate correlated queries, and the original segment scan used family
information to choose references. The results can support or weaken the
case for further testing. They cannot establish a new pedigree. A persuasive
advantage would require net gains across distinct families, including
marker-robust recoveries missed by individual comparisons.

## Scope of replication

Assess the released Swedish and Austrian [Study 6 records](../06_kinship_benchmark/recovery/README.md)
for independent validation. Count people, possible and scorable pairs,
documented controls and missing measurements. Check endpoint compatibility.
Use the released [Mödling graph](../08_joint_pedigrees/moedling/README.md)
to count actual competing families and opportunities, restoring the one
documented comparison withheld for that study. Keep the original identity
exclusions and report remaining warnings. Restrict this inventory to
released evidence. It supplies no new European scores.

Run the Pacific comparison and inventory locally in one Python process.
Allow under one minute per replay. Record source digests, keep the
registered networks unchanged and leave new genomic scans and joint
pedigree fits outside this comparison.
