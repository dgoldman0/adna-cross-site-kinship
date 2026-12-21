# What could settle the Beniamin and Noratus case?

**The strongest local comparison is an uncle and nephew whose relationship
can be inferred through the nephew's father. The key missing measurements
are direct dates on the two Noratus individuals who supplied the DNA.**
The published family shows how much sharing to expect between two close
relatives. Even a perfect genetic match cannot establish which bone a
radiocarbon laboratory received.

## What a known family tells us

[Southern Arc Data S1, rows 134 and 143](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip)
describe two families buried at Bagheri-Tchala in Armenia. I14065 and
I14619 were brothers. I14619 was the father of I14617. Even if we hide
the direct comparison of I14065 with I14617, those two relationships imply
that the men were uncle and nephew. This gives a more specific prediction
than the archive's second- or third-degree label for them.

The [regional comparison](outputs/reference_pairs.tsv) measures how much
less often the observed alleles differ than expected for the regional
background. The percentages measure reductions in differences. They do
not measure the fraction of the genome inherited from an ancestor.

| Pair | Comparable positions | Fewer differences, all markers | Fewer differences, transversions |
|---|---:|---:|---:|
| Bagheri-Tchala brothers | 331,153 | 24.34% | 24.85% |
| Bagheri-Tchala father and son | 374,768 | 24.62% | 24.93% |
| Bagheri-Tchala uncle and nephew | 333,737 | 12.48% | 12.40% |
| Noratus Tomb 19 and Beniamin Burial 17 | 162,885 | 13.29% | 13.52% |
| Noratus Tomb 1 and Beniamin Burial 7 | 291,177 | 8.43% | 8.76% |

Among 7,258 scored pairs, the Tomb 19 pair ranked seventh by this measure
on both marker sets. The same six first-degree controls occupied the six
higher places. The [date-blind fits](outputs/ranks.tsv) favored an uncle
and nephew in the reference family on both marker sets. They favored
half-siblings in the main Tomb 19 analysis. Other second-degree
relationships also fit those two people closely.

I14065's son I16216 was I14617's first cousin.
Only 9,285 positions could be compared between the cousins. The comparison
failed the regional check for balanced allele sharing. It belongs to the
separate lower-coverage analysis. All six first-degree controls and all
six controls labelled second or third degree fell in their recorded
ranges. Only the first-degree labels specify a single degree.
The uncle comparison improves interpretation, but one family with
roughly twice the marker overlap of Tomb 19 supplies no reliable error
rate for distinguishing second from third degree.

The relatives' DNA contributed to the published family reconstruction.
This comparison is retrospective. For a more stringent test, hide the
target labels and dates in several other families, reproduce the missing
positions and error rates of each target, and record how often the model
favors second degree for known third-degree pairs by a margin at least as
large as the one for Tomb 19. Simulated families should also include
shared ancestors through multiple lines.
The likelihood ratio between the best fits for each degree cannot
supply that error rate.

The [three-person study](subnetwork/README.md) recovered the uncle and
nephew through the father in the measured network. It also recovered
the family structure from the DNA on both marker sets after removing
every direct comparison between the uncle and nephew. Neither Beniamin
pair has such a route in the measured network. The weaker observations
outside that network consistently favor a link for Tomb 1 alone when
the direct comparison is hidden. Neither family yielded a reliable
degree in this test.

## Which genetic evidence could change the conclusion?

The [regional segment analysis](../14_south_caucasus/armenia/outputs/measurements/measures.tsv)
estimated 1,293 centimorgans in 19 shared stretches for Tomb 19 using
all markers and just 26 centimorgans in one stretch using transversions.
The genome-wide signal survives this restriction much better than the
individual stretches. The surviving marker sets overlap. Repeating the
analysis on them tests sensitivity to damage and missing information.

The [public sequence inventory](runs.tsv) identifies the original nuclear
alignments. Two checks using those alignments remain open.

* **Recheck the DNA calls.** Compare the original reads against each
  person's archived alleles and the other individuals from the same sites.
  Verify sex, contamination and duplicated specimens. Compare kinship
  with [KIN](https://doi.org/10.1186/s13059-023-02847-7), which can account
  for contamination and long stretches in which the two copies within one
  person agree. That matters for I18467, who has about 149 centimorgans
  in long runs of homozygosity. [READv2](https://doi.org/10.1186/s13059-024-03350-3)
  offers a second implementation of a mismatch comparison on the same genomes.
* **Trace inherited segments.** [Ringbauer and colleagues](https://pubmed.ncbi.nlm.nih.gov/38123640/)
  demonstrated accurate detection of segments longer than eight
  centimorgans with ancIBD above 1× average depth for targeted capture
  and 0.25× for whole-genome sequencing. The [Noratus samples](https://doi.org/10.1126/science.abm4247)
  average 0.69× on targets for Tomb 19 and 3.80× for Tomb 1. The
  [Beniamin men](https://cdn.elifesciences.org/articles/79714/elife-79714-supp2-v1.zip)
  have 0.93× and 1.10× shotgun coverage respectively. Tomb 1 is the
  better candidate for this check. A negative result at Tomb 19 would
  require a sensitivity test at the observed depth. The published
  benchmarks concern ancIBD. The regional segment analysis used a
  different method.

The [joint fits](subnetwork/outputs/near.tsv) now include I19323 in
Tomb 18 with I18467, and I19321 in Tomb 1 with I18470. Multiple trees
can account for the observed sharing. In the
[nearby Tomb 4 study](../14_south_caucasus/lake_sevan/tomb4/README.md),
477 of 512 simulated uncle–nephew pairs also fit half-brothers.
[Study 18](../18_joint_families/README.md) shows how a fourth relative
sometimes distinguishes relationships that fit three people equally well.

These checks reuse existing biological material. An independent DNA
sample from an identified skeleton would also test the connection between
the physical remains and the archived sequence.

## What would resolve the dates?

The [sample table](https://cdn.elifesciences.org/articles/79714/elife-79714-supp2-v1.zip)
and [laboratory table](https://cdn.elifesciences.org/articles/79714/elife-79714-supp3-v1.zip)
agree on the two Beniamin specimen codes. The laboratory table assigns
UCIAMS-237546 to Burial 17 (R11536) and UCIAMS-237549 to Burial 7 (R11675).
Both identifiers persist across the [three archive releases](outputs/versions.tsv).
The releases repeat the original two measurements.

Exchanging the two intervals on paper gives 96.5 years of overlap for
Tomb 19 and a 4.5-year gap for Tomb 1. We checked [all 12 ordered assignments](outputs/date_assignments.tsv)
of two different intervals among the four Beniamin panel members. Four
leave both gaps at or below 4.5 years. The cutoff comes from the hypothetical
exchange. These assignments entail different changes to the records and
have no assigned probabilities. **The calendar fit cannot establish a
swap. Both published assignments stand.**

The [joint calendars](subnetwork/outputs/date_pairs.tsv) ask a different
question of the same 12 assignments. With parenthood at 12–60 years
and deaths at 0–100 years, five assignments retain a close genetic fit
for both trios on each marker set if the dates represent deaths. That
count allows different trees on each marker set. The hypothetical
exchange is one of the five. The original assignment falls outside
the range of two natural log units from the best genetic fits.

The decisive records would trace each skeleton through excavation,
curation, DNA sampling and radiocarbon submission. At Noratus, match the
Tomb 19 specimen P5778 and Tomb 1 specimen P5781 to individual bones,
burial layers and independent age assessments. A direct measurement
on each securely identified individual would test the archaeological
assignments. At Beniamin, compare sampling records with laboratory
receipts, including the exact part of each petrous bone. A repeat
measurement on independently identified material could check an
unexpected result. Repeating a measurement from the same container
leaves an earlier labelling error unresolved.

Evaluate calibrated date distributions, the age when the dated tissue
formed, collagen quality and possible dietary offsets before imposing
kinship constraints. [Historic England's radiocarbon guidance](https://historicengland.org.uk/images-books/publications/radiocarbon-dating-chronological-modelling/the-bayesian-process/)
discusses sample association and replication. If independently verified
dates remain far apart, reconsider the simple pedigrees and sample
associations together. A date inferred from the proposed relatives cannot
supply the independent test.

[Case study](README.md) · [Source records and verification](REPRODUCE.md)
