# Can we distinguish what the Västerhus siblings inherited?

**The man from Staraya Ladoga agreed with both siblings at 120 of 169
informative positions in their shared stretch of chromosome 14. Where
the children had inherited different maternal alleles in the adjoining
stretch, he agreed with the daughter 94 times and her brother 57 times.**
His agreement with the prediction exceeded that of all seven regional
peers in both comparisons.

![Reported chromosome 14 matches with VK20 and his agreement with each maternal transmission at directly observed positions.](figures/vasterhus_chr14.png)

## Why the two stretches make a useful test

[Study 1](../../01_viking_age_pilot/outputs/k1_ancibd_tracts.tsv) reported
that VK20, a man buried at Staraya Ladoga in 1000–1100 CE, shared
64.27 centimorgans (cM) with the Västerhus mother and 64.30 cM with her
daughter. Her son's reported match with VK20 covered only 33.34 cM
inside that interval. This gives two predictions we can check against
the man's directly observed alleles.

The [earlier search](../README.md#did-the-family-information-improve-the-search)
left out positions where both mother and daughter carried two different
alleles. Here the father had two identical copies, so the daughter
received her other allele from the mother. A brother with the same
two alleles received the same maternal allele. A brother with two copies
of the father's allele received the other maternal allele. We used these
two kinds of positions in the [specified intervals](DESIGN.md), leaving
out the short tail beyond the son's match.

| Chromosome 14, GRCh37 bases inclusive | Predicted maternal alleles | Family predictions | Aligned to direct data | Observed in VK20 | Agreement with prediction | Transversions |
|---|---|---:|---:|---:|---:|---:|
| 30,575,473–57,306,909 | Different, favor daughter | 706 | 384 | 151 | 94 | 18 / 29 |
| 57,306,910–90,082,265 | Same, favor shared allele | 696 | 403 | 169 | 120 | 27 / 38 |

The [family calls](outputs/markers.tsv) came from separately imputed
genomes. Each assigned genotype had probability at least 0.99. We
compared the predicted allele with a single observed allele in VK20
and each peer at positions observed in both. Transversions provide a
check less sensitive to typical damage in VK20's untreated library.
When we hid the mother's genotype at other, checkable positions, her
calls agreed with 989 of 992 predictions for the daughter and 1,002 of
1,004 for the son. The [union of those checks](outputs/controls.tsv)
contains 1,006 distinct positions.

## What the comparison establishes

Where the siblings differed, VK20's advantage over the seven peers
averaged 32.88 percentage points overall and 29.05 on transversions.
Where they agreed, it averaged 42.38 and 42.87 points respectively.
He also beat all four peers from his burial site and all 69 eligible
peers in the wider panel in both stretches. The [peer groups](outputs/roster.tsv)
overlap. Both results held at a genotype probability threshold of
0.999, with [86 agreements for the daughter and 52 for the son](outputs/direction.tsv)
where their alleles differed.

The full intervals matter. In the higher-coordinate half of the stretch
where the siblings differed, VK20 favored the daughter 40 to 28 overall
but the son six to four on transversions. All four halves met the peer
rule. On chromosome 22 VK20 had just one transversion observation
where the predictions agreed and four where they differed. Both counts
fell below the minimum of five. That
[comparison](outputs/comparisons.tsv) remains inconclusive.

After excluding VK20, one [substitute](outputs/recovery.tsv) met the peer
rule in the shared stretch (VK18) and a different one in the adjoining
stretch (VK223). Neither met it in both. Replacing each observed allele
with the predicted one with probability one half led to 7,000 of 7,000
successful peer comparisons per stretch. That simulation tests recovery
of strong agreement with the observed missing data.

The family information distinguished the expected transmissions at
positions omitted from the earlier ranking. The intervals were known
in advance and the imputation and direct calls draw on overlapping
observations. This single retrospective test cannot estimate performance
in a blind search, prove a particular relationship or locate an exact
crossover. It provides no reason to change the network ranking.

See the [Asparn-Schletz lead](../../63_karasuk3_consensus_snowball/asparn_schletz/README.md)
for the same rule applied to a selected match. The [reproduction instructions](../INTERVALS.md)
cover the [sample and run identities](outputs/roles.tsv), [input hashes](outputs/inputs.tsv),
[pair counts](outputs/pairs.tsv), separate recount and [figure](figures/vasterhus_chr14.pdf).
