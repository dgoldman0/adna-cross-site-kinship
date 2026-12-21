# The Mediterranean network

This is the working home for the Mediterranean investigation within Study 4. The [four searches](baseline/eastern_mediterranean/14_independent_search/README.md) led back to **one recorded family at Qornet ed-Deir in Mount Lebanon**. They have yet to establish a family connection between that family and any of the four starting burials. Work on the medieval Jewish network can proceed independently.

[Portable panel](outputs/panel.jsonl) · [People](outputs/people.tsv) · [Family segments](outputs/segments.tsv) · [Open comparisons](outputs/pending.tsv) · [Next study](DESIGN.md)

## Adding the Bronze Age Levant

The [80-person comparison](../levant/bronze_age/README.md) adds 68 people at eight earlier sites. All 816 comparisons with the original profiles were measurable. None yielded a genome-wide lead or a reproducible segment. The Qornet pair remained the only qualifying pair among the original twelve. The [separate panel](../levant/bronze_age/outputs/panel.jsonl) adds four published pairs with reproducible segments at Tel Megiddo and Baq’ah.

The three starting people whose earlier searches ranked a Qornet relative first show slightly more allele sharing with the Bronze Age sample than their matched peers do, relative to a Balkan reference. The fourth shows less. The [uncertainty in those differences](../levant/bronze_age/figures/contrasts.svg) leaves room for no excess. The earlier sample cannot resolve the question about other Lebanese families from the Qornet period.

## Where the evidence stands

With chromosome 18 set aside and the same 1,212 earlier people available to each search, the [highest-ranked comparisons](outputs/first.tsv) were as follows.

| Starting burial | Date in CE | Highest-ranked comparison |
|---|---|---|
| Dobrić, Croatia | 300–600 | QED-2, Qornet ed-Deir |
| Venosa, Italy | 670–775 | QED-7, Qornet ed-Deir |
| Zeytinliada, Türkiye | 1479–1635 | I26753, Osijek |
| İznik, Türkiye | 1490–1639 | QED-7, Qornet ed-Deir |

QED-2 and QED-7 were relatives. All three first choices pointing to Lebanon therefore involve one family. The concentration at that site was noticed after seeing the rankings. With Qornet ed-Deir removed and comparison people matched for genetic background, [557 of 1,372 control selections](baseline/eastern_mediterranean/14_independent_search/outputs/common/sensitivity.tsv) had at least as many overlaps as the four searches. Mediterranean population history remains a plausible explanation for much of the resemblance.

In the separate dated screen of 13,493 pairs, [ten](outputs/screen_review.tsv) met both score thresholds. All ten failed an allele check. The number of new genome-wide leads after those checks and the number with qualifying segment support were both zero. In the [direct follow-up](baseline/eastern_mediterranean/14_independent_search/outputs/alternative/family/audits.tsv), none of the eight comparisons of the four starts against the two Lebanese relatives passed. The known Lebanese pair passed again.

### Coordinating the Erfurt comparison

The woman QED-7 and the Erfurt burial I14741 have [two proposals](outputs/pending.tsv) on chromosome 3. They overlap from 61 to 69 centimorgans (cM). Each has only two usable comparison peers. The [earlier regional test](baseline/eastern_mediterranean/04_erfurt_connections/outputs/direct/pairs.tsv) failed the allele symmetry check, and the [separate scan](baseline/eastern_mediterranean/04_erfurt_connections/outputs/short.tsv) found no qualifying stretch for this pair. The original review register still listed both windows as pending at the handoff. Count this as one question about a pair. The separate chromosome 19 observation involved **I14740**.

The Jewish network study subsequently opened `eastern_mediterranean/15_qed7_erfurt` to evaluate both windows together. Its [coverage audit plan](https://github.com/dgoldman0/jewish-genetics/blob/7b803ca4fb0a085818876c2068c8a9c86e71aec8/eastern_mediterranean/15_qed7_erfurt/DESIGN.md) identifies observations shared with the earlier searches. Consult that study for later decisions. The pending table here describes the handoff. The next Mediterranean comparison concerns other families and sites.

## What the portable panel contains

The 12 profiles cover the four starts, their first choices and the seven distinct people shared between regions in the original top 1% lists. The only linked pair is QED-2 and QED-7. Its 17 intervals mark the portions of the chromosome scans that agreed between all markers and transversions. They describe one known relationship. The [shared rankings](outputs/contacts.tsv), the two pending windows, the short chromosome 18 resemblance and the Hvar technical controls remain separate. A profile or a high ranking establishes no religious affiliation.

The separate `genetic-networks` collection copies the committed panel to `current/mediterranean.jsonl`. In `current/merged.jsonl`, the reviewed profiles shared with the Jewish study are Dobrić, Osijek, Venosa and QED-7. At the handoff none had a supported segment link in that study. A shared identifier gives the two studies a common comparison person.

The historical date and mean year in the export reproduce the archive comparison. For interpretation use the reviewed [Venosa layer date](baseline/eastern_mediterranean/13_dobric_links/outputs/context.tsv) and [Lebanese dates](baseline/eastern_mediterranean/14_independent_search/outputs/lebanon.tsv). The [source register](outputs/inputs.tsv) pins the public material at revision `c6c98e61573c994ef32a46864ffa9e2212659e7d` of `dgoldman0/jewish-genetics`. The baseline stays fixed. New comparisons belong here in separately named studies. Review any later evidence from the other research project explicitly before incorporating it.

## Read the original evidence

1. The [İznik investigation](baseline/eastern_mediterranean/08_iznik_infant/README.md), [chromosome 18 analysis](baseline/eastern_mediterranean/09_marmara_chr18/README.md) and [Marmara reads](baseline/eastern_mediterranean/10_marmara_reads/README.md) explain the starting observation.
2. The [carrier search](baseline/eastern_mediterranean/11_marmara_network/README.md), [Dobrić reads](baseline/eastern_mediterranean/12_dobric_marmara/README.md) and [Venosa and Tàrrega comparisons](baseline/eastern_mediterranean/13_dobric_links/README.md) show how the panel developed.
3. The [dated search](baseline/eastern_mediterranean/14_independent_search/README.md) and [controls](baseline/eastern_mediterranean/14_independent_search/COMMON.md) test the resemblance elsewhere in the genome.

## Verification

Run these commands in this directory. The first checks the archived files and regenerates the portable records in memory. The second also runs the original compact audits and checks the figure. Neither requires a second checkout or genotype data. Use Python 3.11 or later with NumPy for the full suite.

```sh
python3 -B verify.py
python3 -B verify.py --studies
```

Use `python3 -B snapshot.py --source "$PUBLIC_REPO"` to compare a fresh extraction from the original Git revision. Use `python3 -B build.py` to re-export the seven local tables and panel files. The [reproduction instructions](baseline/eastern_mediterranean/14_independent_search/REPRODUCTION.md) cover genomic replay on the compute host. The snapshot contains the seven studies and selected dependencies. The original history supplies earlier commits for historical staging scripts and peripheral references in the archived documents. Raw genotypes, downloaded papers, alignments, private register state and temporary files stay outside this snapshot.
