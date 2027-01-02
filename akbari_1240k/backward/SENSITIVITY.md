# Could ancestry and family sampling explain the extra matches?

The first [registered exchange](DESIGN.md) gave more passing scores with
the observed intermediate than with the regional substitutes. This
additional check asks how much of that difference remains among closer
genetic neighbors. It uses the same observations and follows inspection
of the overall score comparison.

Keep the source unrelated subset. Exclude damage guards and everyone
in the [pair identity review](../screen/outputs/identity_review.tsv).
Within each original exchange group, split at the median along the
coordinate of largest variance in the [shared-map Akbari fit](../screen/outputs/fit_files.tsv).
Use its 25 coordinates in their original units, resolving ties in source
order. Recurse until five to nine people remain. Omit smaller groups.
The fit includes the chromosome under test, so the matching can absorb
some real similarity.

Start from every weaker target below the original two-half threshold.
Require every potential intermediate to have a reported mean date at
least 250 years later than the target. Exclude the comparison if any
substitute belongs to the target's connected group from the joint screen.
Compare the actual intermediate with 39 permutations inside these smaller
groups. Count both passing scores and complete extensions, including
both half tests and tract gains. Report the same and different regional
codes separately. A regional code cannot identify a cemetery or establish
a migration.

For a short review list retain new paths that pass at both steps after
the regional frequency checks and admit the tighter comparison.
Rank by the weakest of the two direct half scores and the historical
overall and transversion scores, then by the overall historical score.
Report repeated partners and overlap at each location. Test how frequently
a person is reached outside the original direct results for that modern
start, on any interval for that participant, and across the entire panel.
Selection prevents treating these rankings as individual probabilities.
