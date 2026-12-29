# Can genetic patterns outlast their associations?

Three combinations of genetic variants stand out in the Carpathian
Basin during the first millennium CE. They share a core of six local
patterns, one on each of six chromosomes. One combination also shows
an association in samples dated before 3000 BCE. Another leaves a
trace after 1000 CE. How much of that longer history belongs to the
core?

The self-nesting analysis in the Genetic Pattern Atlas let us follow
the shared core in its own right. In West Eurasian samples set aside
for testing, **the six patterns showed a clear association as a group
only in the first millennium CE**. A combination spanning all 22
autosomes followed the same course. The two combinations with
traces in other periods each spanned 16 chromosomes. Even at the
same scale, the choice of which patterns to include alongside the
core changed how far we could trace the association. Adjusting for
ancestry removed nearly all of the core's signal. Its origin and
subsequent fate remain open.

## What weakened over time?

Across the global sample, 66 persistent combinations each contained
two distinguishable groups of patterns. We measured how strongly the
groups were associated in samples from before 1000 BCE and in later
samples. The association appeared to strengthen in 29 cases and
weaken in 17. We then restricted the comparison to panels sampled in
both periods and balanced the regional contributions. None of the
66 changes cleared the study's threshold after that adjustment.

An exploratory comparison of the estimates helps explain why. Among
the 29 apparent increases, the median rise in correlation fell from
0.124 to 0.003. **All 17 apparent declines retained their direction.**
The median decline changed little, from 0.053 to 0.047, while the
median standard error of the estimated change more than doubled on
the scale used for the test. All 17 estimates also pointed downward
in a separate analysis adjusting for ancestry. Many comparisons
share both constituent patterns and samples, and we selected them
by their initial direction and strength. The apparent weakening
across chromosomes therefore remains a hypothesis.

The clearest evidence comes from neighboring stretches of the same
chromosome. In the global sample, both parts of 929 local associations
remained measurable in the earlier and later periods. After adjustment
for ancestry, 80 associations weakened enough to cross the study's
threshold. The largest count in 19 comparisons with dates shuffled
within matched groups was 74. The count of strengthening associations
fell within the shuffled range. The same asymmetry appeared in the
West Eurasian subset. Together these observations suggest that
**two local patterns can remain recognizable as the association
between them fades**.

## Evidence record

The Genetic Pattern Atlas [study design][design], [report][report] and
[archived results][results] document the comparison. The Carpathian
example comes from the worked record for `hpat_45081b20fea5`. The
analysis included the three previously studied combinations among
its starting patterns. The same-chromosome counts come from
`module_h3_cis_hierarchy.local_combination_edges`. The geographic and
ancestry checks use overlapping samples, as do the global and West
Eurasian comparisons.

For the exploratory calculation, group the 66 `split_reports` in
`module_h2_internal_transitions.by_parent` by `tier1_full.status`.
Keep those groups fixed for `tier2_fixed_geo` and `tier3_pc10`.
Convert each period's pooled Fisher estimate back to a correlation
before subtracting the earlier value from the later one. Across the
17 declines, the median standard error of the difference on the
Fisher scale rose from 0.034 to 0.073. The [test implementation][test]
calculates it as the square root of the sum of the reciprocals of
`early_w` and `late_w`.

[design]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/54383fbb334874d63cec6b500f18b24878811924/audits/HIERARCHICAL_DESIGN.md
[report]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/54383fbb334874d63cec6b500f18b24878811924/audits/HIERARCHICAL.md
[results]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/54383fbb334874d63cec6b500f18b24878811924/audits/hierarchical.json
[test]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/54383fbb334874d63cec6b500f18b24878811924/pattern_atlas/models/evolution.py#L1898-L1904
