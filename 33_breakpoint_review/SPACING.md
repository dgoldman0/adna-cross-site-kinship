# Exploratory check on marker spacing

In the first evaluation, 27 of 72 candidate regions crossed the simulated
age thresholds with separate carrier endpoints and one did so with a
single endpoint. Study 31 also fitted a sum of pairwise age contrasts.
That experiment used spaced observations and different reference groups.
The difference between studies cannot isolate an effect of the estimator.

Before comparing age scores on matched data, fix these supplementary
conditions. Keep the Study 33 regions, founder model, joint observations,
frequency estimates, stress assumptions, withheld test batches and
threshold criteria. For each draw evaluate the nested endpoint model
and the pairwise contrast from Study 31 on the very same alleles.
Compare two selections. Use every jointly eligible site, or keep the
nearest one and proceed outward with a minimum separation of 0.02 cM.
In stress keep every second site of each selection. Apply all choices
without inspecting alleles. Report the counts of sites. Thinning changes
information density without reproducing linkage disequilibrium.

Use 100 new training examples per age and 300 separate evaluation
examples per age, key and condition. Set each method's threshold at
its own balanced training median. Compute Study 31's marginal
likelihood over possible endpoints with midpoint birth offsets and
the 28-year generation interval, using a logarithmic calculation to
avoid overflow. Check against its original integral. Report held-out
performance and the original five lists without reselecting. This
comparison is exploratory and leaves both earlier decisions intact.
