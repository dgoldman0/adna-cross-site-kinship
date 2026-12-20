"""Conditional counting and finite randomization summaries."""
DRAWS = 9999


def distribution(test, measure, observed, null):
    values = sorted(map(int, null))
    assert len(values) == DRAWS
    top = sum(v >= observed for v in values)
    return dict(test=test, measure=measure, observed=int(observed), draws=DRAWS,
                mean=f"{sum(values)/DRAWS:.4f}", low=values[249], high=values[9749],
                as_large=top, upper_tail=f"{(1+top)/(DRAWS+1):.4f}",
                variable=int(values[0] != values[-1]))
