"""Follow-up diagnostic of read ends and mapping at the eleven named sites."""

from bisect import bisect_left
from collections import Counter
from panel import FOCAL, OUT, read, require, write
from measure import cli, stream, reason


def inspect(args):
    sites = {int(s["pos"]) - 1: s["marker"] for s in read(OUT / "named.tsv")}
    order = sorted(sites)
    rows = []
    for k in FOCAL[::-1] if args.reverse else FOCAL:
        for r in stream(args, k):
            if r.is_unmapped or r.reference_end is None:
                continue
            j = bisect_left(order, r.reference_start)
            if j >= len(order) or order[j] >= r.reference_end:
                continue
            seq, q = r.query_sequence, r.query_qualities
            for i, x in r.get_aligned_pairs(matches_only=True):
                if x not in sites:
                    continue
                require(seq is not None and q is not None, "Missing sequence")
                rows.append(
                    dict(
                        person=k,
                        marker=sites[x],
                        pos=x + 1,
                        base=seq[i],
                        start=r.reference_start + 1,
                        end=r.reference_end,
                        strand="-" if r.is_reverse else "+",
                        end_margin=min(i, len(seq) - 1 - i),
                        mapq=r.mapping_quality,
                        bq=q[i],
                        status=reason(r, seq, q, i),
                        name=r.query_name,
                    )
                )
    names = Counter(r["name"] for r in rows)
    bounds = Counter((r["start"], r["end"], r["strand"]) for r in rows)
    for r in rows:
        r["same_name"] = names[r.pop("name")]
        r["same_bounds_strand"] = bounds[r["start"], r["end"], r["strand"]]
    write(args.out, "fragments", sorted(rows, key=lambda r: tuple(r.values())))


if __name__ == "__main__":
    inspect(cli(__doc__))
