"""Keep individual branch support, sensitivity checks and exploratory variants separate."""

from collections import Counter, defaultdict
from itertools import combinations
from panel import FOCAL, PEOPLE, OUT, read, write, require
from measure import BASES, replicated

# Positions are organized by the external route only for the named tests.
# Independent Yleaf assignments stop at the last covered node in that tree.
PATH = "E-M34 E-M84 E-Y5413 E-S11387 E-CTS5265 E-Y5767 E-Y5427 E-PF6751 E-PF6748 E-S21355 E-Z20966 E-S1896 E-FT178874".split()
MODES = ("primary", "only_Yleaf", "ten_base_margin", "no_repeats_or_duplications", "without_YP4759")


def repeated_in_mode(r, mode):
    if not replicated(r):
        return False
    if mode != "ten_base_margin":
        return True
    # Each excluded fragment can remove at most one distinct boundary pair.
    # Require two guaranteed distinct pairs among the surviving reads.
    excluded = int(r["fragments"]) - int(r["interior"])
    return int(r["distinct"]) - excluded >= 2


def routes(src, out):
    sites = {r["pos"]: r for r in read(src / "panel.tsv")}
    rows = read(src / "observations.tsv")
    lookup = {(r["person"], r["target"]): r for r in rows if r["target"] != ".."}
    compact = []
    for s in read(src / "named.tsv"):
        item = {k: s[k] for k in ("marker", "pos", "ancestral", "derived")}
        for k in PEOPLE:
            r = lookup[k, s["marker"]]
            item[k] = (
                ".." if r["allele"] == "." else r["allele"] + r["fragments"] + "/" + r["interior"]
            )
        compact.append(item)
    write(out, "named_counts", compact)
    profiles = []
    evidence = []
    for k in FOCAL:
        for mode in MODES:
            calls = []
            for r in rows:
                if (
                    r["person"] != k
                    or r["state"] not in ("derived", "ancestral")
                    or r["ambiguous"] == "1"
                ):
                    continue
                s = sites[r["pos"]]
                node = s["branch"]
                if mode != "only_Yleaf" and s["external"] != "..":
                    node = "E-" + s["external"]
                if node == "..":
                    continue
                if mode == "ten_base_margin" and r["interior"] == "0":
                    continue
                if mode == "no_repeats_or_duplications" and (s["repeat"] == "1" or s["dup"] == "1"):
                    continue
                if mode == "without_YP4759" and s["target"] == "YP4759":
                    continue
                if node not in PATH:
                    # No eligible derived call in a competing Yleaf branch was observed.
                    require(r["state"] != "derived", (k, node, s["markers"]))
                    continue
                calls.append((PATH.index(node), r))
            derived = [(i, r) for i, r in calls if r["state"] == "derived"]
            against = [
                (i, r) for i, r in calls if r["state"] == "ancestral" and repeated_in_mode(r, mode)
            ]
            supported = []
            for idx, node in enumerate(PATH):
                # A downstream contradiction blocks extension through that node.
                stop = min([i for i, r in against] + [len(PATH)])
                support = [r for i, r in derived if idx <= i < stop]
                contradict = [r for i, r in against if i <= idx]
                tv = [r for r in support if r["tv"] == "1"]
                repeat = [r for r in support if repeated_in_mode(r, mode)]
                passed = bool(len(support) >= 2 and tv and repeat and not contradict)
                if passed:
                    supported.append(node)
                evidence.append(
                    dict(
                        person=k,
                        mode=mode,
                        node=node,
                        derived=len(support),
                        replicated=len(repeat),
                        transversions=len(tv),
                        contradictions=len(contradict),
                        passes=int(passed),
                        support_pos=",".join(r["pos"] for r in support) or "..",
                        contrary_pos=",".join(r["pos"] for r in contradict) or "..",
                    )
                )
            profiles.append(
                dict(
                    person=k,
                    mode=mode,
                    passes_through=supported[-1] if supported else "..",
                    deepest_observation=PATH[max(i for i, r in derived)] if derived else "..",
                    ancestral_replicated=",".join(r["target"] for i, r in against) or "..",
                )
            )
    write(out, "route_scores", evidence)
    write(out, "placements", profiles)


def classify_positions(src):
    observations = defaultdict(dict)
    for r in read(src / "candidate_bases.tsv"):
        observations[r["pos"]][r["person"]] = r
    for s in read(src / "annotations.tsv"):
        p = s["pos"]
        hits = observations[p]

        def called(k):
            return k in hits and hits[k]["allele"] in list(BASES)

        def base(k):
            return hits[k]["allele"] if called(k) else "."

        majority = Counter(base(k) for k in FOCAL if called(k))
        allele, n = majority.most_common(1)[0]
        require(n >= 2, p)
        partners = [k for k in FOCAL if base(k) == allele]
        replicated_focal = sum(replicated(hits[k]) for k in partners)
        comp = [k for k in PEOPLE[3:] if called(k)]
        opposite = {base(k) for k in comp}
        other = next(iter(opposite)) if len(opposite) == 1 and allele not in opposite else "."
        contrast = other != "." and len(comp) >= 2
        full = replicated_focal == 3 and contrast
        clean = s["repeat"] == s["dup"] == "0"
        flag = full and clean
        tv = int((allele in "AG") != (other in "AG")) if other != "." else ".."
        direction = "unknown"
        if (allele, other) == (s["da"], s["aa"]):
            direction = "derived"
        elif (allele, other) == (s["aa"], s["da"]):
            direction = "ancestral"
        group = (
            "all_three" if n == 3 else "brothers" if FOCAL[0] not in partners else "Hazor_and_one"
        )
        yield dict(
            pos=p,
            group=group,
            allele=allele,
            people=",".join(partners),
            replicated=replicated_focal,
            comparator=other,
            callable_comparators=len(comp),
            consistent_contrast=int(contrast),
            transversion=tv,
            unmasked=int(clean),
            before_mask=int(full),
            passes=int(flag),
            focal_state=direction,
            **{k: base(k) for k in PEOPLE},
            **{k: s[k] for k in ("reference", "repeat", "dup", "in_panel", "names", "yleaf")},
        )


def search(src, out):
    rows = list(classify_positions(src))
    write(out, "search", rows)
    report = []
    for group in ("all_three", "brothers", "Hazor_and_one"):
        part = [r for r in rows if r["group"] == group]
        for label, sites in (
            ("all", part),
            ("outside_panel", [r for r in part if r["in_panel"] == "0"]),
        ):
            n = 3 if group == "all_three" else 2
            strong = [r for r in sites if r["replicated"] == n]
            split = [r for r in strong if r["consistent_contrast"]]
            left = [r for r in split if r["unmasked"]]
            report.append(
                dict(
                    group=group,
                    marker_set=label,
                    selected=len(sites),
                    replicated=len(strong),
                    contrast=len(split),
                    contrast_tv=sum(r["transversion"] == 1 for r in split),
                    unmasked_contrast=len(left),
                    unmasked_tv=sum(r["transversion"] == 1 for r in left),
                    eligible_three_way=sum(r["passes"] for r in left),
                    eligible_derived=sum(
                        r["passes"] and r["focal_state"] == "derived" for r in left
                    ),
                )
            )
    write(out, "search_summary", report)
    # Fixed pair denominators count people, regardless of agreement with a third.
    for record in read(src / "opportunities.tsv"):
        ids = record["people"].split(",")
        require(
            sum(all(r[k] == r["allele"] for k in ids) for r in rows) == int(record["retained"]), ids
        )


def paired(src, out):
    table = {
        (r["person"], r["pos"]): r
        for r in read(src / "observations.tsv")
        if r["allele"] in list(BASES)
    }
    sites = read(src / "panel.tsv")
    records = []
    for group in list(combinations(FOCAL, 2)) + [FOCAL]:
        for key in ("all", "transversions", "ten_base_margin", "no_repeats_or_duplications"):
            eligible = []
            for s in sites:
                if key == "transversions" and s["tv"] != "1":
                    continue
                if key == "no_repeats_or_duplications" and (s["repeat"] != "0" or s["dup"] != "0"):
                    continue
                if not all((k, s["pos"]) in table for k in group):
                    continue
                calls = [table[k, s["pos"]] for k in group]
                if key == "ten_base_margin" and not all(int(r["interior"]) for r in calls):
                    continue
                eligible.append((s, calls))
            conflicts = [s for s, calls in eligible if len({r["allele"] for r in calls}) > 1]
            derived = [
                s
                for s, calls in eligible
                if s["ambiguous"] == "0" and all(r["state"] == "derived" for r in calls)
            ]
            records.append(
                dict(
                    people=",".join(group),
                    check=key,
                    joint=len(eligible),
                    differences=len(conflicts),
                    discordant_positions=",".join(s["pos"] for s in conflicts) or "..",
                    shared_derived=len(derived),
                    derived_positions=",".join(s["pos"] for s in derived) or "..",
                )
            )
    write(out, "paired", records)


def generate(src, out):
    routes(src, out)
    search(src, out)
    paired(src, out)


if __name__ == "__main__":
    generate(OUT, OUT)
