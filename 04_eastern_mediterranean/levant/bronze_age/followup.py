"""Post-screen review. These summaries do not change any registered decision."""
from collections import defaultdict
from math import sqrt
from statistics import mean
import sys

from report import decision, key, context
from roster import PANEL, ROOT, OUT, QED, SITES, read, write

sys.path.append(str(ROOT/"03_adaptive_kinship"))
from verify_stability import decode
from stability_rules import encode

MODES = ("local", "pooled")


def shared_windows(anchor, draws):
    """One highest minimum vote count per chromosome for a common 12 cM window."""
    best = {}
    for c, x, y in anchor["local"]:
        for d, u, v in anchor["pooled"]:
            if c != d:
                continue
            lo, hi = max(x, u), min(y, v)-1200
            if hi < lo:
                continue
            starts = {lo} | {a for mode in MODES for series in draws[mode] for ch, a, _ in series
                             if ch == c and lo <= a <= hi}
            for s in sorted(starts):
                counts = tuple(sum(any(ch == c and a <= s and b >= s+1200 for ch, a, b in series)
                                   for series in draws[mode]) for mode in MODES)
                if min(counts) >= 11 and (c not in best or min(counts) > min(best[c][1])):
                    best[c] = (s, counts)
    return best


def follow(src, out):
    people = {p["master_id"]: p for p in read(src/"people.tsv")}
    ids = {p["genetic_id"]: k for k, p in people.items()}
    controls = {key(r): r["degree"] for r in read(src/"controls.tsv")}
    special = set(controls)
    fit, draws = {}, defaultdict(lambda: defaultdict(list))
    for mode in MODES:
        fit[mode] = {key(r): r for r in read(src/(mode+".tsv"))
                     if all(people[k]["region"] == "Bronze" for k in key(r))}
        special.update(k for k, r in fit[mode].items() if decision(r)["lead"] or decision(r)["recurrent"])
        for r in read(src/(mode+"_draws.tsv")):
            if r["arm"] == "priority":
                draws[ids[r["id1"]], ids[r["id2"]]][mode].append(decode(r["intervals"]))
    results, windows = [], []
    for pair in sorted(special):
        a, b = pair
        anchor = {mode: decode(fit[mode][pair]["baseline"]) for mode in MODES}
        common = shared_windows(anchor, draws[pair])
        for c, (s, counts) in sorted(common.items()):
            windows.append(dict(a=a, b=b, window=encode([(c, s, s+1200)]),
                                local_votes=counts[0], pooled_votes=counts[1]))
        row = dict(a=a, b=b, site=people[a]["site"], recorded=controls.get(pair, "-"),
                   gap=context(people[a], people[b])["gap"], common_chromosomes=len(common))
        for mode in MODES:
            r = fit[mode][pair]
            row.update({mode+"_"+k: v for k, v in {**decision(r), "alleles": r["original"],
                        "ratio": r["ratio"], "ratio_tv": r["ratio_tv"]}.items() if k != "wider"})
        results.append(row)
    write(out, "families", results)
    write(out, "common_windows", windows)


def combined(src, out):
    # Each jackknife iteration omits the same chromosome for all focal people.
    first = read(PANEL/"first.tsv")
    ids = {r["genetic_id"]: r["master_id"] for r in read(src/"people.tsv")}
    sets = {"all_four": [ids[r["start"]] for r in first],
            "Qornet_first": [ids[r["start"]] for r in first if ids[r["other"]] in QED]}
    values = defaultdict(dict)
    for r in read(src/"contrasts.tsv"):
        values[r["markers"], r["contrast"], r["site"]][int(r["chrom"])] = (int(r["observed"]), float(r["total"]))
    rows = []
    for group, members in sets.items():
        for mode in ("all", "tv"):
            def effect(omit=0, skip="", remove=""):
                def one(k, s):
                    n, totals = zip(*(v for c, v in values[mode, k, s].items() if c != omit))
                    return sum(totals)/sum(n)
                return mean(one(k, s) for k in members if k != remove for s in SITES if s != skip)
            drops = [effect(c) for c in range(1, 23) if c != 18]
            center = mean(drops)
            se = sqrt(20/21*sum((x-center)**2 for x in drops))
            sites = [effect(skip=s) for s in SITES]
            people = [effect(remove=k) for k in members]
            rows.append(dict(group=group, members=",".join(members), markers=mode, estimate=effect(), se=se,
                             min_without_site=min(sites), max_without_site=max(sites),
                             min_without_start=min(people), max_without_start=max(people),
                             min_without_chrom=min(drops), max_without_chrom=max(drops)))
    write(out, "combined", rows)


if __name__ == "__main__":
    follow(OUT, OUT)
    combined(OUT, OUT)
