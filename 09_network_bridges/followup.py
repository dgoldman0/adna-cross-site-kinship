"""Audit potential joins and look up earlier endpoint evidence without scoring."""
from itertools import product

from bridges import between, graph, key, overlay
from evaluate import spans
from network_check import variants_and_arms
from plan import BASE, OUT, POSITIVE, ROUTES, check, describe, prior_pairs, read, save


def investigate(out, source=OUT):
    members = {r["id"]:set(r["panels"].split(",")) for r in read(source/"nodes.tsv")}
    adj = graph(members,[(r["a"],r["b"]) for r in read(source/"links.tsv")])
    alt = overlay(adj,variants_and_arms(source)["short"])
    alt_class = {(a,b):kind for a,b,kind in between(members,alt,"mediterranean","jewish")}
    scores = read(source/"scores.tsv")
    matches = []
    for p,r in zip(read(source/"plan.tsv"),scores,strict=True):
        if p["kind"] == "control":
            continue
        changed = alt_class.pop((p["a"],p["b"]))
        if changed == "groups" or r["wider"] == "1":
            matches.append(dict(a=p["a"],b=p["b"],main=p["kind"],short=changed,band=p["band"],
                                gap_years=p["gap_years"],minimum_years=p["minimum_years"],
                                **{k:r[k] for k in ("n","tv","z","z_tv","ordinary","wider","alleles","joint")}))
    check(not alt_class,"Different target set")
    save(out/"review.tsv",matches)
    people = {r["genetic_id"]:r for r in read(source/"people.tsv")}
    for p in people.values():
        for col in ("lo","hi","prior","survey"):
            p[col] = int(p[col])
    prior = prior_pairs(people)
    questions = []
    for r in read(source/"questions.tsv"):
        if r["mode"] == "measured":
            fields = describe(r["a"],r["b"],people,prior)
            questions.append(dict(scenario=r["scenario"],via=r["via"],**fields))
    save(out/"endpoints.tsv",questions)
    # Use only the single archived survey for the three-way intersection.
    # The focal outer pair was absent from both input arms.
    example, = [q for q in questions if q["scenario"] == "recorded"]
    ids = {people[example[k]]["master_id"] for k in ("a","via","b")}
    rows = [r for r in read(BASE/ROUTES["survey"][0]) if r["panel"]=="all" and {r["a"],r["b"]}<=ids]
    check(len({key(r["a"],r["b"]) for r in rows}) == len(rows) == 3, "One measurement per pair")
    common = []
    for parts in product(*(spans(r["intervals"]) for r in rows)):
        chrom = parts[0][0]
        start, end = max(p[1] for p in parts), min(p[2] for p in parts)
        if chrom != 18 and start < end and all(p[0]==chrom for p in parts):
            common.append(dict(chrom=chrom,start_cm=start/100,end_cm=end/100,length_cm=(end-start)/100))
    save(out/"hvar.tsv",common)
    # For the alternative network check whether any prior direct interval
    # qualifies in the archived Erfurt comparison or larger survey.
    direct = {key(r["id1"],r["id2"]):r for r in read(BASE/ROUTES["erfurt04"][0])}
    earlier = {key(r["a"],r["b"]):r for r in read(BASE/ROUTES["survey"][0]) if r["panel"]=="all"}
    found = []
    for q in questions:
        pair = key(q["a"],q["b"])
        m = key(*(people[i]["master_id"] for i in pair))
        for label,r in (("erfurt04",direct.get(pair)),("survey",earlier.get(m))):
            if r:
                found.append(dict(a=pair[0],b=pair[1],source=label,trigger=r["trigger"],joint=r["joint"],
                                  original=r["original"],priority=r.get("priority_votes",r.get("votes")),
                                  density=r["density_votes"]))
    save(out/"archived.tsv",found)


if __name__ == "__main__":
    investigate(OUT)
