"""Verify the compact public bridge study. Optional portable and engine replay."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import tempfile

from bridges import between, components, graph, key, overlay, suggestions
from evaluate import evaluate, majority, summaries
from followup import investigate
from network_check import OTHER, decisions, replay, summarize, variants_and_arms
from plan import OUT, POSITIVE, build, check, digest, projection, read, save


def tests():
    # Shared identities can join two sources even when endpoint labels differ.
    members = {"a":{"east"}, "b":{"west"}, "c":{"west","east"}, "d":{"west"}}
    adj = graph(members,[("a","c"),("c","b")])
    check(list(between(members,adj,"east","west")) == [("a","d","extension")], "Shared identity")
    changed = overlay(adj, [("a","d")])
    check(suggestions(changed) == {("a","b"):{"c"},("c","d"):{"a"}}, "One round only")
    check(len(set(components(adj).values())) == 2 and not adj["d"], "Mutated graph")
    # High vote counts in two separate places cannot add an edge.
    anchor = [(1,0,3000)]
    draws = {"priority":[[(1,0,1200)]]*11+[[]]*9,"density":[[(1,1700,2900)]]*11+[[]]*9}
    check(not majority(anchor,draws),"Disjoint windows")
    draws["density"] = [[(1,0,1200)]]*11+[[]]*9
    check(majority(anchor,draws) == {1:(1,0,1200)}, "Inclusive 12 cM boundary")


def same(path):
    check(path.read_bytes() == (OUT/path.name).read_bytes(), "Reproduction "+path.name)


def measurements():
    for item in read(OUT/"run.tsv"):
        path = OUT.parent/item["file"]
        check(digest(path) == item["sha256"], path)
        if path.suffix != ".tsv":
            continue
        # In the forward run only the damaged profiles had blank trailing fields.
        raw = path.read_bytes()
        if path.name == "scores.tsv":
            raw = b"".join(line.replace(b"\tNA",b"\t") if b"\tdamage\t" in line else line
                           for line in raw.splitlines(keepends=True))
        check(hashlib.sha256(raw).hexdigest() == item["forward_sha256"], "Forward replay "+path.name)
    setup, = read(OUT/"setup.tsv")
    check(list(map(int,setup.values())) == [387,705553,119664,74305], "Input grid")
    quality = read(OUT/"quality.tsv")
    check(len(quality)==6 and all(r["stable"]=="1" and float(r["adaptive_rmse"]) < float(r["flat_rmse"])
                                   for r in quality), "Withheld rotations")
    scores = read(OUT/"scores.tsv")
    checks = read(OUT/"identity.tsv")
    check(len(checks)==3011 and all(r["identity"]=="1" for r in checks[-7:]), "Technical replicates")
    check(all(len(r["chromosomes"].split(",")) == 22 for r in checks), "22 chromosome audit")
    check(len({key(s["a"],s["b"]) for s in scores})==3004, "Distinct direct comparisons")
    for s,t in zip(scores, checks[:-7], strict=True):
        check((s["a"],s["b"],s["identity"]) == (t["a"],t["b"],"0"), "Identity check")
        check(int(s["n"]) >= 3000 and int(s["tv"]) >= 600, "Shared markers")
        if s["status"]=="scored":
            check(s["alleles"] in {"genome","asymmetric","segment"} and s["joint"] in {"0","1"},
                  "Missing direct test")
        else:
            check(s["status"]=="damage" and s["b"]=="DA27_d.SG" and
                  all(v=="NA" for v in list(s.values())[6:]), "Held profile")
    check(Counter(s["alleles"] for s in scores[:-4]) ==
          {"asymmetric":2522,"genome":470,"NA":8}, "Segment evidence")
    draws = read(OUT/"draws.tsv")
    check(len(draws)==160, "Draw records")
    for r,s in zip(draws[::2],draws[1::2],strict=True):
        check((r["arm"],s["arm"]) == ("priority","density") and
              all(r[k]==s[k] for k in ("id1","id2","draw","all_n","tv_n")), "Matched draws")
    return scores


def analysis(tmp):
    results = evaluate(OUT)
    save(tmp/"results.tsv",results)
    save(tmp/"summary.tsv",list(summaries(results)))
    same(tmp/"results.tsv")
    same(tmp/"summary.tsv")
    target, controls = results[:-4], results[-4:]
    check([(r["a"],r["b"]) for r in controls] == list(POSITIVE), "Controls")
    check(all(r["genome"] and r["stable"] for r in controls) and
          [r["peers"] for r in controls]==[19,51,14,24] and
          [r["graph"] for r in controls]==[1,1,0,1], "Control tiers")
    check(Counter(r["prior"] for r in target)=={"segments":176,"screen":636,"roster":1504,
                                                "unlocated":684}, "Earlier records")
    check(Counter(r["kind"] for r in target)=={"groups":27,"isolates":2436,"extension":537},
          "Components at entry")
    check(sum(r["genome"] or r["joint"]=="1" or r["graph"] for r in target)==0, "Primary outcome")
    check(Counter(r["band"] for r in target if r["wider"]=="1")=={"near":4,"far":4}, "Wider route")
    check(sum(r["band"]=="near" and r["status"]=="scored" for r in target)==441, "Primary dates")
    check(len({r["b"] for r in target if r["band"]=="hold"})==2, "Conflicting dates")
    planned = read(OUT/"plan.tsv")[:-4]
    check(sum("med14" in r["saved"].split(",") for r in planned)==750 and
          sum("med14" in r["segments"].split(",") for r in planned)==66, "Handoff")


def networks(tmp, nodes, links):
    variants = variants_and_arms(OUT)
    additions, controls = decisions(OUT)
    check(not additions and controls == [key(*POSITIVE[1])], "Proposed edges")
    members = {r["id"]:set(r["panels"].split(",")) for r in nodes}
    edges = {key(r["a"],r["b"]) for r in links}
    check(sum(int(r["intervals"]) for r in links)==2491, "Measured intervals")
    results,questions = [],[]
    for mode, current in (("measured",edges),("with_context",edges | set(variants["context"]))):
        summary,follow = summarize(members,current,variants,additions,controls)
        results.extend(dict(mode=mode,**r) for r in summary)
        questions.extend(dict(mode=mode,**r) for r in follow)
        check([r["new_pairs"] for r in summary]==[0,0,17,0,0,1], "Conditional third-person search")
    save(tmp/"networks.tsv",results)
    save(tmp/"questions.tsv",questions)
    same(tmp/"networks.tsv")
    same(tmp/"questions.tsv")
    check({r["file"]:r["sha256"] for r in read(OUT/"sensitivity_inputs.tsv")} == OTHER, "Variants")
    investigate(tmp)
    for name in ("review","endpoints","archived","hvar"):
        same(tmp/(name+".tsv"))
    review = read(OUT/"review.tsv")
    check([sum(r[k]=="groups" and r["band"]=="near" for r in review) for k in ("main","short")]
          == [2,5], "Near group joins")
    check(Counter((x["scenario"],x["band"]) for x in read(OUT/"endpoints.tsv")) ==
          {("recorded","near"):1,("short","far"):17}, "Dates of added suggestions")
    check([r["length_cm"] for r in read(OUT/"hvar.tsv")]==["7.18","24.99","8.34"], "Hvar intersections")


def main(collection):
    tests()
    measurements()
    with tempfile.TemporaryDirectory() as root:
        tmp = Path(root)
        nodes,links = read(OUT/"nodes.tsv"),read(OUT/"links.tsv")
        if collection:
            check(projection(collection/"merged.jsonl") == (nodes,[{**r,"intervals":int(r["intervals"])}
                                                                 for r in links]),"Graph projection")
            people = {r["genetic_id"]:r for r in read(OUT/"people.tsv")}
            with (collection/"merged.jsonl").open() as f:
                for p in map(json.loads,f):
                    if p["kind"]=="person" and p["id"] in people:
                        r = people[p["id"]]
                        check(all(p[c]==r[c] for c in ("mean_ce","site","assay","review")) and
                              p["date"]==r["full_date"], p["id"])
            replay(collection,tmp,True)
            for f in tmp.glob("*.tsv"):
                same(f)
        build(nodes,links,tmp)
        for f in tmp.glob("*.tsv"):
            same(f)
        analysis(tmp)
        networks(tmp,nodes,links)
    print("Verified 3,000 targets, 2,992 direct tests, four controls, seven repeats and 12 network scenarios.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collection",type=Path,help="Pinned portable release, with discovery engine on PYTHONPATH")
    main(cli.parse_args().collection)
