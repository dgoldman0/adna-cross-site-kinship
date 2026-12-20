"""Reconstruct registered ranks and disjoint reference groups from compact tables."""
from collections import defaultdict
import hashlib
from pathlib import Path
from statistics import fmean

from study_paths import regional_dir
from background_figure import OUTPUT, draw
from verify_stability import decode

ROOT = Path(__file__).resolve().parent
ARMS = ("matched", "coverage", "inferred")
STUDIES = ("pooled", "early", "late", "medieval", "viking")


def key(r):
    return r["study"], r["id1"], r["id2"]


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def components(members):
    """Union of family links, retaining the lowest roster index as representative."""
    ids = {r["genetic_id"]: int(r["idx"]) for r in members}
    parent = list(range(len(ids)))

    def root(i):
        while i != parent[i]:
            i = parent[i]
        return i

    first = {}
    for r in members:
        i = int(r["idx"])
        j = first.setdefault((r["held"], r["component"]), i)
        a, b = root(i), root(j)
        parent[max(a, b)] = min(a, b)
    indices = {x: i for i, x in enumerate(sorted({root(i) for i in parent}))}
    return {person: indices[root(i)] for person, i in ids.items()}


def metrics(donors):
    n = len(donors)
    result = dict(spans=sum(float(r["total_cm"]) >= 12 for r in donors),
                  joint=sum(int(r["joint"]) for r in donors),
                  stable=sum(int(r["votes"]) >= 11 for r in donors))
    for f in ("total_cm", "longest_cm", "retained_cm", "mismatch", "mismatch_tv"):
        result[f] = fmean(float(r[f]) for r in donors) if n else None
    return result


def verify_background(get):
    def read(name):
        return get("background/"+name)

    method, = read("method")
    assert method["selection_sha256"] == hash_file(ROOT/"marker_priority.c")
    assert method["match_sha256"] == hash_file(ROOT/"background_peers.cpp")
    assert [int(method[k]) for k in ("sample_limit", "pcg64_seed", "max_peers", "draws", "min_votes",
                                     "min_peers", "tail_peers")] == [50000, 20261219, 64, 20, 11, 6, 19]
    assert [float(method[k]) for k in ("min_overlap", "min_ratio", "route_all", "route_tv", "tail")
            ] == [.5, .5, 1.5, .5, .05]
    inputs = read("inputs")
    assert inputs[0]["sha256"] == get("stability/method")[0]["pilot_sha256"]
    assert inputs[1]["sha256"] == "41a3e10f2859a95998910a9c74de972b615d4053e4688af5a2e40c590703ea0a"
    reference = {r["study"]: r for r in read("reference")}
    assert sum(int(r["measured"]) for r in reference.values()) == 125288
    families, checks = {}, {}
    for study in STUDIES:
        files = [dict(r) for r in inputs if r["study"] == study]
        for f in files:
            del f["study"]
        assert files[:3] == get(f"regional/{study}/inputs")
        assert files[3]["sha256"] == hash_file(regional_dir(study)/"checks.tsv")
        source = {"pooled": "pacific", "early": "periods/early", "late": "periods/late"}.get(study, study)
        families[study] = components(get(source+"/memberships"))
        assert families[study] == {r["genetic_id"]: int(r["family"]) for r in read("families")
                                   if r["study"] == study}
        assert int(reference[study]["families"]) == len(set(families[study].values()))
        checks.update({(study, r["id1"], r["id2"]): r for r in get(f"regional/{study}/checks")})
    withheld = {k for k, r in checks.items()
                if {"known", "prior_segment", "prior_genome"}.intersection(r["groups"].split(","))}
    original = {key(r): r for r in get("stability/pairs")}
    recurrent = defaultdict(int)
    for r in get("stability/draws"):
        if r["arm"] == "priority":
            k = key(r)
            for c, x, y in decode(r["intervals"]):
                for d, a, b in decode(original[k]["baseline"]):
                    overlap = min(b, y)-max(a, x)
                    if c == d and overlap >= 1200:
                        recurrent[k] += overlap
    rows = read("pairs")
    pairs = {key(r): r for r in rows}
    assert len(rows) == len(pairs) == 16929 and checks.keys() <= pairs.keys()
    assert {k for k in checks if pairs[k]["joint"] == "1"} == original.keys()
    groups = defaultdict(list)
    for k, r in pairs.items():
        trigger, route, votes = (int(r[f]) for f in ("trigger", "route", "votes"))
        assert trigger <= route and (route or k in checks)
        assert int(r["flag"]) == (trigger and r["original"] in ("segment", "genome"))
        if k in checks:
            c = checks[k]
            assert (r["trigger"], r["original"]) == (c["new_pass"], c["plain_regional"])
            assert route == (float(c["new_z"]) >= 1.5 and float(c["new_z_tv"]) >= .5)
            assert r["groups"].split(",missed_combined")[0] == c["groups"]
        if k in original:
            s = original[k]
            assert int(r["votes"]) == int(s["priority_votes"]) and r["passes"] == s["priority_passes"]
            assert float(r["retained_cm"]) == recurrent[k]/2000
        if r["joint"] == "0":
            assert not votes and float(r["retained_cm"]) == 0 and not int(r["passes"])
        assert 0 <= votes <= int(r["passes"]) <= 20
        assert 0 <= float(r["retained_cm"]) <= float(r["total_cm"])
        assert 0 <= float(r["longest_cm"]) <= float(r["total_cm"])
        for arm in ARMS:
            n, ge = int(r[arm+"_peers"]), int(r[arm+"_ge"])
            assert 0 <= ge <= n <= 64
            rank = (ge+1)/(n+1)
            assert r[arm+"_rank"] == (str(round(rank, 8)) if n >= 6 else "NA")
            assert int(r[arm+"_exceptional"]) == (votes >= 11 and n >= 19 and rank <= .05)
        n = int(r["matched_peers"])
        assert r["support"] == ("insufficient" if n < 6 else "limited" if n < 19 else "resolved")
        assert int(r["automatic"]) == route*int(r["matched_exceptional"])
        assert 0 <= int(r["peer_stable"]) <= int(r["peer_joint"]) <= int(r["peer_spans"]) <= n
        tags = r["groups"].split(",")
        assert ("missed_combined" in tags) == ("known" in tags and r["flag"] == "0")
        for tag in tags:
            groups[k[0], tag].append(r)
    audit_peers(read, pairs, families, withheld)
    audit_groups(get, read, groups, reference)
    audit_reads(get, read, pairs)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Background ranks, family exclusions, recurrent lengths and read decomposition verified.")


def audit_peers(read, pairs, families, withheld):
    donors = {(r["study"], r["index"]): r for r in read("donors")}
    observed = set()
    measures = {}
    for r in read("audit"):
        k = key(r)
        s, a, b = k
        arm = r["arm"]
        focal = pairs[k]
        assert focal["joint"] == "1" and arm in ARMS and (k, arm) not in measures
        seen = {families[s][a], families[s][b]}
        rows = []
        for index in ([] if r["indices"] == "none" else r["indices"].split(",")):
            observed.add((s, index))
            peer = donors[s, index]
            if arm != "inferred":
                assert key(peer) not in withheld
            for person in (peer["id1"], peer["id2"]):
                f = families[s][person]
                assert f not in seen
                seen.add(f)
            if key(peer) in pairs:
                other = pairs[key(peer)]
                assert other["original"] != "check_identity"
                for field in ("total_cm", "longest_cm", "joint", "votes", "retained_cm",
                              "mismatch", "mismatch_tv"):
                    assert peer[field] == other[field]
            rows.append(peer)
        assert len(rows) == int(focal[arm+"_peers"])
        assert int(focal[arm+"_ge"]) == sum(float(x["retained_cm"]) >= float(focal["retained_cm"])
                                            for x in rows)
        result = metrics(rows)
        if arm == "matched":
            for f, v in result.items():
                x = focal["peer_"+f]
                if v is None:
                    assert x == "NA"
                else:
                    assert abs(float(x)-v) < 1.1e-8
        if rows:
            for field in ("spans", "joint", "stable"):
                result[field] /= len(rows)
        measures[k, arm] = result
    assert observed == donors.keys()
    assert measures.keys() == {(k, a) for k, r in pairs.items() if r["joint"] == "1" for a in ARMS}
    contrast = read("contrast")
    assert len(contrast) == 20
    for c in contrast:
        arm = c["arm"]
        use = [k for k, r in pairs.items() if k[0] == c["study"] and r["route"] == "1" and
               int(r["votes"]) >= 11 and min(int(r["matched_peers"]), int(r["coverage_peers"]))
               >= int(c["minimum"])]
        assert len(use) == int(c["pairs"])
        assert int(c["without_stable"]) == sum(measures[k, arm]["stable"] == 0 for k in use)
        assert int(c["without_equal"]) == sum(pairs[k][arm+"_ge"] == "0" for k in use)
        for f in metrics([]):
            if not use:
                assert c[f] == "NA"
            else:
                assert abs(float(c[f])-fmean(measures[k, arm][f] for k in use)) < 1.1e-8


def audit_groups(get, read, groups, reference):
    previous = {(r["study"], r["group"]): r for r in get("stability/summary")}
    summaries = {(r["study"], r["group"]): r for r in read("summary")}
    assert summaries.keys() == previous.keys() | {(s, "missed_combined") for s in STUDIES}
    for k, s in summaries.items():
        rows = groups[k]
        if k in previous:
            old = previous[k]
            for f in ("possible", "scored", "unscored", "flags"):
                assert s[f] == old[f]
            assert s["old_stable"] == old["screen_priority_votes_11"]
            assert s["direct_stable"] == old["direct_priority_votes_11"]
        if k[1] == "all":
            assert int(reference[k[0]]["sampled"]) == min(int(s["scored"]), 50000)
        if s["direct_stable"] != "NA":
            assert len(rows) == int(s["scored"])
            assert sum(int(r["votes"]) >= 11 for r in rows) == int(s["direct_stable"])
            assert sum(r["support"] == "resolved" for r in rows) == int(s["direct_resolved"])
            assert sum(int(r["matched_exceptional"]) for r in rows) == int(s["direct_exceptional"])
        assert len(rows) == int(s["inspected"])
        assert sum(int(r["flag"]) for r in rows) == int(s["flags"])
        routed = [r for r in rows if r["route"] == "1"]
        assert len(routed) == int(s["routed"])
        for f in ("insufficient", "limited", "resolved"):
            assert sum(r["support"] == f for r in routed) == int(s[f])
        stable = [r for r in routed if int(r["votes"]) >= 11]
        assert len(stable) == int(s["stable"])
        assert sum(r["support"] == "resolved" for r in stable) == int(s["stable_resolved"])
        assert sum(int(r["automatic"]) for r in stable) == int(s["automatic"])
        assert sum(int(r["automatic"]) for r in stable if r["flag"] == "0") == int(s["added"])
        both = [r for r in stable if r["support"] == "resolved" and int(r["coverage_peers"]) >= 19]
        assert len(both) == int(s["both"])
        for a in ("coverage", "inferred"):
            assert int(s[a]) == sum(int(r[a+"_exceptional"]) for r in stable)
        for a, b in (("coverage", "matched"), ("matched", "coverage")):
            assert int(s["both_"+a]) == sum(int(r[a+"_exceptional"]) for r in both)
            assert int(s[a+"_only"]) == sum(r[a+"_exceptional"] > r[b+"_exceptional"] for r in both)
        for f in ("joint", "stable"):
            assert int(s["no_peer_"+f]) == sum(r["peer_"+f] == "0" for r in both)
    for tag, results in (("known", [(128, 108, 38, 37), (14, 12, 0, 0), (114, 95, 15, 15),
                                    (7, 4, 0, 0), (68, 49, 49, 49)]),
                         ("missed_combined", [(35, 20, 4, 4), (0, 0, 0, 0), (46, 28, 3, 3),
                                              (3, 0, 0, 0), (2, 2, 2, 2)])):
        for study, expected in zip(STUDIES, results, strict=True):
            s = summaries[study, tag]
            assert tuple(int(s[f]) for f in ("scored", "stable", "stable_resolved", "automatic")) == expected


def audit_reads(get, read, pairs):
    epi = ("pooled", "I4096.AG", "I4106.AG")
    assert [k for k, r in pairs.items() if r["read_sites"] != "NA"] == [epi]
    assert pairs[epi]["read_sites"] == "380303" and pairs[epi]["votes"] == "6"
    assert pairs[epi]["matched_peers"] == "4"
    earlier = {(r["region"], r["markers"]): r for r in get("epi_reads/coverage")}
    rates = {(r["region"], r["markers"]): r for r in read("reads")}
    assert len(rates) == 6
    for (region, m), r in rates.items():
        assert key(r) == epi
        assert abs(float(r["between"])-(float(r["within_left"])+float(r["within_right"]))/2
                   -float(r["residual"])) < 2e-9
        if region != "remainder":
            prior = earlier["forward" if region == "segments" else region, m]
            assert prior["called"] == r["sites"]
            assert abs(float(r["between"])-float(prior["mismatch"])) < 6e-8
    for mode in ("all", "tv"):
        genome, inside, rest = (rates[r, mode] for r in ("genome", "segments", "remainder"))
        n, a, b = [int(r["sites"]) for r in (genome, inside, rest)]
        assert n == a+b
        for f in ("between", "within_left", "within_right", "residual"):
            assert abs((a*float(inside[f])+b*float(rest[f]))/n-float(genome[f])) < 1.1e-9
