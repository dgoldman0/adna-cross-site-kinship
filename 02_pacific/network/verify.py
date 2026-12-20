"""Check the public release using the standard library and the unshifted archive map."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

from explorer import render
from study import (ADAPT, CASES, GUAM, LEAD, MODES, OLD, OUT, SAIPAN, annotations,
                   digest, identity, key, members, pair, read, sources)
from summary import prior_screens, summary

# Frozen measurement files and the two public relationship inventories.
FIXED = {
    "relationships": "9a2752ca7c18aa28883dc5f8e63c5e3e678180a12d9858a86d234aa40b3259c9",
    "pairs": "b8e31ad639ed68cb2645ed4a66e53f68e0997309f1952d70a40e991e21af0e6a",
    "segments": "67e504741c0d54f1ffce839343a0fcd0c1368d60ccc11dd77bd7d3d0e41ba78d",
    "identity": "e977fd2d3ec21bac92ed936b07d56316f76d4a5d504b50190d8ad0f4539988e3",
}


def strings(row):
    return {k: str(v) for k, v in row.items()}


def span(r):
    return (int(r["chrom"]), float(r.get("start_cm", r.get("start"))),
            float(r.get("end_cm", r.get("end"))), int(r["first_bp"]), int(r["last_bp"]))


def length(s):
    return s[2]-s[1]


def top(spans):
    return max(map(length, spans), default=0)


def common(*layers):
    """Intersect maps in chromosome order, independently of the search library."""
    current = layers[0]
    for other in layers[1:]:
        if not current:
            break
        found = []
        for chrom, a, b, x, y in current:
            for c, d, e, u, v in other:
                if c == chrom and min(b, e)-max(a, d) >= 4 and min(y, v) > max(x, u):
                    found.append((c, max(a, d), min(b, e), max(x, u), min(y, v)))
        current = found
    return current


class Audit:
    def __init__(self, folder):
        self.folder = folder
        self.people = members()
        self.known = set(annotations(self.people))
        self.maps = defaultdict(list)
        self.n = {}

    def table(self, name):
        return read(self.folder/(name+".tsv"))

    def inputs(self):
        assert self.table("inputs") == list(map(strings, sources()))
        assert self.table("people") == list(map(strings, self.people.values()))
        for name, value in FIXED.items():
            assert digest(self.folder/(name+".tsv")) == value, name
        links = self.table("relationships")
        assert {key(r): r["aadr"] for r in links} == annotations(self.people)
        assert sum(r["s33_row"] != "NA" for r in links) == 109
        for row in self.table("segments"):
            m, q, s = row["mode"], key(row), span(row)
            seq = self.maps[m, q]
            assert s[3] < s[4] and length(s) >= 8 and int(row["segment"]) == len(seq)+1
            assert not seq or s[0] > seq[-1][0] or (s[0] == seq[-1][0] and s[1] >= seq[-1][2])
            seq.append(s)
        old = {key(r): r for r in read(OLD/"local.tsv")}
        expected = {(m, q) for q in combinations(sorted(self.people), 2) for m in MODES}
        for r in self.table("pairs"):
            m, q = r["mode"], key(r)
            expected.remove((m, q))
            spans = self.maps[m, q]
            lengths = [length(s) for s in spans]
            big = [n for n in lengths if n >= 12]
            assert len(lengths) == int(r["segments"]) and sum(lengths) == float(r["total8"])
            assert len(big) == int(r["n12"]) and sum(big) == float(r["total12"])
            assert top(spans) == float(r["longest"])
            assert int(r["refs"]) == 56-len({self.people[k]["family"] for k in q})
            if m == "all":
                self.n[q] = int(r["markers"])
                if q in old:
                    prior = old.pop(q)
                    assert all(r[k] == prior[k] for k in r if k not in ("id1", "id2", "mode"))
        assert not old and not expected
        counts = {key(r): [tuple(map(int, r[f"chr{i}"].split("/"))) for i in range(1, 23)]
                  for r in self.table("identity")}
        assert self.n == {q: sum(n for d, n in sites) for q, sites in counts.items()}
        assert self.table("identity") == list(map(strings, identity(self.people, counts)))
        assert all(r["status"] == "usable" for r in self.table("identity"))

    def panel(self):
        records = [json.loads(s) for s in (self.folder/"panel.jsonl").read_text().splitlines()]
        header, *rest = records
        assert (header["kind"], header["build"], header["min_cm"]) == ("panel", "GRCh37", 4)
        people = {r["id"]: r for r in rest if r["kind"] == "person"}
        assert people.keys() == self.people.keys()
        for k, p in people.items():
            r = self.people[k]
            assert p == dict(kind="person", id=k, assay=k, mean_ce=r["date_ce"],
                             date=r["full_date"], review=r["assessment"], reserved=False,
                             root=k in GUAM+SAIPAN)
        offsets = {int(r["chrom"]): float(r["shift_cm"]) for r in self.table("map")}
        assert offsets == {int(r["chrom"]): max(0, -float(r["start"])) for r in read(OLD/"maps.tsv")}
        expected = {(q, i): s for q in self.known for i, s in enumerate(self.maps["all", q], 1)}
        assert len(expected) == 2335 and len(rest) == 120+len(expected)
        for r in rest:
            if r["kind"] != "person":
                q = r["a"], r["b"]
                assert r["kind"] == "link" and q in self.known
                c, x, y, a, b = r["span"]
                assert float(a) >= 0
                i = int(r["ref"].split("/")[-1])
                assert r["ref"] == f"segments.tsv/{q[0]}/{q[1]}/all/{i}"
                assert expected.pop((q, i)) == (c, float(a)-offsets[c], float(b)-offsets[c], x, y)
        assert not expected

    @lru_cache(maxsize=None)
    def triple(self, q, who):
        edges = [q, *(pair(k, who) for k in q)]
        all_map, ts, tv = [common(*(self.maps[m, e] for e in edges)) for m in MODES]
        return dict(all=all_map, ts=ts, tv=tv, all_tv=common(all_map, tv),
                    split=common(ts, tv), all_split=common(all_map, ts, tv))

    def reads(self):
        results = {(key(r), int(r["segment"])): r for r in self.table("read_comparison")}
        for q, case in CASES.items():
            raw = read(ADAPT/case/"segments.tsv")
            reads, tv = [[span(r) for r in raw if r["arm"] == arm] for arm in ("reads", "tv")]
            for i, s in enumerate(self.maps["all", q], 1):
                r = results.pop((q, i))
                assert s == span(r) and length(s) == float(r["cm"])
                assert top(common([s], self.maps["tv", q])) == float(r["tv_cm"])
                assert top(common([s], self.maps["ts", q], self.maps["tv", q])) == float(r["split_cm"])
                assert top(common([s], reads)) == float(r["read_cm"])
                assert top(common([s], reads, tv)) == float(r["read_and_read_tv_cm"])
        assert not results

    def graph(self):
        backgrounds = {(r["scenario"], key(r), r["replace"]): r for r in self.table("local_contacts")}
        assert len(backgrounds) == len(self.table("local_contacts")) == 826

        @lru_cache(maxsize=None)
        def proposed(q, who):
            return common(*(self.maps["all", pair(k, who)] for k in q))

        def ranking(edges, floor):
            adjacent = defaultdict(set)
            for a, b in edges:
                if top(self.maps["all", (a, b)]) >= floor:
                    adjacent[a].add(b)
                    adjacent[b].add(a)
            contacts = defaultdict(set)
            for who, others in adjacent.items():
                for a, b in combinations(sorted(others), 2):
                    if a not in adjacent[b]:
                        contacts[a, b].add(who)

            def order(q):
                sizes = [top(proposed(q, who)) for who in contacts[q]]
                valid = [x for x in sizes if x >= floor]
                return -len(valid), -max(valid, default=0), -len(sizes), q

            return contacts, sorted(contacts, key=order)

        def check(row, contacts, order, floor):
            q = key(row)
            neighbors = contacts.get(q, ())
            assert row["rank"] == (str(order.index(q)+1) if neighbors else "NA")
            assert len(order) == int(row["choices"]) and len(neighbors) == int(row["contacts"])
            assert int(row["direct_segments"]) == len(self.maps["all", q])
            proposals = [top(proposed(q, h)) for h in neighbors]
            hits = [d for d in proposals if d >= floor]
            assert len(hits) == int(row["overlapping"]) and max(hits, default=0) == float(row["proposed_cm"])
            for k in ("all", "ts", "tv", "all_tv", "split", "all_split"):
                high = max((top(self.triple(q, h)[k]) for h in neighbors), default=0)
                assert float(row[k+"_cm"]) == (high if high >= floor else 0)
            if neighbors and floor == 4:
                for who, fixed in (q, q[::-1]):
                    r = backgrounds.pop((row.get("scenario", "hidden"), q, who))
                    assert r["fixed"] == fixed and float(row["all_cm"]) == float(r["all_cm"])
                    assert sorted(neighbors) == r["contacts"].split(",")
                    self.check_substitutions(r, who, fixed, neighbors)

        holds = self.table("controls")
        suggestions = self.table("suggestions")
        witnesses = {(r["scenario"], int(r["minimum"]), key(r), r["contact"]): r
                     for r in self.table("witnesses")}
        assert len(witnesses) == len(self.table("witnesses"))
        for floor in (4, 12):
            rows = [r for r in holds if int(r["minimum"]) == floor]
            assert len(rows) == 110 and set(map(key, rows)) == self.known
            for r in rows:
                check(r, *ranking(self.known-{key(r)}, floor), floor)
            for label, extra in (("recorded", set()), ("provisional", set(CASES)), ("chromosome11", {LEAD})):
                contacts, order = ranking(self.known | extra, floor)
                rows = [r for r in suggestions if int(r["minimum"]) == floor and r["scenario"] == label]
                assert list(map(key, rows)) == order
                for r in rows:
                    q = key(r)
                    check(r, contacts, order, floor)
                    for h in contacts[q]:
                        witness = witnesses.pop((label, floor, q, h))
                        best = top(proposed(q, h))
                        if best < floor:
                            assert witness["chrom"] == "NA"
                        else:
                            assert span(witness) in proposed(q, h) and length(span(witness)) == best
                            runs = []
                            for k, side in zip(q, ("left", "right")):
                                _, a, b, mode, i = witness[side].split("/")
                                assert (a, b) == pair(k, h) and mode == "all"
                                runs.append([self.maps[mode, (a, b)][int(i)-1]])
                            assert common(*runs) == [span(witness)]
        assert not witnesses and not backgrounds and len(holds) == 220 and len(suggestions) == 654

    def check_substitutions(self, row, who, fixed, neighbors):
        blocked = {self.people[k]["family"] for k in [who, fixed, *neighbors]}
        observed = float(row["all_cm"])
        values = []
        for k, p in self.people.items():
            if p["family"] in blocked or not p["representative"] or p["island"] != self.people[who]["island"]:
                continue
            if all(.8 <= self.n[pair(k, v)]/self.n[pair(who, v)] <= 1.25 for v in (fixed, *neighbors)):
                values.append(max(top(self.triple(pair(fixed, h), k)["all"]) for h in neighbors))
        n, greater, ties = len(values), sum(x > observed for x in values), values.count(observed)
        assert (n, greater, ties) == tuple(int(row[k]) for k in ("peers", "higher", "equal"))
        assert row["resolution"] == ("sufficient" if n >= 19 else "limited")
        assert row["upper"] == (str(round((greater+ties+1)/(n+1), 6)) if n else "NA")

    def calibration(self):
        trios = self.table("trios")
        expected = {(q, k) for q in self.known | set(CASES) if self.maps["all", q]
                    for k in self.people if k not in q}
        assert len(expected) == len(trios) == 13098
        intervals = defaultdict(list)
        for r in self.table("overlaps"):
            tag = key(r), r["person"], r["mode"]
            assert float(r["cm"]) == length(span(r)) and int(r["interval"]) == 1+len(intervals[tag])
            intervals[tag].append(span(r))
        groups, trials = defaultdict(list), defaultdict(list)
        for r in trios:
            q, k = key(r), r["person"]
            expected.remove((q, k))
            p = self.people[k]
            assert r["anchor"] == ("case" if q in CASES else "recorded")
            assert p["island"] == r["island"]
            location = ("mixed_anchor" if q == GUAM else
                        "within" if self.people[q[0]]["island"] == p["island"] else "between")
            assert r["location"] == location
            inside = p["family"] in {self.people[a]["family"] for a in q}
            assert r["family"] == ("inside" if inside else "outside")
            for a, name in zip(q, "ab"):
                edge = pair(k, a)
                assert int(r["markers_"+name]) == self.n[edge]
                assert float(r["via_"+name+"_cm"]) == top(common(self.maps["all", q], self.maps["all", edge]))
            for m, spans in self.triple(q, k).items():
                assert sorted(intervals.pop((q, k, m), [])) == sorted(spans)
                assert top(spans) == float(r[m+"_cm"])
            assert int(r["intervals"]) == len(self.triple(q, k)["all"])
            groups[r["anchor"], location].append(r)
            if q in self.known and not inside:
                trials[location, k].append(r)
        assert not intervals and not expected
        for rows in groups.values():
            sizes = Counter(float(r["all_cm"]) for r in rows)
            ranks, first = {}, 1
            for value in sorted(sizes, reverse=True):
                ranks[value] = first, first+sizes[value]-1
                first += sizes[value]
            for r in rows:
                assert ranks[float(r["all_cm"])] == (int(r["first"]), int(r["last"]))
                assert len(rows) == int(r["total"])
        self.background(trios, trials)

    def background(self, trios, trials):
        def test(row, score, others):
            n = len(others)
            ties = others.count(score)
            above = sum(x > score for x in others)
            assert (n, above, ties) == tuple(int(row[k]) for k in ("peers", "higher", "equal"))
            assert row["resolution"] == ("sufficient" if n >= 19 else "limited")
            assert row["upper"] == (str(round((1+ties+above)/(1+n), 6)) if n else "NA")

        def substitutes(who):
            focal = self.people[who]
            return [k for k, p in self.people.items() if p["representative"]
                    and p["island"] == focal["island"] and p["family"] != focal["family"]]

        markers = {k: self.people[k]["markers"] for k in self.people}
        scores = {(key(r), r["person"]): float(r["all_cm"]) for r in trios if r["family"] == "outside"}
        for r in trios:
            who, q = r["person"], key(r)
            if r["family"] == "inside":
                assert r["resolution"] == "inside_family" and r["peers"] == "NA"
                continue
            others = [scores[q, k] for k in substitutes(who) if (q, k) in scores and
                      all(.8 <= self.n[pair(a, k)]/self.n[pair(a, who)] <= 1.25 for a in q)]
            test(r, scores[q, who], others)
        maxima = self.table("maxima")
        assert len(maxima) == len(trials) == 240
        best = {tag: max(float(r["all_cm"]) for r in rows) for tag, rows in trials.items()}
        for r in maxima:
            who, loc = r["person"], r["location"]
            val = best[loc, who]
            assert float(r["maximum_cm"]) == val and int(r["anchors"]) == len(trials[loc, who])
            assert int(r["tied"]) == sum(float(s["all_cm"]) == val for s in trials[loc, who])
            if val:
                assert scores[key(r), who] == val
            test(r, val, [best[loc, k] for k in substitutes(who) if .8 <= markers[k]/markers[who] <= 1.25])


def verify(folder):
    if not __debug__:
        raise RuntimeError("Run without -O")
    check = Audit(folder)
    check.inputs()
    check.panel()
    check.reads()
    check.graph()
    check.calibration()
    assert check.table("summary") == list(map(strings, summary(folder)))
    assert check.table("comparison") == list(map(strings, prior_screens(folder)))
    leads = [r for r in check.table("comparison") if r["source"] == "recorded_search"]
    assert len(leads) == 108 and sum(r["pooled"] != "no_trigger" for r in leads) == 1
    repeated = [r for r in leads if float(r["recurring_cm"]) >= 4]
    assert len(repeated) == 3 and all(r["pooled"] == r["late"] == "no_trigger" for r in repeated)
    assert (folder/"explorer.html").read_text(encoding="utf-8") == render(folder)
    print("Verified 7,140 pairs, 110 controls, 654 ranked suggestions across six searches, "
          "13,098 trio comparisons and 240 local maxima.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUT)
    verify(cli.parse_args().out)
