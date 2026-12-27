"""Offline arithmetic and provenance checks shared by the two follow-ups."""
from collections import defaultdict
import csv
from fractions import Fraction
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check_files(folder, out):
    assert __debug__
    entries = read(out/"inputs.tsv")
    assert len(entries) == len({r["input_id"] for r in entries})
    for r in entries:
        src = Path(r["input_id"])
        assert not src.is_absolute() and ".." not in src.parts
        assert len(bytes.fromhex(r["sha256"])) == 32 and int(r["size_bytes"]) > 0
        if src.parts[0][:2].isdigit() and len(src.parts) > 1:
            path = ROOT/src
            assert digest(path)==r["sha256"] and path.stat().st_size==int(r["size_bytes"]), src
    manifest = folder/"checksums.sha256"
    if manifest.exists():
        hashes = {row.split()[1]: row.split()[0] for row in manifest.read_text().splitlines()}
        assert hashes == {"outputs/"+p.name:digest(p) for p in out.glob("*.tsv")}, "archive checksum"


def nums(row, keys):
    return tuple(int(row[k]) for k in keys.split())


def verdict(r):
    n, t, u, w, ties, losses = nums(r,"calls tv_calls usable wins ties losses")
    assert u == w+ties+losses and u<=int(r["peers"])
    assert 0<=int(r["tv_matches"])<=min(t,int(r["matches"])) and int(r["matches"])<=n<=int(r["sites"])
    assert t <= int(r["tv_sites"]) and int(r["matches"])-int(r["tv_matches"]) <= n-t
    if n<20 or t<5 or u<3:
        return "sparse"
    return "met" if 5*w>=4*u and float(r["difference"])>0 and float(r["tv_difference"])>0 else "unmet"


def audit(folder, out, primary, expected_pools):
    check_files(folder, out)
    def rows(key):
        return read(out/(key+".tsv"))
    identity = rows("identity")
    assert [int(r["chrom"]) for r in identity] == list(range(1,23))
    assert sum(int(r["markers"]) for r in identity)==1243531 and all(float(r["median"])>0 for r in identity)
    roster = rows("roster")
    assert len(roster)==len({r["master_id"] for r in roster})==len({r["genetic_id"] for r in roster})
    peers = {r["genetic_id"] for r in roster if r["role"]=="peer"}
    controls = rows("controls")
    assert [r["child"] for r in controls]==["first","second","union"]
    for r in controls:
        n,k,t,v = nums(r,"checks correct tv_checks tv_correct")
        assert 100<=n and 20<=t<=n and .98<=k/n<=1 and .95<=v/t<=1 and int(r["passed"])
    by = defaultdict(list)
    for p in rows("pairs"):
        assert p["peer"] in peers
        by[p["comparison"],p["pool"]].append(p)
    summaries = rows("comparisons")
    assert set(by)=={(r["comparison"],r["pool"]) for r in summaries} and len(by)==len(summaries)
    for r in summaries:
        key = r["comparison"],r["pool"]
        assert len(by[key])==len({p["peer"] for p in by[key]})==int(r["peers"])==expected_pools[key[1]]
        diffs, tv = [], []
        for p in by[key]:
            n,x,y,t,a,b = nums(p,"common person_match peer_match tv_common tv_person_match tv_peer_match")
            assert 0<=a<=x<=n<=int(r["calls"]) and 0<=b<=y<=n and max(a,b)<=t<=int(r["tv_calls"])
            assert x<=int(r["matches"]) and a<=int(r["tv_matches"]) and max(x-a,y-b)<=n-t
            assert int(p["usable"])==int(n>=10 and t>=3)
            if n>=10 and t>=3:
                diffs.append(Fraction(x-y,n))
                tv.append(Fraction(a-b,t))
        assert nums(r,"usable wins ties losses")==(
            len(diffs),sum(d>0 for d in diffs),diffs.count(0),sum(d<0 for d in diffs))
        for values,col in ((diffs,"difference"),(tv,"tv_difference")):
            if not values:
                assert r[col]=="."
            else:
                assert abs(sum(values)/len(values)-Fraction(r[col]))<=Fraction(1,200000000)
        assert verdict(r)==r["criterion"]
    results = {r["comparison"]: r for r in summaries if r["pool"]=="primary"}
    for name,(natural,draws,recovered) in primary.items():
        rec = [r for r in rows("recovery") if r["comparison"]==name]
        assert {r["peer"] for r in rec}=={r["peer"] for r in by[name,"primary"]}
        assert all(r["criterion"]==verdict(r) and int(r["peers"])==len(rec)-1 for r in rec)
        assert (sum(r["criterion"]=="met" for r in rec),sum(int(r["draws"]) for r in rec),
                sum(int(r["recovered"]) for r in rec)) == (natural,draws,recovered)
    rule = rows("decision")
    assert len(rule)==1 and nums(rule[0],"family_pass comparisons peer_rules_met")==(
        1,len(primary),sum(results[x]["criterion"]=="met" for x in primary))
    print(f"Verified {len(roster)} identities, {len(summaries)} comparisons and {len(rows('pairs'))} peer rows.")
    return results,rule[0]["result"]


def add_halves(data, name, left, right):
    for field in "sites calls matches tv_sites tv_calls tv_matches".split():
        assert int(data[name][field])==int(data[left][field])+int(data[right][field])
