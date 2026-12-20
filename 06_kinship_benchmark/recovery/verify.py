"""Verify published recovery counts, paired comparisons, lists and seals offline."""
import csv
import hashlib
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(file, folder=OUT):
    with (folder/(file+".tsv")).open(newline="",encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle,delimiter="\t",strict=True))
    assert rows and all(None not in r and all(v for v in r.values()) for r in rows)
    for r in rows:
        assert all(re.fullmatch("[a-f0-9]{64}",v) for k,v in r.items() if k.endswith("sha256"))
    return rows


def index(file,*keys):
    rows = read(file)
    values = {tuple(r[k] for k in keys):r for r in rows}
    assert len(values) == len(rows), file
    return values


def num(row,key):
    n = int(row[key])
    assert n >= 0
    return n


def add(rows,key):
    return sum(num(r,key) for r in rows)


def verify():
    # Digest of the sorted checksum lines for the twenty aggregate exports.
    manifest = sorted(f"{sha(f)}  {f.name}\n" for f in OUT.glob("*.tsv") if f.name != "inputs.tsv")
    assert hashlib.sha256("".join(manifest).encode()).hexdigest() == (
        "6813606296e2df97e74f1f9f9c48b4dbf8cd0517b2ceb5921abf93cc7e07c42a")
    fixed = read("inputs",HERE.parent/"outputs")
    files = read("inputs")
    assert len(files) == 10 and files[:7] == fixed[:4]+fixed[-3:]
    release, = read("release")
    for field,file in (("labels_sha256","label_lock"),("predictions_sha256","prediction_lock")):
        assert sha(OUT/(file+".tsv")) == release[field]
    sealed = {r["file"]:r for r in read("prediction_lock")}
    assert all(r["utc"] <= release["unsealed_utc"] for r in sealed.values())
    for file in ("checks.tsv","fits.tsv"):
        assert sha(OUT/file) == sealed[file]["sha256"]
    for r in read("label_lock"):
        if r["file"] in ("mapping.tsv","inventory.tsv"):
            assert sha(OUT/r["file"]) == r["sha256"]
    panels = read("fits")
    assert [int(t["people"]) for t in panels] == [94,47,21,12,8,5,1,0,570,375,121,74]
    checks = index("checks","panel")
    assert list(checks) == [(p["panel"],) for p in panels if p["status"]=="fit"]
    summary = index("recovery","panel","method")
    methods = {m for g,m in summary if g=="S0"}
    assert len(methods)==16
    groups = index("controls","panel","group")
    reasons = ("unlisted","disagreement","weak_or_secondary","fractional","identity")
    for (g,m),r in summary.items():
        assert num(r,"scorable_hits") <= num(r,"hits") <= num(r,"controls") <= num(r,"pairs")
        assert num(r,"scorable_hits") <= num(r,"scorable") <= num(r,"eligible") <= num(r,"pairs")
        assert num(r,"hits")+sum(num(r,k) for k in reasons) == num(r,"alerts")
        assert num(r,"hits") <= num(r,"alerts") <= num(r,"pairs")
        if m not in ("read_native",):
            assert r["scorable_hits"]==r["hits"]
        if m.startswith("read_top"):
            other = summary[g,m.replace("read_","plink_")]
            assert {**r,"method":other["method"]} == other
        if m.endswith("_stable"):
            before = m[:-7]
            if before == "read":
                before = "read_native"
            for key in ("alerts","hits","scorable_hits"):
                assert num(r,key) <= num(summary[g,before],key)
    shortlist = read("shortlists")
    for (g,),t in checks.items():
        n = num(t,"people")
        assert num(t,"possible") == n*(n-1)//2
        assert num(t,"scored") <= num(t,"read_pairs") <= num(t,"possible")
        assert num(t,"draw_rows")%40 == 0 and num(t,"markers") >= num(t,"transversions") > 0
        assert t["predictions_sha256"] == sealed[g+"/predictions.tsv"]["sha256"]
        k = min(25,(num(t,"scored")+99)//100)
        assert k == num(t,"slots")
        for method,field in (("adaptive","adaptive_rank"),("plink","mismatch_rank")):
            chosen = [r for r in shortlist if r["panel"]==g and r[field]!="NA"]
            assert sorted(int(r[field]) for r in chosen)==list(range(1,k+1))
            assert all((int(r["votes"])>=11)==(r["stable"]=="1") for r in chosen)
            for ending in ("","_stable"):
                rows = [r for r in chosen if not ending or r["stable"]=="1"]
                r = summary[g,method+"_top"+ending]
                assert len(rows)==num(r,"alerts")
                assert sum(row["degree"]!="NA" for row in rows)==num(r,"hits")
    for pop,source_rows in (("S",114),("V",733)):
        inventory = [r for r in read("inventory") if r["pop"]==pop]
        assert add(inventory,"assays")==source_rows
        assert add([r for r in inventory if r["reason"]=="primary"],"assays")==num(checks[pop+"0",],"people")
        for method in methods:
            pooled,local,union,within = [summary[pop+k,method] for k in "0LUP"]
            assert pooled["controls"]==union["controls"] and within["controls"]==local["controls"]
            site_rows = [summary[g,method] for (g,) in checks if g[0]==pop and g[1:]!="0"]
            for key in ("pairs","alerts","hits","controls","scorable","scorable_hits"):
                assert add(site_rows,key)==num(local,key)
                assert max(num(pooled,key),num(local,key))<=num(union,key)<=num(pooled,key)+num(local,key)
            for scope in ("0","U"):
                name = pop+scope
                all_row = groups[name,"all"]
                assert num(all_row,method)==num(summary[name,method],"hits")
                for split in (("degree_1","degree_2","degree_3"),("shared","archive_only","paper_only")):
                    subsets = [groups[name,k] for k in split if (name,k) in groups]
                    for column in ("controls","scorable",method):
                        assert add(subsets,column)==num(all_row,column)
        for kind in ("eligibility","dates","location","sites","overlap","read_degree"):
            part = [r for r in read("breakdown") if r["pop"]==pop and r["group"]==kind]
            total = groups[pop+"0","all"]
            assert add(part,"pairs")==num(checks[pop+"0",],"possible")
            for column in ("controls","scorable",*methods):
                assert add(part,column)==num(total,column)
        for method in methods:
            a = [r for r in read("locations") if r["pop"]==pop and r["method"]==method]
            assert add(a,"selected")==num(summary[pop+"0",method],"alerts")
            assert add(a,"documented")==num(summary[pop+"0",method],"hits")
    for r in read("contrasts"):
        name,group = r["panel"],r["group"]
        assert sum(num(r,k) for k in ("both","left_only","right_only","neither"))==num(r,"controls")
        assert sum(num(r,k) for k in ("common_both","common_left","common_right"))<=num(r,"eligible")
        for side in ("left","right"):
            method = r[side]
            total = (num(summary[name,method],"hits") if group=="all" else num(groups[name,group],method))
            assert num(r,"both")+num(r,side+"_only")==total
    for pop in ("S","V"):
        for group in ("overall","site","overlap"):
            subset = [r for r in read("archive_groups") if r["pop"]==pop and r["group"]==group]
            archive = groups[pop+"0","archive"]
            assert add(subset,"pairs")==num(archive,"controls")
            assert add(subset,"scored")==num(archive,"scorable")
            for m in ("read_native","adaptive_flag","wide_stable","direct"):
                assert add(subset,m)==num(archive,m)
        for method,field in (("adaptive","adaptive_rank"),("plink","mismatch_rank")):
            results = [r for r in read("shortlist_diagnostics") if r["pop"]==pop and r["method"]==method]
            for row in results:
                sample = [r for r in shortlist if r["panel"]==pop+"0" and r[field]!="NA"
                          and (row["outcome"]=="all" or (r["stable"]=="1")==(row["outcome"]=="kept"))]
                assert len(sample)==num(row,"pairs")
                assert num(row,"read_first")==sum(r["read_degree"]=="1" for r in sample)
                counts = [num(r,"markers") for r in sample]
                assert min(counts)==num(row,"min_overlap") and max(counts)==num(row,"max_overlap")
    assert add(read("swedish_labels"),"pairs")==num(groups["S0","paper"],"controls")
    for r in read("swedish_labels"):
        assert num(r,"outside_midpoints") <= num(r,"pairs")
    for r in read("identity_warnings"):
        assert r["read_degree"]=="-2" or r["adaptive"]=="check_identity"
    print("Verified eight fits, two population unions, control sources, rankings, segment outcomes and paired counts.")


if __name__ == "__main__":
    verify()
