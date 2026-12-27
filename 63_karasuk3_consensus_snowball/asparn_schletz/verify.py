"""Reconcile the complete inventory, family checks and matched comparisons."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"13_parental_transmission"))
from verify_intervals import read, nums, audit, add_halves, digest, ROOT


def check_substitutions(out, data):
    for line in (HERE/"recount.sha256").read_text().splitlines():
        sha, path = line.split()
        assert digest(ROOT/path)==sha
    target, *peers = read(out/"halves.tsv")
    assert target["person"] == "I25329.AG" and target["core"]==data["core"]["criterion"]
    assert len(peers)==45 and {r["person"]:r["core"] for r in peers}=={
        r["peer"]:r["criterion"] for r in read(out/"recovery.tsv")}
    valid = []
    for r in [target, *peers]:
        outcomes, strong = [], []
        for side in ("left","right"):
            p = side+"_"
            n,t,w,u = nums(r," ".join(p+k for k in ("calls","tv_calls","wins","usable")))
            assert 0<=w<=u<=45-(r is not target) and 0<=t<=n
            if r is target:
                assert (n,t,w,u)==nums(data[side],"calls tv_calls wins usable")
                assert r[p+"delta"]==data[side]["difference"] and r[p+"tv_delta"]==data[side]["tv_difference"]
            if n<20 or t<5 or u<3:
                assert r[p+"met"]=="."
                continue
            passed = 5*w>=4*u and float(r[p+"delta"])>0 and float(r[p+"tv_delta"])>0
            assert int(r[p+"met"])==passed
            outcomes.append(passed)
            strong.append(passed and 45*w>=39*u)
        if len(outcomes)<2:
            assert all(r[k]=="." for k in ("either","at_least_target","gap","gap_at_least_target"))
            continue
        gap = abs(float(r["right_delta"])-float(r["left_delta"]))
        assert abs(float(r["gap"])-gap)<1.1e-8
        assert nums(r,"either at_least_target gap_at_least_target")==(
            any(outcomes),any(strong),float(r["gap"])>=float(target["gap"]))
        if r is not target:
            valid.append(r)
    assert len(valid)==44 and [sum(int(r[k]) for r in valid) for k in
                               ("either","at_least_target","gap_at_least_target")]==[11,8,10]


def verify(out):
    data, decision = audit(HERE, out, {"core":(8,45000,44986)}, dict(
        primary=45, same_site=43, same_group=43, other_sites=2, all_assays=60))
    selection = read(out/"selection.tsv")
    assert len(selection)==len({nums(r,"chrom start_cm")+(r["side"],) for r in selection})==453
    for r in selection:
        ok = True
        for prefix in ("first","second","union"):
            n,k,t,v = nums(r," ".join(prefix+"_"+x for x in ("checks","correct","tv_checks","tv_correct")))
            ok &= n>=100 and t>=20 and 100*k>=98*n and 100*v>=95*t
        assert int(r["passed"])==int(ok)
    assert [r["templates"] for r in selection if int(r["passed"])]==["K3_MAT_BOTH_c01_13"]
    assert read(out/"replicates.tsv")==read(HERE.parent/"paternal_chr2/outputs/replicates.tsv")
    for r in read(out/"family.tsv"):
        s,m,c,n,d,p = nums(r,"sites missing incompatible resolved different predictions")
        assert m+c+n<=s and d+p<=n
        k = "sites" if r["markers"]=="all" else "tv_sites"
        assert p==int(data[r["region"]][k])
    for suffix in ("","_template"):
        add_halves(data,"core"+suffix,"left"+suffix,"right"+suffix)
    assert nums(data["core"],"sites calls matches tv_calls tv_matches wins")== (128,111,33,22,5,25)
    assert [data[k]["criterion"] for k in ("left","right","core_template")]==["unmet","met","met"]
    assert decision==data["core"]["criterion"]=="unmet"
    check_substitutions(out, data)
    print("Asparn-Schletz. One qualifying family window. Full interval below criterion.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"outputs")
