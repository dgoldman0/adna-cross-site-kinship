"""Reconcile the complete inventory, family checks and matched comparisons."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"13_parental_transmission"))
from verify_intervals import read, nums, audit, add_halves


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
    print("Asparn-Schletz. One qualifying family window. Full interval below criterion.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"outputs")
