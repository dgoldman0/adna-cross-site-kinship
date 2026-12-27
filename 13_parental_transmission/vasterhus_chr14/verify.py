"""Check allele direction separately from peer preference and from marker coverage."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify_intervals import read, nums, audit, add_halves


def verify(out):
    data, decision = audit(HERE, out, {"shared":(1,7000,7000), "different":(1,7000,7000)},
                           dict(primary=7, full_panel=69, same_site=4))
    prev = HERE.parent/"outputs"
    assert read(out/"roles.tsv")==read(prev/"identity.tsv")
    assert read(out/"orientation.tsv")==[r for r in read(prev/"orientation.tsv") if r["chrom"] in ("14","22")]
    for r in read(out/"markers.tsv"):
        g,e,c,p,a,t = nums(r,"markers eligible confident predictions aligned aligned_tv")
        assert g>=e>=c>=p>=a>=t and nums(data[r["comparison"]],"sites tv_sites")== (a,t)
    for r in read(out/"direction.tsv"):
        d,s,x,y = nums(r,"daughter son tv_daughter tv_son")
        assert nums(data[r["comparison"]],"calls matches tv_calls tv_matches")== (d+s,d,x+y,x)
        if r["comparison"]=="different":
            assert (d,s,x,y)==(94,57,18,11) and d>s and x>y
        elif r["comparison"]=="different_gp999":
            assert (d,s,x,y)==(86,52,16,10)
        elif r["comparison"]=="different_right":
            assert (d,s,x,y)==(40,28,4,6)
    assert {(r["comparison"],r["peer"]) for r in read(out/"recovery.tsv")
            if r["criterion"]=="met"}=={("shared","VK18.SG"),("different","VK223.SG")}
    assert nums(data["shared"],"calls matches tv_calls tv_matches")== (169,120,38,27)
    for name in ("shared","different"):
        add_halves(data,name,name+"_left",name+"_right")
        assert data[name]["criterion"]==data[name+"_gp999"]["criterion"]==decision=="met"
        assert data[name+"_chr22"]["criterion"]=="sparse"
    print("Västerhus. Both primary contrasts met. Chromosome 22 remains sparse.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"outputs")
