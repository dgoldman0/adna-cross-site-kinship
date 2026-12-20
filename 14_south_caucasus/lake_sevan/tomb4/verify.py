"""Audit the read, chronology, simulation and family comparisons from compact tables."""
import argparse
from collections import Counter,defaultdict
from itertools import combinations,product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from summary import BASE, HERE, build, read, require
from cohort import TRIO, ROOT, digest
from provenance import MEASURES
from pair_figure import figure


def sources(folder,builder):
    pins = read(folder/"provenance.tsv")
    files = {(r["role"],r["path"]) for r in pins}
    require(len(files)==len(pins) and {p for kind,p in files if kind=="result"} ==
            {k+".tsv" for k in MEASURES},"Manifest")
    for row in pins:
        base = dict(builder=builder,research=ROOT,result=folder)[row["role"]]
        if base is not None:
            require(digest(base/row["path"]) == row["sha256"], "Digest mismatch "+row["path"])


def preprocessing(table):
    runs = read(HERE/"runs.tsv")
    require([r["person"] for r in runs]==list(TRIO) and len({r["run"] for r in runs})==3, "Run selection")
    inputs = table("inputs")
    require(len(inputs)==11 and inputs[:8]==read(BASE/"inputs.tsv"), "Original inputs")
    for r,s in zip(runs,inputs[8:],strict=True):
        require(r["size_bytes"]==s["size_bytes"] and s["input_id"]==r["person"]+".bam" and
                r["run"] in s["public_source_accession"] and len(s["sha256"])==64, "Read input")
    assays = {r["master_id"]:r for r in read(BASE/"people.tsv")}
    require(len(assays) == 52 and len(table("identity")) == 156, "Library comparison count")
    require([r["person"] for r in table("quality")] == list(TRIO), "Read QC")
    for r in table("quality"):
        k = r["person"]
        require(r["library"]==assays[k]["libraries"] and int(r["primary"]) >= int(r["filtered"]) > 0
                and int(r["covered"])>=int(r["retained"])>=int(r["multiple"])>=int(r["unanimous"])>0
                and int(r["raw_bases"])>=int(r["filtered_bases"])>0 and int(r["groups"])>0,"Read counts")
        checks = [v for v in table("recounts") if v["person"]==k]
        require(len(checks)==5 and {int(v["chrom"]) for v in checks} == {4,5,9,11,13}
                and all(int(v["end_bp"])-int(v["start_bp"])==249999 and
                        int(v["raw_bases"])>=int(v["filtered_bases"])>0 for v in checks), "Recounts")
        rows = [v for v in table("identity") if v["capture"]==k]
        require({v["archive"] for v in rows}==assays.keys(), "Archive comparison")
        for v in rows:
            require(round(int(v["same"])/int(v["sites"]),8)==float(v["agreement"]), "Concordance")
        own, = [v for v in rows if v["archive"]==k]
        require(int(own["sites"])>=5000 and float(own["agreement"])>=.95 and
                all(float(v["agreement"])<float(own["agreement"]) for v in rows if v!=own), "Identity hold")


def measured(table):
    spans = defaultdict(list)
    for r in table("segments"):
        chrom,lo,hi = int(r["chrom"]),float(r["start_cm"]),float(r["end_cm"])
        overlap = max(0.,min(hi,195.5)-max(lo,13.)) if chrom==5 else 0.
        q = (r["pair"],r["arm"])
        if spans[q]:
            c,_,end,_ = spans[q][-1]
            require(c<chrom or c==chrom and end<lo,"Overlapping segments")
        require(1<=chrom<=22 and hi-lo>=8 and int(r["markers"])>0 and
                float(r["overlap5"])==overlap,"Segment")
        spans[q].append((chrom,lo,hi,overlap))
    old = {(r["a"],r["b"]):r for r in read(BASE/"measures.tsv") if r["mode"]=="all"}
    people = dict(zip("ABC",TRIO,strict=True))
    data = {(r["pair"],r["arm"]):r for r in table("scans")}
    require(data.keys() == set(product(("AB","BC","AC"),("reads","tv","sparse","single","cost8","cost12")))
            and spans.keys() <= data.keys(),"Scan completeness")
    for q,r in data.items():
        lengths = [hi-lo for _,lo,hi,_ in spans[q]]
        large = [x for x in lengths if x>=12]
        expected = dict(total8=sum(lengths),total12=sum(large),n12=len(large),longest=max(lengths,default=0),
                        segments=len(lengths),overlap5=sum(t[-1] for t in spans[q]))
        require(all(float(r[k])==v for k,v in expected.items()), "Span totals "+str(q))
        if q[1]=="single":
            prior = old[tuple(sorted(people[x] for x in q[0]))]
            require(all(r[k]==prior[k] for k in ("markers","segments","total8","total12","n12","longest")),
                    "Single-allele measurements")
    for mode in ("reads","tv"):
        require(float(data["AB",mode]["total8"])>float(data["AC",mode]["total8"]),"Positive control")
    return data


def simulations(table, data):
    local = table("local")
    people = sorted(set(r["master_id"] for r in read(BASE/"people.tsv"))-set(TRIO))
    require(len(local)==1176 and {(r["id1"],r["id2"]) for r in local}==set(combinations(people,2)),
            "Comparison people")
    require(Counter(r["group"] for r in local)=={"parent":1,"degree2or3":4,"linked":2,"background":1169},
            "Background and controls")
    records = {(r["a"],r["b"]) for r in read(BASE/"relationships.tsv") if r["a"] in people}
    require({(r["id1"],r["id2"]) for r in local if r["group"] in {"parent","degree2or3"}}==records
            and not any(r["group"]=="background" and {r["id1"],r["id2"]} <= {"I18470","I18481","I19321"}
                        for r in local), "Family exclusions")
    models = {r["model"] for r in table("transmission")}
    require(len(models)==31 and len(table("banks"))==12 and
            all(int(r["replicates"])==128 for r in table("banks")), "Simulation banks")
    for r in table("transmission"):
        require(int(r["replicates"])==8192 and all(
            abs(float(r["expected_"+k])-float(r["observed_"+k])) <= 6*float(r["se_"+k])+1e-7
            for k in ("one","two")), "Transmission fractions")
    fits = table("fits")
    arms = ("reads","no_extra","lower_error","tv","cost8","cost12","single")
    require(len(fits)==217 and {(r["arm"],r["model"]) for r in fits}==set(product(arms,models)),
            "Missing compatibility test")
    for r in fits:
        arm = r["arm"] if ("BC",r["arm"]) in data else "reads"
        for k in ("total8","total12","n12","longest"):
            require(float(r[k])==float(data["BC",arm][k]) and
                    float(r[k+"_05"])<=float(r[k+"_50"])<=float(r[k+"_95"]),"Measurement or quantile")
        probability = (1+int(r["farther"]))/4097
        require(int(r["calibration"])==4096 and 0<probability<=1 and round(probability,7)==float(r["tail"])
                and int(probability>=.05)==int(r["compatible"]),"Compatibility tail")
    confusion = table("confusion")
    require(len(confusion)==961 and {(r["generated"],r["tested"]) for r in confusion}==set(product(models,repeat=2))
            and all(int(r["held_out"])==512 and 0<=int(r["compatible"])<=512 for r in confusion),"Confusion")
    initial = {(r["id1"],r["id2"],r["model"]):r["tail"] for r in table("controls")}
    matched = table("matched")
    require(len(initial)==155 and len(matched)==25 and {(r["id1"],r["id2"]) for r in matched}==records,
            "Control rechecks")
    for r in matched:
        require(initial[r["id1"],r["id2"],r["model"]]==r["initial"] and
                int(float(r["tail"])>=.05)==int(r["compatible"]), "Control fit")


def family(table):
    models = {r["model"] for r in read(BASE/"models.tsv")}
    old = {(r["markers"],r["model"]):r for r in read(BASE/"scores.tsv") if r["view"]=="joint"}
    reduced = table("reductions")
    require(len(reduced)==40 and len(table("pair_reductions"))==2 and
            all(float(r["max_absolute_error"])<1e-9 for r in table("pair_reductions")), "Pair reduction")
    for r in reduced:
        v = old.pop((r["markers"],r["model"]))
        require(r["reference"]==v["log_ratio"] and r["sites"]==v["sites"] and
                abs(float(v["log_ratio"])-float(r["reconstructed"]))<=1e-6,"Single-call reduction")
    scores = table("joint")
    variants = ("primary","lower_error","wider")
    require(len(scores)==120 and {(r["setting"],r["markers"],r["model"]) for r in scores}
            ==set(product(variants,("all","tv"),models)), "Joint histories")
    decomposition = defaultdict(dict)
    parts = table("chromosomes")
    for r in parts:
        decomposition[r["markers"],r["model"]][int(r["chrom"])]=(float(r["log_ratio"]),int(r["sites"]))
    require(len(parts)==880,"Chromosome count")
    by_view = defaultdict(dict)
    for r in scores:
        key = r["setting"],r["markers"]
        by_view[key][r["model"]] = float(r["log_ratio"])
        n = int(r["sites"])
        require(n==sum(int(r[k]) for k in ("ab","bc","ac"))-2*int(r["triple"]), "Observation counts")
        if key[0]=="primary":
            terms = decomposition[key[1],r["model"]]
            require(set(terms)==set(range(1,23)) and n==sum(x[1] for x in terms.values()) and
                    abs(sum(x[0] for x in terms.values())-float(r["log_ratio"]))<2e-6,"Chromosome sums")
    for r in scores:
        fits=by_view[r["setting"],r["markers"]]
        require(abs(max(fits.values())-float(r["log_ratio"])-float(r["loss"]))<1e-6 and
                fits["unrelated"]==0., "Relative fit")
    for r in table("contrasts"):
        k = r["setting"],r["markers"]
        c = int(r["omitted"])
        scores = by_view[k] if not c else {
            m:sum(value for j,(value,n) in decomposition[k[1],m].items() if c!=j) for m in models}
        require(set(r["best"].split(","))=={m for m,v in scores.items() if max(scores.values())-v<=.00001},
                "Chromosome omissions")
    dates = table("calendar")
    require(len(dates)==80 and {(r["source"],int(r["age_min"]),r["model"]) for r in dates}
            ==set(product(("archive","publication"),(0,15),models)), "Date scenarios")
    for r in dates:
        count = int(r["compatible"])
        denominator = int(r["denominator"])
        require(0 <= count <= denominator <= int(r["all_assignments"]) and
                round(count/denominator,10)==float(r["fraction"]), "Calendar denominator")


def verify(folder,builder):
    def table(name):
        return read(folder/(name+".tsv"))
    sources(folder,builder)
    preprocessing(table)
    scans = measured(table)
    simulations(table,scans)
    family(table)
    require(figure(folder)==(HERE/"figures/pedigrees.svg").read_text(encoding="utf-8"),"Figure changed")
    with TemporaryDirectory() as d:
        build(folder,Path(d))
        for p in Path(d).iterdir():
            require(p.read_bytes()==(folder/p.name).read_bytes(),"Changed summary "+p.name)
    if builder is not None:
        sys.path.insert(0,str(builder.resolve()))
        from dates import calendar
        require([{k:str(v) for k,v in r.items()} for r in calendar()]==table("calendar"),"Calendar replay")
    print("Verified 3 libraries against 52 people, 18 scans, 31 simulated pedigrees, "
          "20 joint histories, 44 omissions and 4 calendar scenarios.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path)
    cli.add_argument("--folder",type=Path,default=HERE/"outputs")
    verify(**vars(cli.parse_args()))
