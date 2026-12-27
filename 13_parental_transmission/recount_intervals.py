"""Recount primary comparisons one position at a time and substitute Austrian peers by half."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from fractions import Fraction
from pathlib import Path

import h5py
import numpy as np

from verify_intervals import digest, nums, read

ROOT = Path(__file__).resolve().parent.parent
AUSTRIA = ROOT/"63_karasuk3_consensus_snowball/asparn_schletz"
SWEDEN = ROOT/"13_parental_transmission/vasterhus_chr14"


def packed(row, pos):
    return int(row[pos//4]) // (64, 16, 4, 1)[pos%4] % 4


def single(row, pos, a, b):
    return (b, None, a, None)[packed(row, pos)]


def comparison(x, y, tv):
    keep = [i for i, (a,b) in enumerate(zip(x,y)) if a is not None and b is not None]
    trans = [i for i in keep if tv[i]]
    return tuple(v for ix in (keep,trans) for v in (len(ix),sum(x[i] for i in ix),sum(y[i] for i in ix)))


def check(folder, label, calls, tv):
    target = next(iter(calls))
    tab = folder/"outputs"
    r = next(r for r in read(tab/"comparisons.tsv") if r["comparison"]==label and r["pool"]=="primary")
    x = calls[target]
    n,m,_,t,v,_ = comparison(x,x,tv)
    assert nums(r,"calls matches tv_calls tv_matches") == (n,m,t,v)
    rows = [r for r in read(tab/"pairs.tsv") if r["comparison"]==label and r["pool"]=="primary"]
    for row in rows:
        pair = comparison(x,calls[row["peer"]],tv)
        assert nums(row,"common person_match peer_match tv_common tv_person_match tv_peer_match")==pair
    print(label, "recounted", len(rows), "peers", nums(r,"matches calls tv_matches tv_calls"))


def austria(args, maps):
    roster = [r["genetic_id"] for r in read(AUSTRIA/"outputs/roster.tsv")
              if r["role"]=="target" or (r["role"]=="peer" and r["assay"]=="1240k")]
    with np.load(args.family, allow_pickle=False) as fam, np.load(args.catalog, allow_pickle=False) as panel:
        order = list(panel["genetic_id"])
        rows = panel["packed_mat"][[order.index(g) for g in roster]]
        people = dict(zip(fam["genetic_id"], fam["packed_mat"]))
    left, right = [], []
    for bp, (idx,a,b,cm) in sorted(maps[1].items()):
        f,m,s,t = [packed(people[name],idx) for name in ("I3950.DG","I3388.DG","I3949.DG","I6714.DG")]
        if m==s==t==1 and f in (0,2):
            expected = a if f==0 else b
            (left if cm < 56 else right).append((idx,a,b,expected))
    results = defaultdict(dict)
    for label, markers in (("core",left+right),("left",left),("right",right)):
        calls,tv = observe(roster,rows,markers)
        check(AUSTRIA,label,calls,tv)
        if label=="core":
            continue
        for g in roster:
            peers = [other for other in roster[1:] if other!=g]
            pairs = [comparison(calls[g],calls[other],tv) for other in peers]
            valid = [(x-y,n,u-v,t) for n,x,y,t,u,v in pairs if n>=10 and t>=3]
            n,_,_,t,_,_ = comparison(calls[g],calls[g],tv)
            usable = n>=20 and t>=5 and len(valid)>=3
            diff = sum(Fraction(z[0],z[1]) for z in valid)/len(valid) if valid else None
            tdiff = sum(Fraction(z[2],z[3]) for z in valid)/len(valid) if valid else None
            wins = sum(z[0]>0 for z in valid)
            passed = int(5*wins>=4*len(valid) and diff>0 and tdiff>0) if usable else "."
            results[g][label] = (wins, len(valid), diff, tdiff, passed, n, t)
    baseline = {r["peer"]:r["criterion"] for r in read(AUSTRIA/"outputs/recovery.tsv")}
    baseline[roster[0]]="unmet"
    def spread(g):
        return abs(results[g]["right"][2]-results[g]["left"][2])
    out = []
    for g in roster:
        r = dict(person=g, core=baseline[g])
        for k,(w,u,d,t,ok,n,v) in results[g].items():
            r.update({k+"_calls":n,k+"_tv_calls":v,k+"_wins":w,k+"_usable":u,
                      k+"_delta":round(float(d),8) if u else ".",
                      k+"_tv_delta":round(float(t),8) if u else ".",k+"_met":ok})
        both = all(x[4]!="." for x in results[g].values())
        r.update(either=".",at_least_target=".",gap=".",gap_at_least_target=".")
        if both:
            r.update(either=int(any(x[4] for x in results[g].values())),
                     at_least_target=int(any(ok and 45*w>=39*u for w,u,_,_,ok,_,_ in results[g].values())),
                     gap=round(float(spread(g)),8),gap_at_least_target=int(spread(g)>=spread(roster[0])))
        out.append(r)
    eligible = [r for r in out[1:] if r["either"]!="."]
    print("Of",len(eligible),"substitutes", {k:sum(r[k] for r in eligible)
          for k in ("either","at_least_target","gap_at_least_target")})
    with args.out.open("x",newline="") as f:
        writer=csv.DictWriter(f,list(out[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)


def observe(ids,rows,markers):
    result = {}
    for name, row in zip(ids,rows):
        calls = []
        for k,a,b,predicted in markers:
            allele = single(row,k,a,b)
            calls.append(None if allele is None else int(allele==predicted))
        result[name]=calls
    tv = [set([a,b]) not in (set("AG"),set("CT")) for _,a,b,_ in markers]
    return result,tv


def sweden(args, maps):
    roster = ["VK20.SG"]+[r["genetic_id"] for r in read(SWEDEN/"outputs/roster.tsv")
                          if r["role"]=="peer" and r["country"]=="Russia"]
    indices = {r["genetic_id"]:int(r["idx"]) for r in read(args.roster)}
    with np.load(args.viking, allow_pickle=False) as z:
        rows = z["packed_mat"][[indices[g] for g in roster]]
    with h5py.File(args.five) as h:
        pos,ref,alt,af = [h["variants/"+k][:] for k in ("POS","REF","ALT","AF_ALL")]
        gt,gp = h["calldata/GT"][:], h["calldata/GP"][:]
        ids = list(h["samples"].asstr()[:])
    windows = {"different":[], "shared":[]}
    for i,bp in enumerate(pos):
        site = maps[14].get(bp)
        if not site or not .05<=af[i]<=.95:
            continue
        idx,a,b,_ = site
        alleles = [ref[i].decode(),alt[i].decode()]
        if {a,b}!=set(alleles):
            continue
        def genotype(person):
            j = ids.index(person)
            pair = gt[i,j]
            if float(gp[i,j,sum(map(int,pair))]) < .99:
                return set()
            return {alleles[int(k)] for k in pair}
        mother,father,girl,boy = map(genotype,["mbv111","mbv190","wes056","mbv250"])
        if len(mother)!=2 or len(father)!=1 or len(girl)!=2 or not boy:
            continue
        predicted, = girl-father
        if 57306910<=bp<=90082265 and len(boy)==2:
            windows["shared"].append((idx,a,b,predicted))
        if 30575473<=bp<57306910 and boy==father:
            windows["different"].append((idx,a,b,predicted))
    for label,markers in windows.items():
        check(SWEDEN,label,*observe(roster,rows,markers))


def run(args):
    assert __debug__
    h = {r["input_id"]:r["sha256"] for f in [AUSTRIA,SWEDEN] for r in read(f/"outputs/inputs.tsv")}
    for p,k in [(args.snp,"v66.p1_2M_compatibility.aadr.patch.PUB.snp"),
                (args.family,"diploid_karasuk3/panel.npz"), (args.catalog,"target_32panel_dated/panel.npz"),
                (args.viking,"viking_aadr_2m.npz"), (args.five,"anc5_ch14.h5"),
                (args.roster,"01_viking_age_pilot/outputs/viking_roster.tsv")]:
        assert digest(p)==h[k]
    maps = {1:{},14:{}}
    with args.snp.open() as f:
        for i,line in enumerate(f):
            _,ch,morgans,pos,a,b = line.split()
            if int(ch) not in maps:
                continue
            bp=int(pos)
            if int(ch)==1 and not 30277668<=bp<=36565837:
                continue
            tab=maps[int(ch)]
            tab[bp]= None if bp in tab else (i,a,b,round(float(morgans)*100,8))
    sweden(args,maps)
    austria(args,maps)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    for k in ("family","catalog","snp","viking","five","roster","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    run(parser.parse_args())
