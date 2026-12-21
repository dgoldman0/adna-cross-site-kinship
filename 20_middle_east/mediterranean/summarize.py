"""Summarize both genetic backgrounds without counting repeats as independent observations."""
from collections import Counter, defaultdict
from design import DEST, FITS, OUT, LEVANT, PRIOR, read, write, pair, require
from report import decision
from followup import MODES, shared_windows, decode, encode


def recurrence(src, out, ids, plan, measured):
    """Test the same 12 cM position in both fits, including nonwinning positions."""
    first={pair(r) for r in read(OUT/"relationships.tsv") if r["first"]=="1" and r["group"]=="core"}
    first.update(pair(r) for r in read(LEVANT/"controls.tsv") if r["archive"].startswith("1.0"))
    draws=defaultdict(lambda:defaultdict(list))
    modes=dict(zip(MODES,("eastern","regional"),strict=True))
    for mode,fit in modes.items():
        for r in read(src/(fit+"_draws.tsv")):
            if r["arm"]=="priority":
                draws[ids[r["id1"]],ids[r["id2"]]][mode].append(decode(r["intervals"]))
    windows,controls=[],[]
    for k,p in plan.items():
        if p["group"]!="control":
            continue
        common={}
        if int(p["eastern"]):
            anchor={m:decode(measured[f,k]["baseline"]) for m,f in modes.items()}
            common=shared_windows(anchor,draws[k])
            for c,(s,counts) in sorted(common.items()):
                windows.append(dict(a=k[0],b=k[1],window=encode([(c,s,s+1200)]),
                                    eastern_votes=counts[0],regional_votes=counts[1]))
        row=dict(a=k[0],b=k[1],region=p["region"],first=int(k in first),
                 common_chromosomes=len(common) if int(p["eastern"]) else "NA")
        for f in FITS:
            row.update({f+"_"+s:measured.get((f,k),{}).get(s,"NA") for s in
                        ("lead","stable_lead","original","priority_window")})
        controls.append(row)
    write(out,"controls",controls)
    write(out,"common_windows",windows)


def groups(r):
    yield "all"
    yield r["group"]
    if r["group"]=="control":
        yield "control_"+r["region"]
        return
    if r["group"]=="repeat":
        yield "repeat_"+r["region"]
        return
    yield "extension"
    if r["clear_direct"]=="1":
        yield "extension_direct"
    if float(r["mean_gap"])<=50:
        yield "extension_means_50"
    if r["km"]!="NA" and float(r["km"])<=1000:
        yield "extension_1000_km"
    if r["both_panels"]=="1":
        yield "extension_portable"
    if r["prior"]=="historical":
        yield "historical_screen"
    yield r["group"]+"_"+r["region"]
    yield r["group"]+"_"+r["country"]


def summarize(src, out):
    plan={pair(r):r for r in read(DEST/"plan.tsv")}
    recorded={pair(r):r for r in read(OUT/"neighbors.tsv")}
    ids={p["genetic_id"]:p["master_id"] for p in read(DEST/"people.tsv")}
    history={}
    for f in PRIOR:
        for r in read(f):
            if r["available"]=="1" and r["start"] in ids and r["other"] in ids:
                k=tuple(sorted((ids[r["start"]],ids[r["other"]])))
                history[k]=dict(z=r["all_z"], z_tv=r["tv_z"], ratio=r["all_r"])
    counts,review,comparisons=[],[],[]
    measured={}
    for name in FITS:
        batch=defaultdict(list)
        for r in read(src/(name+".tsv")):
            k=pair(r)
            r.update(plan[k],**decision(r))
            for group in groups(r):
                batch[group].append(r)
            measured[name,k]=r
            if (r["group"]=="control" or r["trigger"]=="1" or r["wider"] or
                r["joint"]=="1" or r["original"]=="check_identity" or r["prior"]=="historical" or
                (r["km"]!="NA" and float(r["km"])<=1000 and r["group"]!="repeat")):
                review.append(dict(fit=name,**r))
        for group,rows in sorted(batch.items()):
            tally=Counter(r["status"] for r in rows)
            counts.append(dict(fit=name,group=group,pairs=len(rows),
                **{s:tally[s] for s in ("scored","low_overlap","damage","identity_hold","few_peers",
                                        "iteration_limit","unstable_prediction")},
                threshold=sum(r["trigger"]=="1" for r in rows),
                asymmetric=sum(r["trigger"]=="1" and r["original"]=="asymmetric" for r in rows),
                **{s:sum(r[s] for r in rows) for s in ("lead","stable_lead","recurrent","wider")}))
    for k,p in plan.items():
        if p["group"]=="control":
            continue
        result=dict(p)
        before=recorded[k] if p["prior"]=="neighbors" else history[k] if p["prior"]=="historical" else {}
        if p["prior"]=="neighbors":
            before.update(decision(before))
        for tag,data in (("earlier",before),("regional",measured["regional",k]),("eastern",measured.get(("eastern",k),{}))):
            for f in ("status","z","z_tv","ratio","original","lead","stable_lead","wider","priority_window"):
                result[tag+"_"+f]=data.get(f,"NA")
        comparisons.append(result)
    write(out,"summary",counts)
    write(out,"review",review)
    write(out,"comparisons",comparisons)
    recurrence(src,out,ids,plan,measured)


if __name__=="__main__":
    summarize(DEST,DEST)
