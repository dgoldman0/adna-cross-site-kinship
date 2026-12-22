"""Reconstruct intervals, reference checks and review summaries from compact tables."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def group_id(r):
    return r["panel"], r["a"], r["b"]


def index(rows, key=group_id):
    out = {key(r): r for r in rows}
    require(len(out) == len(rows), "Duplicate result row")
    return out


def ticks(cm):
    return int(Decimal(str(cm))*100)


def spans(value):
    result = []
    if value != "-":
        for part in value.split(","):
            c, limits = part.split(":")
            x,y = map(ticks, limits.rsplit("-", 1))
            require(1 <= int(c) <= 22 and x < y, "Bad segment")
            result.append((int(c), x, y))
    return result


def intersection(tracks):
    result = tracks[0]
    for track in tracks[1:]:
        pieces = sorted((c,max(a,x),min(b,y)) for c,a,b in result for d,x,y in track
                        if c == d and max(a,x) < min(b,y))
        result = []
        for c,x,y in pieces:
            if result and result[-1][0] == c and result[-1][2] >= x:
                _,x,prior = result.pop()
                y = max(y,prior)
            result.append((c,x,y))
    return result


def prior_windows():
    # Earlier local measurements remain separate from the registry's measured links.
    mapping = {}
    for name, path in [
        ("middle_east", "20_middle_east/outputs/main.tsv"),
        ("lake_sevan","14_south_caucasus/armenia/outputs/measurements/main.tsv"),
        ("mediterranean","04_eastern_mediterranean/levant/bronze_age/outputs/families.tsv"),
        ("pacific","02_pacific/network/outputs/pairs.tsv")]:
        for r in read(ROOT/path):
            if name == "pacific":
                if r["mode"] != "all":
                    continue
                a,b = sorted(r[k].split(".")[0] for k in ("id1","id2"))
                note = "all_marker_total12_cm="+r["total12"]
            else:
                a,b = sorted((r["a"],r["b"]))
                if name == "mediterranean":
                    note = "local_recurrent="+r["local_recurrent"]+",pooled_lead="+r["pooled_lead"]
                else:
                    note = "main_priority_votes="+r["priority_votes"]
            mapping[name,a,b] = note
    return mapping


def summarize(folder, previous):
    directory = OUT / folder
    def load(name):
        return read(directory / (name+".tsv"))
    counts = load("counts")
    people = {(r["panel"],r["master_id"]):r for r in read(OUT/"people.tsv")}
    pairs, flags, reviews = [index(load(n)) for n in ("pairs","ordinary","reviews")]
    require(flags.keys() == {k for k,r in pairs.items() if r["trigger"]=="1"}, "Lost ordinary flag")
    require(reviews.keys() == {k for k,r in pairs.items() if r["selected"]=="1"}, "Missing nomination")
    require(not flags.keys() & reviews.keys(), "Overlapping tiers")
    if folder == "old":
        require(sum(int(c["scorable"]) for c in counts) == 96256, "Scorable count")
        require(len(flags)==147 and len(reviews)==116, "Historical roster change")
        require(len({(a,b) for _,a,b in reviews}) == len(reviews), "Repeated reviewed pair")
        require(all(pairs[group_id(r)]["scored"] == "0" for r in load("holds")), "Hold scored")
        require(len(load("centers")) == 110, "Identity audit coverage")
        require(len([r for r in pairs.values() if r["evidence"] in ("parent_child","recorded")
                     and r["scored"]=="1"]) == 221, "Control coverage")
        require(all(pairs[k]["site_a"] == pairs[k]["site_b"] for k in reviews),
                "Review now includes a cross-site comparison")
        for key, ref in index(read(OUT/"comparisons.tsv")).items():
            require(all(pairs[key][field] == ref[field] for field in ("evidence","archive","link")),
                    f"Changed registry or archive evidence for {key}")
    else:
        require(len(flags)==47 and len(reviews)==20, "Later roster change")

    for c in counts:
        panel = c["panel"]
        rs = [r for r in pairs.values() if r["panel"]==panel]
        for field in ("trigger","local","triangle","selected"):
            require(sum(r[field]=="1" for r in rs) == int(c[field]), f"{panel} {field}")
        for label,rows in (("supported_flags",flags),("supported_reviews",reviews)):
            require(sum(int(r["common_12"]) for k,r in rows.items() if k[0]==panel) == int(c[label]),
                    f"{panel} {label}")
    stability = index(load("stability"),lambda r: group_id(r)+(r["fit"],))
    require(sum(r["checked"]=="1" for r in stability.values()) == (157 if folder=="later" else 0),
            "Missing original marker checks")
    tracks = defaultdict(list)
    segment_rows = index(load("segments"),lambda r:group_id(r)+(r["direction"],r["markers"]))
    for key in flags.keys() | reviews.keys():
        for arm in product(("forward","reverse"),("all","tv")):
            tracks[key].append(spans(segment_rows[key+arm]["intervals"]))
        longest = max(intersection(tracks[key]),key=lambda s:s[2]-s[1],default=(0,0,0))
        record = reviews.get(key) or flags[key]
        c,x,y = longest
        require(ticks(record["common_cm"]) == y-x and int(record["common_12"]) == int(y-x>=1200)
                and record["common_12"]==pairs[key]["common_12"], f"Overlap length {key}")
        if c:
            require(c==int(record["chrom"]) and x==ticks(record["start_cm"]) and y==ticks(record["end_cm"]),
                    f"Overlap location {key}")
    require(len(segment_rows)==4*len(tracks), "Extra segment test")
    require(all(k+("main",) in stability for k in tracks), "Missing orientation check")
    require(len(stability)==(263 if folder=="old" else 177), "Stability coverage")
    if folder == "old":
        controls = {k for k,p in pairs.items() if p["evidence"] in ("parent_child","recorded")}
        extra = controls & reviews.keys()
        require((len(controls & flags.keys()), len(extra),
                 sum(reviews[k]["common_12"]=="1" for k in extra),
                 sum(stability[k+("main",)]["common_window"]!="-" for k in extra)) ==
                (138,46,40,33), "Changed control results")
        require(sum(stability[k+("main",)]["common_window"]!="-" for k in flags)==129,
                "Changed ordinary common-window count")
    for k,r in stability.items():
        if r["common_window"] != "-":
            c,x,y = r["common_window"].split(":")
            require(ticks(y)-ticks(x)==1200, "Not a 12 cM window")
            for side in ("left","right"):
                require(11<=int(r[side+"_votes"])<=20, "Vote threshold")
                require(any(t==c and ticks(a)<=ticks(x) and ticks(b)>=ticks(y)
                            for t,a,b in (v.split(":") for v in r[side+"_baseline"].split(","))),
                        f"Window outside baseline {k}")
    omissions = index(load("omissions"),lambda r:group_id(r)+(r["markers"],int(r["omit"])))
    subs = index(load("substitutions"),lambda r:group_id(r)+(r["region"],r["substitution"]))
    require(len(omissions)==46*len(reviews), "Incomplete chromosome exclusions")
    leads = []
    for key,r in reviews.items():
        p = pairs[key]
        panel,a,b = key
        require(r["status"]=="scored" and set(r["peers"].split(",")).isdisjoint({a,b})
                and 20<=int(r["n_peers"])<=40, f"Reference set {key}")
        require(r["local"]=="1" or r["triangle"]=="1", f"No route {key}")
        if r["local"]=="1":
            require(p["site_a"]==p["site_b"] and float(p["km"])<10 and int(p["overlap"])>=100000
                    and float(p["z"])>=2.5 and float(p["z_tv"])>=2, f"Local rule {key}")
        if r["triangle"]=="1" and folder=="old":
            require(all((panel,*sorted((x,m))) in flags for x in (a,b) for m in r["via"].split(",")),
                    f"Missing neighbour {key}")
        s = stability.get(key+("main",))
        require(s is not None, f"Missing sensitivity check {key}")
        absent = p["archive"]=="-" and p["evidence"]=="-" and p["link"]=="0"
        row = {k:p[k] for k in ("panel","a","b","site_a","site_b","gap_years","gap_birth","archive",
                               "evidence","link","local","triangle","via","overlap","ratio","z","z_tv")}
        row["unlisted"] = int(absent) if folder=="old" else "NA"
        row.update({k:r[k] for k in ("chrom","start_cm","end_cm","common_cm","common_12")})
        row.update({k:s[k] for k in ("left_votes","right_votes","common_window")})
        row["previous_measure"] = previous.get(key,"-")
        if folder=="old":
            pa,pb = people[panel,a],people[panel,b]
            row["same_y"] = pa["y"] if pa["y"]==pb["y"] and "-" in pa["y"] else "-"
            row["same_mt"] = pa["mt"] if pa["mt"]==pb["mt"] and pa["mt"] not in ("..","n/a") else "-"
        for mode in ("all","tv"):
            full = omissions[key+(mode,0)]
            row[mode+"_best"] = full["best"]
            row[mode+"_within_two"] = full["within_two"]
            row[mode+"_llr"] = max(float(full["d"+str(j)]) for j in range(7))
            row[mode+"_same"] = sum(omissions[key+(mode,j)]["best"] == full["best"] for j in range(1,23))
        for region in ("genome","common"):
            row[region+"_both"] = sum(int(subs[key+(region,cl)]["both"]) for cl in
                                      ("AG","CT","AC","AT","CG","GT")) if region=="genome" or r["chrom"]!="NA" else "NA"
        leads.append(row)
    return sorted(leads,key=lambda r:(r["panel"],r["common_window"]=="-",-float(r["common_cm"]),r["a"],r["b"])),tracks


def check_replay():
    saved = {}
    for panel in ("dulan","xinjiang","xiongnu_mongolia","iron_age_kazakhstan"):
        folder = ROOT / ("28_silk_road" if panel in ("dulan","xinjiang") else "15_eurasian_steppe") / panel / "outputs"
        if panel == "dulan":
            for r in read(folder/"followup_orientation.tsv"):
                if r["direction"]=="forward":
                    saved[panel,r["a"],r["b"],r["fit"]] = r["priority_votes"],r["priority_window"]
        else:
            for path in folder.glob("*_leads.tsv"):
                if path.name=="distant_leads.tsv":
                    continue
                for r in read(path):
                    if r["status"]=="scored":
                        saved[panel,r["a"],r["b"],path.stem.removesuffix("_leads")] = (
                            r["priority_votes_fwd"],r["priority_window_fwd"])
    current = {group_id(r)+(r["fit"],):(r["left_votes"],r["left_window"])
               for r in read(OUT/"later/stability.tsv") if r["checked"]=="1"}
    require(len(current)==157 and current==saved,"Historical left-end results changed")


def triangles(tracks):
    starts = defaultdict(list)
    reference = {group_id(r):r for r in read(OUT/"old/stability.tsv")}
    for r in read(OUT/"starts.tsv"):
        key,arm = group_id(r),r["arm"]
        require(r["peak"]==reference[key][arm+"_votes"] and r["peak_window"]==reference[key][arm+"_window"],
                "Priority replay changed")
        starts[key+(arm,)].append((int(r["chrom"]),ticks(r["first_start"]),ticks(r["last_start"])+1))
    rows = []
    for panel,trio in (("lake_sevan",("I14601","I14617","I14619")),
                       ("mediterranean",("I3703","I6464","I6567"))):
        keys = [(panel,a,b) for a,b in combinations(trio,2)]
        baseline = intersection([track for k in keys for track in tracks[k]])
        shared = intersection([starts[k+(arm,)] for k in keys for arm in ("left","right")])
        for c,x,y in baseline:
            if y-x<1200:
                continue
            overlaps = intersection([shared,[(c,x,y-1199)]])
            rows.append(dict(panel=panel,trio=",".join(trio),chrom=c,start_cm=x/100,end_cm=y/100,
                             length_cm=(y-x)/100,first_stable_start=overlaps[0][1]/100 if overlaps else "NA",
                             stable_starts=sum(b-a for _,a,b in overlaps)))
    return rows


def output(path, rows, update):
    if update:
        with path.open("w",newline="") as f:
            w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    require(read(path) == [{k:str(v) for k,v in r.items()} for r in rows], f"Different summary {path}")


def manifest(toolkit):
    # The public archive and original study inputs have independently fixed hashes.
    source = read(ROOT/"03_adaptive_kinship/followup/outputs/inputs.tsv")
    require(read(OUT/"inputs.tsv")[:4] == source[:4], "Archive changed")
    code = [r for r in source if r["public_source_accession"].startswith("genetic-network-discovery@")]
    require(len(code)==65, "Unexpected toolkit inventory")
    if toolkit:
        for r in code:
            require(sha256((toolkit/r["input_id"]).read_bytes()).hexdigest()==r["sha256"],
                    "Different toolkit file "+r["input_id"])
    files = [HERE/n for n in ("DESIGN.md","prepare_rosters.py","review.py","directions.py","triangles.py")]
    files.extend(OUT/n for n in ("inputs.tsv","people.tsv","excluded.tsv","comparisons.tsv"))
    files.extend(ROOT/n for n in ("registry_dates.py","02_pacific/prepare.py","28_silk_road/cohort.py",
                 "28_silk_road/score.py","03_adaptive_kinship/followup/archive.py",
                 "03_adaptive_kinship/followup/distant.py","03_adaptive_kinship/followup/outputs/pairs.tsv",
                 "04_eastern_mediterranean/levant/bronze_age/outputs/families.tsv",
                 "14_south_caucasus/armenia/outputs/measurements/main.tsv",
                 "20_middle_east/outputs/main.tsv","02_pacific/network/outputs/pairs.tsv"))
    for name in ("dulan","xinjiang","iron_age_kazakhstan","xiongnu_mongolia"):
        d = ROOT / ("28_silk_road" if name in ("dulan","xinjiang") else "15_eurasian_steppe") / name / "outputs"
        files.extend(d/n for n in ("people.tsv","identity.tsv","relationships.tsv"))
        if name=="dulan":
            files.append(d/"followup_orientation.tsv")
        else:
            files.extend(f for f in d.glob("*_leads.tsv") if f.name!="distant_leads.tsv")
    return code + [dict(input_id=str(f.relative_to(ROOT)), public_source_accession="adna-cross-site-kinship",
                        size_bytes=f.stat().st_size, sha256=sha256(f.read_bytes()).hexdigest())
                   for f in sorted(files)]


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--summarize", action="store_true")
    ap.add_argument("--toolkit",type=Path)
    args = ap.parse_args()
    output(OUT/"sources.tsv",manifest(args.toolkit),args.summarize)
    roster = read(OUT/"people.tsv")
    require(len(roster)==836 and len({r["genetic_id"] for r in roster})==831 and len(read(OUT/"excluded.tsv"))==6,
            "Historical cohort changed")
    check_replay()
    old,old_tracks = summarize("old", prior_windows())
    later,later_tracks = summarize("later", {})
    for name,rows in (("old",old),("later",later)):
        output(OUT/name/"review_summary.tsv",rows,args.summarize)
    unlisted = [r for r in old if r["unlisted"]]
    require(len(unlisted)==68 and sum(r["common_12"]=="1" for r in unlisted)==42,
            "Unlisted four-way comparison count")
    stable = [r for r in unlisted if r["common_window"]!="-"]
    require(len(stable)==27 and all(r["common_12"]=="1" for r in stable), "Unlisted priority count")
    require(sorted(int(r["gap_birth"]) for r in stable) == [0]*25+[51,128],
            "Changed birth-range conflicts")
    require(sum(r["common_window"]!="-" for r in old)==61, "Changed shared-window count")
    output(OUT/"priority.tsv", stable, args.summarize)
    shared = intersection(old_tracks["jewish","SGZ001","SGZ002"] +
                          later_tracks["iron_age_kazakhstan","SGZ001","SGZ002"])
    intervals = [dict(chrom=c,start_cm=x/100,end_cm=y/100,length_cm=(y-x)/100)
                 for c,x,y in shared if y-x>=1200]
    output(OUT/"segizsay.tsv",intervals,args.summarize)
    require(len(intervals)==4 and sum(ticks(r["length_cm"]) for r in intervals)==9773,
            "Segizsay cross-panel intervals")
    overlaps = triangles(old_tracks)
    require([(r["chrom"],r["length_cm"],r["first_stable_start"]) for r in overlaps]
            == [(18,48.81,45.23),(10,13.56,"NA")], "Shared family windows")
    output(OUT/"triangles.tsv",overlaps,args.summarize)
    print("Verified five earlier panels, 157 original forward results and 136 scoped comparisons.")
    print("Previously unlisted, four-way, common stable window:",
          [sum(r["unlisted"]==1 and gate(r) for r in old) for gate in
           (lambda r:True,lambda r:r["common_12"]=="1",lambda r:r["common_window"]!="-")])


if __name__=="__main__":
    main()
