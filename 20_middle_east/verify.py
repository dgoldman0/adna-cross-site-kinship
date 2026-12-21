"""Verify Study 20 from the compact tables. Source materials and the toolkit are optional."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from cohort_east import (ROOT, OUT, PIN, prepare, read, write, digest, pair, pins, check, require, components,
                         CHAIN, COUNTRIES, HASHES, COMPARISONS)
from plan import FITS, comparison, references, controls
from report import decision
from summary import summarize
from network import TWINS, build, exportable, endpoints
from figure import FIGURE, draw
from hajji_firuz.refit import LIMITS, FOCUS, selection
from hajji_firuz.audit import LOCAL, compare, specimens
sys.path.append(str(ROOT/"03_adaptive_kinship"))
from verify_stability import decode, check_track
from stability_rules import frequencies, encode


def table(name, src=OUT):
    rows = read(src/(name+".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def match(folder, baseline=OUT):
    for f in folder.iterdir():
        require(f.read_bytes() == (baseline/f.name).read_bytes(), "Changed "+f.name)


def sources(builder, raw, iran):
    entries = table("inputs")
    require(len(entries) == 14 and entries[:4] == pins() and
            {r["input_id"]:r["sha256"] for r in entries[4:6]} == HASHES, "Source manifest")
    for file, row in zip(COMPARISONS, entries[6:10], strict=True):
        require(file == ROOT/row["input_id"] and digest(file) == row["sha256"], "Adjacent study")
    for r in table("dependencies"):
        tool = r["source"] == "genetic-network-discovery"
        if tool:
            require(r["revision"] == PIN, "Toolkit revision")
            if not builder:
                continue
        require(digest((builder if tool else ROOT)/r["path"]) == r["sha256"], r["path"])
    for folder, fits, extra in ((OUT,FITS,{"centers","identity","maps","histories","path"}), (LOCAL,LIMITS,set())):
        expected = extra | {f+s for f in fits for s in ("","_draws","_fit","_windows")}
        replay = table("replay",folder)
        require(len(replay) == len(expected) and {r["table"] for r in replay} == {s+".tsv" for s in expected},
                "Replay coverage")
        for r in replay:
            require(digest(folder/r["table"]) == r["sha256"], "Replay mismatch "+r["table"])
    if raw:
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"roster"
            prepare(*raw, out)
            require(table("inputs",out) == entries[:10], "Original source manifest")
            for file in out.glob("*.tsv"):
                if file.stem != "inputs":
                    require(file.read_bytes() == (OUT/file.name).read_bytes(),file.name)
    if iran:
        folder, arc = iran
        for entry in entries[10:]:
            check(folder/entry["input_id"], entry)
        with TemporaryDirectory() as tmp:
            specimens(arc, folder/"narasimhan.pdf", Path(tmp))
            match(Path(tmp), LOCAL)


def roster():
    people = {r["master_id"]:r for r in table("people")}
    require(len(people) == len(table("people")) == len({r["genetic_id"] for r in people.values()}) == 298,
            "Profile identity")
    require(len({(r["locality"], r["skeletal_code"].casefold()) for r in people.values()}) == 298, "Skeleton")
    libs = [x.strip() for r in people.values() for x in r["libraries"].split(",") if x.strip() not in ("","..")]
    require(len(set(libs)) == len(libs), "Duplicate library")
    require(Counter(r["group"] for r in people.values()) == dict(core=137,lower=15,early_Levant=68,
            later_Levant=26,Sevan=52), "Cohort counts")
    local = [p for p in people.values() if p["group"] in ("core","lower")]
    inventory = table("countries")
    require(tuple(r["country"] for r in inventory) == COUNTRIES and
            sum(int(r["ancient_assays"]) for r in inventory) == 204, "Inventory")
    for row in inventory:
        for group in ("core","lower"):
            members = [r for r in local if r["group"] == group and r["country"] == row["country"]]
            require(len(members) == int(row[group]), "Regional selection")
    require(len({r["locality"] for r in local if r["group"] == "core"}) == 25 and
            all((int(r["markers"]) >= 50000) == (r["group"]=="core") and int(r["markers"]) >= 10000 and
                int(r["early"]) <= float(r["mean_ce"]) <= int(r["late"]) for r in local), "Coverage and dates")
    require(Counter(r["reason"] for r in table("excluded")) == dict(assessment=26,alternate=17,damage=5,coverage=4),
            "Exclusions")
    rels = table("relationships")
    copied = {k:dict(r) for k,r in people.items()}
    components(copied,rels)
    require(all((r["family"],int(r["representative"])) == (copied[k]["family"],copied[k]["representative"])
                for k,r in people.items()), "Family assignment")
    require(len(rels) == 46 and sum(r["first"]=="1" and r["group"]=="core" for r in rels)==7, "Controls")
    require({r["master_id"] for r in table("soqotra")} == {p["master_id"] for p in local if p["country"]=="Yemen"}
            and len(table("published_ibd")) == 28, "Burial records")
    require([int(r["chrom"]) for r in table("centers")] == list(range(1,23)), "Chromosome census")
    identities = table("identity")
    require([pair(r) for r in identities] == list(combinations(people,2)), "Pairwise identity census")
    held = {pair(r) for r in identities if r["status"]=="hold"}
    require(held == {pair(r) for r in identities if int(r["autosomes"]) < 22 or float(r["maximum"]) <= .65}
            == {TWINS, ("BOE001","BOE002"), ("I1951","I3883"), ("I20711","I3883"), ("I20711","NEO817")},
            "Identity review")
    return people, held


def screen(name, people, held):
    src = OUT if name in FITS else LOCAL
    selected, targets = (comparison if name in FITS else selection)(people, name)
    check_screen(name, selected, targets, held, src, omit18=name=="neighbors")


def check_screen(name, selected, targets, held, src, *, omit18):
    fit = table(name+"_fit",src)
    require(len(fit) == 6 and all(int(r["people"]) == len(set(selected)-{"BOE002"}) and r["stable"]=="1"
            for r in fit) and {(int(r["held"]),r["markers"]) for r in fit} ==
            {(c,m) for c in range(3) for m in ("all","tv")}, "Regional fit "+name)
    rows = table(name,src)
    require([pair(r) for r in rows] == sorted(targets), "Comparison census "+name)
    draws = defaultdict(dict)
    for repeat in table(name+"_draws",src):
        label = (repeat["id1"], repeat["id2"], repeat["arm"])
        index = int(repeat["draw"])
        spans = decode(repeat["intervals"])
        require(repeat["study"] == name and index not in draws[label] and bool(spans) == bool(int(repeat["joint"]))
                and (not omit18 or all(c != 18 for c,_,_ in spans)), "Repeated interval")
        draws[label][index] = (spans, repeat["all_n"], repeat["tv_n"])
    windows = {pair(r):r for r in table(name+"_windows",src)}
    for r in rows:
        a,b = (selected[k] for k in pair(r))
        excluded = "BOE002" in pair(r)
        expected = ("identity_hold" if excluded or pair(r) in held else
                    "low_overlap" if int(r["overlap"]) < 3000 or int(r["tv"]) < 600 else
                    "damage" if any(p.get("damage")=="1" for p in (a,b)) else "scored")
        require(r["status"] == expected and (r["overlap"] == r["tv"] == "NA") == excluded, "Disposition "+name)
        if expected != "scored":
            require(r["trigger"] == r["original"] == r["joint"] == "NA", "Withheld pair")
            continue
        trigger = float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95
        require(trigger == bool(int(r["trigger"])) and r["original"] in ("segment", "genome", "asymmetric"),
                "Threshold or identity check")
        anchor = decode(r["baseline"])
        require(bool(anchor) == bool(int(r["joint"])) and
                (not omit18 or all(c != 18 for c,_,_ in anchor)), "Marker mask")
        if not anchor:
            require(r["priority_votes"] == r["density_votes"] == "NA", "Unexpected votes")
            continue
        require(r["original"] == "segment", "Joint segment disposition")
        for arm in ("priority","density"):
            data = draws.pop((a["genetic_id"], b["genetic_id"], arm))
            require(set(data) == set(range(1,21)), "Incomplete repeats")
            sizes = {k:v[1:] for k,v in data.items()}
            if arm == "priority":
                reference = sizes
            else:
                require(sizes == reference, "Density check")
            series = [v[0] for v in data.values()]
            _, tracks = frequencies(anchor, series)
            _, count, region = check_track(anchor, series, tracks)
            require(count == int(r[arm+"_votes"]) and encode(region) == r[arm+"_window"], "Window votes")
        if decision(r)["recurrent"]:
            w = windows.pop(pair(r))
            require(w["window"] == r["priority_window"] and int(w["start_bp"]) < int(w["end_bp"]), "Map")
    require(not draws and not windows, "Orphan evidence")


def results(people):
    summary = {(r["fit"],r["group"]):r for r in table("summary")}
    for name, group, counts in (
        ("main","all",(9316,9294,25,16)), ("main","recorded",(44,44,25,16)),
        ("main","first_degree",(7,7,7,4)), ("main","different_cavities",(193,193,11,7)),
        ("main","between_sites",(8598,8577,0,0)), ("main","primary",(413,410,0,0)),
        ("main","primary_clear_direct",(132,132,0,0)), ("main","between_countries_overlap",(62,60,0,0)),
        ("continental","all",(5356,5340,5,4)), ("island","all",(406,405,12,6)),
        ("lower","all",(2160,1503,4,0)), ("lower","primary",(190,93,0,0)),
        ("neighbors","neighbor_contacts",(1446,1446,0,0)), ("neighbors","external_control",(16,16,15,13)),
        ("neighbors","all",(1506,1506,41,29))):
        require(tuple(int(summary[name,group][k]) for k in ("pairs","scored","lead","stable_lead")) == counts,
                name+" "+group)
    sites = [r for r in table("sites") if int(r["primary_scored"])]
    require(len(sites)==33 and sum(int(r["primary_scored"]) for r in sites)==410, "Contemporary sites")
    for fit, expected in (("lower",{"I2323","I4349","I4351"}),
                          ("iran_iraq",{"I2323","I4349","I4351"}), ("early",{"I4351"})):
        rows = table(fit, OUT if fit=="lower" else LOCAL)
        leads = [r for r in rows if decision(r)["lead"] and (fit=="lower" or FOCUS in pair(r))]
        pairs = {tuple(sorted((FOCUS,k))) for k in expected}
        if fit=="lower":
            pairs.add(("I20721","I21117"))
        require({pair(r) for r in leads} == pairs and
                not any(decision(r)["recurrent"] for r in leads), "Supplementary evidence "+fit)
    for name in ("main", *LIMITS):
        checks = [r for r in table("comparison",LOCAL) if r["fit"]==name and r["role"]=="published"]
        require(len(checks)==3 and all(r["stable_lead"]=="1" for r in checks), "Hajji Firuz controls")
    require(not any(r["lead"]=="1" for r in table("comparison",LOCAL) if r["role"]=="comparator"),
            "Contemporaries")
    family = {k for k,r in people.items() if r["family"]==people[CHAIN[0]]["family"]}
    require(len(family)==18 and family.isdisjoint(references(people)["with_Levant"]), "Family in reference")
    require([(r["refs"], r["all_sites"], r["tv_sites"]) for r in table("maps")] ==
            [("14","1","0"),("36","28441","12037")], "Reference maps")
    assessments = table("path")
    omissions = table("omissions")
    require(len(assessments) == 16 and len(omissions) == 184, "Path results")
    for row in assessments:
        if row["background"] == "island_gulf":
            require(row["status"] == "insufficient_data", "Local map")
            continue
        sub = [r for r in omissions if all(r[k] == row[k] for k in ("start","n","markers"))]
        expected = "full" if row["start"]=="0" else "grand" if row["n"]=="4" else "half"
        require([int(r["omitted"]) for r in sub] == list(range(23)) and row["status"] == "review_only" and
                row["top"] == sub[0]["best"] == expected and row["retained"] == sub[0]["retained"],
                "Family control")
        if expected != "half":
            require(all(r["best"]==expected for r in sub), "Chromosome omissions")
        else:
            require(all({"grand","half"} <= set(r["retained"].split(",")) for r in sub), "Trio ambiguity")


def panel(people):
    data, evidence = [[json.loads(x) for x in (OUT/(name+".jsonl")).read_text().splitlines()]
                      for name in ("panel","evidence")]
    header = data[0]
    require(header["inputs"] == digest(OUT/"inputs.tsv") and header["toolkit"] == PIN and
            header["measurements"] == digest(OUT/"main.tsv"), "Panel manifest")
    ids = {p["genetic_id"]:k for k,p in people.items() if p["group"]=="core"}
    profiles = {r["id"]:r for r in data if r["kind"]=="person"}
    require(len(data)==154 and ids.keys()==profiles.keys() and all(r["root"] and not r["reserved"] and
            r["master_id"]==ids[x] and r["date"]==people[ids[x]]["date"] for x,r in profiles.items()),
            "Panel profiles")
    for x,r in profiles.items():
        p=people[ids[x]]
        clear=p["assessment"]=="Pass" and p["warnings"] in ("","..") and ids[x] not in (*TWINS,"BOE001")
        require(r["archive_assessment"]==p["assessment"] and (r["review"]=="none")==clear,
                "Archive assessment and outstanding flags")
    links = {tuple(ids[x] for x in pair(r)):r["span"] for r in data if r["kind"]=="link"}
    require(len(links) == 16, "Panel links")
    for k,recorded,w in exportable(OUT):
        chrom,a,b = w["window"].split(":")
        require(recorded and links.pop(k) == [int(chrom),int(w["start_bp"]),int(w["end_bp"]),a,b] and
                float(a)>=0 and abs(float(b)-float(a)-12)<1e-6, "Exported coordinates")
    require(not links, "Unmatched links")
    release = digest(OUT/"panel.jsonl")
    arms = {tuple(ids[x] for x in pair(r)):r for r in evidence if r["kind"]=="arm"}
    known,_ = controls()
    require(len(evidence)==182 and all(r["release"]==release for r in evidence) and
            set(arms)==known|{TWINS} and arms[TWINS]["evidence"]=="hold", "Evidence identity")
    births = {r["person"]:r for r in evidence if r["kind"]=="birth"}
    require(births.keys()==ids.keys() and all((r["early"],r["late"],r["sex"]) ==
            (int(people[ids[x]]["early"])-100,int(people[ids[x]]["late"]),people[ids[x]]["sex"])
            for x,r in births.items()), "Chronological evidence")
    for r in table("relationships"):
        if r["parent"] != "-":
            require(ids[arms[pair(r)]["parent"]]==r["parent"], "Published parent")
    require([(r["view"],r["pairs"],r["linked_people"],r["multi_person_groups"],r["largest_group"],r["suggestions"])
             for r in table("network")] == [("measured","16","21","6","7","19"),
            ("recorded","44","31","7","18","69"),("exploratory","16","21","6","7","19")], "Network counts")
    reach = table("reach")
    require({r["master_id"] for r in reach} == set(ids.values()) and len(reach)==137 and
            sum(int(r["reached"])>0 for r in reach)==9, "Search starts")
    qs = table("endpoints")
    for view, n, distinct, passed in (("measured",19,19,5), ("recorded",69,46,0), ("exploratory",19,19,5)):
        group = [r for r in qs if r["view"]==view]
        require(len(group)==n and len({tuple(sorted((r["a"],r["c"]))) for r in group})==distinct and
                sum(int(r["lead"]) for r in group)==passed and all(r["stable_lead"]=="0" for r in group),
                "Endpoint comparisons "+view)


def verify(builder,raw,iran):
    require(__debug__, "Use normal mode for the interval audit")
    sources(builder,raw,iran)
    people,held = roster()
    for name in (*FITS,*LIMITS):
        screen(name,people,held)
    results(people)
    panel(people)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        summarize(OUT,folder)
        if builder:
            build(OUT,folder,builder)
        else:
            write(folder,"endpoints",endpoints(table("suggestions"), people, {pair(r) for r in table("relationships")},
                  {pair(r):r for r in table("main")},{pair(r) for r in table("published_ibd")}))
        match(folder)
    with TemporaryDirectory() as tmp:
        compare(Path(tmp))
        match(Path(tmp),LOCAL)
    ElementTree.parse(FIGURE)
    require(FIGURE.read_text(encoding="utf-8")==draw(), "Network figure")
    print("Verified 44,253 identity checks, 33 replay hashes, seven screens, all repeat votes, "
          "the Zaflah and Hajji Firuz comparisons, network and diagram.")
    if builder:
        print("Rebuilt the panel, evidence, searches and endpoint comparisons with the pinned toolkit.")
    if raw:
        print("Reproduced sample selection and Soqotra records.")
    if iran:
        print("Checked the Iranian sources and reconstructed both Hajji Firuz specimen records.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path)
    cli.add_argument("--raw", type=Path, nargs=4, metavar=("ANNO","IND","XLSX","PDF"))
    cli.add_argument("--iran", type=Path, nargs=2, metavar=("FOLDER","ARC_ZIP"))
    verify(**vars(cli.parse_args()))
