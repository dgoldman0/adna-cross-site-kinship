"""Run one registered study group at a time on the verified public archive."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FOLLOW = ROOT / "03_adaptive_kinship/followup"
sys.path[:0] = [str(FOLLOW), str(ROOT / "28_silk_road"), str(ROOT / "02_pacific")]
from archive import full_map, require, single_calls
from distant import nominate, regional_screen, review, segments
from directions import measure_all
from prepare import stream_aadr
from prepare_rosters import OLD, OUT
from score import check_identity, decode_calls, pack_npz
from adaptive_kinship import regional, segment, stability
from adaptive_kinship.panels import digest, load_panel, read, write
from genetic_kinship import model


def pair(row):
    return tuple(sorted((row["a"], row["b"])))


def group_files(name):
    return ROOT / ("28_silk_road" if name in ("dulan", "xinjiang") else "15_eurasian_steppe") / name / "outputs"


def later():
    for name in ("dulan", "xinjiang", "xiongnu_mongolia", "iron_age_kazakhstan"):
        original = group_files(name)
        people = read(original / "people.tsv")
        if name == "dulan":
            fits = {"main": [r for r in people if r["group"] in ("focal", "tibet_qinghai")],
                    "nepal": [r for r in people if r["group"] in ("focal", "nepal_himalaya")]}
        elif name == "xinjiang":
            fits = {"main": people, "ia_hist": [r for r in people if r["era"] != "bronze_age"],
                    "bronze_age": [r for r in people if r["era"] == "bronze_age"]}
        else:
            main = [r for r in people if r["group"] == "focal"]
            fits = {"main": main}
            if name == "xiongnu_mongolia":
                fits["wider"] = [r for r in people if r["group"] in ("focal", "wider_mongolia")]
                fits["external"] = [r for r in people if r["group"] in ("focal", "external_altai")]
            else:
                fits["core_800_300"] = [r for r in main if r["in_core_window"] == "1"]
                fits["external"] = people
        holds = {pair(r) for r in read(original / "identity.tsv") if r["status"] == "hold"}
        for fit, rows in fits.items():
            if name == "dulan":
                saved = [r for r in read(original/"followup_orientation.tsv")
                         if r["fit"] == fit and r["direction"] == "forward"]
            else:
                saved = read(original/(fit + "_leads.tsv"))
            yield name, fit, rows, holds, {pair(r): r for r in saved if r.get("status","scored") == "scored"}


def inputs(source, jobs):
    files = read(OUT/"inputs.tsv")[:4]
    for r in files:
        path = source / r["input_id"]
        require(path.stat().st_size == int(r["size_bytes"]) and digest(path) == r["sha256"], path.name)
    _, ind, snp, geno = [source / r["input_id"] for r in files]
    ids = [line.split()[0] for line in ind.read_text().splitlines()]
    samples = {}
    for name, fit, rows, _, _ in jobs:
        for r in rows:
            i = int(r["source_row"])
            require(ids[i] == r["genetic_id"], f"{name} {fit} index mismatch")
            samples[i] = dict(source_row=i, genetic_id=ids[i])
    with snp.open() as stream:
        n = sum(1 for _ in stream)
    raw = stream_aadr(geno, len(ids), n, list(samples.values()))
    return raw, snp, full_map(snp), files[2]["sha256"]


def gap(x, y):
    def bounds(r):
        return r.get("first_birth", int(r["early"])-100), r.get("last_birth", r["late"])
    a,b = bounds(x)
    c,d = bounds(y)
    return "NA" if "NA" in (a,b,c,d) else max(0, int(a)-int(d), int(c)-int(b))


def old():
    rows = read(OUT/"people.tsv")
    known = read(OUT/"comparisons.tsv")
    for name in OLD:
        holds = {pair(r) for r in known if r["panel"] == name and r["evidence"] == "hold"}
        yield name, "main", [r for r in rows if r["panel"] == name], holds, {}


def get_nominations(name, panel, fit, data):
    rows = nominate(panel, fit, data)
    if name == "dulan":
        focal = {r["master_id"] for r in panel.rows if r["group"] == "focal"}
        # Keep every background trigger for peer exclusion, but no background nominations.
        for r in rows.values():
            if not set(pair(r)) <= focal:
                r["selected"] = 0
    return rows


def analyze(job, sources, engines, tables, tmp, workers):
    name, tag, rows, holds, prior = job
    label = name if tag == "main" else name+"_"+tag
    print(label, len(rows), "assays", flush=True)
    raw, snp, smap, snp_hash = sources
    peers, lib, engine, priority = engines
    roster = {r["master_id"]: r for r in rows}
    known = {pair(r): r for r in read(OUT/"comparisons.tsv") if r["panel"] == name}
    if name not in OLD:
        known = {pair(r): dict(archive=r["archive_relation"], evidence="-", link="-")
                 for r in read(group_files(name)/"relationships.tsv") if set(pair(r)) <= roster.keys()}
    if name in OLD:
        dos, _ = decode_calls(raw, roster, smap)
        computed = check_identity(name, roster, dos, smap, tmp)
        del dos
        holds = holds | computed
        for r in read(tmp/"identity_centers.tsv"):
            tables["centers"].append(dict(panel=name, **r))
        for r in read(tmp/"identity.tsv"):
            if pair(r) in holds:
                tables["holds"].append(dict(panel=name, **r, prior=int(known.get(pair(r),{}).get("evidence")=="hold")))
    write(tmp/"roster.tsv", rows)
    npz = pack_npz(tmp/"packed.npz", rows, raw, snp_hash)
    panel = load_panel(tmp/"roster.tsv", npz, snp)
    fit, data = regional_screen(panel, holds, peers)
    keys = {tuple(sorted((rows[i]["master_id"],rows[j]["master_id"]))): k
            for k,(i,j) in enumerate(zip(data["i"], data["j"], strict=True))}
    require(not (keys.keys() & holds), "Identity hold leaked into comparison")
    selected = {key: k for key,k in keys.items() if data["trigger"][k]} if name in OLD else {
        key:keys[key] for key in prior}
    if tag == "main":
        candidates = get_nominations(name, panel, fit, data)
        focal = {r["master_id"] for r in rows if name != "dulan" or r["group"]=="focal"}
        frame = {key:k for key,k in keys.items() if set(key) <= focal}
        selected.update({key:k for key,k in frame.items() if candidates[k]["selected"]})
        print(label,len(frame),"scorable",sum(candidates[k]["trigger"] for k in frame.values()),
              "flags", sum(candidates[k]["selected"] for k in frame.values()),"reviews", flush=True)
        if name == "xinjiang":
            baseline = {pair(r) for r in read(FOLLOW/"outputs/pairs.tsv")
                        if r["panel"] == name and r["selected"] == "1"}
            require(baseline == {key for key,k in frame.items() if candidates[k]["selected"]},
                    "Changed Xinjiang benchmark nominations")
        sc = single_calls(rows, raw, smap)
        review(name, panel, fit, data, candidates, smap, sc, lib, engine, tables)
        del sc
        for key,k in frame.items():
            r = candidates[k]
            if r["trigger"]:
                result = segments(dict(panel=name, a=r["a"], b=r["b"]),panel,fit,data,k,lib,tables)
                r["common_12"] = result["common_12"]
                tables["ordinary"].append(dict(panel=name,a=r["a"],b=r["b"],**result))
        for key in sorted(set(frame)|set(known)):
            if not set(key) <= focal:
                continue
            r = candidates[frame[key]] if key in frame else {}
            ref = known.get(key, {})
            if not ref and not r.get("selected") and not r.get("trigger"):
                continue
            tables["pairs"].append(dict(panel=name,a=key[0],b=key[1],scored=int(bool(r)),
                evidence=ref.get("evidence","-"), archive=ref.get("archive","-"), link=ref.get("link",0),
                gap_birth=gap(*(roster[x] for x in key)),
                **{f:r.get(f,"NA") for f in ("site_a","site_b","km","gap_years","overlap","tv","ratio",
                    "ratio_tv","z","z_tv","trigger","local","triangle","via","selected","common_12")}))
        tables["counts"].append(dict(panel=name, people=len(focal), total=len(focal)*(len(focal)-1)//2,
            scorable=len(frame), **{field:sum(candidates[k].get(field,0) for k in frame.values())
            for field in ("trigger","nearby","local","triangle","selected")},
            supported_flags=sum(candidates[k]["trigger"]*candidates[k].get("common_12",0) for k in frame.values()),
            supported_reviews=sum(candidates[k]["selected"]*candidates[k].get("common_12",0) for k in frame.values())))
    print(label,len(selected),"priority comparisons",flush=True)
    measured = measure_all(list(selected.values()),panel,fit,data,lib,priority,workers)
    for key,k in selected.items():
        r = measured[k]
        if key in prior:
            prev = prior[key]
            suffix = "" if name == "dulan" else "_fwd"
            for field in ("votes","window"):
                v = prev["priority_"+field+suffix]
                require(str(r["left_"+field]) == v, f"{label} {key} {field}: {r} vs {v}")
        tables["stability"].append(dict(panel=name,fit=tag,a=key[0],b=key[1],
            trigger=int(data["trigger"][k]), checked=int(key in prior), **r))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, choices=range(1,17), default=4)
    parser.add_argument("--group", choices=("old","later"), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    jobs = list(old() if args.group=="old" else later())
    t = monotonic()
    sources = inputs(args.archive, jobs)
    tables = defaultdict(list)
    with TemporaryDirectory(dir=args.out) as folder:
        tmp = Path(folder)
        engines = regional.compiler(tmp), segment.compile_hmm(tmp), model.engine(tmp), stability.compile_priority(tmp)
        for job in jobs:
            analyze(job, sources, engines, tables, tmp, args.workers)
            for table,records in tables.items():
                if records:
                    write(args.out/(table+".tsv"),records)
            print("Elapsed seconds",round(monotonic()-t,1), flush=True)
    print("Completed",args.group,flush=True)


if __name__ == "__main__":
    main()
