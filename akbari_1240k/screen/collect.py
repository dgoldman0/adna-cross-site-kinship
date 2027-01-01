"""Assemble compact, study-local results from the three complete runs."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = {"joint": "first", "common": "common", "native": "native"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(file):
    return sha256(file.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pair(r):
    return tuple(sorted((r["a"], r["b"])))


def groups(edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    todo = set(adj)
    results = []
    while todo:
        members = {todo.pop()}
        stack = list(members)
        while stack:
            for node in adj[stack.pop()] & todo:
                stack.append(node)
                members.add(node)
                todo.remove(node)
        results.append((sorted(members), sum(len(adj[g]) for g in members)//2))
    return sorted(results, key=lambda item: (-len(item[0]), item[0]))


def component_records(mode, edges, meta):
    summary, by_id = [], {}
    for members, n in groups(edges):
        lab = members[0]
        by_id.update({g: lab for g in members})
        dates = [float(meta[g]["mean_bp"]) for g in members if meta[g]["mean_bp"]]
        locations = sorted({meta[g]["region"] for g in members if meta[g]["panel"] == "akbari4"})
        historical = {meta[g]["prior_component"] for g in members if int(meta[g]["prior_size"]) > 1}
        summary.append(dict(fit=mode, component=lab, people=len(members), pairs=n,
                            capture_regions=",".join(locations), min_mean_bp=min(dates), max_mean_bp=max(dates),
                            historical_families=len(historical), members=",".join(members)))
    return summary, by_id


def annotations(key, meta):
    x, y = (meta[name] for name in key)
    gap = abs(float(x["mean_bp"]) - float(y["mean_bp"])) if x["mean_bp"] and y["mean_bp"] else "NA"
    mt = (set(x["mt"].split(",")) & set(y["mt"].split(","))) - {"", "NA", "..", "?"}
    return dict(a=key[0], b=key[1], mean_gap_years=gap, shared_mt=",".join(sorted(mt)) or "NA",
                damage_flag=int("1" in {x["tv_only_guard"], y["tv_only_guard"]}))


def summarize(out, rosters, leads):
    meta = {k: v for r in rosters.values() for k, v in r.items()}
    held = {g for g, r in rosters["common"].items() if r["review_counterpart"] == "1"}
    check(len(held) == 55 and not held.intersection(rosters["joint"]), "Overlaps entered joint fit")
    tables = {m: {pair(r): r for r in data if r["pool"] == "internal"} for m, data in leads.items()}
    agreement = []
    for field in ("primary", "conservative", "tv_pass"):
        sets = {m: {k for k, r in d.items() if r[field] == "1"} for m, d in tables.items()}
        counts = Counter(("overlap_involved" if held.intersection(k) else "common_people",
                          *(int(k in v) for v in sets.values())) for k in set.union(*sets.values()))
        for (pool, a, b, c), n in sorted(counts.items()):
            agreement.append(dict(rule=field, pool=pool, joint=a if pool == "common_people" else "NA",
                                  common=b, native=c, pairs=n))
    write(out / "agreement.tsv", agreement)
    review = sorted({k for d in tables.values() for k, r in d.items() if r["review"] == "1"})
    write(out / "identity_review.tsv", [
        dict(**annotations(k, meta), sex_a=meta[k[0]]["sex"], sex_b=meta[k[1]]["sex"],
             mt_a=meta[k[0]]["mt"], mt_b=meta[k[1]]["mt"],
             **{m+"_"+v: tables[m][k][v] for m in RUNS for v in ("r_all", "r_tv", "review")})
        for k in review])
    strong = {m: {k for k, r in d.items() if r["conservative"] == "1" and r["review"] == "0"}
              for m, d in tables.items()}
    strong["shared"] = set.intersection(*strong.values())
    historical = {pair(r): r for r in leads["joint"] if r["pool"] == "historical" and
                  r["conservative"] == "1" and r["review"] == "0"}
    strong["historical"] = set(historical)
    components, membership = [], {}
    for label, edges in strong.items():
        data, membership[label] = component_records(label, edges, meta)
        components.extend(data)
    write(out / "components.tsv", components)
    shared = []
    for k in sorted(strong["shared"]):
        x, y = (meta[g] for g in k)
        shared.append(dict(component=membership["shared"][k[0]], **annotations(k, meta),
                           region_a=x["region"], region_b=y["region"], unrelated_a=x["unrelated"],
                           unrelated_b=y["unrelated"], **{m+"_"+v: tables[m][k][v]
                           for m in RUNS for v in ("r_all", "r_tv")}))
    write(out / "shared.tsv", sorted(shared, key=lambda r: (r["component"], r["a"], r["b"])))
    hist = []
    for k, r in historical.items():
        new, prior = sorted(k, key=lambda g: meta[g]["panel"] != "akbari4")
        other = meta[prior]
        hist.append(dict(capture=new, historical=prior, panel=other["panel"], capture_region=meta[new]["region"],
                         reference_country=other["region"] or "NA", capture_mean_bp=meta[new]["mean_bp"],
                         reference_mean_bp=other["mean_bp"] or "NA", prior_component=other["prior_component"],
                         prior_size=other["prior_size"], reference_under_review=other["review_counterpart"],
                         **{s: v for s, v in annotations(k, meta).items() if s not in ("a", "b")},
                         r_all=r["r_all"], r_tv=r["r_tv"]))
    write(out / "historical.tsv", hist)
    # Retain weaker nominations into the same pre-existing family for context.
    families = defaultdict(list)
    for r in leads["joint"]:
        if r["pool"] != "historical" or r["primary"] != "1" or r["review"] != "0":
            continue
        new, prior = sorted(pair(r), key=lambda g: meta[g]["panel"] != "akbari4")
        if int(meta[prior]["prior_size"]) > 1:
            families[new, meta[prior]["prior_component"]].append((prior, r["conservative"]))
    records = []
    for (new, component), relatives in sorted(families.items()):
        strong = [g for g, flag in relatives if flag == "1"]
        if not strong:
            continue
        persons = [r for r in rosters["joint"].values() if r["prior_component"] == component]
        records.append(dict(capture=new, prior_component=component, prior_size=persons[0]["prior_size"],
                            present=len(persons), primary=len(relatives), conservative=len(strong),
                            other_primary_ids=",".join(g for g, flag in relatives if flag == "0") or "NA",
                            conservative_ids=",".join(strong)))
    write(out / "family_context.tsv", records)


def collect(root, out, discovery):
    out.mkdir(parents=True, exist_ok=True)
    tables = defaultdict(list)
    rosters, leads, inputs = {}, {}, {}
    for label, run in RUNS.items():
        base = root / run
        src = base / "outputs"
        for pin in read(src / "inputs.tsv"):
            check(inputs.setdefault(pin["name"], pin) == pin, "Conflicting provenance")
        for key in ("pools", "controls", "fit", "calibration", "focus_internal", "counter_checks",
                    "screen_panel", "fit_files"):
            tables[key].extend(dict(screen=label, **r) for r in read(src / (key + ".tsv")))
        roster = base / "panel/panel.tsv"
        expected = {r["name"]: r["sha256"] for r in read(src / "screen_panel.tsv")}
        check(sha(roster) == expected["panel.tsv"], "Roster changed")
        rosters[label] = {r["genetic_id"]: r for r in read(roster)}
        leads[label] = read(src / "leads.tsv")
        for row in leads[label]:
            members = [rosters[label][g] for g in pair(row)]
            row["overlap_involved"] = int(any(r["review_counterpart"] == "1" and r["panel"] == "akbari4"
                                               for r in members))
            row["reference_under_review"] = int(any(r["review_counterpart"] == "1" and r["panel"] != "akbari4"
                                                    for r in members))
        write(out / (label + "_leads.tsv"), leads[label])
    for k, values in tables.items():
        write(out / (k + ".tsv"), values)
    for filename in ("ingest.py", "identity.py", "roster.py"):
        file = HERE.parent / filename
        inputs[filename] = dict(name=filename, source="Akbari intake 6073ec1",
                                bytes=file.stat().st_size, sha256=sha(file))
    for filename in ("tools/stage2_validate.py", "tools/markers.py", "tools/cohort_inputs.py", "tools/pack_panel.py",
                     "adaptive_kinship/pedigree_model.py", "genetic_kinship/model.py"):
        file = discovery / filename
        inputs[filename] = dict(name=filename, source="genetic-network-discovery c8ce6a2",
                                bytes=file.stat().st_size, sha256=sha(file))
    write(out / "inputs.tsv", list(inputs.values()))
    common, native = rosters["common"], rosters["native"]
    check(list(common) == list(native) and
          all(r["basis"] == native[g]["basis"] for g, r in common.items()), "Internal basis changed")
    summarize(out, rosters, leads)
    return rosters


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--discovery", type=Path, required=True)
    args = ap.parse_args()
    rosters = collect(args.root, args.out, args.discovery)
    from validation import collect_validation
    collect_validation(args.root, args.out, rosters)
