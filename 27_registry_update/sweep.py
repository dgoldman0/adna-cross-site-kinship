"""Run the graph searches and reconcile available comparisons by assay and master ID."""

import argparse
from collections import Counter
from pathlib import Path
from shutil import copyfile
import subprocess

from snapshot import BASE, IRON, ROOT, network
import explorer
import graphs
import pacific
import synthesis
from shared import check, pair, save, sha, table

SOURCE = "087a497c77edcf0b4a0d2f32140f31f086d3c5e9"
LEVANT = "23_levant_sevan/outputs"
NORATUS = "24_beniamin_noratus/merged/outputs"
SCREENS = (
    (LEVANT, "levant_sevan", "local", "a", "b", "trigger", 3536),
    (NORATUS, "beniamin_noratus", "review", "case", "other", "lead", 4928),
    (IRON, "iron_age", "review", "a", "b", "lead", 4127),
)


def history(out):
    names = [f"{folder}/{file}.tsv" for folder, _, src, *_ in SCREENS for file in ("people", src)]
    names += [f"{LEVANT}/plan.tsv", f"{LEVANT}/summary.tsv", f"{IRON}/lineages.jsonl"]
    names += [f"22_network_sweep/outputs/{name}.tsv" for name in
              ("historical", "matches", "cross_panel", "joint", "calendar", "trios",
               "modern", "calibration", "pacific", "routes", "panel_counts")]
    inputs = []
    for name in names:
        path = ROOT / name
        if (ROOT / ".git").exists():
            source = subprocess.check_output(["git", "-C", ROOT, "show", SOURCE + ":" + name])
            check(path.read_bytes() == source, name)
        inputs.append(dict(input=name, revision=SOURCE, source=name,
                           bytes=path.stat().st_size, sha256=sha(path)))
    save(out, "study_inputs", inputs)


def inventory(net):
    scores = synthesis.previous(ROOT, net)
    selected = {pair(r["a"], r["b"]) for r in table(ROOT / LEVANT / "plan.tsv")
                if r["local"] == "1" and r["group"] != "control"}
    summary = next(r for r in table(ROOT / LEVANT / "summary.tsv")
                   if r["fit"] == "local" and r["group"] == "all_cross")
    check(len(selected) == int(summary["scored"]) == 3536 and summary["lead"] == "0",
          "Study 23 cross-panel selection")
    for folder, name, stem, left, right, flag, count in SCREENS:
        rows = table(ROOT / folder / "people.tsv")
        lookup = {r["master_id"]: r["genetic_id"] for r in rows}
        check(len(lookup) == len(rows) == len(set(lookup.values())), name)
        seen = set()
        for r in table(ROOT / folder / (stem + ".tsv")):
            k = pair(r[left], r[right])
            if r["status"] != "scored" or (folder == LEVANT and k not in selected):
                continue
            check(k not in seen and k[0] != k[1], name)
            seen.add(k)
            for w in k:
                check(net.p.people[lookup[w]]["master_id"] == w, (name, w))
            scores[pair(*(lookup[w] for w in k))].append((name, r[flag]))
        check(len(seen) == count and (folder != LEVANT or seen == selected), name)
    return scores


def roster(net, out):
    previous = {r["person"] for r in table(BASE / "outputs/historical.tsv")}
    sites = {r["person"]: r["locality"] for r in table(net.root / "release/context/pacific/people.tsv")}
    save(out, "roster", (
        dict(person=w, master_id=r["master_id"], panels=",".join(sorted(r["networks"])),
             added=int(w not in previous), root=int(w in net.p.roots), date=r["date"],
             mean_ce=r["mean_ce"], site=r.get("site") or sites[w])
        for w, r in sorted(net.p.people.items())
    ))
    return previous


def differences(out, previous):
    hits = table(out / "matches.tsv")
    cross = table(out / "cross_panel.tsv")
    close = [r for r in cross if r["timing"] in {"overlap", "1_to_180"}]
    pending = [r for r in close if r["archived_scores"] == ".."]
    # A person in two panels can contribute to two panel margins. Count the pair
    # just once here, preserving both complete membership sets as the group key.
    groups = {}
    for r in cross:
        k = pair(r["panels_a"], r["panels_b"])
        g = groups.setdefault(k, Counter())
        g["matches"] += 1
        if r["timing"] in {"overlap", "1_to_180"}:
            g["within180"] += 1
            g["unscored" if r["archived_scores"] == ".." else "scored"] += 1
    save(out, "cross_counts", (
        dict(panels_1=a, panels_2=b, matches=g["matches"], within180=g["within180"],
             scored=g["scored"], unscored=g["unscored"])
        for (a, b), g in sorted(groups.items())
    ))

    def added(r):
        return not {r["a"], r["b"]} <= previous

    def exact(r):
        return "1" in (r["exact_Y"], r["exact_mt"])

    def key(r):
        return int(r["min_birth_gap"]), r["panels_a"], r["panels_b"], r["a"], r["b"]

    save(out, "priority", (dict(new_pair=int(added(r)), **r,
          specimen_review=specimen(r["a"], r["b"])) for r in sorted(pending, key=key)))
    changes = []
    scored = [r for r in close if r["archived_scores"] != ".."]
    for scope, rows in (("all", hits), ("disjoint", cross), ("within180", close),
                        ("scored180", scored), ("unscored180", pending)):
        prefix = "shared_" if scope != "all" else ""
        for period, state in (("previous", False), ("new", True), ("combined", None)):
            chosen = [r for r in rows if state is None or added(r) == state]
            changes.append(dict(
                scope=scope, cohort=period, pairs=len(chosen), exact=sum(map(exact, chosen)),
                nested_only=sum(not exact(r) for r in chosen),
                Y=sum(r[prefix + "Y"] != ".." for r in chosen),
                mt=sum(r[prefix + "mt"] != ".." for r in chosen),
                both=sum(".." not in (r[prefix + "Y"], r[prefix + "mt"]) for r in chosen),
            ))
    save(out, "change", changes)
    check(sum(not added(r) for r in pending) == 49, "Previous score inventory")
    print("Within 180 years", len(close), "unscored", len(pending),
          "including new pairs", sum(map(added, pending)))
    print("Outstanding by panel", Counter(pair(r["panels_a"], r["panels_b"]) for r in pending))


def specimen(*people):
    # Preserve the distinct multi-code decisions in the Armenian study.
    notes = {"I11855.AG": "different skeleton numbers, withhold links",
             "I19340.AG": "two codes, same burial", "I18478.AG": "two codes"}
    return ", ".join(w + " " + notes[w] for w in people if w in notes) or ".."


def date_review(root, out):
    """Descriptive follow-up. Substitute published Armenian dates at fixed age bounds."""
    context = root / "release/context"
    people = {r["genetic_id"]: r for panel in ("lake_sevan", "middle_east")
              for r in table(context / panel / "people.tsv")}
    dates = {r["master_id"]: r for r in table(context / "lake_sevan/dates.tsv")}
    tree = {r["branch"]: r["parent"] for r in table(context / "merged/trees.tsv")
            if r["system"] == "Y"}

    def under_m12149(branch):
        while branch in tree:
            if branch == "R-M12149":
                return True
            branch = tree[branch]
        return False

    results = []
    for r in table(out / "cross_panel.tsv"):
        if {r["panels_a"], r["panels_b"]} != {"lake_sevan", "middle_east"}:
            continue
        sides = ("a", "b") if r["panels_a"] == "lake_sevan" else ("b", "a")
        a, b = (people[r[s]] for s in sides)
        d = dates[a["master_id"]]
        check(d["archive_date"] == a["date"], a["master_id"])

        def burial_gap(early, late):
            return max(0, int(early) - int(b["late"]), int(b["early"]) - int(late))

        g = burial_gap(a["early"], a["late"])
        alternate = burial_gap(d["source_early"], d["source_late"])
        check(max(0, g - 100) == int(r["min_birth_gap"]), "Birth gap")
        results.append(dict(
            armenia=a["genetic_id"], other=b["genetic_id"], site=a["site"], other_site=b["site"],
            country=b["country"], shared_Y=r["shared_Y"], shared_mt=r["shared_mt"],
            under_M12149=int(under_m12149(r["shared_Y"])), exact_Y=r["exact_Y"],
            Y_armenia=r["Y_" + sides[0]], Y_other=r["Y_" + sides[1]],
            date=a["date"], basis=a["basis"], other_date=b["date"], other_basis=b["basis"],
            direct_both=int(a["basis"] == b["basis"] == "direct"),
            archive_burial_gap=g, archive_gap=max(0, g - 100),
            alternate=d["source"], alternate_date=d["source_date"],
            alternate_burial_gap=alternate, alternate_gap=max(0, alternate - 100),
            archived_scores=r["archived_scores"], specimen_review=specimen(a["genetic_id"]),
        ))
    save(out, "armenian_dates", results)


def build(root, lineage_dir, out):
    net = network(root)
    graphs.run_all(net, out)
    copyfile(root / "inputs.tsv", out / "inputs.tsv")
    for name in ("coverage.tsv", "matches.tsv", "starts.tsv", "trios.tsv"):
        copyfile(lineage_dir / name, out / name)
    history(out)
    pacific.audit_inputs(ROOT, out)
    pacific.check_paths(net, out, ROOT)
    previous = roster(net, out)
    synthesis.join(net, out, ROOT, scores=inventory(net))
    differences(out, previous)
    date_review(root, out)
    explorer.build(net, out, out / "explorer.html", study=27, armenia="Armenia (including Lake Sevan)",
                   screens="the archived comparisons in Studies 9, 20, 23, 24 and the Iron Age Levant study")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("input", "lineages", "out"):
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    build(a.input, a.lineages, a.out)
