"""Reconcile all frozen and revised tables. See REPLAY.md for the output layout."""
from collections import Counter
import csv
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DATA = HERE / "outputs"
ROOT = HERE.parents[1]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as f:
        rows = csv.writer(f, delimiter="\t", lineterminator="\n")
        rows.writerow(header.split())
        rows.writerows(records)


def study(number):
    directory, = ROOT.glob(str(number) + "_*")
    return directory


def verify87(folder, out):
    """Use the original verifier with a separate checksum list for the sensitivity."""
    base = study(87)
    original = base / "outputs"
    names = [line.split()[1] for line in (base / "outputs.sha256").read_text().splitlines()]
    rows = []
    for name in names:
        old = original / name
        revised = (folder.parent if name == "lead.tsv" else folder) / name
        rows.append(f"{digest(revised)}  {name}\n")
        if name in {"inputs.tsv", "versions.tsv", "census.tsv", "excluded_pairs.tsv",
                    "positive.tsv", "patterns.tsv"}:
            require(old.read_bytes() == revised.read_bytes(), name)
    manifest = out / "revised87.sha256"
    manifest.write_text("".join(rows))
    spec = spec_from_file_location("verify87", base / "verify.py")
    check = module_from_spec(spec)
    spec.loader.exec_module(check)
    # The original verifier reads ROOT/outputs.sha256 and ROOT.parent/<source>.
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        check.ROOT = root / "check"
        check.ROOT.mkdir()
        (check.ROOT / "outputs.sha256").symlink_to(manifest.resolve())
        for index in (73, 86, 87):
            directory = study(index)
            (root / directory.name).symlink_to(directory, target_is_directory=True)
        check.verify(folder)
    def both(name):
        return zip(read(original / name), read(folder / name), strict=True)

    roster = list(both("roster.tsv"))
    changed = {a["person"] for a,b in roster if a != b}
    require(changed == {"1788","1790"}, changed)
    for a,b in roster:
        require(all(a[k] == b[k] for k in a if k not in ("first","last","date_source")), a)
    def units(r):
        return {tuple(u.split(":")) for u in r["units"].split(",") if u != "."}

    deltas, order = [], 0
    for a,b in both("matches.tsv"):
        require(all(a[k] == b[k] for k in a if k != "units"), a["key"])
        old, new = units(a), units(b)
        order += old == new and a != b
        for side, diff in (("lost",old-new), ("added",new-old)):
            for carrier,control in sorted(diff):
                deltas.append((a["key"], a["method"], side, carrier, control,
                               int(bool(changed.intersection([carrier, control])))))
    write(out / "assignments.tsv", "pattern method change carrier control involves_revised_date", deltas)
    require(order == 211 and len({d[:2] for d in deltas}) == 266, "Control reuse")
    print("Reordered only", order, "changed sets", len({d[:2] for d in deltas}))
    for name in ("inventory", "markers"):
        changes = []
        for a,b in both(name+".tsv"):
            require(a["key"] == b["key"], name)
            if name == "markers":
                if a["method"] != "pattern" or a["p"] == b["p"] == "NA":
                    continue
                fields = ("usable", "units", "effect", "p", "adjusted", "status")
            else:
                fields = tuple(a)
            for k in fields:
                if a[k] != b[k]:
                    changes.append((a["key"], a.get("band","-"), k, a[k], b[k]))
        write(out / (name+"87.tsv"), "pattern band field original revised", changes)
    tests = [r for r in read(folder / "markers.tsv") if r["adjusted"] != "NA"]
    require(len(tests) == 461 and len({r["key"] for r in tests}) == 207, "Eligibility")
    best = min(tests, key=lambda r: float(r["adjusted"]))
    require(best["key"] == "03_225155_225274_1" and 0.084 < float(best["adjusted"]) < 0.085, best)
    (out / "summary87.tsv").write_bytes((folder / "summary.tsv").read_bytes())
    (out / "lead87.tsv").write_bytes((folder.parent / "lead.tsv").read_bytes())


def verify91(mid, late):
    original = study(91) / "outputs"
    for folder in (original, mid, late):
        stats = json.loads((folder / "triage_summary.json").read_text())
        require(len(stats["controls"]) == 10 and all(stats["controls"].values()), "Controls")
        for key,value in stats["output_hashes"].items():
            require(digest(folder / key) == value, key)
        for key in ("inputs", "late_core_hits", "late_branch_feasibility", "sparsity_comparison"):
            require(digest(folder / (key+".tsv")) == digest(original / (key+".tsv")), key)
    # The independent annotation read changes one pool while the primary calendar
    # comparison changes only the catalog histories.
    for name in ("family_core_hits", "family_phasing_feasibility", "late_cohort_inventory"):
        require(digest(mid / (name+".tsv")) == digest(original / (name+".tsv")), name)
    for name in ("core_triage", "case_dossiers"):
        require(digest(mid / (name+".tsv")) == digest(late / (name+".tsv")), name)
    inventory = read(late / "late_cohort_inventory.tsv")
    require([(r["n_individuals"], r["n_components"]) for r in inventory] ==
            [("126", "126"), ("124", "124"), ("44", "44"),
             ("708", "609"), ("707", "608"), ("81", "75")], "Capture inventory")
    anno = json.loads((late / "annotation.json").read_text())
    require([a for a, fields in anno.items() if fields[3] == "Pass"] == ["QLSZ2.AG"] and
            anno["QLSZ2.AG"] == ["2275", 1556.5, "9.7658", "Pass"], "Coverage")
    for name in ("family_core_hits.tsv", "family_phasing_feasibility.tsv"):
        for a,b in zip(read(mid / name), read(late / name), strict=True):
            if a["family_idx"] == "48":
                require(a["mean_ce"] == "-100.0" and a["min_cov"] == "0.33", a)
                a["mean_ce"] = "139.5"
            require(a == b, name)

    def counts(folder):
        d = json.loads((folder / "triage_summary.json").read_text())["module_b"]["pool_hit_summary"]
        return Counter({(pool, k): n for pool, result in d.items() for k,n in result.items()})
    diff = counts(late)
    diff.subtract(counts(mid))
    require({k:v for k,v in diff.items() if v} == {
        ("late_capture_8x|admitted_core", "excluded_major_seen"): 47,
        ("late_capture_8x|pair_extension", "excluded_major_seen"): 65,
        ("late_capture_8x|pair_extension", "unmeasured"): 2}, diff)


def historical_order(runs, out):
    """Align by fitted state or by state and unordered pair before comparing ranks."""
    changes = []
    for table in ("all_rare_haplotypes", "regional_mini_y_catalog"):
        def by_id(folder):
            rows = read(folder / (table + ".tsv"))
            mapped = {r["hap_id"]: (i, r) for i, r in enumerate(rows, 1)}
            require(len(mapped) == len(rows), table)
            return mapped

        before = by_id(study(73) / "outputs")
        for run in ("early73", "mid73", "late73"):
            after = by_id(runs / run / "outputs")
            require(before.keys() == after.keys(), table)
            for key, (i, a) in before.items():
                j, b = after[key]
                changed = {f for f in a if a[f] != b[f]}
                require(changed <= {"held_peak_region_span_yr", "held_span_yr", "held_earliest",
                                    "held_reg_earliest", "held_reg_latest"}, changed)
                for scope, length, first, last in (
                        ("all", "held_span_yr", "held_earliest", "held_latest"),
                        ("peak_region", "held_peak_region_span_yr", "held_reg_earliest", "held_reg_latest")):
                    if length in changed:
                        changes.append((run, table, key, i, j, scope, a[first], b[first], a[last], b[last],
                                        a[length], b[length]))
    write(out / "spans73.tsv", "run table hap_id original_row revised_row scope original_first "
          "revised_first original_last revised_last original_span_yr revised_span_yr", changes)

    def by_pair(folder):
        pairs = read(folder / "track2_deep_lineage_dossiers.tsv")
        where = {(r["hap_id"], *sorted((r["older_id"], r["younger_id"]))): (i, r)
                 for i, r in enumerate(pairs, 1)}
        require(len(where) == len(pairs) == 60, "Ranked list")
        return where

    a, b = by_pair(study(86) / "outputs"), by_pair(runs / "mid86/outputs")
    changes = []
    for key in sorted(a.keys() | b.keys()):
        old, new = a.get(key), b.get(key)
        if old == new:
            continue
        status = ("added" if not old else "lost" if not new else
                  "reordered" if old[1] == new[1] else "changed")
        changes.append((*key, status, old[0] if old else "-", new[0] if new else "-"))
    write(out / "pairs86.tsv", "hap_id person_a person_b change original_row revised_row", changes)

def reconcile(runs, out):
    out.mkdir()
    comparisons = []
    for n, base, variants in [(73, "base73", ("early73", "mid73", "late73")),
                              (86, "base86", ("mid86",)), (87, "baseline87", ("revised87",)),
                              (91, "old91", ("mid91","updated91"))]:
        old = study(n) / "outputs"
        for file in sorted(old.glob("*.tsv")):
            if n == 87 and file.name == "lead.tsv":
                continue
            require(file.read_bytes() == (runs / base / "outputs" / file.name).read_bytes(), file)
            for run in variants:
                folder = runs / run / "outputs"
                meta = json.loads((folder / "sensitivity.json").read_text())
                require(meta["review"] == digest(DATA / "calendar.tsv") and
                        meta["runner"] == digest(HERE / "impact.py") and int(meta["study"]) == n and
                        meta["mode"] == ("bounds" if n == 87 else run[:-2] if n == 73 else "mid"), run)
                other = folder / file.name
                comparisons.append((run, file.name, digest(file), digest(other)))
    write(out / "tables.tsv", "run table original_sha256 sensitivity_sha256", comparisons)
    for path in (runs / "revised87/outputs").glob("*.tsv"):
        require(digest(path) == digest(runs / "replay87/outputs" / path.name), path)
    verify87(runs / "revised87/outputs", out)
    verify91(runs / "mid91/outputs", runs / "updated91/outputs")
    (out / "quartets.tsv").write_bytes((runs / "quartets.tsv").read_bytes())
    for n, variants in [(73, ("early73","mid73","late73")), (86, ("mid86",)), (91, ("updated91",))]:
        changes = []
        for path in sorted((study(n) / "outputs").glob("*.tsv")):
            old = read(path)
            for run in variants:
                new = read(runs / run / "outputs" / path.name)
                for i,(a,b) in enumerate(zip(old, new, strict=True), 1):
                    require(a.keys() == b.keys(), path)
                    name = a.get("hap_id") or a.get("id") or a.get("family_idx") or a.get("pool") or "-"
                    for k in a:
                        if a[k] != b[k]:
                            changes.append((run, path.stem, i, name, k, a[k], b[k]))
        write(out / f"changes{n}.tsv", "run table row original_id field original revised", changes)
        print(n, Counter(r[1] for r in changes))
    historical_order(runs, out)
    checks(out)


def checks(out):
    spans = read(out / "spans73.tsv")
    for table, expected in (("all_rare_haplotypes", [18,17,16]), ("regional_mini_y_catalog", [4,4,3])):
        require([sum(r["run"] == run and r["table"] == table for r in spans)
                 for run in ("early73","mid73","late73")] == expected, table)
    mid = [r for r in spans if r["run"] == "mid73" and r["table"] == "all_rare_haplotypes"]
    require(sum(float(r["original_span_yr"]) < float(r["revised_span_yr"]) for r in mid) == 11, "Spans")
    require(Counter(r["change"] for r in read(out / "pairs86.tsv") if r["change"] != "reordered")
            == {"lost":2, "added":2, "changed":1}, "Ranked list")
    d = read(out / "assignments.tsv")
    require(Counter((r["change"],r["involves_revised_date"]) for r in d) ==
            {("lost","1"):224, ("lost","0"):104, ("added","1"):178, ("added","0"):150}, "Assignments")
    q = read(out / "quartets.tsv")
    require([sum(int(x["usable_quartets"]) for x in q if x[k] != "-")
             for k in ("old_band","new_band")] == [279855,280019], "Quartets")
    require(sum(int(x["usable_quartets"]) for x in q if x["new_band"] == x["old_band"])
            == 276102, "Retained quartets")
    manifest = {row.split()[1]: row.split()[0]
                for row in (out / "revised87.sha256").read_text().splitlines()}
    for short in ("summary", "lead"):
        require(digest(out / (short+"87.tsv")) == manifest[short+".tsv"], short)
    rows = [r for r in read(out / "summary87.tsv") if r["status"] != "context"]
    require(len(rows) == 9 and all(r["status"] == "inconclusive" and r["positive_ok"] == r["placebo_ok"] == "1" and float(r["lower"]) < 0
                                 for r in rows), "Pooled decisions")
    require(not any(r["field"] in {"primary_class","regional_tier","pass","tier"}
                    for n in (73,86,91) for r in read(out / f"changes{n}.tsv")), "Changed classification")
    for r in read(out / "tables.tsv"):
        require(digest(study(r["run"][-2:]) / "outputs" / r["table"]) == r["original_sha256"], r["table"])
    print("Original table hashes, assignments, quartets and pooled decisions checked.")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        reconcile(*map(Path, sys.argv[1:]))
    elif len(sys.argv) == 1:
        checks(DATA)
        for line in (HERE / "impact.sha256").read_text().splitlines():
            expected, name = line.split()
            require(digest(DATA / name) == expected, name)
    else:
        raise SystemExit("compare.py [RUNS FRESH_DIRECTORY]")
