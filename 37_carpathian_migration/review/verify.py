"""Bind reproduced Study 37 measurements to eligible people in the reviewed baseline."""
import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CALENDAR = HERE.parents[1] / "66_historical_metadata_and_pedigrees/outputs/birth_date_overrides.tsv"
COLLECTION = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
MAP = "grch37_1240k_std"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)


def records(path):
    with path.open(encoding="utf-8") as stream:
        yield from map(json.loads, stream)


def key(row):
    return tuple(sorted([row["a"], row["b"]]))


def index(path):
    data = list(rows(path))
    table = {key(r): r for r in data}
    require(len(table) == len(data), f"Repeated pair in {path.name}")
    return table


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def checked(release):
    inventory = release / "checksums.tsv"
    require(digest(inventory) == COLLECTION, "Unexpected collection")
    for r in rows(inventory):
        path = release / r["file"]
        require(path.stat().st_size == int(r["bytes"]) and digest(path) == r["sha256"], r["file"])
    for name in ("people.tsv", "main_windows.tsv", "main_leads.tsv", "identity.tsv", "inputs.tsv"):
        require(digest(OUT / name) == digest(release / "context/carpathian_migration" / name), name)
    require(digest(CALENDAR) == digest(release / "context/study66_directed_pedigrees" / CALENDAR.name),
            "Burial review changed")
    require(digest(OUT / "panel.jsonl") == digest(release / "carpathian_migration.jsonl"), "Panel changed")
    people = {r["master_id"]: r for r in rows(OUT / "people.tsv")}
    leads, windows = index(OUT / "main_leads.tsv"), index(OUT / "main_windows.tsv")
    calendar = {r["person"]: (int(r["early"]), int(r["late"])) for r in rows(CALENDAR)}
    merged = release / "context/merged"
    held = {x for r in records(merged / "pedigrees.jsonl") if r.get("evidence") == "hold" for x in key(r)}
    active = {r["id"]: r["map_id"] for r in rows(release / "membership.tsv")}
    panel = {r["id"]: r for r in records(release / "merged.jsonl") if r["kind"] == "person"}
    links = {key(r) for r in records(release / "merged.jsonl") if r["kind"] == "link"}
    source, = [r for r in rows(release / "maps.tsv") if r["source"] == "carpathian_migration"]
    require(source["map_id"] == MAP, "Unexpected map")
    replay = HERE / "outputs/replay.tsv"
    require(digest(replay) == "2f910577b318bb8729dbc6f75690e311cf05d0366a1398607adc93c35716795e",
            "Replay changed")
    tests = index(replay)
    controls = {("Anapa-11", "Anapa-9"): 30, ("A1821", "KFP-6"): 0}
    require(len(tests) == 65 and controls.keys() <= tests.keys(), "Incomplete replay")
    checks, spans = {}, []
    for pair, t in sorted(tests.items()):
        lead, w = leads[pair], windows[pair]
        ids = [people[x]["genetic_id"] for x in pair]
        dates = [calendar.get(pid, (int(people[x]["early"]), int(people[x]["late"])))
                 for x, pid in zip(pair, ids)]
        gap = max(0, max(a for a, _ in dates) - min(b for _, b in dates))
        require(gap == int(t["reviewed_gap"]) == controls.get(pair, 0), pair)
        require(lead["pair_role"] == "focal" and lead["trigger"] == lead["joint"] == "1"
                and w["both_alleles_excess"] == "1" and t["het_sites"] == "0", pair)
        require(lead["priority_window_fwd"] == lead["priority_window_rev"] == t["window"] == w["window"]
                and lead["priority_votes_fwd"] == lead["priority_votes_rev"] == t["votes"]
                and w["priority_votes_fwd"] == w["priority_votes_rev"] == t["votes"]
                and 11 <= int(t["votes"]) <= 20, pair)
        for mode, metric in (("all", "discordant_codes"), ("tv", "tv_discordant_codes")):
            require(Decimal(w[mode+"_observed"]) == int(t[metric]) < Decimal(w[mode+"_expected"]), pair)
        if pair in controls:
            require((tuple(sorted(ids)) in links) == (gap == 0), pair)
            continue
        require(int(lead["date_gap_yr"]) > 0 and held.isdisjoint(ids)
                and tuple(sorted(ids)) not in links, pair)
        for x, pid in zip(pair, ids):
            p = panel[pid]
            require(p["master_id"] == x and p["assay"] == people[x]["assay"]
                    and not p["reserved"] and active[pid] in ("", MAP)
                    and "carpathian_migration" in p["source_networks"], pid)
            checks[pid] = dict(kind="person_check", id=pid, master_id=x, assay=p["assay"])
        chrom, lo, hi = w["window"].split(":")
        require(Decimal(hi)-Decimal(lo) == 12, pair)
        spans.append(dict(kind="link", a=ids[0], b=ids[1],
                          span=[int(chrom), int(w["start_bp"]), int(w["end_bp"]), lo, hi],
                          ref=f"main_windows.tsv/{w['a']}/{w['b']}"))
    require(len(spans) == 63 and len(checks) == 55, "Review coverage")
    header = dict(kind="evidence_layer", schema=1, build="GRCh37", min_cm="4", map_id=MAP,
                  name="Study 37 calendar review, single-allele screen", collection=COLLECTION,
                  replay_sha256=digest(replay), windows_sha256=digest(OUT / "main_windows.tsv"),
                  dates_sha256=digest(CALENDAR))
    return "".join(json.dumps(r, sort_keys=True) + "\n"
                   for r in [header, *(checks[x] for x in sorted(checks)), *spans]).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("release", type=Path)
    cli.add_argument("--export", type=Path, help="new evidence file outside the baseline")
    args = cli.parse_args()
    result = checked(args.release)
    if args.export:
        with args.export.open("xb") as f:
            f.write(result)
    else:
        require((HERE / "outputs/evidence_layer.jsonl").read_bytes() == result, "Changed evidence")
    print("Study 37 verified 63 windows, 55 people and 2 controls.", sha256(result).hexdigest())
