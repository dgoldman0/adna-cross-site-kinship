"""Freeze the public assay selections, dates, family controls and matching sets."""
import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
MED = HERE.parents[1]
ROOT = MED.parent
sys.path.append(str(ROOT / "14_south_caucasus/lake_sevan"))
from cohort import ANNO, IND, SNP, GENO, check, digest, pins, read, require, sheet, write

OUT = HERE / "outputs"
PANEL = MED / "network/outputs"
HIST = MED / "outputs/people.tsv"
PEERS = MED / "network/baseline/eastern_mediterranean/14_independent_search/outputs/alternative/affinity.tsv"
PIN = "08acf8cfe1549621cd51083ccb2c7f06ab7cd3c0"
S1 = "1-s2.0-S0092867420304876-mmc2.xlsx"
TABLE = "2936eb5a8accf09ad80ada2af86398724c751a619ab023628e49401ed35eaa64"
TRIO = ("I6461", "I3707", "I3985")
QED = ("QED-2", "QED-7")
HVAR = {("I33810", "I33886"), ("I33886", "I33888")}
SITES = {"Tel Megiddo": 25, "Baq'ah": 20, "Ebla / Tell Mardikh": 7, "Ashkelon": 6,
         "Hazor": 3, "Yehud": 3, "College Site": 3, "Tel Shadud": 1}


def dates(text):
    match = re.match(r"^(\d+)\s*(?:cal)?(BCE|CE)?\s*[-–]\s*(\d+)\s*(?:cal)?(BCE|CE)\b", text)
    def year(n, era):
        return int(n) * (-1 if era == "BCE" else 1)
    if match:
        a, u, b, v = match.groups()
        return year(a, u or v), year(b, v)
    single = re.fullmatch(r"(\d+) (BCE|CE)", text)
    require(single, "Unparsed date " + text)
    return (year(*single.groups()),) * 2


def damage(r):
    return "_d." in r[0] or r[0].endswith("_d") or r[2].endswith("_pmd")


def select(anno, ind):
    with ind.open() as f:
        index = {s.split()[0]: i for i, s in enumerate(f)}
    historical = {p["id"]: p for p in read(HIST)}
    portable = {p["id"]: p for p in read(PANEL/"people.tsv")}
    peers = {p["id"]: p for p in read(PEERS) if p["selected"] == "1"}
    needed = set(historical) | set(portable) | set(peers)
    kept, old, excluded = {}, {}, []
    with anno.open(newline="", encoding="utf-8") as f:
        for record in csv.reader(f, delimiter="\t"):
            r = [x.strip() for x in record]
            if r[0] in needed:
                require(r[0] in index and r[0] not in old, "Assay lookup " + r[0])
                old[r[0]] = r
            if r[16] not in ("Israel", "Jordan", "Lebanon", "Syria"):
                continue
            try:
                mean = 1950 - float(r[10])
            except ValueError:
                continue
            if not -2000 <= mean <= -1200:
                continue
            if r[0] not in index:
                reason = "absent"
            elif not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                reason = "assessment"
            elif not r[26].isdigit() or int(r[26]) < 50000:
                reason = "coverage"
            elif damage(r):
                reason = "damage"
            elif r[2] in kept:
                kept[r[2]], r = sorted([r, kept[r[2]]], key=lambda t: (-int(t[26]), t[0]))
                reason = "alternate"
            else:
                kept[r[2]] = r
                continue
            excluded.append(dict(genetic_id=r[0], master_id=r[2], site=r[15], date=r[12],
                                 markers=r[26], assessment=r[47], reason=reason))
    require(set(old) == needed and len(set(historical) | set(portable)) == 356, "Previous roster")
    people = {}
    for r in sorted([*kept.values(), *old.values()], key=lambda x: x[2]):
        key, assay = r[2], r[0]
        inv, panel, peer = (lookup.get(assay, {}) for lookup in (historical, portable, peers))
        require(key not in people and all(not t or t["master_id"] == key for t in (inv, panel)), key)
        require(not panel or panel["skeletal_code"] == r[3], "Skeletal code " + key)
        lo, hi = dates(inv.get("full_date", r[12]))
        region = inv.get("region", "Bronze" if key in kept else "panel" if panel else "peers")
        people[key] = dict(master_id=key, genetic_id=assay, source_row=index[assay], region=region,
            panel=int(bool(panel)), root=panel.get("root", "0"), branch=peer.get("branch", "-"),
            country=inv.get("country", r[16]), site=inv.get("site", r[15]).split(" (")[0],
            locality=inv.get("site", r[15]), lat=inv.get("lat", r[17]), lon=inv.get("lon", r[18]),
            date=inv.get("full_date", r[12]), early=lo, late=hi, mean_ce=1950-float(r[10]),
            direct=int(r[9].startswith("Direct")), method=r[9], age=r[13], sex=r[30],
            skeletal_code=r[3], element=r[4], mt=r[38], y=r[34], assay=r[21], markers=int(r[26]),
            libraries=r[45], damage=int(damage(r)), assessment=r[47], warnings=r[48], doi=r[7],
            accession=r[8], family_labels=r[31])
    require(Counter(people[k]["site"] for k in kept) == SITES, "Changed Bronze Age sites")
    require(len({(people[k]["site"], people[k]["skeletal_code"].lower()) for k in kept}) == len(kept),
            "Repeated site and skeletal code")
    libs = [x.strip() for k in people for x in people[k]["libraries"].split(",") if x.strip() not in ("", "..")]
    require(len(set(libs)) == len(libs), "Shared libraries")
    return people, excluded


def families(people):
    component = {k: {k} for k in people}
    edges = {}
    for p in people.values():
        for text in p["family_labels"].split(","):
            if text.count(":") != 2:
                continue
            label, a, b = text.split(":")
            if a in people and b in people:
                edges[tuple(sorted((a, b)))] = label
                merged = component[a] | component[b]
                for k in merged:
                    component[k] = merged
    def best(keys):
        return min(keys, key=lambda k: (int(people[k]["damage"]), -int(people[k]["markers"]), k))
    for k, p in people.items():
        p.update(family=min(component[k]), representative=int(k == best(component[k])))
    return edges


def published(path, people, edges):
    require(digest(path) == TABLE, "Unexpected Table S1")
    members = {}
    for n, r in sheet(path.read_bytes()):
        match = re.match(r"Family (\d+) ", r.get("Z", ""))
        if match:
            members[r["E"]] = (n, int(match[1]))
    require(len(members) == 17, "Supplementary family rows")
    controls = []
    for (a, b), label in sorted(edges.items()):
        if people[a]["region"] != "Bronze":
            continue
        na, family = members[a]
        nb, other = members[b]
        require(family == other and people[a]["site"] == people[b]["site"], "Family membership")
        controls.append(dict(a=a, b=b, archive=label, family_number=family, row_a=na, row_b=nb,
                             degree="siblings" if label.startswith("1.") else "second_or_third"))
    require(len(controls) == 8 and set(TRIO) <= members.keys(), "Control roster")
    return controls


def groups(people):
    def representatives(keys):
        return [k for k in keys if int(people[k]["representative"]) and not int(people[k]["damage"])]
    reserved = {p["family"] for p in people.values() if int(p["panel"]) or p["branch"] != "-"}
    refs = representatives(k for k, p in people.items() if p["region"] == "Balkans" and p["family"] not in reserved)
    sites = {s: representatives(k for k, p in people.items() if p["region"] == "Bronze" and p["site"] == s)
             for s in SITES}
    tests = {}
    for k, p in people.items():
        if int(p["root"]):
            matches = [x for x, v in people.items() if v["branch"] == p["branch"] and not int(v["root"])]
            require(p["branch"] != "-" and len(matches) == 6, "Previous substitutes")
            tests[k] = ([k], matches)
    tests["Qornet"] = (list(QED), representatives(k for k, p in people.items() if p["country"] == "Lebanon"
                        and p["site"] != "Qornet ed-Deir" and 1 <= float(p["mean_ce"]) <= 700))
    for focal, matches in tests.values():
        require(len(matches) >= 3 and len(refs) >= 14 and
                not any(int(people[x]["damage"]) for x in focal + matches), "Contrast membership")
        require(len(set(focal + matches + refs)) == len(focal + matches + refs), "Contrast overlap")
    return refs, sites, tests


def prepare(anno, ind, table, out):
    out.mkdir(parents=True, exist_ok=False)
    manifest = pins()
    for path in (anno, ind):
        check(path, next(r for r in manifest if r["input_id"] == path.name))
    for path in (table, PANEL/"panel.jsonl", PANEL/"people.tsv", HIST, PEERS):
        item = S1 if path == table else str(path.relative_to(ROOT))
        source = "doi:10.1016/j.cell.2020.04.024 Table S1" if path == table else "Study 4 at 4f9a783"
        manifest.append(dict(input_id=item, public_source_accession=source,
                             size_bytes=path.stat().st_size, sha256=digest(path)))
    people, omitted = select(anno, ind)
    controls = published(table, people, families(people))
    groups(people)
    write(out, "people", people.values())
    write(out, "excluded", omitted)
    write(out, "controls", controls)
    write(out, "inputs", manifest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("anno", "ind", "table", "out"):
        cli.add_argument("--" + flag, type=Path, required=True)
    prepare(**vars(cli.parse_args()))
