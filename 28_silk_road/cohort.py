#!/usr/bin/env python3
"""Freeze public AADR v66.p1 rosters, exclusions, positive controls, and provenance for Study 28."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from panels import digest, read, write

ANNO = "v66.p1_1240K.aadr.PUB.anno"
IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
GENO = "2M.geno.zst"
DISCOVERY_PIN = "9918977b19a82bdccd97ec60a1e3246dcb81660a"
REGISTRY_RELEASE = "d59993f6d77ef741a91fb700c0747d34860d5278f9ede1f77550eba7f4d290c5"
PILOT_FILE = ROOT / "01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py"
PILOT_HASH = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def pair_key(r):
    return tuple(sorted((r["a"], r["b"])))


def is_damage_restricted(r):
    return "_d." in r[0] or r[0].endswith("_d") or r[2].endswith("_pmd")


def is_pass(r):
    return r[47].upper().startswith(("PASS", "MERGE_PASS", "PROVISIONAL_PASS"))


def parse_dates(text, bp_val):
    m = re.match(r"^\s*(\d+)\s*(?:cal)?(BCE|CE)?\s*[-–]\s*(\d+)\s*(?:cal)?(BCE|CE)\b", text)
    if m:
        a, u, b, v = m.groups()
        u = u or v
        lo = int(a) * (-1 if u == "BCE" else 1)
        hi = int(b) * (-1 if v == "BCE" else 1)
        return min(lo, hi), max(lo, hi)
    s = re.match(r"^\s*(\d+)\s*(?:cal)?(BCE|CE)\b", text)
    if s:
        y = int(s.group(1)) * (-1 if s.group(2) == "BCE" else 1)
        return y, y
    mean = int(round(1950 - bp_val))
    return mean - 100, mean + 100


def parse_bp(r):
    try:
        return float(r[10])
    except ValueError:
        return None


def load_anno_and_ind(folder):
    with (folder / IND).open(encoding="utf-8") as f:
        ind = {line.split()[0]: i for i, line in enumerate(f)}
    rows = []
    with (folder / ANNO).open(encoding="utf-8", newline="") as f:
        next(csv.reader(f, delimiter="\t"))
        for raw in csv.reader(f, delimiter="\t"):
            if len(raw) >= 49:
                rows.append([x.strip() for x in raw])
    return rows, ind


def extract_relationships(people_dict):
    """Extract documented AADR col-31 family relationships strictly among included master_ids."""
    masters = set(people_dict)
    by_pair = {}
    for m, p in people_dict.items():
        raw = p["family_labels"]
        if raw in ("", "..", "n/a"):
            continue
        for tok in raw.split(","):
            parts = [t.strip() for t in tok.split(":")]
            if len(parts) >= 3:
                deg, a, b = parts[0], parts[1], parts[2]
                if a in masters and b in masters and a != b:
                    key = tuple(sorted((a, b)))
                    if key not in by_pair or len(deg) > len(by_pair[key]):
                        by_pair[key] = deg
    rels = []
    for (a, b), deg in sorted(by_pair.items()):
        ga, gb = people_dict[a]["group"], people_dict[b]["group"]
        rels.append(dict(a=a, b=b, group_a=ga, group_b=gb, archive_relation=deg))
    return rels


def assign_families(people_dict, rels):
    """Connected components over documented AADR relations; pick highest-SNP representative per component."""
    parent = {m: m for m in people_dict}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r in rels:
        ra, rb = find(r["a"]), find(r["b"])
        if ra != rb:
            lo, hi = sorted((ra, rb))
            parent[hi] = lo

    comps = defaultdict(list)
    for m in people_dict:
        comps[find(m)].append(m)

    for root, members in sorted(comps.items()):
        fam_id = f"F_{root}"
        rep = max(members, key=lambda k: (int(people_dict[k]["markers"]), k))
        for m in members:
            people_dict[m]["family"] = fam_id
            people_dict[m]["representative"] = "1" if m == rep else "0"


def build_site(site_name, rows, ind, group_specs):
    """
    group_specs: list of (group_label, min_snps, predicate) in priority order.
    First matching group_label captures candidate rows; exclusions audit rejected focal/ref rows.
    """
    kept = {}
    excluded = []
    for r in rows:
        matched_group = None
        matched_min = None
        for glabel, min_snps, pred in group_specs:
            if pred(r):
                matched_group = glabel
                matched_min = min_snps
                break
        if matched_group is None:
            continue
        bp = parse_bp(r)
        if r[0] not in ind:
            reason = "absent_from_ind"
        elif not is_pass(r):
            reason = "assessment"
        elif is_damage_restricted(r):
            reason = "damage_restricted"
        elif not r[26].isdigit() or int(r[26]) < matched_min:
            reason = "coverage"
        elif bp is None:
            reason = "missing_date"
        else:
            m = r[2]
            if m in kept:
                prev_g, prev_r = kept[m]
                # Prefer focal group over ref, then higher SNP count, then deterministic genetic_id
                rank_new = (matched_group != "focal", -int(r[26]), r[0])
                rank_old = (prev_g != "focal", -int(prev_r[26]), prev_r[0])
                if rank_new < rank_old:
                    kept[m] = (matched_group, r)
                    r_drop, g_drop = prev_r, prev_g
                else:
                    r_drop, g_drop = r, matched_group
                excluded.append(dict(
                    genetic_id=r_drop[0], master_id=r_drop[2], group=g_drop, site=r_drop[15],
                    date=r_drop[12], markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay"
                ))
                continue
            kept[m] = (matched_group, r)
            continue
        # Record all excluded focal rows and notable excluded reference rows
        if matched_group == "focal" or reason in ("assessment", "damage_restricted"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=r[12], markers=r[26], assessment=r[47], reason=reason
            ))

    people = {}
    for m in sorted(kept):
        glabel, r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            date=r[12],
            early=str(lo),
            late=str(hi),
            mean_ce=str(round(1950.0 - bp, 1)),
            direct=str(int(r[9].startswith("Direct"))),
            sex=r[30],
            skeletal_code=r[3],
            mt=r[38],
            y=r[34],
            y_isogg=r[35],
            assay=r[21],
            markers=r[26],
            library_type=r[44],
            damage="0",
            assessment=r[47],
            warnings=r[48],
            publication=r[6],
            doi=r[7],
            accession=r[8],
            family_labels=r[31],
            family="",
            representative="1",
        )

    rels = extract_relationships(people)
    assign_families(people, rels)

    site_out = HERE / site_name / "outputs"
    write(site_out / "people.tsv", list(people.values()))
    write(
        site_out / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["group"] != "focal", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(
        site_out / "relationships.tsv",
        rels,
        ["a", "b", "group_a", "group_b", "archive_relation"],
    )
    return people, rels, excluded


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory holding public AADR v66.p1 files")
    args = ap.parse_args()

    rows, ind = load_anno_and_ind(args.archive)

    # Substudy A: Dulan Wayan Reservoir
    def dulan_bp(r):
        bp = parse_bp(r)
        return bp is not None and 200 <= bp <= 4500

    dulan_specs = [
        ("focal", 10000, lambda r: "dulan" in r[14].lower()),
        ("tibet_qinghai", 150000, lambda r: r[14].startswith(("China_Tibet_", "China_Qinghai_")) and "dulan" not in r[14].lower() and dulan_bp(r)),
        ("nepal_himalaya", 150000, lambda r: r[16] == "Nepal" and dulan_bp(r)),
        ("north_china", 150000, lambda r: r[16] == "China" and r[14].startswith(("China_NorthernChina_", "China_Henan_", "China_Shandong_", "China_Shaanxi_", "China_Gansu_")) and (parse_bp(r) is not None and 400 <= parse_bp(r) <= 3500)),
    ]
    d_people, d_rels, d_excl = build_site("dulan", rows, ind, dulan_specs)

    # Substudy B: Hetian / Khotan Antiquity
    hetian_specs = [
        ("focal", 10000, lambda r: "hetian" in r[14].lower() and "KumarFuScience2022" in r[6]),
        ("xinjiang", 150000, lambda r: "KumarFuScience2022" in r[6] and "hetian" not in r[14].lower() and (parse_bp(r) is not None and 1 <= parse_bp(r) <= 2600)),
        ("central_asia", 200000, lambda r: r[16] in ("Kyrgyzstan", "Kazakhstan") and (parse_bp(r) is not None and 400 <= parse_bp(r) <= 2300)),
    ]
    h_people, h_rels, h_excl = build_site("hetian", rows, ind, hetian_specs)

    # Record input checksums (public archive + pinned pilot)
    inputs = []
    for fname, acc in (
        (ANNO, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (IND, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (SNP, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (GENO, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
    ):
        p = args.archive / fname
        inputs.append(dict(input_id=fname, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    pilot_sha = digest(PILOT_FILE)
    require(pilot_sha == PILOT_HASH, "Pinned pilot hash mismatch")
    inputs.append(dict(
        input_id=PILOT_FILE.name,
        public_source_accession="01_viking_age_pilot (pinned segment model)",
        size_bytes=PILOT_FILE.stat().st_size,
        sha256=pilot_sha,
    ))
    write(OUT / "inputs.tsv", inputs)

    d_counts = defaultdict(int)
    for p in d_people.values():
        d_counts[p["group"]] += 1
    h_counts = defaultdict(int)
    for p in h_people.values():
        h_counts[p["group"]] += 1
    print(f"Dulan roster: {dict(d_counts)} | recorded relations: {len(d_rels)} | excluded rows: {len(d_excl)}")
    print(f"Hetian roster: {dict(h_counts)} | recorded relations: {len(h_rels)} | excluded rows: {len(h_excl)}")


if __name__ == "__main__":
    main()
