"""Export the Mediterranean evidence without rerunning genomic inference."""
from decimal import Decimal
import hashlib
from itertools import product
import json

from snapshot import HERE, INPUTS, REVISION, ROOT, STUDY, check, read, require, tsv

OUT = HERE / "outputs"
SEARCH = ROOT / STUDY / "outputs"
FAMILY = ("QED-2.SG", "QED-7.SG")
FAMILY_TEST = SEARCH / "alternative/family"
ERFURT = "I14741.AG.TW"
PAIR = (ERFURT, FAMILY[1])


def select(row, fields):
    return {k: row[k] for k in fields.split()}


def unique(rows):
    [row] = list(rows)
    return row


def interval(a, b):
    """Take the intersection in both coordinate systems, using recorded endpoints."""
    if a["chrom"] != b["chrom"]:
        return None
    start = max(int(x["start_bp"]) for x in (a, b))
    end = min(int(x["end_bp"]) for x in (a, b))
    left = max(Decimal(x["start_cm"]) for x in (a, b))
    right = min(Decimal(x["end_cm"]) for x in (a, b))
    if end > start and right > left:
        return [int(a["chrom"]), start, end, str(left), str(right)]


def family_links():
    # Only this measured, archive-listed relationship belongs to the focal panel.
    test = unique(r for r in read(FAMILY_TEST / "audits.tsv")
                  if (r["start"], r["other"]) == FAMILY)
    leave = unique(read(FAMILY_TEST / "leave.tsv"))
    require(test["support"] == "segment" and test["annotated"] == "1"
            and test["panel"] == "no18" and test["flags"] == "none"
            and (leave["start"], leave["other"]) == FAMILY
            and min(float(leave[k]) for k in ("all_z", "tv_z")) > 0, "family control")
    source = read(FAMILY_TEST / "segments.tsv")
    tracks = {kind: [(i, r) for i, r in enumerate(source, 1) if r["mode"] == kind]
              for kind in ("all", "tv")}
    require(all((r["start"], r["other"]) == FAMILY and r["panel"] == "no18"
                and r["chrom"] != "18" for r in source), "wrong pair or chromosome")
    segments = []
    for (i, a), (j, b) in product(tracks["all"], tracks["tv"]):
        span = interval(a, b)
        if span is None:
            continue
        chrom, x, y, left, right = span
        length = Decimal(right) - Decimal(left)
        if length < 12:
            continue
        ref = f"QED/no18/{i}/{j}"
        segments.append(dict(ref=ref, a=FAMILY[0], b=FAMILY[1], chrom=chrom, start_bp=x,
                             end_bp=y, start_cm=left, end_cm=right, length_cm=str(length),
                             all_row=i, transversion_row=j))
    require(max(Decimal(r["length_cm"]) for r in segments) == Decimal(leave["overlap"]),
            "strongest family interval")
    return segments


def roster():
    rows = {r["id"]: r for r in read(SEARCH / "people.tsv")}
    choices = [r for r in read(SEARCH / "first.tsv") if r["original"] == "1"]
    contacts = [r for r in read(SEARCH / "contacts.tsv") if r["assay"] == "all"
                and r["per_thousand"] == "10" and r["comparison"] in ("DV", "DM", "VM")]
    origins = {r["start"] for r in choices}
    targets = {r["other"] for r in choices}
    shared = {r["other"] for r in contacts}
    ids = origins | targets | shared
    require(len(origins) == 4 and len(shared) == 7 and set(FAMILY) <= targets, "selection")
    archive = {r["genetic_id"]: r for r in
               read(ROOT / "medieval_jewish_kinship/outputs/historical_roster.tsv")}
    people = []
    for who in sorted(ids):
        r = rows[who]
        a = archive[who]
        require(r["build"] == "GRCh37" and r["release"] == "Pass" and
                (a["sex"], a["locality"], a["data_type"], a["date_ce"]) ==
                (r["sex"], r["site"], r["assay"], r["mean_ce"]), who)
        people.append(dict(id=who, master_id=a["master_id"], skeletal_code=a["skeletal_code"],
                           root=int(who in origins), first=int(who in targets),
                           common=int(who in shared), prior_profile=r["profile"],
                           **select(r, "country site sex assay mean_ce full_date review accession source")))
    require(len({r["master_id"] for r in people}) == len(ids), "duplicate person")
    return people, choices, contacts


def proposals():
    source = ROOT / "modern_placement/08_single_seed/outputs/review.tsv"
    windows = [r for r in read(source) if (r["recent"], r["earlier"]) == PAIR]
    a, b = windows
    shared = interval(a, b)
    previous = ROOT / "eastern_mediterranean/04_erfurt_connections/outputs"
    direct = unique(r for r in read(previous / "direct/pairs.tsv") if (r["id1"], r["id2"]) == PAIR)
    short = unique(r for r in read(previous / "short.tsv") if (r["id1"], r["id2"]) == PAIR)
    require(shared and all(r["review"] == "pending" for r in windows), "review state")
    return [dict(**select(r, "recent earlier window chrom start_bp end_bp start_cm end_cm usable "
                         "as_strong status starts seeds review"),
                 overlap_start_bp=shared[1], overlap_end_bp=shared[2],
                 overlap_start_cm=shared[3], overlap_end_cm=shared[4],
                 regional_result=direct["evidence"], short_scan_cm=short["longest"])
            for r in windows]


def build():
    check()
    people, choices, contacts = roster()
    segments = family_links()
    high = [r for r in read(SEARCH / "review.tsv") if r["test"] == "primary" and
            r["known"] == "0" and float(r["all_z"]) >= 4.43 and float(r["tv_z"]) >= 2]
    counts = unique(r for r in read(SEARCH / "exposure.tsv") if r["scope"] == "total")
    require(len(high) == int(counts["both"]) == 10 and int(counts["supported"]) == 0 and
            all(r["failed_alleles"] != "none" for r in high), "screen disposition")
    records = [dict(kind="panel", schema=1, name="Mediterranean comparisons without chromosome 18",
                    build="GRCh37", min_cm="4", revision=REVISION,
                    evidence=hashlib.sha256(INPUTS.read_bytes()).hexdigest(),
                    protocol="recorded-family-no18-joint-12cm-v1")]
    for r in people:
        records.append(dict(kind="person", **select(r, "id master_id site assay mean_ce review"),
                            date=r["full_date"], root=bool(r["root"]), reserved=False))
    for r in segments:
        records.append(dict(kind="link", a=r["a"], b=r["b"], ref=r["ref"],
                            span=[r[k] for k in ("chrom", "start_bp", "end_bp", "start_cm", "end_cm")]))
    panel = "".join(json.dumps(r, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
                    for r in records)
    return {"panel.jsonl": panel.encode(), "people.tsv": tsv(people), "segments.tsv": tsv(segments),
            "first.tsv": tsv(choices), "contacts.tsv": tsv(contacts),
            "screen_review.tsv": tsv(high), "pending.tsv": tsv(proposals())}


if __name__ == "__main__":
    for name, data in build().items():
        (OUT / name).write_bytes(data)
