"""Select the study roster from public records, before opening any genotypes."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RELEASE = "a3e4119d8f9a3b45fa038078666fffda24a2fa8be057bdf8be8577c805382657"
TOOLKIT = "34c6adaa9d1aaac046e16e9f671979efd50e7a71"
FAMILY = ["I3950.SG", "I3388.SG", "I3949.SG", "I6714.SG"]
DIPLOID = [s.replace(".SG", ".DG") for s in FAMILY]
# Target, group substring, reviewed full sibling if sampled, source roster
POOLS = [
    ("I12687.AG", "Yamnaya", "I24088.AG.TW", "60_pontic_volga_steppe_ba"),
    ("VLI076.AG", "CordedWare", "", "58_central_europe_steppe_ba"),
    ("I3387.SG", "Afanasievo", "RISE511.SG", "64_global_coverage_expansion/08_siberia_far_east"),
]
TARGETS = [p[0] for p in POOLS]
COLUMNS = ("genetic_id master_id panel aadr_group country site mean_ce assay udg snps_1240k "
           "sex skeletal_code y mt publication doi accession").split()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def record(path, name, source):
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(input_id=name, public_source_accession=source,
                size_bytes=path.stat().st_size, sha256=digest)


def eligible(r, t, group, linked):
    return (r["genetic_id"] == r["primary_rep"] and r["panel"] == t["panel"]
            and r["country"] == t["country"] and group in r["aadr_group"]
            and r["mean_ce"] != "" and abs(float(t["mean_ce"]) - float(r["mean_ce"])) <= 400
            and int(r["snps_1240k"]) * 2 >= int(t["snps_1240k"])
            and r["assessment"] == "Pass" and r["tv_only_guard"] == "0"
            and r["family_labels"] in ("", "..") and r["site"] != "Karasuk-3"
            and r["genetic_id"] not in linked | set(FAMILY + TARGETS))


def prepare(release, toolkit, out):
    out.mkdir(parents=True, exist_ok=True)
    inputs = []
    for name in ("inputs.tsv", "three_horizon_loci.tsv", "arm_b_continuous_hits.tsv",
                 "arm_a_afanasievo_tracts.tsv"):
        path = HERE.parent / "outputs" / name
        inputs.append(record(path, "original/" + name, "Study 63"))
    inputs.append(record(HERE / "DESIGN.md", "DESIGN.md", "Study 63 chromosome 2"))
    seeds = [r for r in read(HERE.parent / "outputs/three_horizon_loci.tsv")
             if r["chrom"] == "2" and r["start_cm"] == "96.0" and r["side"] == "PAT"]
    assert {r["members"] for r in seeds} == {"I3949.DG,I3950.DG", "I3950.DG,I6714.DG"}
    for r in seeds:
        assert all(i in r["earlier_steppe_carriers"] + r["afanasievo_carriers"] for i in TARGETS)
        assert (r["start_bp"], r["end_bp"]) == ("73193440", "79859819")
    for name in ("scan_consensus.py", "prescreen_global.py"):
        inputs.append(record(toolkit / name, name, "genetic-network-discovery " + TOOLKIT))

    context = release / "context/merged"
    for name, digest in [
        ("pedigrees.jsonl", "8f44cc1e6ad35de2dd218b75f0915c492d1e5bc2fbc8153a00f91063b637430b"),
        ("relationships.tsv", "60d6a89dd91f7afcbf395a4d2a30ea5695ba1558b55ded0c627d4cd4c2f315cd"),
    ]:
        item = record(context / name, name, "genetic-networks " + RELEASE)
        assert item["sha256"] == digest, name
        inputs.append(item)
    linked, held = set(), set()
    with (context / "pedigrees.jsonl").open(encoding="utf-8") as f:
        for r in map(json.loads, f):
            if r["kind"] == "arm":
                linked.update([r["a"], r["b"]])
                if r["evidence"] == "hold":
                    held.update([r["a"], r["b"]])
    relations = {frozenset([r["a"], r["b"]]): (r["relationship"], r["parent"])
                 for r in read(context / "relationships.tsv")}
    for p in FAMILY[:2]:
        for s in FAMILY[2:]:
            assert relations[frozenset([p, s])] == ("parent_child", p)
    assert relations[frozenset(FAMILY[2:])][0] == "full_sibling"

    rows = []
    for target, group, sibling, folder in POOLS:
        path = ROOT / folder / "outputs/people.tsv"
        inputs.append(record(path, folder + "/outputs/people.tsv", "AADR v66.p1 doi:10.7910/DVN/FFIDCW"))
        data = {r["genetic_id"]: r for r in read(path)}
        t = data[target]
        if sibling:
            assert relations[frozenset([target, sibling])][0] == "full_sibling"
        for gid, r in sorted(data.items()):
            if gid in FAMILY:
                role = "replicate"
            elif gid == target:
                role = "target"
            elif gid == sibling:
                role = "sibling"
            elif eligible(r, t, group, linked):
                role = "peer"
            else:
                continue
            assert gid not in held and r["primary_rep"] == gid
            rows.append(dict(target=target if role != "replicate" else ".", role=role,
                             same_assay=int(r["assay"] == t["assay"]),
                             same_site=int(r["site"] == t["site"]),
                             **{c: r[c] for c in COLUMNS}))
    assert len(set(r["master_id"] for r in rows)) == len(rows)
    assert {r["genetic_id"] for r in rows if r["role"] == "replicate"} == set(FAMILY)
    write(out / "roster.tsv", rows)
    inputs.append(record(out / "roster.tsv", "roster.tsv", "Study 63 chromosome 2"))
    write(out / "sources.tsv", inputs)
    pins = read(HERE.parent / "outputs/inputs.tsv")
    write(out / "original.tsv", pins)
    print("Selected rows", len(rows), Counter((r["target"], r["same_assay"])
                                             for r in rows if r["role"] == "peer"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True, type=Path)
    parser.add_argument("--toolkit", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    prepare(args.release, args.toolkit, args.out)
