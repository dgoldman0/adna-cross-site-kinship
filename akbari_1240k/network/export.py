"""Export public capture profiles, measured segments and separate family review records."""

import csv
import hashlib
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "network/outputs"
SOURCE = ROOT / "outputs"
JOINT = ROOT / "screen/outputs"
AFRICA = ROOT / "north_africa/outputs"
BASE = "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
MAP = "grch37_1240k_std"
PREFIX = "akbari4:"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(file):
    with file.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def tsv(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def jsonl(rows):
    return "".join(
        json.dumps(
            r,
            sort_keys=True,
            ensure_ascii=False,
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
        for r in rows
    ).encode()


def pair(r):
    return tuple(sorted((r["a"], r["b"])))


def people(captures, excluded, blocked):
    for r in captures:
        who = PREFIX + r["genetic_id"]
        if who in excluded:
            continue
        assert not r["registry_match"] and r["registry_held"] == "0"
        labels = r["mt_library_labels"]
        flags = []
        if "," in labels:
            flags.append("Multiple mitochondrial library labels: " + labels)
        if "preQC" in who or "_SQ" in who:
            flags.append("Source assay quality tag")
        if who in blocked:
            flags.append("Identity review")
        if r["tv_only_guard"] == "1":
            flags.append("Includes untreated library")
        yield {
            "genetic_id": who,
            "master_id": PREFIX + r["master_id"],
            "source_genetic_id": r["genetic_id"],
            "source_master_id": r["master_id"],
            "source_row": r["source_row"],
            "group": "focal",
            "source_dataset": "DVN/7RVV9N",
            "publication": "Akbari et al. 2026",
            "assay": r["assay"],
            "assessment": "Capture",
            "warnings": " | ".join(flags),
            "skeletal_code": "",
            "site": "",
            "sex": r["sex"],
            "region": r["region"],
            "date": "Reported mean " + r["mean_bp"] + " BP",
            "mean_ce": str(1950 - int(r["mean_bp"])),
            "early": "",
            "late": "",
            "mt": "" if "," in labels else labels,
            "mt_library_labels": labels,
            "y": "",
            "run_accession": r["run_accession"],
            "sample_accession": r["sample_accession"],
            "mean_coverage": r["mean_coverage"],
            "unrelated_set": r["unrelated_set"],
            "udg": r["udg"],
            "tv_only_guard": r["tv_only_guard"],
            "libraries": r["libraries"],
        }


def arm(key, evidence, source, n):
    return {
        "kind": "arm",
        "a": key[0],
        "b": key[1],
        "source": source,
        "evidence": evidence,
        "copy": "unknown",
        "markers": int(n),
        "parent": "unknown",
        "detection": None,
    }


def selected():
    # Original one-based source line numbers include the header.
    tests = {}
    for base, name, col in ((JOINT, "validation", "screen"), (AFRICA, "tests", "run")):
        for i, r in enumerate(read(base / (name + ".tsv")), 2):
            k = (r[col], pair(r))
            assert k not in tests
            tests[k] = i, r
    passing = defaultdict(list)
    for base, col, file in (
        (JOINT, "screen", "tracts"),
        (AFRICA, "run", "local_tracts"),
    ):
        for i, r in enumerate(read(base / "tracts.tsv"), 2):
            key = r[col], pair(r)
            test_id, t = tests[key]
            if r["interval_pass"] == "1" and t["numerical_pass"] == "1":
                assert r["source"] == "4way_phmm" and float(r["length_cm"]) >= 12
                assert (
                    int(r["sub_both_6"]) >= 5
                    and t["loco_tv"] == "22/22"
                    and t["gk_best_tv"] != "unrelated"
                )
                assert all(
                    r["null_n_" + m] == "135" and r["null_le_pair_" + m] == "0"
                    for m in ("all", "tv")
                )
                passing[key].append(
                    {
                        "a": key[1][0],
                        "b": key[1][1],
                        "run": r[col],
                        "test_line": test_id,
                        "ref": f"{file}.tsv/{i}",
                        "chrom": r["chrom"],
                        "start_bp": r["start_bp"],
                        "end_bp": r["end_bp"],
                        "start_cm": r["start_cm"],
                        "end_cm": r["end_cm"],
                        "joint": t["ov_all"],
                        "damage_flag": t["damage_flag"],
                    }
                )
    local = {(r["historical"], r["capture"]) for r in read(AFRICA / "carthage.tsv")}
    for (run, k), rows in passing.items():
        _, t = tests[run, k]
        if (
            (
                run == "joint"
                and t["reason"] in ("internal", "historical")
                and k not in local
            )
            or run == "internal"
            and t["role"] in ("strict", "additional")
        ):
            yield from rows
    for base, priority in ((JOINT, ("joint",)), (AFRICA, ("joint", "punic"))):
        for r in read(base / "overlap.tsv"):
            k = pair(r)
            if base == AFRICA and not all(
                passing[m, k] for m in ("punic", "southeast")
            ):
                continue
            for run in priority:
                match = [
                    x
                    for x in passing[run, k]
                    if x["chrom"] == r["chrom"]
                    and max(int(x["start_bp"]), int(r["overlap_start_bp"]))
                    < min(int(x["end_bp"]), int(r["overlap_end_bp"]))
                ]
                if match:
                    assert len(match) == 1
                    yield match[0]
                    break
            else:
                raise ValueError(k)


def build(membership):
    inputs = []
    for r in read(SOURCE / "inputs.tsv"):
        ann = r["name"] == "1240K.anno"
        inputs.append(
            {
                "input_id": "v66.p1_1240K.aadr.PUB.anno" if ann else r["name"],
                "public_source_accession": "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
                if ann
                else r["source"],
                "size_bytes": r["bytes"],
                "sha256": r["sha256"],
            }
        )
    for d, stems in (
        (SOURCE, ("capture", "identity_review", "bundle")),
        (
            JOINT,
            (
                "validation",
                "shared",
                "identity_review",
                "tracts",
                "joint_leads",
                "overlap",
            ),
        ),
        (AFRICA, ("carthage", "tests", "tracts", "overlap")),
    ):
        for stem in stems:
            path = d / (stem + ".tsv")
            inputs.append(
                {
                    "input_id": str(path.relative_to(ROOT)),
                    "public_source_accession": "Akbari capture study, DVN/7RVV9N",
                    "size_bytes": path.stat().st_size,
                    "sha256": sha(path.read_bytes()),
                }
            )
    inputs.append(
        {
            "input_id": "membership.tsv",
            "public_source_accession": "genetic-networks " + BASE,
            "size_bytes": len(membership),
            "sha256": sha(membership),
        }
    )
    old = {
        r["id"]: r
        for r in csv.DictReader(io.StringIO(membership.decode()), delimiter="\t")
    }
    assert (
        len(old) == 14475
        and sha(membership)
        == "a85ea3eb184ece6c4e4b87ce17533d7713d09ff0eaefb19a80b25c3cccbd84a8"
    )
    excluded = {r["capture"] for r in read(SOURCE / "identity_review.tsv")}
    holds = {pair(r) for r in read(JOINT / "identity_review.tsv")}
    blocked = set().union(*holds)
    roster = list(people(read(SOURCE / "capture.tsv"), excluded, blocked))
    person = {r["genetic_id"]: r for r in roster}
    assert (
        len(person) == len(roster) == 9371
        and len(excluded) == 55
        and blocked <= person.keys()
        and len(blocked) == 13
    )
    nominated = {pair(r): i for i, r in enumerate(read(JOINT / "shared.tsv"), 2)}
    overlap = {pair(r): r["ov_all"] for r in read(JOINT / "joint_leads.tsv")}
    assert len(nominated) == 1456 and nominated.keys() <= overlap.keys()
    leads = [
        {"a": k[0], "b": k[1], "source_line_1based": i, "markers": overlap[k]}
        for k, i in sorted(nominated.items())
        if not blocked.intersection(k)
    ]
    arms = {
        k: arm(k, "hold", f"identity.tsv/{i}", overlap[k])
        for i, r in enumerate(read(JOINT / "identity_review.tsv"), 2)
        for k in [pair(r)]
    }
    arms.update(
        {
            pair(r): arm(
                pair(r),
                "lead",
                "shared.tsv/" + str(r["source_line_1based"]),
                r["markers"],
            )
            for r in leads
        }
    )
    measurements = []
    internal = []
    bridges = []
    crossing = {}
    for r in sorted(
        selected(), key=lambda x: (pair(x), int(x["chrom"]), int(x["start_bp"]))
    ):
        k = pair(r)
        if blocked.intersection(k):
            continue
        assert set(k) <= (person.keys() | old.keys()) and person.keys() & set(k)
        internal_pair = set(k) <= person.keys()
        conflict = any(w in old and old[w]["map_id"] not in ("", MAP) for w in k)
        r["action"] = (
            "map_review" if conflict else "panel" if internal_pair else "bridge"
        )
        measurements.append(r)
        link = {
            "kind": "link",
            "a": k[0],
            "b": k[1],
            "ref": r["ref"],
            "span": [
                int(r["chrom"]),
                int(r["start_bp"]),
                int(r["end_bp"]),
                r["start_cm"],
                r["end_cm"],
            ],
        }
        assert 0 <= float(r["start_cm"]) < float(r["end_cm"])
        if not conflict:
            (internal if internal_pair else bridges).append(link)
        dest = arms if internal_pair else crossing
        dest[k] = arm(
            k,
            "lead" if conflict else "screen_segment",
            "measurements.tsv/" + str(len(measurements) + 1),
            r["joint"],
        )
    assert len({r["ref"] for r in measurements}) == len(measurements)
    output = {
        "inputs.tsv": tsv(inputs),
        "people.tsv": tsv(roster),
        "measurements.tsv": tsv(measurements),
        "leads.tsv": tsv(leads),
    }
    header = {
        "schema": 1,
        "build": "GRCh37",
        "min_cm": "4",
        "protocol": "akbari-capture-four-way-v1",
        "inputs": sha(output["inputs.tsv"]),
        "measurements": sha(output["measurements.tsv"]),
    }
    persons = [
        {
            "kind": "person",
            "id": k,
            "master_id": r["master_id"],
            "assay": r["assay"],
            "site": r["site"],
            "date": r["date"],
            "mean_ce": r["mean_ce"],
            "root": True,
            "reserved": False,
            "review": r["warnings"] or "none",
            "archive_assessment": r["assessment"],
        }
        for k, r in sorted(person.items())
    ]
    panel = jsonl(
        [dict(header, kind="panel", name="Akbari capture cohort"), *persons, *internal]
    )
    output["panel.jsonl"] = panel
    output["pedigrees.jsonl"] = jsonl(
        [dict(r, release=sha(panel)) for k, r in sorted(arms.items())]
    )
    output["evidence_layer.jsonl"] = jsonl(
        [
            dict(
                header,
                kind="evidence_layer",
                name="Akbari comparisons with historical panels",
                map_id=MAP,
            ),
            *bridges,
            *[crossing[k] for k in sorted(crossing)],
        ]
    )
    return output


def write(files):
    OUT.mkdir(exist_ok=True)
    for name, data in files.items():
        (OUT / name).write_bytes(data)
    (OUT.parent / "checksums.tsv").write_bytes(
        tsv(
            [
                {"file": name, "sha256": sha(data)}
                for name, data in sorted(files.items())
            ]
        )
    )


if __name__ == "__main__":
    base = Path(sys.argv[1])
    if sha((base / "checksums.tsv").read_bytes()) != BASE:
        raise ValueError("Use the original complete 45-panel release")
    write(build((base / "membership.tsv").read_bytes()))
