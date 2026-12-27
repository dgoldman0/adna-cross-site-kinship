#!/usr/bin/env python3
"""Export reviewed pair types without changing either study's directed pedigree."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path

OUT = Path(__file__).resolve().parent / "outputs"
S66 = OUT.parents[1] / "66_historical_metadata_and_pedigrees" / "outputs"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def tsv(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def index(rows):
    result = {tuple(sorted((r["pair_a"], r["pair_b"]))): r for r in rows}
    if len(result) != len(rows) or any(a == b for a, b in result):
        raise ValueError("Repeated pair or self-comparison")
    return result


def sibling_conflicts(pair, parents, scores):
    """Full siblings would share both parents. Test only directly observed comparisons."""
    conflicts = []
    for child, sibling in (pair, pair[::-1]):
        for parent in sorted(parents[child] - parents[sibling]):
            other = tuple(sorted((parent, sibling)))
            if scores.get(other, {}).get("autosomal_class") == "NON_PC_DEG2_OR_DISTANT":
                conflicts.append("/".join(other))
    return ",".join(sorted(conflicts))


def build():
    paths = [
        S66 / "unified_historical_profiles.tsv", S66 / "module_a1_final_disposition.tsv",
        S66 / "phase2a_first_degree_global.tsv", S66 / "evidence_layer.jsonl",
        OUT / "evidence_layer.jsonl", OUT / "study67_all_scored_first_degree.tsv",
        OUT / "study67_verified_pc_disposition.tsv", OUT / "study67_verified_full_siblings.tsv",
        OUT / "study67_forensic_anomalies.tsv",
    ]
    inputs = [dict(path=p.relative_to(OUT.parents[1]).as_posix(),
                   sha256=sha256(p.read_bytes()).hexdigest()) for p in paths]
    people = {r["genetic_id"]: r["master_id"] for r in read(paths[0])}
    earlier = index(read(paths[1]))
    global66 = index([r for r in read(paths[2]) if r["pair_kind"] == "audited_pc"])
    parents = defaultdict(set)
    directed = set()
    for path in paths[3:5]:
        for row in map(json.loads, path.read_text().splitlines()):
            if row["kind"] != "arm":
                continue
            key = tuple(sorted((row["a"], row["b"])))
            p = row["parent"]
            if p not in key or key in directed or row["evidence"] != "parent_child":
                raise ValueError(f"Unexpected directed arm {key}")
            parents[next(x for x in key if x != p)].add(p)
            directed.add(key)
    scores, later, siblings = (index(read(p)) for p in paths[5:8])
    refuted = index([r for r in read(paths[8]) if r["anomaly_class"] in {
        "AADR_EXPLICIT_PC_REFUTED_AUTOSOMAL", "AADR_LABELED_SIBLING_REFUTED_AUTOSOMAL"}])
    review = {}

    def add(key, study, relationship, basis, decision="accept", conflicts=""):
        if key in directed or key in review:
            raise ValueError(f"Conflicting relationship {key}")
        markers = int((global66 if study == 66 else scores)[key]["raw_ov_all"])
        review[key] = dict(a=key[0], b=key[1], study=study, relationship=relationship,
                           decision=decision, basis=basis,
                           incompatible_parent_child_pairs=conflicts, markers=markers)

    for key, r in earlier.items():
        action, tier = r["phase3_action"], r["autosomal_tier"]
        if (action in {"KEEP_UNDIRECTED_RECORDED", "KEEP_UNDIRECTED_OR_TIER2_REVIEW"}
                and tier == "VERIFIED_PC_GLOBAL_STRONG"
                and r["current_arm_evidence"] in {"recorded", "screen_segment"}):
            add(key, 66, "parent_child", tier)
        elif action == "REJECT_NON_PC_AADR_ERROR" and r["current_arm_evidence"] == "recorded":
            kind = {"REJECTED_NON_PC_DEG2_GRANDPARENT": "grandparent_grandchild",
                    "REJECTED_NON_PC_DEG2_LOCAL_BASELINE": "second_degree"}[tier]
            add(key, 66, kind, tier, "revise")
    for key, r in later.items():
        if r["phase5_action"] == "RETAIN_UNDIRECTED_VERIFIED_PC":
            add(key, 67, "parent_child", r["autosomal_class"])
    for key, r in siblings.items():
        conflicts = sibling_conflicts(key, parents, scores)
        if r["source"] != scores[key]["autosomal_class"]:
            raise ValueError(f"Sibling score mismatch {key}")
        add(key, 67, "full_sibling", r["source"], "review" if conflicts else "accept", conflicts)
    for key in refuted.keys() - siblings.keys():
        basis = scores[key]["autosomal_class"]
        kind = {"NON_PC_DEG2_OR_DISTANT": "second_degree_or_more_distant",
                "PC_LOW_TV_CAVEAT": "unresolved"}[basis]
        add(key, 67, kind, basis, "revise")

    if Counter(r["decision"] for r in review.values()) != {"accept": 713, "review": 4, "revise": 5}:
        raise ValueError("Review the change in the reconciled findings")
    rows = [review[k] for k in sorted(review)]
    active = [r for r in rows if r["decision"] != "review"]
    layer = [dict(kind="evidence_layer", name="Studies 66 and 67 reviewed family relationships",
                  schema=1, build="GRCh37", map_id="grch37_1240k_std", min_cm="4")]
    for who in sorted({r[field] for r in active for field in ("a", "b")}):
        layer.append(dict(kind="person_check", id=who, master_id=people[who]))
    for r in active:
        relation = r["relationship"]
        layer.append(dict(kind="arm", a=r["a"], b=r["b"], parent="unknown",
                          evidence="parent_child" if relation == "parent_child" else "recorded",
                          markers=r["markers"], copy="unknown", detection=None,
                          source=f"Study {r['study']} {relation} ({r['basis']})"))
    return {"relationship_inputs.tsv": tsv(inputs), "relationship_review.tsv": tsv(rows),
            "relationship_evidence.jsonl": "".join(json.dumps(r, sort_keys=True) + "\n"
                                                   for r in layer).encode()}


if __name__ == "__main__":
    for name, data in build().items():
        (OUT / name).write_bytes(data)
