#!/usr/bin/env python3
"""Standalone offline verification suite for Study 67 (`67_unannotated_pedigrees`)."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import export_relationships

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FORBIDDEN_PATHS = ("/media/projectspace/dna-analysis", "/media/projectspace/jewish-genetics")


def read_tsv(name: str) -> list[dict[str, str]]:
    p = OUT / name
    assert p.is_file(), f"Missing output: {p}"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows, f"Empty TSV: {p}"
    return rows


def main() -> int:
    # 1. Privacy / zero hardcoded private paths check
    for p in (
        list(HERE.glob("*.py"))
        + list(HERE.glob("*.md"))
        + list(OUT.rglob("*.tsv"))
        + list(OUT.rglob("*.jsonl"))
    ):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_PATHS:
            assert bad not in txt, f"Forbidden private path {bad!r} in {p}"

    # 2. Candidate queue, gaps, and provenance
    inputs = read_tsv("inputs.tsv")
    assert len(inputs) == 3 and all(len(r["sha256"]) == 64 for r in inputs)

    queue = read_tsv("candidate_queue.tsv")
    assert len(queue) == 3738, f"Expected 3738 queue rows, got {len(queue)}"
    qcats = Counter(r["queue_category"] for r in queue)
    assert qcats["CALIB_PC_CTRL"] == 24 and qcats["CALIB_SIB_CTRL"] == 24
    assert qcats["AADR_UNSEEN_EXPLICIT_PC"] == 147

    gaps = read_tsv("cemetery_pedigree_gaps.tsv")
    assert len(gaps) == 458

    # 3. Calibration controls (56/56 perfect separation across global41 + trackb43)
    g41 = read_tsv("phase2_global41_first_degree.tsv")
    assert len(g41) == 1827
    pc_c41 = [r for r in g41 if r["queue_category"] == "CALIB_PC_CTRL"]
    sib_c41 = [r for r in g41 if r["queue_category"] == "CALIB_SIB_CTRL"]
    assert len(pc_c41) == 24 and all(float(r["all_delta"]) < -2.3 and float(r["tv_delta"]) < -2.3 for r in pc_c41)
    assert len(sib_c41) == 24 and all(r["autosomal_verdict"] == "SIBLINGS_SUPPORTED_WITH_IBD2" for r in sib_c41)

    tb43 = read_tsv("phase2_trackb43_first_degree.tsv")
    assert len(tb43) == 60
    pc_c43 = [r for r in tb43 if r["queue_category"] == "CALIB_PC_CTRL"]
    sib_c43 = [r for r in tb43 if r["queue_category"] == "CALIB_SIB_CTRL"]
    assert len(pc_c43) == 4 and all(r["autosomal_verdict"] == "PC_SUPPORTED_STRONG_BOTH" for r in pc_c43)
    assert len(sib_c43) == 4 and all(r["autosomal_verdict"] == "SIBLINGS_SUPPORTED_WITH_IBD2" for r in sib_c43)

    # 4. hapROH & ROH-masked replay invariants
    h_tb = read_tsv("phase2_trackb_haproh_summary.tsv")
    assert len(h_tb) == 40
    h_g41 = read_tsv("phase3_global41_haproh_summary.tsv")
    assert len(h_g41) == 71
    roh_rev = read_tsv("phase3_global41_roh_masked_review.tsv")
    assert len(roh_rev) == 38
    flips = [r for r in roh_rev if r["masked_verdict"] == "PC_SUPPORTED_STRONG_BOTH" and r["original_verdict"] != "PC_SUPPORTED_STRONG_BOTH"]
    assert len(flips) == 9, f"Expected 9 ROH-masked flips, got {len(flips)}"

    # 5. LOCO comparisons & solver outputs
    loco = read_tsv("phase4_loco_orientation.tsv")
    assert len(loco) == 1078

    scored = read_tsv("study67_all_scored_first_degree.tsv")
    assert len(scored) == 1831
    acls = Counter(r["autosomal_class"] for r in scored)
    assert acls["VERIFIED_PC_GLOBAL_STRONG"] == 433
    assert acls["VERIFIED_PC_LOCO_RESOLVED"] == 17
    assert acls["VERIFIED_PC_ROH_MASKED"] == 9
    assert acls["VERIFIED_PC_TV_STRONG"] == 2
    assert acls["ENDOGAMOUS_2ND_OR_3Q_SIB"] == 46

    pcs = read_tsv("study67_verified_pc_disposition.tsv")
    assert len(pcs) == 461
    acts = Counter(r["phase5_action"] for r in pcs)
    assert acts["PROMOTE_DIRECTED_PC"] == 281
    assert acts["PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT"] == 6
    assert acts["RETAIN_UNDIRECTED_VERIFIED_PC"] == 168
    assert acts["HOLD_FORENSIC_REVIEW"] == 6

    sibs = read_tsv("study67_verified_full_siblings.tsv")
    assert len(sibs) == 510

    anoms = read_tsv("study67_forensic_anomalies.tsv")
    assert len(anoms) == 32
    assert any(r["pair_a"] == "RTW003" and r["anomaly_class"] == "Y_DNA_MACRO_CONFLICT_HOLD" for r in anoms)
    assert any(r["pair_a"] == "I5319.SG" and r["anomaly_class"] == "AADR_EXPLICIT_PC_REFUTED_AUTOSOMAL" for r in anoms)
    assert any(r["pair_a"] == "LEO055.AG" and r["anomaly_class"] == "AADR_LABELED_SIBLING_REFUTED_AUTOSOMAL" for r in anoms)

    # 6. Verify canonical-registry-v1 evidence_layer.jsonl schema & strict DAG integrity
    ev_path = OUT / "evidence_layer.jsonl"
    assert ev_path.is_file()
    lines = [json.loads(ln) for ln in ev_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    hdr = lines[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["map_id"] == "grch37_1240k_std" and hdr["min_cm"] == "4"
    checks = [x for x in lines[1:] if x["kind"] == "person_check"]
    arms = [x for x in lines[1:] if x["kind"] == "arm"]
    links = [x for x in lines[1:] if x["kind"] == "link"]
    assert len(links) == 0, "Directed pedigree evidence layer must carry 0 coordinate links"
    assert len(arms) == 281, f"Expected 281 promoted directed arms, got {len(arms)}"
    check_ids = {x["id"] for x in checks}
    assert len(check_ids) == 418
    for ar in arms:
        assert ar["evidence"] == "parent_child"
        assert ar["parent"] in (ar["a"], ar["b"])
        assert ar["a"] in check_ids and ar["b"] in check_ids

    # Combined Study 66 + Study 67 DAG & biological integrity check
    profs_path = HERE.parent / "66_historical_metadata_and_pedigrees" / "outputs" / "unified_historical_profiles.tsv"
    s66_ev_path = HERE.parent / "66_historical_metadata_and_pedigrees" / "outputs" / "evidence_layer.jsonl"
    profs = {}
    with profs_path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            profs[r["genetic_id"]] = r

    def sex_of(g: str) -> str:
        for c in ("sex_pedigree", "sex_aadr"):
            s = (profs.get(g, {}).get(c) or "").strip().upper()
            if s in ("M", "F"):
                return s
        return "U"

    ch_of: dict[str, set[str]] = defaultdict(set)
    par_of: dict[str, set[str]] = defaultdict(set)
    edge_pairs: set[tuple[str, str]] = set()

    for ln in s66_ev_path.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        o = json.loads(ln)
        if o.get("kind") == "arm" and o.get("evidence") == "parent_child":
            par = o["parent"]
            ch = o["b"] if par == o["a"] else o["a"]
            ch_of[par].add(ch)
            par_of[ch].add(par)
            edge_pairs.add(tuple(sorted((o["a"], o["b"]))))

    for ar in arms:
        pair = tuple(sorted((ar["a"], ar["b"])))
        assert pair not in edge_pairs, f"Duplicate arm overlapping Study 66: {pair}"
        par = ar["parent"]
        ch = ar["b"] if par == ar["a"] else ar["a"]
        ch_of[par].add(ch)
        par_of[ch].add(par)
        edge_pairs.add(pair)

    for ch, pars in par_of.items():
        assert len(pars) <= 2, f"Combined DAG >2 parents on {ch}: {pars}"
        assert sum(1 for x in pars if sex_of(x) == "M") <= 1, f"Combined DAG >1 father on {ch}: {pars}"
        assert sum(1 for x in pars if sex_of(x) == "F") <= 1, f"Combined DAG >1 mother on {ch}: {pars}"

    # Topological acyclicity check
    nodes = set(ch_of) | set(par_of)
    indeg = Counter({n: len(par_of[n]) for n in nodes})
    q = [n for n in nodes if indeg[n] == 0]
    vis = 0
    while q:
        u = q.pop()
        vis += 1
        for v in ch_of.get(u, ()):
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    assert vis == len(nodes), f"Combined Study 66 + Study 67 DAG contains a cycle ({vis}/{len(nodes)})"

    # The subsequent cross-study review never supplies a direction or a segment.
    for name, data in export_relationships.build().items():
        assert (OUT / name).read_bytes() == data, f"Rebuild {name} with export_relationships.py"
    reviews = read_tsv("relationship_review.tsv")
    assert Counter((r["study"], r["relationship"], r["decision"]) for r in reviews) == {
        ("66", "parent_child", "accept"): 39, ("67", "parent_child", "accept"): 168,
        ("67", "full_sibling", "accept"): 506, ("67", "full_sibling", "review"): 4,
        ("66", "second_degree", "revise"): 1, ("66", "grandparent_grandchild", "revise"): 1,
        ("67", "second_degree_or_more_distant", "revise"): 2, ("67", "unresolved", "revise"): 1,
    }
    extra = [json.loads(s) for s in (OUT / "relationship_evidence.jsonl").read_text().splitlines()]
    assert Counter(r["kind"] for r in extra) == {"evidence_layer": 1, "person_check": 1124, "arm": 718}
    pairs = {(r["a"], r["b"]) for r in extra if r["kind"] == "arm"}
    assert pairs.isdisjoint(edge_pairs) and len(pairs) == 718
    assert all(r["parent"] == "unknown" and r["markers"] > 0 for r in extra if r["kind"] == "arm")
    assert pairs == {(r["a"], r["b"]) for r in reviews if r["decision"] != "review"}
    print("Family review passed for 207 undirected parent-child pairs, 506 sibling pairs, "
          "4 conflicting sibling calls and 5 other label revisions.")

    # 7. Figures and dossiers exist
    for fn in ("study67_unannotated_pedigrees.png", "study67_unannotated_pedigrees.pdf"):
        fp = FIG / fn
        assert fp.is_file() and fp.stat().st_size > 10_000, f"Missing or tiny figure: {fp}"
    doss = HERE / "PEDIGREE_DOSSIERS.md"
    assert doss.is_file() and doss.stat().st_size > 3000

    print(
        f"Study 67 verify.py PASSED: 3,738 queued, 56/56 calib controls, 1,831 scored, "
        f"461 verified PC (281 strict directed + 6 low-TV + 168 undirected + 6 held), "
        f"510 pairwise full-sibling calls, 46 endogamous 2nd/3q-sib, 9 hapROH flips, "
        f"combined S66+S67 DAG ({len(edge_pairs)} edges, 0 cycles, 0 multi-parent conflicts)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
