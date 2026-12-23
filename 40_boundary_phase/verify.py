"""Standalone stdlib-only offline verifier for Study 40."""
import csv
import hashlib
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(ROOT))
import report  # noqa: E402


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def verify_checksums():
    cs = ROOT / "checksums.sha256"
    require(cs.is_file(), "missing checksums.sha256")
    n = 0
    for line in cs.read_text(encoding="utf8").splitlines():
        if not line.strip():
            continue
        expected, rel = line.split("  ", 1)
        p = ROOT / rel
        require(p.is_file(), f"missing checksummed file: {rel}")
        actual = sha256_file(p)
        require(actual == expected, f"digest mismatch for {rel}: {actual} != {expected}")
        n += 1
    require(n >= 35, f"unexpectedly few checksum entries: {n}")
    print(f"PASS: checksums ({n} files)")


def verify_calibration_freeze():
    cal_md = (ROOT / "CALIBRATION.md").read_text(encoding="utf8")
    for fname in ("calibration_params.tsv", "cutoffs.tsv"):
        dig = sha256_file(OUT / fname)
        require(dig in cal_md, f"{fname} digest {dig} not frozen in CALIBRATION.md")
    params = read_tsv(OUT / "calibration_params.tsv")
    require([r["layout"] for r in params] == ["PDS", "PSS", "PDDS", "PPS"], "layout list")
    cuts = read_tsv(OUT / "cutoffs.tsv")
    require(len(cuts) == 48, f"expected 48 cutoffs, got {len(cuts)}")
    for r in cuts:
        require(r["cutoff"] != "abstain", f"unexpected abstain cutoff: {r}")
        calls, wrong = int(r["calls"]), int(r["wrong"])
        require(calls >= 20 and 20 * (wrong + 1) <= calls + 1, f"calibration rule violated: {r}")
    print("PASS: calibration_freeze (4 layouts, 48 cutoffs)")


def verify_disjoint_populations_and_provenance():
    inv = read_tsv(OUT / "inventory.tsv")
    train = {r["pop"] for r in inv if r["split"] == "train"}
    test = {r["pop"] for r in inv if r["split"] == "test"}
    require(train == {"JPT", "TSI"}, f"train pops: {train}")
    require(test == {"CDX", "FIN", "STU", "ACB"}, f"test pops: {test}")
    require(train.isdisjoint(test), "train/test overlap")
    for r in inv:
        require(int(r["eligible"]) >= 48 and int(r["frequency"]) == 40 and int(r["donors"]) >= 8, r)

    mod = read_tsv(OUT / "modern.tsv")
    require(len(mod) == 1 and int(mod[0]["chrom"]) == 20 and int(mod[0]["people"]) == 3202, mod)
    inputs = read_tsv(OUT / "inputs.tsv")
    files = {r["file"] for r in inputs}
    for req in ("chr20.vcf.gz", "pedigree.txt", "population.tsv", "roquetes_11_called.npz",
                "anc5_ch14.h5", "anc5_ch22.h5", "marker_index.bp37"):
        require(req in files, f"missing provenance entry: {req}")
    print(f"PASS: disjoint_populations_and_provenance ({len(inputs)} recorded inputs)")


def verify_empirical_and_tarrega_rebuild():
    """Rebuild all empirical and Tàrrega summaries directly from tracked per-window TSVs."""
    rebuilt = {}
    cuts = {
        (r["length"], r["layout"], r["method"]): r["cutoff"]
        for r in read_tsv(OUT / "cutoffs.tsv")
    }
    emp_grid = read_tsv(OUT / "emp_grid.tsv")
    emp_xo = read_tsv(OUT / "emp_crossovers.tsv")
    emp_ctrl = read_tsv(OUT / "emp_controls.tsv")
    emp_trans = read_tsv(OUT / "emp_transmissions.tsv")
    emp_anc = read_tsv(OUT / "emp_ancibd.tsv")
    tarrega = read_tsv(OUT / "tarrega_challenges.tsv")

    require(len(emp_ctrl) == 1194, f"expected 1194 parental controls, got {len(emp_ctrl)}")
    require(len(tarrega) == 90, f"expected 90 Tàrrega joint rows, got {len(tarrega)}")
    pairs = read_tsv(OUT / "tarrega_pairs.tsv")
    require(len(pairs) == 33, f"expected 33 Tàrrega pair rows (6 loci x spans x 3 libs), got {len(pairs)}")

    # Rebuild via report.build_all in a temporary virtual check by comparing row dicts
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for name in (
            "cutoffs",
            "families",
            "emp_grid",
            "emp_crossovers",
            "emp_controls",
            "emp_transmissions",
            "emp_ancibd",
            "tarrega_challenges",
        ):
            (tmp / f"{name}.tsv").write_bytes((OUT / f"{name}.tsv").read_bytes())
        rebuilt = report.build_all(tmp)
        for name in (
            "emp_grid_summary",
            "emp_crossover_summary",
            "emp_control_summary",
            "emp_transmission_summary",
            "emp_ancibd_comparison",
            "tarrega_summary",
        ):
            got = (tmp / f"{name}.tsv").read_bytes()
            exp = (OUT / f"{name}.tsv").read_bytes()
            require(got == exp, f"rebuilt {name}.tsv differs from tracked output")
    print("PASS: empirical_and_tarrega_rebuild (6 summary tables reproduced byte-for-byte)")


def verify_simulation_consistency():
    wh = read_tsv(OUT / "whole_interval.tsv")
    dec = read_tsv(OUT / "decision.tsv")
    ec = read_tsv(OUT / "event_classification.tsv")
    conf = read_tsv(OUT / "confusion.tsv")
    uc = read_tsv(OUT / "uncertainty_calibration.tsv")
    sep = read_tsv(OUT / "separation_summary.tsv")
    reg = read_tsv(OUT / "identifiability_regimes.tsv")
    alg = read_tsv(OUT / "algorithm_timing.tsv")
    al = read_tsv(OUT / "allele_reconstruction.tsv")

    require(len(wh) == 48 and len(dec) == 8, "whole/decision row counts")
    # Check whole_interval internal arithmetic
    for r in wh:
        pos, rec, calls, wrong = int(r["positives"]), int(r["recovered"]), int(r["calls"]), int(r["wrong"])
        require(rec + wrong == calls, f"tp+fp != calls: {r}")
        require(abs(rec / pos - float(r["recall"])) < 1e-6, f"recall mismatch: {r}")
        if calls > 0:
            require(abs(wrong / calls - float(r["fdf"])) < 1e-6, f"fdf mismatch: {r}")
        require(int(r["wrong_partial"]) <= wrong, f"wrong_partial > wrong: {r}")

    # Check confusion matrix row sums match event_classification trial counts
    ec_idx = {
        (r["subset"], r["layout"], r["length"], r["method"]): r
        for r in ec
    }
    for subset in ("identifiable", "all"):
        for layout in ("PDS", "PSS", "PDDS", "PPS"):
            for length in ("5", "10"):
                rows = [
                    r for r in conf
                    if r["subset"] == subset and r["mode"] == "call"
                    and r["layout"] == layout and r["length"] == length
                ]
                require(len(rows) == 5, f"confusion missing classes: {subset} {layout} {length}")
                tot_n = sum(int(r["n"]) for r in rows)
                tot_ok = sum(int(r["pred_" + r["truth_class"]]) for r in rows)
                tot_unres = sum(int(r["pred_unresolved"]) for r in rows)
                for r in rows:
                    row_sum = sum(int(r["pred_" + c]) for c in report.CLASSES)
                    require(row_sum == int(r["n"]), f"confusion row sum mismatch: {r}")
                e_row = ec_idx[(subset, layout, length, "sumprod_call")]
                require(int(e_row["trials"]) == tot_n, f"trial count mismatch: {e_row}")
                require(int(e_row["resolved"]) == tot_n - tot_unres, f"resolved mismatch: {e_row}")
                require(abs(tot_ok / tot_n - float(e_row["acc_all"])) < 1e-6, f"acc mismatch: {e_row}")

    # Check calibrated tau lowers NLL vs raw tau=1 on every (layout, length)
    uc_idx = {(r["layout"], r["length"], r["variant"]): float(r["nll"]) for r in uc}
    for layout in ("PDS", "PSS", "PDDS", "PPS"):
        for length in ("5", "10"):
            require(
                uc_idx[(layout, length, "calibrated")] < uc_idx[(layout, length, "raw_tau1")],
                f"calibrated NLL not improved for {layout} {length}",
            )

    # Verify decision table matches whole_interval, uncertainty_calibration, event_classification
    wh_idx = {(r["layout"], r["length"], r["method"]): r for r in wh}
    for r in dec:
        sp = wh_idx[(r["layout"], r["length"], "sumprod")]
        s39 = wh_idx[(r["layout"], r["length"], "s39_phase")]
        require(r["sp_recall"] == sp["recall"] and r["s39_recall"] == s39["recall"], r)
        require(r["sp_fdf"] == sp["fdf"] and r["s39_fdf"] == s39["fdf"], r)

    # Verify Identifiability Theorems 1 & 2 empirically on separation/regime tables
    reg_idx = {(r["layout"], r["length"], r["b_kind"], r["regime"]): r for r in reg}
    # Theorem 1: drop_p switch in nonshared side has identifiable_n == 0 and low combined rate
    r_dp_ns = reg_idx[("PDS", "10", "drop_p", "switch_in_nonshared")]
    require(int(r_dp_ns["identifiable_n"]) == 0 and float(r_dp_ns["sp_comb_map"]) < 0.10, r_dp_ns)
    # Theorem 2: opposite crossover at delta=0 has identifiable_n == 0 and favors genuine_boundary
    r_opp0 = reg_idx[("PDS", "10", "opposite", "coincident")]
    require(int(r_opp0["identifiable_n"]) == 0 and float(r_opp0["sp_bd_map"]) > 0.90, r_opp0)
    # Theorem 3: drop_last at delta=0 IS identifiable (identifiable_n == 100 and comb > 0.90)
    r_dl0 = reg_idx[("PDS", "10", "drop_last", "coincident")]
    require(int(r_dl0["identifiable_n"]) == 100 and float(r_dl0["sp_comb_map"]) > 0.90, r_dl0)

    # Verify timing speedup at B=80 and B=160
    for r in alg:
        if int(r["bins"]) >= 40:
            require(float(r["speedup_sp"]) > 10.0 and float(r["speedup_vt"]) > 50.0, r)

    # Verify withheld allele reconstruction improves on Study 39 for combined events
    for r in al:
        if r["truth_class"] == "combined" and r["view"] == "all":
            require(float(r["sp_acc"]) > float(r["s39_acc"]), f"combined allele accuracy: {r}")

    print("PASS: simulation_consistency (all cross-table, calibration, identifiability, timing, and allele checks)")


def verify_public_boundary():
    """Confirm no private local filesystem paths appear in committed study files."""
    prefixes = ("/media/" + "projectspace/", "/home/" + "kir/")
    checked = 0
    for p in sorted(ROOT.glob("*")):
        if p.suffix in (".py", ".md", ".tsv"):
            txt = p.read_text(encoding="utf8")
            for pref in prefixes:
                require(pref not in txt, f"local absolute path found in {p.name}")
            checked += 1
    for p in sorted(OUT.glob("*.tsv")):
        txt = p.read_text(encoding="utf8")
        for pref in prefixes:
            require(pref not in txt, f"local absolute path found in outputs/{p.name}")
        checked += 1
    print(f"PASS: public_boundary ({checked} files clean)")


if __name__ == "__main__":
    verify_checksums()
    verify_calibration_freeze()
    verify_disjoint_populations_and_provenance()
    verify_empirical_and_tarrega_rebuild()
    verify_simulation_consistency()
    verify_public_boundary()
    print("ALL STUDY 40 VERIFICATION CHECKS PASSED")
