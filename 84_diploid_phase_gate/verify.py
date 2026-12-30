"""Standalone standard-library verifier for Study 84 (Diploid Phase Gate)."""

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REQUIRED_OUTPUTS = [
    "decision.tsv",
    "inputs.tsv",
    "m1_dst_shrinkage.tsv",
    "m1_error_model.json",
    "m1_genotype.tsv",
    "m1_panel_stability.tsv",
    "m1_phase.tsv",
    "m1_phase_bins.tsv",
    "m1_prep.tsv",
    "m1_ranking.tsv",
    "m1_reversals.tsv",
    "m2_calibration.tsv",
    "m2_per_sample.tsv",
    "m2_samples.tsv",
    "timing.tsv",
    "transfer_contrasts.tsv",
    "transfer_hashes.tsv",
    "transfer_limits.tsv",
    "transfer_performance.tsv",
    "transfer_scores.tsv",
    "transfer_unphased_decomp.tsv",
]


def read_tsv(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(out_dir):
    out_dir = Path(out_dir)
    for fn in REQUIRED_OUTPUTS:
        p = out_dir / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing output {p}"

    # 1. Verify pinned repository input hashes
    inputs = {r["input"]: r["sha256"] for r in read_tsv(out_dir / "inputs.tsv")}
    repo_pins = [
        "84_diploid_phase_gate/DESIGN.md",
        "84_diploid_phase_gate/sim_segs.cpp",
        "81_mesoscale_pattern_affinity/outputs/donors.tsv",
        "73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv",
        "83_imputed_regional_affinity/outputs/archive.tsv",
    ]
    for rel in repo_pins:
        assert rel in inputs, f"Missing input pin {rel}"
        actual = sha256(BASE / rel)
        assert actual == inputs[rel], f"Hash mismatch for {rel}: {actual} != {inputs[rel]}"

    # 2. Verify M1 preparation invariants (4 chroms, crossover rates, nested depths)
    m1_prep = read_tsv(out_dir / "m1_prep.tsv")
    assert [int(r["chr"]) for r in m1_prep] == [19, 20, 21, 22]
    for r in m1_prep:
        m_len, xo = float(r["map_morgan"]), float(r["mean_xo"])
        assert abs(xo - m_len) < 0.02, f"Crossover drift on chr{r['chr']}: {xo} vs {m_len}"
        assert float(r["dp_4x"]) > float(r["dp_2x"]) > float(r["dp_1x"]) > float(r["dp_05x"]) > 0.45

    # 3. Verify M2 sample accounting (15 independent retained components >= 2.0x)
    m2_s = read_tsv(out_dir / "m2_samples.tsv")
    assert len(m2_s) == 15
    assert len({r["component"] for r in m2_s}) == 15
    assert len({r["sample"] for r in m2_s}) == 15
    for r in m2_s:
        assert float(r["dp_full"]) >= 2.0
        assert float(r["dp_full"]) >= float(r["dp_2x"]) >= float(r["dp_1x"]) >= float(r["dp_05x"])

    # 4. Verify timing covers exact 7,256 GLIMPSE2 runs
    timing = read_tsv(out_dir / "timing.tsv")
    total_runs = sum(int(r["n_runs"]) for r in timing)
    assert total_runs == 7256, f"Expected 7256 GLIMPSE2 runs, got {total_runs}"

    # 5. Verify positive control (true_phase matches Study 82 exact +17.1875 pp) and shuffle null
    contrasts = {(r["view"], r["target"], r["method"], r["baseline"]): r
                 for r in read_tsv(out_dir / "transfer_contrasts.tsv")}
    tp = contrasts[("true_phase", "corridor", "changing", "sites")]
    assert abs(float(tp["gain"]) - 0.171875) < 1e-6, f"Positive control mismatch: {tp['gain']}"
    assert float(tp["low"]) > 0.10

    dst = {(r["depth"], r["panel"], int(r["shuffled"])): r for r in read_tsv(out_dir / "m1_dst_shrinkage.tsv")}
    for d, p in [("1allele", "include"), ("2.0x", "include"), ("2.0x", "omit")]:
        assert abs(float(dst[(d, p, 1)]["r_unphased"])) < 0.05, f"Shuffled unphased null failed: {d} {p}"

    # 6. Verify error model JSON integrity and consistency with tables
    em = json.loads((out_dir / "m1_error_model.json").read_text())
    assert len(em) == 10
    for key, rec in em.items():
        conf = rec["conf_3x3"]
        assert len(conf) == 3 and all(len(row) == 3 for row in conf)
        for row in conf:
            assert abs(sum(row) - 1.0) < 1e-6 and all(0.0 <= v <= 1.0 for v in row)
        assert 0.0 <= rec["gamma_extra"] <= 1.0
        assert rec["sigma_extra"] >= 0.0

    # 7. Independently recompute decision.tsv and verify exact match
    limits = {(r["view"], r["target"], r["method"]): float(r["rate"])
              for r in read_tsv(out_dir / "transfer_limits.tsv")}
    m1_stab = {r["depth"]: float(r["inc_omit_dhet_conc"])
               for r in read_tsv(out_dir / "m1_panel_stability.tsv")}
    m2_cal = {(r["stratum"], r["depth"]): float(r["inc_omit_dhet_conc"])
              for r in read_tsv(out_dir / "m2_calibration.tsv")}
    dec_rows = read_tsv(out_dir / "decision.tsv")
    assert len(dec_rows) == 5
    any_go = False
    for row in dec_rows[:4]:
        d = row["depth"]
        c1 = True
        for p in ("include", "omit"):
            v = f"geno_switch_shrink_{d}_{p}"
            c = contrasts[(v, "corridor", "changing", "sites")]
            if not (float(c["gain"]) >= 0.05 and float(c["low"]) > 0.0
                    and limits[(v, "corridor", "changing")] <= 0.05
                    and limits[(v, "corridor", "sites")] <= 0.05):
                c1 = False
        c2 = all(float(dst[(d, p, 0)]["r_centered"]) >= 0.50 and float(dst[(d, p, 0)]["beta_signal"]) >= 0.35
                 for p in ("include", "omit"))
        m2_d = "full" if d == "4.0x" else d
        c3 = (m2_cal[("all", m2_d)] >= 0.75 and m2_cal[("prehistoric_we", m2_d)] >= 0.70
              and m2_cal[("non_eur_steppe", m2_d)] >= 0.70
              and (m1_stab[d] - m2_cal[("all", m2_d)]) <= 0.10)
        assert int(row["c1_pass"]) == int(c1)
        assert int(row["c2_pass"]) == int(c2)
        assert int(row["c3_pass"]) == int(c3)
        expected = "GO" if (d != "4.0x" and c1 and c2 and c3) else ("DIAGNOSTIC_4X" if d == "4.0x" else "NO_GO")
        assert row["verdict"] == expected, (d, row["verdict"], expected)
        if expected == "GO":
            any_go = True
    assert dec_rows[4]["depth"] == "OVERALL_GATE"
    assert dec_rows[4]["verdict"] == ("GO" if any_go else "NO_GO")

    # 8. Check figure and public-data hygiene
    fig = HERE / "figures" / "phase_gate.png"
    assert fig.is_file() and fig.stat().st_size > 20_000, f"Missing or tiny figure {fig}"
    forbidden = ("/media/projectspace/dna-analysis", "/home/kir/jewish-genetics", "/media/projectspace/jewish-genetics")
    for path in sorted(HERE.glob("*.py")) + sorted(HERE.glob("*.md")) + sorted(HERE.glob("*.sh")):
        if path.name == "verify.py":
            continue
        text = path.read_text()
        for bad in forbidden:
            assert bad not in text, f"Private/hardcoded path {bad} in {path.name}"

    print(
        f"Study 84 verification PASSED: {len(REQUIRED_OUTPUTS)} output files, "
        f"{total_runs} GLIMPSE2 runs, 15 M2 components, verdict={dec_rows[4]['verdict']}."
    )


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
    verify(target)
