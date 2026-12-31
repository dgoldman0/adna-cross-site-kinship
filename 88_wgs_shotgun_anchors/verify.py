#!/usr/bin/env python3
"""Standalone offline standard-library verifier for Study 88 Phase 0 outputs."""
import csv
from hashlib import sha256
from math import isclose
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
DEFAULT_OUT = ROOT / "outputs"

EXPECTED_DESIGN_SHA = "ac995f717bbd2f47fc9a873b4e6aa4043b2e35891a4fbf562b250dd6fbee43ba"

EXPECTED_OUTPUT_SHAS = {
    "cohort_qc.tsv": (19, "689f176f5ca89c76555d44608e1c0dab85adf008eb3aee6f04653f150c5d0d57"),
    "controls.tsv": (6, "b9d7d7430d0fc2224d5d10b725cb35f1ceead730a9c733bf640837bef517497e"),
    "decision.tsv": (15, "d6edf5d218b5ef61ef781ea8a4caf97dd5730baf4adc2e10cd1e4de2d22540e7"),
    "density_census.tsv": (30, "9516003328a318f8f0632c49e8b9db3ddc6610deb7428b81d945320933b47d7a"),
    "locus_benchmark.tsv": (19250, "bd34ab6212ad19154a4ea4e8f4e37e5b24254d28ac6fe764e5f555868071e805"),
    "person_benchmark.tsv": (27008, "cc178b91201cdd5454a89d8eb8cbd60c77d48144d6e9a2a2688d4fa611777014"),
    "sampling_and_decomp.tsv": (50, "2fa94d67b01990860b34382aeacb35d3b8a5938b87d9f263a037d4d4b69208c7"),
    "sensitivity.tsv": (268, "d377d40980ecb5b6cad19f21dd96084ab88d1aee455ee1c643bf8e0a1d54bb58"),
    "sister_spillover.tsv": (32, "f8869a3c68086525ef20b4eccfd80f6a91b61f7d229d46dd2e8dd370d911bb33"),
}

FORBIDDEN_SUBSTRINGS = (
    "/media/" + "projectspace/dna-analysis",
    "/media/" + "projectspace/jewish-genetics",
    "/home/" + "kir/",
)


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def load_tsv(path: Path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify_inputs():
    inp_path = ROOT / "outputs" / "inputs.tsv"
    check(inp_path.is_file(), f"Missing {inp_path}")
    rows = load_tsv(inp_path)
    check(len(rows) == 14, f"Expected 14 input rows, got {len(rows)}")
    design_rows = [r for r in rows if r["input"] == "88_wgs_shotgun_anchors/DESIGN.md"]
    check(len(design_rows) == 1, "Missing DESIGN.md entry in inputs.tsv")
    actual_design_sha = file_sha256(ROOT / "DESIGN.md")
    check(
        actual_design_sha == EXPECTED_DESIGN_SHA == design_rows[0]["sha256"],
        f"DESIGN.md SHA mismatch: file={actual_design_sha}, inputs={design_rows[0]['sha256']}",
    )


def verify_hashes(out_dir: Path, check_hashes: bool):
    for name, (exp_rows, exp_sha) in EXPECTED_OUTPUT_SHAS.items():
        p = out_dir / name
        check(p.is_file(), f"Missing output table: {p}")
        rows = load_tsv(p)
        check(len(rows) == exp_rows, f"{name}: expected {exp_rows} rows, got {len(rows)}")
        if check_hashes:
            got_sha = file_sha256(p)
            check(got_sha == exp_sha, f"{name} SHA mismatch: got {got_sha}, expected {exp_sha}")


def verify_cohort_qc(out_dir: Path):
    rows = load_tsv(out_dir / "cohort_qc.tsv")
    kin = [r for r in rows if r["category"] == "kinship_guard"]
    check(len(kin) == 6, f"Expected 6 kinship_guard rows, got {len(kin)}")
    for r in kin:
        v = float(r["value"])
        check(0.5 < v < 0.85, f"Kinship guard failed on {r['metric']}: max_ibs={v}")
    census = [r for r in rows if r["category"] == "site_census"]
    check(len(census) == 4, f"Expected 4 chromosome site_census rows, got {len(census)}")
    total_rare_tv = sum(int(float(r["value"])) for r in census)
    check(total_rare_tv == 512192, f"Unexpected total rare TV count: {total_rare_tv}")
    total_blocks = 0
    for r in census:
        parts = dict(kv.split("=") for kv in r["note"].split(";"))
        total_blocks += int(parts["valid_0.5cM_blocks"])
    check(total_blocks == 698, f"Expected 698 valid 0.50 cM blocks, got {total_blocks}")


def verify_controls(out_dir: Path):
    rows = load_tsv(out_dir / "controls.tsv")
    expected_names = {
        "CTRL_POS_SELF_THIN_0.25x",
        "CTRL_POS_SELF_THIN_0.5x",
        "CTRL_POS_LONG_TRACTS",
        "CTRL_NEG_PERM",
        "CTRL_NEG_SISTER_SPILLOVER",
        "CTRL_NEG_TRANSITION_DAMAGE",
    }
    by_name = {r["control"]: r for r in rows}
    check(set(by_name) == expected_names, f"Unexpected controls: {set(by_name)}")
    for name, r in by_name.items():
        check(r["pass"] == "1", f"Control failed: {name} ({r['note']})")
    perm_auc = float(by_name["CTRL_NEG_PERM"]["value"])
    check(0.42 <= perm_auc <= 0.58, f"Permuted AUROC out of bounds: {perm_auc}")
    tv_delta = float(by_name["CTRL_NEG_TRANSITION_DAMAGE"]["value"])
    check(isclose(tv_delta, 0.0, abs_tol=1e-9), f"TV deamination delta non-zero: {tv_delta}")
    long_auprc = float(by_name["CTRL_POS_LONG_TRACTS"]["value"])
    check(long_auprc >= 0.85, f"Long tract positive control AUPRC too low: {long_auprc}")


def verify_decision_and_cross_tables(out_dir: Path):
    dec = load_tsv(out_dir / "decision.tsv")
    locus = load_tsv(out_dir / "locus_benchmark.tsv")
    person = load_tsv(out_dir / "person_benchmark.tsv")

    l_idx = {
        (r["regime"], r["target_pop"], r["draw"], r["depth"], r["noise"], r["k"], r["method"]): r
        for r in locus
    }
    p_idx = {
        (r["regime"], r["target_pop"], r["draw"], r["depth"], r["noise"], r["k"], r["method"]): r
        for r in person
    }

    reg_map = {
        "R1_FIN": ("R1_FIN", "FIN"),
        "R2_CLM_PUR": ("R2_PEL", "CLM_PUR"),
        "R3_Bot_g50": ("R3_Bottlenecked_Founder", "g50"),
        "R3_Diff_g50": ("R3_Diffuse_EAS", "g50"),
    }

    g1_primary = {}
    g2_by_noise = {}
    g3_phase = []
    g3_sens = []
    verdict_row = None

    for r in dec:
        gate = r["gate"]
        if gate == "VERDICT":
            verdict_row = r
            continue
        reg_key, pop_key = reg_map[r["regime"]]
        val_a = float(r["val_a"])
        val_b = float(r["val_b"])
        diff = float(r["diff"])
        ci_lo = float(r["ci_lo"])
        auprc_a = float(r["auprc_a"])
        auprc_b = float(r["auprc_b"])
        auprc_diff = float(r["auprc_diff"])
        passed = int(r["passed"])

        if gate == "G1":
            la = l_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "8", "WGS_Unphased_Hard2")]
            lb = l_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "8", "1240K_Block_Hard2")]
            check(isclose(val_a, float(la["recall_fdr05"]), abs_tol=2e-6), f"G1 val_a mismatch on {r['regime']}")
            check(isclose(val_b, float(lb["recall_fdr05"]), abs_tol=2e-6), f"G1 val_b mismatch on {r['regime']}")
            check(isclose(diff, val_a - val_b, abs_tol=2e-6), "G1 diff mismatch")
            exp_pass = int((diff >= 0.20 or (val_b < 0.10 and val_a >= 3.0 * max(val_b, 0.01))) and ci_lo > 0.0)
            check(passed == exp_pass, f"G1 pass mismatch on {r['regime']}: got {passed}, exp {exp_pass}")
            if r["regime"] in ("R1_FIN", "R2_CLM_PUR", "R3_Bot_g50"):
                g1_primary[r["regime"]] = passed
        elif gate == "G2":
            noise = r["comparison"].split("0.25x_")[1]
            la = l_idx[(reg_key, pop_key, "0", "0.25x", noise, "8", "WGS_Unphased_Hard2")]
            lb = l_idx[(reg_key, pop_key, "0", "0.25x", noise, "8", "WGS_SingleRareTV")]
            check(isclose(val_a, float(la["recall_fdr05"]), abs_tol=2e-6), f"G2 val_a mismatch {r['regime']} {noise}")
            check(isclose(val_b, float(lb["recall_fdr05"]), abs_tol=2e-6), f"G2 val_b mismatch {r['regime']} {noise}")
            exp_pass = int((diff >= 0.15 or auprc_diff >= 0.15) and ci_lo > 0.0)
            check(passed == exp_pass, f"G2 pass mismatch {r['regime']} {noise}")
            g2_by_noise.setdefault(noise, []).append(passed)
        elif gate == "G3_phase":
            la = l_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "8", "WGS_Unphased_Hard2")]
            lb = l_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "8", "WGS_Phased_Hard2")]
            check(isclose(auprc_a, float(la["auprc"]), abs_tol=2e-6), "G3_phase auprc_a mismatch")
            check(isclose(auprc_b, float(lb["auprc"]), abs_tol=2e-6), "G3_phase auprc_b mismatch")
            ratio = auprc_a / auprc_b
            check(passed == (1 if ratio >= 0.80 else 0), "G3_phase pass mismatch")
            g3_phase.append(passed)
        elif gate == "G3_sens":
            pa = p_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "8", "WGS_Unphased_Hard2")]
            pb = p_idx[(reg_key, pop_key, "0", "0.25x", "err_0.5%", "4", "WGS_Unphased_Hard2")]
            check(isclose(val_a, float(pa["tpr_fpr05"]), abs_tol=2e-6), "G3_sens K8 mismatch")
            check(isclose(val_b, float(pb["tpr_fpr05"]), abs_tol=2e-6), "G3_sens K4 mismatch")
            check(passed == (1 if val_a >= 0.25 else 0), "G3_sens pass mismatch")
            g3_sens.append(passed)

    g1_ok = sum(g1_primary.values()) >= 2
    g2_ok = sum(1 for v in g2_by_noise.values() if any(v)) >= 2
    g3_ok = all(g3_phase) and all(g3_sens)
    check(verdict_row is not None, "Missing VERDICT row")
    check((not g1_ok) and (not g2_ok) and g3_ok, f"Unexpected gate states: G1={g1_ok} G2={g2_ok} G3={g3_ok}")
    check(verdict_row["comparison"] == "NO_GO" and verdict_row["passed"] == "0", "Expected VERDICT = NO_GO")


def verify_physical_invariants(out_dir: Path):
    dens = load_tsv(out_dir / "density_census.tsv")
    for reg in ("R1_FIN", "R2_PEL", "R3_EAS"):
        r05 = [r for r in dens if r["regime"] == reg and r["mut_class"] == "TV_only"
               and isclose(float(r["af_bg_max"]), 0.005) and isclose(float(r["block_cm"]), 0.5)][0]
        check(float(r05["density_ratio_wgs_vs_1240k"]) > 100.0, f"Expected >100x WGS site gain in {reg}")
        check(float(r05["per_hap_mean"]) < 2.5, f"Expected <2.5 rare TVs/hap in 0.5 cM for {reg}")

    sens = load_tsv(out_dir / "sensitivity.tsv")
    s_idx = {(r["regime"], r["setting"], r["depth"], r["noise"], r["method"]): float(r["recall_fdr05"]) for r in sens}
    check(s_idx[("R3_Bot_g50", "2.00cM_TVplusTS_af0.5pct", "modern_diploid", "clean", "WGS_Unphased_Hard2")] > 0.85,
          "Expected >85% modern 2.0 cM TV+TS recall on R3_Bot_g50")
    check(s_idx[("R2_CLM_PUR", "2.00cM_TVplusTS_af0.5pct", "modern_diploid", "clean", "WGS_Shared2_Hard2")] > 0.80,
          "Expected >80% modern 2.0 cM TV+TS Shared2 recall on R2_CLM_PUR")
    check(s_idx[("R3_Bot_g50", "2.00cM_TVplusTS_af0.5pct", "0.25x", "err_0.5%", "WGS_Unphased_Hard2")] > 0.35,
          "Expected >35% 0.25x 2.0 cM TV+TS recall on R3_Bot_g50")

    spill = load_tsv(out_dir / "sister_spillover.tsv")
    sp0 = {(r["bg_filter"], r["method"]): float(r["chb_sister_fpr"])
           for r in spill if r["draw"] == "0" and r["depth"] == "0.25x" and r["noise"] == "err_0.5%"}
    check(isclose(sp0[("EUR_AFR", "WGS_Unphased_Hard2")], 1.0), "Expected 100% CHB spillover without EAS outgroup")
    check(sp0[("EUR_AFR_EAS", "WGS_Unphased_Hard2")] <= 0.15, "Expected <=15% CHB spillover with EAS outgroup")
    check(isclose(sp0[("EUR_AFR_EAS", "WGS_Shared2_Hard2")], 0.0), "Expected 0% Shared2 CHB spillover with EAS outgroup")

    decomp = load_tsv(out_dir / "sampling_and_decomp.tsv")
    for draw in ("0", "1"):
        vals = [
            float(r["frac_blocks_ibd05"])
            for r in sorted(
                [x for x in decomp if x["regime"] == "R2_PEL" and x["draw"] == draw
                 and x["stratum"] == "ADMIX_AMR_modern_diploid_clean"],
                key=lambda x: int(x["k"]),
            )
        ]
        check(len(vals) == 5 and all(vals[i] < vals[i + 1] for i in range(4)),
              f"R2_PEL IBD coverage not strictly increasing with K in draw {draw}: {vals}")


def verify_no_private_paths():
    exts = {".py", ".c", ".sh", ".md", ".tsv"}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or p.suffix not in exts or "__pycache__" in p.parts:
            continue
        text = p.read_text(encoding="utf8", errors="ignore")
        for bad in FORBIDDEN_SUBSTRINGS:
            check(bad not in text, f"Forbidden private path '{bad}' found in {p}")


def main():
    args = sys.argv[1:]
    allow_new_hash = "--allow-new-hash" in args
    pos_args = [a for a in args if not a.startswith("--")]
    out_dir = Path(pos_args[0]).resolve() if pos_args else DEFAULT_OUT

    verify_inputs()
    verify_hashes(out_dir, check_hashes=not allow_new_hash)
    verify_cohort_qc(out_dir)
    verify_controls(out_dir)
    verify_decision_and_cross_tables(out_dir)
    verify_physical_invariants(out_dir)
    verify_no_private_paths()
    print(f"Study 88 Phase 0 verification PASSED ({out_dir}): 9/9 tables, 6/6 controls, VERDICT=NO_GO, 0 private paths.")


if __name__ == "__main__":
    main()
