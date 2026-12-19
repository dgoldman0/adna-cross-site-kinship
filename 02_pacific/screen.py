"""Run the pinned Viking Stage 2 in isolated directories and export uncapped audits."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys

from prepare import PILOT, SNP, WORK, digest, read

PILOT_HASH = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
RUNS = {"early": ("early", 50), "late": ("late", 50), "early20": ("early", 20)}

# Save uncensored overlap counts, including pairs too sparse for a score.
AUDIT = """
    np.savez(OUT / "pairs.npz", i=iu, j=ju, all=ov_all[iu, ju], tv=ov_tv[iu, ju],
             cross=is_xsite, long=is_long, background=bg_mask, distance=d_pair,
             markers=H_s.size, transversions=aut_tv.sum())
    if not bg_mask.any():
        print("No calibration pairs")
        return
"""
SCORES = """
    assert np.isfinite(z_a_xv).all() and np.isfinite(z_t_xv).all()
    np.savez(OUT / "z.npz", index=xsite_valid_k, z=z_a_xv, ztv=z_t_xv,
             r=rdca_xv, rtv=rdct_xv, median=rdc_med_a, median_tv=rdc_med_t,
             scale=z_scale_a, scale_tv=z_scale_t)
"""
CONTROLS = """
    for ma, mb in published:
        i, j = mid_to_prim[ma], mid_to_prim[mb]
        if ov_all[i, j] >= 3000 and ov_tv[i, j] >= 600:
            add_pair(i, j, "S1Q_KIN")
"""


def instrument(source, floor, published, followup=None):
    """Check each insertion against a fixed revision. Never edit the pilot on disk."""
    def replace(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError(f"Unexpected Stage 2 source near {old}")
        source = source.replace(old, new)

    replace("n_call >= 50", f"n_call >= {floor}")
    replace('row["is_dmg_restricted"] = ', 'row["is_dmg_restricted"] = bool(int(row["damage"])) or ')
    replace("    rdc_med_a = ", AUDIT + "    rdc_med_a = ")
    replace("    both_dmg_xv = ", SCORES + "    both_dmg_xv = ")
    checks = f"    published = {published!r}\n" + CONTROLS
    if followup is not None:
        checks += """
    for i, j in followup:
        if ov_all[i, j] >= 3000 and ov_tv[i, j] >= 600:
            add_pair(i, j, "PAIRED_CHECK")
    for k in np.flatnonzero(both_prim & is_within & valid_pair):
        i, j = int(iu[k]), int(ju[k])
        if roster[i]["period"] != roster[j]["period"]:
            add_pair(i, j, "LOCAL_TIME_CHECK")
""".replace("in followup:", f"in {followup!r}:")
    replace("    # Trigger 0 ", checks + "    # Trigger 0 ")
    replace('    write_tsv(OUT / "qc_gates.tsv",',
            '    write_tsv(OUT / "scored.tsv", scored_rows)\n    write_tsv(OUT / "qc_gates.tsv",')
    replace("    aadr_fam_pairs = parse_aadr_rel_pairs(roster)",
            """    aadr_fam_pairs = parse_aadr_rel_pairs(roster)
    with (OUT / "aadr_pairs.tsv").open("w") as af:
        for ma, mb in sorted(aadr_fam_pairs):
            print(ma, mb, sep="\\t", file=af)""")
    return source


def run(name, pilot, snp):
    period, floor = RUNS[name]
    roster = [r for r in read("roster.tsv") if r["period"] == period]
    published = [(r["master1"], r["master2"]) for r in read("published_controls.tsv")
                 if r["period"] == period]
    execute(name, pilot, snp, roster, published, floor, WORK / f"{period}.npz")


def execute(name, pilot, snp, roster, published, floor, panel, followup=None):
    folder = WORK / name
    folder.mkdir(parents=True, exist_ok=True)
    if digest(pilot) != PILOT_HASH:
        raise ValueError("Use the Stage 2 source from b33aee7")
    with (folder / "roster.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=roster[0], delimiter="\t")
        w.writeheader()
        w.writerows(roster)
    code = instrument(pilot.read_text(), floor, published, followup)
    engine = folder / "engine.py"
    engine.write_text(code)
    env = dict(os.environ, VIKING_NPZ=str(panel),
               VIKING_ROSTER=str(folder / "roster.tsv"), AADR_2M_SNP=str(snp.resolve()),
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    print(f"{name} with {floor} calls per SNP", flush=True)
    with (folder / "engine.log").open("w") as log:
        subprocess.run([sys.executable, "-u", str(engine)], cwd=folder, env=env,
                       stdout=log, check=True)
    for line in (folder / "engine.log").read_text().splitlines():
        if line.startswith(("Loaded roster", "Retained polymorphic", "Double-centered", "Empirical Z",
                            "Total unique", "  [CHECK", "  [PASS", "  [INFO", "No calibration", "Total Stage")):
            print(line, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="public input directory")
    parser.add_argument("--pilot", type=Path, default=PILOT)
    parser.add_argument("--run", choices=RUNS, help="default is all, sequentially")
    args = parser.parse_args()
    if digest(args.folder / SNP) != next(r["sha256"] for r in read("inputs.tsv") if r["input_id"] == SNP):
        raise ValueError("The SNP map differs from the one used to prepare the panels")
    for label in ([args.run] if args.run else RUNS):
        run(label, args.pilot, args.folder / SNP)
