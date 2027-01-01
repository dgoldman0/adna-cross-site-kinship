"""Recount claims that cross table, study or archive boundaries. No fitting or scoring."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEVANT = ("syr013.SG", "R3359.SG", "I11095.AG", "HGDP00649.DG")


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: expected {expected!r}, found {actual!r}")


def table(study, name, subdir=""):
    folder, = ROOT.glob(f"{study}_*")
    path = folder / subdir / "outputs" / (name + ".tsv")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def one(rows, **filters):
    result, = [r for r in rows if all(r[k] == v for k, v in filters.items())]
    return result


def fields(row, names, cast=int):
    return tuple(cast(row[k]) for k in names.split())


def carpathian():
    people = table(37, "people")
    qc = table(37, "stage3_bam_imputation_qc")
    for person, sex, dates in [("CGG_2_018927.SG", "F", (800, 950, 958)),
                               ("MGS231.AG", "M", (650, 800, 725))]:
        r = one(people, genetic_id=person)
        check(person, (r["sex"], fields(r, "early late mean_ce", float)), (sex, dates))
        check(person, one(qc, sample_id=r["master_id"])["inferred_sex"], sex)
    r = one(table(37, "stage3_validation_summary"), pair="CGG_2_018927 x MGS231")
    check("Study 37", fields(r, "ancibd_sum_ge8_cm ancibd_n_ge8 ancibd_n_chrs_ge8 "
                            "uhmm_total_ibd_ge8_cm best_degree_post raw_in_ibs0_2x raw_out_ibs0_2x",
                            float), (379.5, 14, 13, 380.04, .8832, .03571, .09923))
    check("degree", r["best_degree"], "Degree_4")
    other = one(table(57, "deep_dive/deepdive_local_sensitivity"), local_pool="central_eu",
                a="CGG_2_018917.SG", b="MGS054.AG")
    check("Study 57", fields(other, "peers_selected total_4way_cm", float), (30, 144.31))


def levant():
    dates = table(71, "unified_historical_profiles")
    intervals = ("665-766", "680-827", "1400-1700", "1176-1264")
    for person, interval in zip((*LEVANT[:3], "R3361.SG"), intervals):
        check(person, one(dates, genetic_id=person)["date_raw"].split()[0], interval)
    calls = [r for r in table(52, "stage2_ancibd_tracts_ge4cm")
             if r["ch"] == "15" and r["passes_snp_cm_220"] == "1" and float(r["len_cm"]) >= 4
             and {r["iid1"], r["iid2"]} <= set(LEVANT)
             and int(r["StartBP"]) <= 47_100_000 and int(r["EndBP"]) >= 42_200_000]
    expected = {frozenset(pair) for pair in combinations(LEVANT, 2)} - {frozenset(LEVANT[2:])}
    check("Study 52 pairs", Counter(frozenset((r["iid1"], r["iid2"])) for r in calls),
          Counter(expected))
    check("modern panel", {r[f"pop{i}"] for r in calls for i in (1, 2)
                           if r[f"iid{i}"] == LEVANT[3]}, {"Mod_BedouinB"})
    check("intersection", (max(int(r["StartBP"]) for r in calls),
                           min(int(r["EndBP"]) for r in calls)), (42765624, 47119751))


def imputed_copies(path):
    import h5py
    import numpy as np

    check("Study 52 input", sha256(path.read_bytes()).hexdigest(),
          "07d47e8884dc160458ce44bb2f3e7a9e50ce6270893d170829348ba0f112b2d0")
    with h5py.File(path, "r") as f:
        ids = list(f["samples"].asstr()[:])
        bp = f["variants/POS"][:]
        use = (bp >= 42_200_000) & (bp <= 47_100_000)
        gt = f["calldata/GT"][use, :, :][:, [ids.index(key) for key in LEVANT], :]
    check("complete sites", (gt.shape, bool(np.isin(gt, [0, 1]).all())), ((1423, 4, 2), True))
    pairs = {(i, j): (gt[:, i, :, None] != gt[:, j, None, :]).sum(axis=0)
             for i, j in combinations(range(4), 2)}
    check("pairwise minima", [int(m.min()) for m in pairs.values()], [147, 129, 157, 128, 180, 106])
    best = [v for v in product(range(2), repeat=4)
            if all(m[v[i], v[j]] == m.min() for (i, j), m in pairs.items())]
    check("joint minima", best, [(1, 0, 0, 1)])
    print("Study 52: six mismatch rankings on 1,423 imputed sites agree.")


def family():
    multi = table(63, "arm_b_multichr_carriers")
    check("Study 63 distinct people", len({r["target_master_id"] for r in multi}), 63)
    check("multi-chromosome matches", Counter(r["panel"] for r in multi if int(r["n_chroms"]) >= 2),
          {"pontic_volga_steppe_ba": 51, "central_europe_steppe_ba": 6,
           "xinjiang": 5, "iron_age_nw_europe": 1})
    markers = table(63, "marker_availability", "paternal_chr2")
    for window, counts in [("96-100", (1469, 2, 0)), ("100-104", (1304, 152, 58))]:
        check(window, fields(one(markers, window=window, kind="all"),
                             "father_hom father_het both_het"), counts)
    peer = one(table(63, "comparisons", "asparn_schletz"), comparison="core", pool="primary")
    check("Asparn-Schletz", fields(peer, "wins usable"), (25, 45))
    check("Asparn-Schletz criterion", peer["criterion"], "unmet")


def phase():
    cores = table(70, "p2_cores")
    segments = table(70, "p2_segments")
    for modern, cm, counts in [("HGDP01197.DG", 7.12, (268, 0, 45, 17, 20)),
                               ("HGDP01196.DG", 6.96, (269, 0, 44, 12, 21))]:
        r = one(cores, ancient="HuaqiaoNL26", modern=modern)
        check(modern, fields(r, "tv_hom tv_opp tv_het ref_tv_best core_tv_best"), counts)
        s = one(segments, **{k: r[k] for k in ("ancient", "modern", "chrom", "lo_bp", "hi_bp")})
        check(modern, round(float(s["cm"]), 2), cm)
    locus = one(table(70, "p2_loci"), ancient="EPS001", modern="HGDP00868.DG", chrom="8")
    check("EPS001 phase", fields(locus, "tv_het ref_tv_best core_tv_best"), (43, 4, 16))
    check("EPS001 focal overlap", [s for s in segments if all(s[k] == locus[k] for k in
          ("ancient", "modern", "chrom")) and int(s["lo_bp"]) <= int(locus["hi_bp"])
          and int(s["hi_bp"]) >= int(locus["lo_bp"])], [])
    pairs = [r for r in table(70, "p2_genome_pairs") if r["ancient"] == "EPS001" and r["eligible"] == "1"]
    check("Americas", sum(r["panel"] == "Americas" for r in pairs), 64)
    check("8 cM carriers", Counter(r["panel"] for r in pairs if int(r["n8"])), {"Americas": 20})
    check("8 cM calls", sum(int(r["n8"]) for r in pairs), 27)


def patterns():
    regional = table(73, "regional_mini_y_catalog")
    tier = [r for r in regional if r["regional_tier"] == "tier1_mini_y"]
    for rows, counts in [(regional, (452, 11)), (tier, (123, 8))]:
        check("states and regions", (len({r["hap_id"] for r in rows}),
                                     len({r["peak_region"] for r in rows})), counts)
    clusters = Counter(r["cluster_id"] for r in tier)
    check("first-tier clusters", len(clusters), 122)
    check("two states", [k for k, n in clusters.items() if n > 1], ["rcl_8473ad3319a0b995"])

    definitions = [r for r in table(74, "module2_biography_dissolution")
                   if r["pattern_id"].startswith("hpat_")]
    check("definitions", len({r["pattern_id"] for r in definitions}), 28)
    active = [r for r in definitions if int(r["n_pc_parent_ge2"]) > 0]
    check("parent carriers", Counter(r["scope"] for r in active), {"Global": 8, "WestEurasia": 1})
    check("West Eurasian definition", one(active, scope="WestEurasia")["pattern_id"], "hpat_685c92bd9ef3")
    keys = ("n_pc_parent_ge2 pc_child_stays_ge2 pc_ret_num_ge2 pc_ret_den_ge2 "
            "trio_both_ch_ge2 trio_both_ge2 trio_mix_ch_ge2 trio_mix_ge2 sib_disc_ge2 sib_any_ge2")
    check("Study 74 pooled counts", tuple(sum(int(r[k]) for r in definitions) for k in keys.split()),
          (554, 271, 506, 1587, 21, 26, 24, 90, 525, 831))

    summary = table(75, "group_meta_summary")
    for metric, values in [("lc_all_post", (10, .1278, .00438)),
                           ("lc_onecomp_post", (9, .0322, .61507))]:
        r = one(summary, group="Patrilocal_10_controls", metric=metric)
        check(metric, fields(r, "n_sites ivw_beta ivw_p", float), values)

    trajectory = table(76, "trajectory")
    for generation, values in [("10", (21.74479167, .009808)), ("14", (23.54947917, .00071041))]:
        r = one(trajectory, contrast="wide", arm="isolated_to_open", group="all", generation=generation)
        check(generation, fields(r, "complete excess", float), values)
    for method, count in [("pattern", 21), ("ancestry_pc", 255)]:
        r = one(table(76, "detection"), contrast="wide", arm="isolated_to_open", view="sparse",
                method=method)
        check(method, fields(r, "by10 n"), (count, 256))


def anchors():
    rows = table(88, "decision")
    changes = []
    for r in rows:
        if r["gate"] != "G1":
            continue
        a, b, lower = fields(r, "val_a val_b ci_lo", float)
        absolute = a - b >= .20
        recorded = lower > 0 and (absolute or (b < .10 and a >= 3 * max(b, .01)))
        check(r["regime"], int(recorded), int(r["passed"]))
        # Only positive baselines admit a ratio. Keep the zero case separate.
        if b > 0:
            written = lower > 0 and (absolute or (b < .10 and a >= 3*b))
            if written != recorded:
                changes.append(r["regime"])
    check("changed G1 rows", sorted(changes), ["R2_CLM_PUR", "R3_Diff_g50"])
    check("zero baselines", {r["regime"]: r["passed"] for r in rows
                             if r["gate"] == "G1" and float(r["val_b"]) == 0},
          {"R1_FIN": "0", "R3_Bot_g50": "1"})
    check("G2 failures", [r["passed"] for r in rows if r["gate"] == "G2"], ["0"] * 6)
    check("decision", one(rows, gate="VERDICT")["passed"], "0")


def feasibility():
    rows = table(91, "family_phasing_feasibility")
    check("family count", len({r["family_idx"] for r in rows}), 95)
    branches = table(91, "late_branch_feasibility")
    check("branch comparisons", len(branches), 50)
    check("both states", sum(all(fields(r, "hi_fit_00 hi_fit_11")) for r in branches), 0)
    eligible = []
    for r in rows:
        passed = (r["all_in_bundle"] == "1" and float(r["min_cov"] or "nan") >= 2
                  and float(r["mean_ce"] or "nan") >= -1000)
        check(r["family_idx"], r["tier"] == "post1000bce_min2.0x", passed)
        if passed:
            strong = any(fields(r, "n_adm_strong_cores n_branch_strong_cores"))
            check("candidate flag", int(r["is_trio_phasing_candidate"]), int(strong))
            eligible.append(r)
    check("families", (len(eligible), sum(int(r["n_children"]) > 1 for r in eligible)), (14, 4))
    check("no strong core", one(eligible, is_trio_phasing_candidate="0")["family_idx"], "24")


def probes():
    branch = [r for r in table(92, "probe1_branch_profiles")
              if r["group"] == "deep43" and r["is_locus_rep"] == "1"]
    check("frequency ranks", (len(branch), sum(float(r["cat_vs_held_spearman_rho"]) > 0
                                                for r in branch)), (31, 30))
    cold = one(table(92, "probe1_coldspot_and_sweeps"), test="coldspot_deep43_independent")
    check("median recombination", fields(cold, "obs_median_cluster_cm_per_mb "
                                         "null_median_cluster_cm_per_mb", float), (.3682, 1.1723))
    rows = table(92, "probe2_parent_of_origin_benchmark")
    for marker, signals, rates in [("deep43_independent_loci", (40, 36), (.00338, .00522)),
                                    ("best_single_snp_indep", (45, 37), (.01933, .0383))]:
        original = one(rows, marker_set=marker, error_rate="0.0")
        check(marker, fields(original, "labeled_total children_ge1_labeled", float), signals)
        noisy = one(rows, marker_set=marker, error_rate="0.02")
        check(marker, (float(original["T0_false_child_rate"]), float(noisy["T0_false_child_rate"])), rates)
    r = one(table(92, "probe2_fragmentation_bounds"), set_label="deep43_independent_loci")
    check("mixed calls", fields(r, "child_mixed_minor_major child_all_minor "
                                "exp_unbroken_mixed_given_any_minor upper_bound_95_excess_frag", float),
          (17, 9, .8161, 0))
    cascade = table(92, "probe3_calibration_cascade")
    for rule, deep in [("R4", "15/31"), ("R5", "6/31"), ("R6", "0/31")]:
        row, = [r for r in cascade if r["rule"].startswith(rule + "_")]
        check(rule, fields(row, "deep43_indep_kn reg58_indep_kn s73_tier1_123_kn", str),
              (deep, "29/29", "123/123"))
    inventory = table(92, "locus_inventory")
    reps = {}
    for group, expected in [("deep43", (43, 31, 16, 47)), ("reg58", (58, 29, 0, 0))]:
        group_rows = [r for r in inventory if r["group"] == group]
        selected = [r for r in group_rows if r["is_locus_rep"] == "1"]
        matches = [int(r["diploid_inferred_matches"]) for r in selected]
        check(group, (len(group_rows), len(selected), sum(m > 0 for m in matches), sum(matches)), expected)
        check(group, Counter(r["locus_id"] for r in selected), Counter({r["locus_id"] for r in group_rows}))
        reps.update({r["id"]: r for r in selected})
    check("distinct representatives", len(reps), 60)
    return reps


def imputation(folder, reps, output):
    from pattern_atlas.diploid import DiploidEvidence, EVIDENCE, SURVEY

    check("diploid manifest", EVIDENCE, "ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2")
    check("survey", SURVEY, "cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f")
    archive = DiploidEvidence(folder, SURVEY)
    seen = set()
    results = []
    for chrom in range(1, 23):
        for raw in archive.chromosome(chrom)["cores"]:
            r = reps.get(raw["id"])
            if r is None:
                continue
            check("unique archive key", raw["id"] in seen, False)
            seen.add(raw["id"])
            counts = archive.core(raw)
            m, k = counts["inferred_measured"], counts["inferred_matches"]
            check(raw["id"], (chrom, k, 0 <= k <= m),
                  (int(r["chrom"]), int(r["diploid_inferred_matches"]), True))
            results.append((r["group"], chrom, r["locus_id"], raw["id"], m, k))
    check("missing from archive", set(reps) - seen, set())
    for group, expected in [("deep43", (18, 16, 564, 47)), ("reg58", (4, 0, 109, 0))]:
        pairs = [(m, k) for g, _, _, _, m, k in results if g == group]
        check(group, (sum(m > 0 for m, k in pairs), sum(k > 0 for m, k in pairs),
                      sum(m for m, k in pairs), sum(k for m, k in pairs)), expected)
    if output:
        with output.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["group", "chrom", "locus_id", "id", "inferred_measured", "inferred_matches"])
            writer.writerows(sorted(results))
    print("Study 92: 18 deep and four regional representatives measurable in the diploid archive.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chromosome15", type=Path, help="Study 52 chromosome 15 HDF5")
    parser.add_argument("--diploid", type=Path, help="Pattern Atlas diploid evidence directory")
    parser.add_argument("--export", type=Path, help="new TSV of measured and matching people by representative")
    args = parser.parse_args()
    if args.export and not args.diploid:
        parser.error("--export requires --diploid")
    for review in (carpathian, levant, family, phase, patterns, anchors, feasibility):
        review()
    reps = probes()
    print("Compact recount passed for Studies 37, 52, 57, 63, 70, 73-76, 88, 91 and 92.")
    if args.chromosome15:
        imputed_copies(args.chromosome15)
    if args.diploid:
        imputation(args.diploid, reps, args.export)


if __name__ == "__main__":
    main()
