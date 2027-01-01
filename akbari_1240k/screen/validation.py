"""Audit the selected pairs, eligible comparison samples and individual four-way intervals."""
from collections import Counter, defaultdict
from itertools import product
from collect import RUNS, annotations, check, pair, read, write


def interval_ok(r):
    return (r["source"] == "4way_phmm" and float(r["length_cm"]) >= 12 and
            int(r["sub_both_6"]) >= 5 and r["tv_ratio"] != "NA" and
            all(r["null_n_" + m] == "135" and r["null_le_pair_" + m] == "0" for m in ("all", "tv")))


def stable_tv(r):
    # LOCO counts agreement with the winning model, including when unrelated wins.
    return r["gk_best_tv"] != "unrelated" and float(r["gk_llr_tv"]) > 0 and r["loco_tv"] == "22/22"


def intersections(lists):
    # Maps can assign different genetic positions. Compare physical spans on GRCh37.
    for group in product(*lists):
        if len({r["chrom"] for r in group}) != 1:
            continue
        starts = [int(r["start_bp"]) for r in group]
        ends = [int(r["end_bp"]) for r in group]
        if max(starts) < min(ends):
            yield dict(chrom=int(group[0]["chrom"]), overlap_start_bp=max(starts),
                       overlap_end_bp=min(ends), union_start_bp=min(starts), union_end_bp=max(ends),
                       fraction=round((min(ends)-max(starts))/(max(ends)-min(starts)), 6))


def shared_chromosomes(lists):
    matched = {r["chrom"] for r in intersections(lists)}
    return ",".join(map(str, sorted(matched))) or "NA"


def compare_changes(changes, outputs, meta):
    by_pair = {(r["screen"], pair(r)): r for r in outputs["validation"]}
    intervals = defaultdict(list)
    for r in outputs["tracts"]:
        if r["interval_pass"]:
            intervals[r["screen"], pair(r)].append(r)
    grouped = defaultdict(dict)
    for r in changes:
        grouped[pair(r)][r["fit"]] = r
    results = []
    for key, scores in sorted(grouped.items()):
        rule = scores["joint"]["pool"]
        x, y = (meta[g] for g in key)
        notes = dict(rule=rule, **annotations(key, meta), region_a=x["region"], region_b=y["region"])
        passing = {}
        for mode in RUNS:
            test = by_pair[mode, key]
            check(all(test[f] == scores[mode][f] for f in ("ov_all", "ov_tv")), "Different pair coverage")
            notes[mode + "_nomination"] = scores[mode][rule]
            notes[mode + "_pass"] = test["numerical_pass"]
            passing[mode] = intervals[mode, key] if test["numerical_pass"] else []
        results.append(dict(**notes, internal_overlap_chr=shared_chromosomes(
            [passing["common"], passing["native"]]), all_overlap_chr=shared_chromosomes(passing.values())))
        for span in intersections(passing.values()):
            outputs["overlap"].append(dict(rule=rule, a=key[0], b=key[1], **span))
    return results


def checks(manifest, base, n, eligible):
    pins = {r["name"]: r["sha256"] for f in ("screen_panel.tsv", "fit_files.tsv")
            for r in read(base / "outputs" / f)}
    expected = dict(embedding_sha256=pins["embedding.npz"], pairs_validated=str(n),
                    eligible_peer_pool=str(len(eligible)), peer_ratios="adjusted", workers="4",
                    peer_k="30", peer_min_snps="200000", peer_min_ratio="0.94", null_peers="15",
                    loco="1", with_genetic_kinship="1", with_pedigree_model="1", het_profiles="0",
                    count_backend="cached", pair_windows_sha256="none")
    for name in ("panel.npz", "panel.tsv", "markers.snp"):
        expected[name + "_sha256"] = pins[name]
    for k, v in expected.items():
        check(manifest[k] == v, f"{base} validation mismatch on {k}")


def collect_validation(root, out, rosters):
    outputs = defaultdict(list)
    seen = set()
    for screen, stage in (("joint", "ranked"), ("common", "ranked"), ("native", "ranked"),
                          ("native", "additional"), ("joint", "additional"),
                          ("common", "sensitivity"), ("joint", "sensitivity")):
        run = RUNS[screen]
        base = root / run
        location = base / "validation" if stage == "ranked" else root / stage / run
        target = base / "outputs/targets.tsv" if stage == "ranked" else location.with_suffix(".tsv")
        batch = dict(screen=screen, batch=stage)
        meta = rosters[screen]
        eligible = {k for k, r in meta.items() if r["basis"] == "1" and r["tv_only_guard"] == "0"
                    and int(r["called"]) >= 200000}
        check(all(meta[k]["control"] == meta[k]["review_counterpart"] == "0" for k in eligible),
              "Hold or control in peer pool")
        wanted = read(target)
        reasons = {pair(r): r["reason"] for r in wanted}
        rows = read(location / "validation_summary.tsv")
        check(len(rows) == len(wanted) == len(reasons) and {pair(r) for r in rows} == set(reasons),
              f"{location} missing or repeated target")
        manifest = {r["key"]: r["value"] for r in read(location / "stage2_manifest.tsv")}
        checks(manifest, base, len(rows), eligible)
        outputs["validation_manifest"].append(dict(**batch, **{k: v for k, v in manifest.items()
                                                             if k != "elapsed_seconds"}))
        peers, intervals = defaultdict(list), Counter()
        n_pass, substitutions = Counter(), Counter()
        for r in read(location / "peers.tsv"):
            who, key = r["peer_id"], pair(r)
            check(key in reasons and who in eligible and who not in key and who not in peers[key]
                  and int(r["peer_rank"]) == len(peers[key]) + 1 and meta[who]["called"] == r["n_called"]
                  and min(float(r["r_endpoint_" + suffix]) for suffix in "ab") >= .94,
                  f"Unexpected peer for {screen} {key}: {who}")
            peers[key].append(who)
            outputs["peers"].append(dict(**batch, **r, panel=meta[who]["panel"],
                                         region=meta[who]["region"] or "NA"))
        for r in read(location / "substitutions.tsv"):
            check(pair(r) in reasons, "Unselected substitution test")
            substitutions[pair(r)] += int(r["region"] == "genome")
            outputs["substitutions"].append(dict(**batch, **r))
        for r in read(location / "tracts.tsv"):
            key = pair(r)
            check(key in reasons and r["source"] == "4way_phmm", "Unselected interval")
            intervals[key] += 1
            passed = int(interval_ok(r))
            n_pass[key] += passed
            outputs["tracts"].append(dict(**batch, **r, interval_pass=passed))
        for r in rows:
            key = pair(r)
            check((screen, key) not in seen, "Repeated validation in one fit")
            seen.add((screen, key))
            check(int(r["peers_selected"]) == len(peers[key]) == 30 and substitutions[key] == 6
                  and int(r["n_tracts_4way"]) == intervals[key], f"Incomplete validation of {key}")
            notes = annotations(key, meta)
            origins = Counter((meta[g]["panel"], meta[g]["region"] or "NA") for g in peers[key])
            outputs["peer_audit"].append(dict(**batch, a=key[0], b=key[1],
                  region_a=meta[key[0]]["region"], region_b=meta[key[1]]["region"],
                  genome_sub_median=r["genome_sub_median"], n_tracts_4way=r["n_tracts_4way"],
                  peers_by_panel_region="|".join(f"{p}/{loc}={n}" for (p, loc), n in origins.most_common())))
            check((r.pop("a"), r.pop("b")) == key, "Unexpected endpoint order")
            r.pop("tracts_4way")  # The full interval table supersedes the abbreviated list.
            outputs["validation"].append(dict(**batch, reason=reasons[key], **notes, **r,
                                        n_strict_intervals=n_pass[key], stable_tv=int(stable_tv(r)),
                                        numerical_pass=int(n_pass[key] > 0 and stable_tv(r))))
    changes = read(root / "additional/changes.tsv")
    labels = {run: screen for screen, run in RUNS.items()}
    for r in changes:
        r["fit"] = labels[r["fit"]]
    outputs["recovered"] = compare_changes(changes, outputs, rosters["native"])
    write(out / "changes.tsv", changes)
    for name, rows in outputs.items():
        write(out / (name + ".tsv"), rows)
