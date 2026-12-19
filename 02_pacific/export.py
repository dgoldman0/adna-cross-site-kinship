"""Export complete pair denominators and compact candidate and control tables."""
from collections import defaultdict
import csv
from statistics import median, pstdev

import numpy as np

from prepare import WORK, read, write
from screen import RUNS


def load_rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pairkey(x):
    return (x["id1"], x["id2"])


def export(label, panel, outputs, floor):
    path = WORK / label / "outputs"
    with np.load(path / "pairs.npz") as archive:
        a = dict(archive)
    with np.load(path / "z.npz") as archive:
        z = dict(archive)
    scores = {k: n for n, k in enumerate(z["index"])}
    hmm = {pairkey(x): x for x in load_rows(path / "scored.tsv")}
    family = {tuple(line.split()) for line in (path / "aadr_pairs.tsv").read_text().splitlines()}
    periods = {r["period"] for r in panel}
    s1q = {(r["master1"], r["master2"]) for r in read("published_controls.tsv")
           if r["period"] in periods}
    eligible, clean, passing = [], [], []
    regions = defaultdict(list)
    overlaps, controls = [], []
    for k, (i, j) in enumerate(zip(a["i"], a["j"])):
        x, y = panel[i], panel[j]
        ids = x["genetic_id"], y["genetic_id"]
        masters = tuple(sorted([x["master_id"], y["master_id"]]))
        h = hmm.get(ids)
        ov, tv = int(a["all"][k]), int(a["tv"][k])
        enough = ov >= 3000 and tv >= 600
        primary = x["role"] == y["role"] == "PRIMARY"
        n = scores.get(k)
        assert (n is not None) == (primary and a["cross"][k] and enough)
        damage = "1" in (x["damage"], y["damage"])
        tier = h["call_tier"][4] if h and h["pass_discovery"] == "True" else "0"
        if h:
            keep = ("tags any_dmg_d in_aadr_fam gate2_pass dup_skeleton_flag Rdc_all Rdc_tv Z_all Z_tv "
                    "k1_alt_gw_all k1_ref_gw_all k1_alt_gw_tv k1_ref_gw_tv sym_tract_all "
                    "llr_all llr_tv ibd_cm_all ibd_cm_tv max_tract_all max_tract_tv "
                    "min_chr_post1 max_chr_post1 n_chr_lo_post1").split()
            outputs["model"].append(dict(run=label, i=i, j=j, tier=tier, **{f: h[f] for f in keep}))
        control = ("self" if masters[0] == masters[1] else "AADR" if primary and masters in family
                   else "S1Q" if primary and masters in s1q else "")
        if control:
            c = dict(run=label, control=control, id1=ids[0], id2=ids[1], cross=int(a["cross"][k]),
                     overlap=ov, tv=tv, recovered=h["gate2_pass"] if enough else "",
                     tier=tier if enough else "", Rdc_tv=h["Rdc_tv"] if h else "", usable=int(enough))
            controls.append(c)
            outputs["controls"].append(c)
        if not primary:
            continue
        gap = abs(float(x["date_ce"]) - float(y["date_ce"]))
        p = dict(run=label, i=i, j=j, cross=int(a["cross"][k]), gap_years=gap,
                 overlap=ov, tv=tv, background=int(a["background"][k]), Rdc_all="", Rdc_tv="",
                 Z_all="", Z_tv="", tier=tier if n is not None else "", damage=int(damage))
        if n is not None:
            p.update(Rdc_all=round(float(z["r"][n]), 5), Rdc_tv=round(float(z["rtv"][n]), 5),
                     Z_all=round(float(z["z"][n]), 5), Z_tv=round(float(z["ztv"][n]), 5))
            eligible.append(p)
            if not damage:
                clean.append(p)
            if tier != "0":
                assert not damage and h["geo_cat"].endswith("cross_site")
                passing.append(p)
                outputs["candidates"].append(
                    dict(run=label, tier=tier, id1=ids[0], id2=ids[1], loc1=x["locality"], loc2=y["locality"],
                         date1_ce=x["date_ce"], date2_ce=y["date_ce"], gap_years=gap,
                         **{f: h[f] for f in ("dist_km", "cross_study", "in_aadr_fam", "dup_skeleton_flag",
                                               "ov_all", "ov_tv", "Rdc_all", "Rdc_tv", "Z_all", "Z_tv",
                                               "llr_all", "llr_tv", "ibd_cm_all", "ibd_cm_tv")}))
        outputs["pairs"].append(p)
        if a["cross"][k]:
            overlaps.append(p)
            areas = tuple(sorted("Saipan" if r["country"] == "USA" else r["country"] for r in (x, y)))
            regions[areas].append(p)
        if "Philippines" in (x["country"], y["country"]):
            outputs["luzon"].append(dict(id1=ids[0], id2=ids[1], loc1=x["locality"], loc2=y["locality"], **p))
    assert len(passing) == len(load_rows(path / "bonferroni_cross_site_discoveries.tsv"))
    profiles = defaultdict(dict)
    for r in load_rows(path / "chromosome_profiles_top_hits.tsv"):
        profiles[pairkey(r)]["chr" + r["chrom"]] = r["R_chr_norm"]
    for (id1, id2), values in profiles.items():
        assert len(values) == 22
        outputs["chromosomes"].append(dict(run=label, id1=id1, id2=id2, **values))
    for r in load_rows(path / "cross_site_candidate_tracts.tsv"):
        if r["call_tier"].startswith("TIER1"):
            outputs["tier1_tracts"].append(dict(run=label, **r))

    for (left, right), pairs in sorted(regions.items()):
        tested = [p for p in pairs if p["tier"]]
        available = [p for p in tested if not p["damage"]]
        outputs["regions"].append(dict(
            run=label, region1=left, region2=right, pairs=len(pairs), overlap=len(tested), clean=len(available),
            median_z=round(median(p["Z_all"] for p in tested), 3) if tested else "",
            median_z_tv=round(median(p["Z_tv"] for p in tested), 3) if tested else "",
            tier1=sum(p["tier"] == "1" for p in tested), tier2=sum(p["tier"] == "2" for p in tested)))
    for kind in ("AADR", "S1Q"):
        full = [c for c in controls if c["control"] == kind]
        for min_n in (3000, 10000):
            obs = [c for c in full if c["usable"] and c["overlap"] >= min_n]
            outputs["checks"].append(dict(run=label, sample=kind, min_overlap=min_n, listed=len(full),
                                          tested=len(obs), recovered=sum(c["recovered"] == "True" for c in obs),
                                          screen_pass=sum(c["tier"] in ("1", "2") for c in obs)))
    for tag, minimum in (("GATE3A", 10000), ("GATE3B", 3000), ("GATE3C", 10000)):
        rows = [r for r in hmm.values() if tag in r["tags"]]
        outputs["checks"].append(dict(run=label, sample=tag, min_overlap=minimum, listed=len(rows),
                                      tested=len(rows), recovered="",
                                      screen_pass=sum(r["pass_discovery"] == "True" for r in rows)))
    bg = [p["Z_all"] for p in eligible if p["background"]]
    summary = dict(run=label, people=sum(r["role"] == "PRIMARY" for r in panel), marker_min=floor,
                   markers=int(a["markers"]), transversions=int(a["transversions"]), cross_site=len(overlaps),
                   overlap=len(eligible), clean=len(clean), background=len(bg), background_z_sd=round(pstdev(bg), 4),
                   cross_study=sum(panel[p["i"]]["pub"] != panel[p["j"]]["pub"] for p in eligible),
                   model_pairs=len(hmm), z_both=int(((z["z"] >= 4.43) & (z["ztv"] >= 2)).sum()),
                   tier1=sum(p["tier"] == "1" for p in passing), tier2=sum(p["tier"] == "2" for p in passing))
    outputs["summary"].append(summary)
    print(summary)


def main():
    roster = read("roster.tsv")
    outputs = defaultdict(list)
    for label, (period, floor) in RUNS.items():
        export(label, [r for r in roster if r["period"] == period], outputs, floor)
    for key, rows in outputs.items():
        write(key + ".tsv", rows)


if __name__ == "__main__":
    main()
