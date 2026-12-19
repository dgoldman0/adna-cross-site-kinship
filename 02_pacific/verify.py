"""Check saved Pacific screening results without a genotype archive or third-party modules."""
import csv
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import asin, cos, radians, sin, sqrt
from pathlib import Path
from statistics import pstdev
import re

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"


def table(name):
    with (OUT / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ids(row):
    return row["id1"], row["id2"]


def distance(x, y):
    lat1, lon1, lat2, lon2 = (radians(float(r[f])) for r in (x, y) for f in ("lat", "lon"))
    return 12742 * asin(sqrt(sin((lat1 - lat2)/2)**2
                             + cos(lat1)*cos(lat2)*sin((lon1 - lon2)/2)**2))


def local(r):
    return "".join(k for k in r["locality"].lower().split("(")[0] if k.isalnum())


def check_inputs():
    pilot = ROOT.parent / "01_viking_age_pilot" / "stage2_cross_site_p0_and_phmm_screen.py"
    assert sha256(pilot.read_bytes()).hexdigest() == "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
    manifest = table("inputs")
    assert len({r["input_id"] for r in manifest}) == len(manifest) == 11
    assert all(int(r["size_bytes"]) > 0 and re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in manifest)
    with (pilot.parent / "outputs/inputs.tsv").open() as f:
        hashes = {r["sha256"] for r in csv.DictReader(f, delimiter="\t") if r["input_id"].startswith("AADR_")}
    assert sum(r["sha256"] in hashes for r in manifest) == 4
    a, = table("alignment")
    assert int(a["same_order"]) == 711580 and int(a["heterozygotes_masked"]) == 0
    assert int(a["poseidon_markers"]) == sum(int(a[k]) for k in
        ("same_order", "reverse_order", "non_autosomal", "absent_or_ambiguous"))
    assert {r["period"]: float(r["allele_frequency_r"]) for r in table("orientation")} == {
        "early": 0.88994, "late": 0.883}
    roster = table("roster")
    assert len(roster) == len({r["genetic_id"] for r in roster}) == 303
    prim = [r for r in roster if r["role"] == "PRIMARY"]
    assert len(prim) == len({r["master_id"] for r in prim}) == 302
    assert all(int(r["snps_1240k"]) >= 15000 for r in roster)
    assert [r["master_id"] for r in roster if r["role"] != "PRIMARY"] == ["SIG050_053"]
    assert Counter((r["period"], r["source"]) for r in prim) == {
        ("early", "AADR"): 53, ("early", "Poseidon"): 26,
        ("late", "AADR"): 188, ("late", "Poseidon"): 35}
    assert all((1 <= float(r["date_ce"]) <= 650 if r["period"] == "early"
                else 1242 <= float(r["date_ce"]) <= 1881) for r in roster)
    print("PASS  Input identities, marker alignment, dates and unique individuals")


def check_run(label, expected):
    period = "late" if label == "late" else "early"
    rows = [r for r in table("roster") if r["period"] == period]
    primary = [r for r in rows if r["role"] == "PRIMARY"]
    assert [int(r["idx"]) for r in rows] == list(range(len(rows)))
    assert rows[:len(primary)] == primary
    models = {(int(m["i"]), int(m["j"])): m for m in table("model") if m["run"] == label}
    s, = [r for r in table("summary") if r["run"] == label]
    assert len(models) == int(s["model_pairs"])
    pairs = [p for p in table("pairs") if p["run"] == label]
    assert len(pairs) == len(primary) * (len(primary)-1) // 2
    count = Counter()
    bg, hits, luzon = [], set(), set()
    for p, (i, j) in zip(pairs, combinations(range(len(primary)), 2)):
        assert (int(p["i"]), int(p["j"])) == (i, j)
        x, y = primary[i], primary[j]
        d = distance(x, y)
        cross = local(x) != local(y) and d >= 10
        far = d >= 150 or (x["country"] != y["country"] and d >= 50)
        ov, tv = int(p["overlap"]), int(p["tv"])
        assert 0 <= tv <= ov <= int(s["markers"])
        assert tv <= int(s["transversions"])
        assert float(p["gap_years"]) == abs(float(x["date_ce"])-float(y["date_ce"]))
        assert cross == (p["cross"] == "1")
        damage = "1" in (x["damage"], y["damage"])
        assert damage == (p["damage"] == "1")
        assert (cross and far and ov >= 15000 and tv >= 3000) == (p["background"] == "1")
        count["cross_site"] += cross
        if not (cross and ov >= 3000 and tv >= 600):
            assert not any(p[k] for k in ("tier", "Z_all", "Z_tv", "Rdc_all", "Rdc_tv"))
            continue
        count["overlap"] += 1
        count["clean"] += not damage
        count["cross_study"] += x["pub"] != y["pub"]
        za, zt = float(p["Z_all"]), float(p["Z_tv"])
        count["z_both"] += za >= 4.43 and zt >= 2
        if p["background"] == "1":
            bg.append(za)
        if "Philippines" in (x["country"], y["country"]):
            luzon.add((x["genetic_id"], y["genetic_id"]))
        if za >= 4.0 and not damage:
            assert "TRIG_BONF" in models[i, j]["tags"]
        assert p["tier"] == models.get((i, j), {"tier": "0"})["tier"]
        if p["tier"] in ("1", "2"):
            m = models[i, j]
            assert za >= 4.43 and zt >= 2 and not damage
            assert all(float(m["k1_" + t]) > 0 for t in ("alt_gw_all", "ref_gw_all", "alt_gw_tv", "ref_gw_tv"))
            assert m["dup_skeleton_flag"] == m["in_aadr_fam"] == "False"
            assert (m["sym_tract_all"] == "True") == (p["tier"] == "1")
            count["tier" + p["tier"]] += 1
            hits.add((x["genetic_id"], y["genetic_id"]))
    assert all(count[f] == int(s[f]) for f in
               ("cross_site", "overlap", "clean", "cross_study", "z_both", "tier1", "tier2"))
    assert len(bg) == int(s["background"]) and round(pstdev(bg), 4) == float(s["background_z_sd"])
    assert hits == {ids(r) for r in table("candidates") if r["run"] == label}
    assert luzon == {ids(r) for r in table("luzon") if r["run"] == label and r["tier"]}
    regions = [r for r in table("regions") if r["run"] == label]
    assert sum(int(r["pairs"]) for r in regions) == count["cross_site"]
    assert sum(int(r["overlap"]) for r in regions) == count["overlap"]
    assert (count["cross_site"], count["overlap"], count["clean"], count["tier1"], count["tier2"], len(luzon)) == expected
    controls = [r for r in table("controls") if r["run"] == label]
    for r in controls:
        assert r["cross"] == "0"
        if r["control"] == "self":
            assert 0.46 <= float(r["Rdc_tv"]) <= 0.56
        elif r["usable"] == "1":
            assert r["recovered"] == "True"
    for check in (r for r in table("checks") if r["run"] == label):
        group = check["sample"]
        if group in ("AADR", "S1Q"):
            all_rows = [r for r in controls if r["control"] == group]
            assert len(all_rows) == int(check["listed"])
            sample = [r for r in all_rows if r["usable"] == "1" and int(r["overlap"]) >= int(check["min_overlap"])]
            assert len(sample) == int(check["recovered"])
        else:
            sample = [r for r in models.values() if group in r["tags"]]
        assert len(sample) == int(check["tested"])
        assert sum(r["tier"] != "0" for r in sample) == int(check["screen_pass"])
    print(f"PASS  {label}  {len(pairs)} pairs, {count['overlap']} cross-site scores, {len(hits)} nominal candidates")


def check_review():
    review = {ids(x): x for x in table("candidate_review")}
    assert set(review) == {ids(r) for r in table("candidates")} == {ids(r) for r in table("chromosomes")}
    exclusions = table("distance_review")
    assert len({ids(r) for r in exclusions}) == 24
    assert all(float(r["original_km"]) >= 10 > float(r["max_coast_node_km"]) for r in exclusions)
    excluded_hits = {ids(r) for r in exclusions if r["original_tier"] != "0"}
    assert excluded_hits == {k for k, r in review.items() if r["retained_cross_site"] == "0"}
    assert excluded_hits == {k for k, r in review.items() if r["nominal_tier"] == "1"}
    assert len(excluded_hits) == 3 and len(review) == 6
    late, = [r for r in table("reviewed_summary") if r["run"] == "late"]
    assert tuple(int(late[k]) for k in ("reclassified", "cross_site", "overlap", "clean", "tier1", "tier2")) == (
        24, 20433, 20290, 18436, 0, 3)
    assert all(r["same_region_eligible"] == r["same_region_both_scores"] for r in review.values())
    tracts = table("tier1_tracts")
    assert {(ids(r), r["mode"]) for r in tracts} == {(k, m) for k in excluded_hits for m in ("all", "tv")}
    assert len(table("published_controls")) == 11
    assert len(table("luzon")) == 156
    print("PASS  Profiles, source review and exclusion of 24 nearby Pohnpei pairs including three Tier 1 flags")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run verification")
    check_inputs()
    check_run("early", (2220, 1508, 1462, 0, 0, 0))
    check_run("late", (20457, 20314, 18460, 3, 3, 0))
    check_run("early20", (2220, 2058, 1946, 0, 0, 38))
    check_review()
