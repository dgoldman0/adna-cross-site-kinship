"""Check the numbers in the article and figure from the archived comparison."""

from collections import Counter
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def counts(sample, indexes):
    # Each person contributes once. A dot means a pair could not be assessed.
    code = [[row["separate_in_pair_order"][i] for i in indexes] for row in sample]
    return sum("+" in q for q in code), sum(set(q) != {"."} for q in code)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sources = read(HERE / "outputs/inputs.tsv")
    paths = [ROOT / "73_regional_lineage_markers/outputs/regional_mini_y_catalog.tsv",
             ROOT / "paper2/research/10_endpoint_pairs.tsv"]
    for path, pin in zip(paths, sources):
        assert hashlib.sha256(path.read_bytes()).hexdigest() == pin["sha256"]
    regional = read(paths[0])
    dated = [r for r in read(paths[1]) if r["scope"] == "tier1_regional_span"]
    assert len(dated) == 86
    assert sum(int(r["jointly_callable_pairs"]) > 0 for r in dated) == 70
    assert sum(int(r["shared_pairs"]) > 0 for r in dated) == 39
    assert Counter(len(r["shared_pair_positions_grch37"].split(",")) for r in dated
                   if int(r["shared_pairs"])) == {2: 34, 3: 4, 9: 1}
    east, = [r for r in regional if r["hap_id"] == "rcl_25978aeb469536e4:h2"]
    assert east["n_conf_held_peak"] == "41" and east["peak_region"] == "East_SE_Asia"
    assert (east["pi_em_held_peak"], east["pi_em_held_rest"]) == ("0.158712", "0.00132")
    assert east["held_reg_earliest"] == "C4783_C202|China|-3032.0"
    assert east["held_reg_latest"] == "CSP147|China|1823.0"

    pair_rows = read(HERE / "outputs/pairs.tsv")
    markers = {m["position"]: m for m in read(HERE / "outputs/markers.tsv")}
    assert len(pair_rows) == 98 and len(markers) == 20
    assert sum(m["wang_column"] != "." for m in markers.values()) == 7
    assert sum("missing" not in (p["C4783_C202"], p["CSP147"]) for p in pair_rows) == 64
    shared = [p for p in pair_rows if p["C4783_C202"] == p["CSP147"] == "match"]
    assert len(shared) == 29 and all(p["Vestonice16"] == "observed" for p in shared)
    assert [p for p in pair_rows if p["CSP147"] == "match"] == shared
    assert markers["46690452"]["marker"] == "rs1868082"
    assert all(int(markers["46690452"][x]) for x in ("Vestonice16", "CSP147", "C4783_C202"))
    loci = {p[k] for p in shared for k in ("left", "right")}
    assert Counter(markers[x]["interval"] for x in loci) == {"core": 6, "downstream": 3}
    assert sum(markers[x]["wang_column"] != "." for x in loci) == 3
    mask = [i for i, p in enumerate(shared) if all(markers[p[k]]["wang_column"] == "."
                                                    for k in ("left", "right"))]
    outside = [shared[i] for i in mask]
    bridge = [i for i, p in enumerate(outside)
              if markers[p["left"]]["interval"] != markers[p["right"]]["interval"]]
    assert len(mask) == 11 and len(bridge) == 7
    assert len({p[k] for p in outside for k in ("left", "right")}) == 6
    assert {r["person"]: (r["n"], r["tibetan"], r["alternative"])
            for r in read(HERE / "outputs/reads.tsv") if r["sites"] == "outside_cluster"} == {
        "C4783_C202": ("13", "107", "0"), "CSP147": ("13", "39", "21")}

    series = read(HERE / "outputs/series.tsv")
    assert len(series) == len({r["person"] for r in series}) == 123
    assert Counter(r["subset"] for r in series) == dict(discovery=58, test=29, relative=3,
                                                      index=2, outside_roster=31)
    for r in series:
        if r["subset"] in ("test", "index", "discovery"):
            code = r["all_in_pair_order"]
            assert len(code) == 29 and set(code) <= {"+", "-", "."}
            assert "".join(code[i] for i in mask) == r["separate_in_pair_order"]
    test = [r for r in series if r["subset"] == "test" and r["copies"] != "?"
            and r["separate_in_pair_order"].strip(".")]
    assert len(test) == 24
    focal, = [i for i in bridge if counts(test, [i])[0] == max(counts(test, [j])[0] for j in bridge)]
    left, right = (markers[outside[focal][k]] for k in ("left", "right"))
    assert (left["marker"], right["marker"]) == ("rs76347095", "rs116871724")
    assert left["minor"] == right["minor"] == "A"
    assert int(right["position"]) - int(left["position"]) == 104670
    complete = [r for r in test if "." not in r["separate_in_pair_order"]]
    no_recorded_ties = [r for r in test if r["annotated_links_in_test"] == "."]
    columns = [(test, range(11)), (complete, range(11)), (no_recorded_ties, range(11)),
               (test, bridge), (test, [focal])]
    table = [[counts([r for r in group if r["copies"] == k], pairs)
              for group, pairs in columns] for k in "012"]
    manuscript = (HERE.parent / "paper.tex").read_text(encoding="utf-8")
    body = manuscript.split(r"\midrule")[1].split(r"\bottomrule")[0]
    printed = [[cell.strip() for cell in row.split("&")] for row in body.split(r"\\") if row.strip()]
    assert printed == [[copies, *[f"{n}/{d}" for n, d in row]]
                       for copies, row in zip(("Zero", "One", "Two"), table, strict=True)]
    assert [row[3] for row in table] == [(0, 5), (7, 14), (5, 5)]
    assert sum(r["copies"] == "0" and all(r["separate_in_pair_order"][i] != "." for i in bridge)
               for r in test) == 4
    for subset, expected in [(complete, [(0, 4), (6, 8)]), (no_recorded_ties, [(0, 3), (7, 9)])]:
        assert [counts([r for r in subset if r["copies"] in k], range(11)) for k in ("0", "12")] == expected
        assert sum(r["copies"] == "2" for r in subset) == 1
    spanning = [r for r in test if any(r["separate_in_pair_order"][i] == "+" for i in bridge)]
    instances = [r for r in test if r["separate_in_pair_order"][focal] == "+"]
    assert counts(test, bridge) == (12, 24)
    assert counts(test, [focal]) == (11, 22)
    assert Counter(r["copies"] for r in instances) == {"1": 6, "2": 5}
    assert sum(r["site"] == "Zongri" for r in instances) == 3
    assert any((r["site"], r["date_source"], r["copies"]) == ("Rhirhi", "contextual", "2")
               for r in instances)

    # The three contextual burials are distinct from the directly dated
    # individual at the same site in the figure.
    longsangquduo = [r for r in instances if r["site"] == "Longsangquduo" and r["copies"] == "2"]
    assert {r["person"] for r in longsangquduo} == {"C5155", "C5163", "C5164"}
    roster = ROOT / "64_global_coverage_expansion/05_east_asia_tibet_sw/outputs/people.tsv"
    pin, = [r for r in sources if r["source"] == "Study 64 05_east_asia_tibet_sw"]
    assert hashlib.sha256(roster.read_bytes()).hexdigest() == pin["sha256"]
    people = {r["genetic_id"]: r for r in read(roster)}
    for row in longsangquduo:
        person = people[row["assay"]]
        assert (person["date_type"], person["early"], person["late"]) == ("contextual", "900", "1200")
        if row["person"] in ("C5163", "C5164"):
            assert "siblings:C5163:C5164" in person["family_labels"]

    # Compare the same core A with each downstream site in genomic order.
    # A failed match at the middle site differs from a missing observation.
    across = [i for i in bridge if outside[i]["left"] == left["position"]]
    assert [outside[i]["right"] for i in across] == ["46690452", "46693993", "46724022"]
    sila, = [r for r in spanning if r not in instances]
    ousui, = [r for r in spanning if r["site"] == "Ousui"]
    assert sila["site"] == "Sila"
    assert (people[sila["assay"]]["sex"], people[ousui["assay"]]["sex"]) == ("F", "M")
    assert ["".join(r["separate_in_pair_order"][i] for i in across)
            for r in (ousui, sila)] == ["+++", "+-+"]

    latuotanggu, = [r for r in instances if r["site"] == "Latuotanggu"]
    man = people[latuotanggu["assay"]]
    assert (man["sex"], man["early"], man["late"]) == ("M", "1178", "1276")
    observations = list(zip(shared, latuotanggu["all_in_pair_order"], strict=True))
    assert all(code in "+." for _, code in observations)
    observed_sites = {p[k] for p, code in observations if code == "+" for k in ("left", "right")}
    assert loci - observed_sites == {"46724022"}
    figure = sorted([r for r in spanning if r["date_source"] == "direct"] +
                    [r for r in series if r["subset"] == "index"], key=lambda r: float(r["date_ce"]))
    assert [(r["person"], r["copies"]) for r in figure] == [
        ("C4783_C202", "2"), ("CSP048", "1"), ("C3991", "1"), ("C403", "1"), ("C5173", "1"),
        ("C5153", "1"), ("C5171", "2"), ("CSP147", "1")]
    print("PASS: 98 pairs, 9 shared sites, 7 cross-interval pairs, 24 comparable people, "
          "12 spanning matches, 11 focal matches, both sensitivity checks, all table cells "
          "and 8 directly dated burials including Sila and Latuotanggu.")


if __name__ == "__main__":
    main()
