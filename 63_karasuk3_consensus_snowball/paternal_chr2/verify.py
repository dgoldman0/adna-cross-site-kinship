"""Verify the compact study records offline or independently recount the prepared interval."""
import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path

from cohort import HERE, ROOT, TARGETS, FAMILY, read, record


def integers(row, keys):
    return tuple(int(row[k]) for k in keys.split())


def verify_inputs(out):
    original = {r["input_id"]: r["sha256"] for r in read(HERE.parent / "outputs/inputs.tsv")}
    pins = read(out / "inputs.tsv")
    assert len(pins) == len({r["input_id"] for r in pins}) == 31
    for r in pins:
        name = r["input_id"]
        assert len(bytes.fromhex(r["sha256"])) == 32 and int(r["size_bytes"]) > 0
        if name.startswith("original/"):
            path = HERE.parent / "outputs" / Path(name).name
        elif name.endswith("people.tsv"):
            path = ROOT / name
        elif name == "roster.tsv":
            path = out / name
        else:
            path = HERE / name
        if path.is_file():
            actual = record(path, name, r["public_source_accession"])
            assert actual == {**r, "size_bytes": int(r["size_bytes"])}, name
        key = {"target_32panel_dated/panel.npz": "partitioned_cohort_panel.npz",
               "target_32panel_dated/panel.tsv": "target_32panel_dated_panel.tsv",
               "diploid_karasuk3/panel.npz": "diploid_karasuk3_panel.npz",
               "afanasievo_targets/panel.npz": "afanasievo_targets_panel.npz"}.get(name, name)
        if name.endswith("/markers.snp"):
            key = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
        if key in original:
            assert original[key] == r["sha256"], name
    for p in (HERE / "DESIGN.md", HERE / "CONTROL_REVIEW.md", HERE / "README.md",
              HERE / "cohort.py", HERE / "compare.py", HERE / "inheritance.py", HERE / "extract.py",
              HERE / "figure.py", HERE / "figures/paternal_chr2.png", HERE / "figures/paternal_chr2.pdf"):
        assert p.is_file() and p.stat().st_size > 0, p


def verify_tables(out):
    def table(name):
        return read(out / (name + ".tsv"))

    roster = {r["genetic_id"]: r for r in table("roster")}
    assert len(roster) == len({r["master_id"] for r in roster.values()}) == 114
    assert Counter(r["role"] for r in roster.values()) == dict(replicate=4, peer=105, sibling=2, target=3)
    assert [int(r["chrom"]) for r in table("identity")] == list(range(1, 23))
    assert sum(int(r["markers"]) for r in table("identity")) == 1243531
    assert len(table("availability")) == 118
    assert {r["genetic_id"] for r in table("availability") if r["bundle"] == "public_only"} == set(FAMILY)
    assert len(table("replicates")) == 4
    assert all(int(r["same"]) >= .995 * int(r["jointly_called"]) for r in table("replicates"))
    assert [integers(r, "checks correct tv_checks tv_correct passed") for r in table("controls")] == [
        (327, 312, 66, 63, 0), (347, 327, 69, 64, 0), (373, 339, 75, 68, 0)]
    review = table("control_review")
    assert [integers(r, "checks correct") for r in review[:4]] == [(301, 300), (72, 39), (60, 59), (15, 9)]
    assert int(review[1]["other_matches"]) == 33
    bins = {(r["window"], r["kind"]): r for r in table("transmission")}
    assert len(bins) == 60
    assert integers(bins["96-104", "all"], "markers informative same different primary all_shared") == (
        2965, 74, 70, 4, 58, 2571)
    assert integers(bins["96-104", "tv"], "informative primary") == (15, 12)
    assert bins["96-104", "all"]["state"] == "mixed"
    for r in table("marker_availability"):
        w, k = r["window"], r["kind"]
        s = bins[w, k]
        assert sum(integers(r, "father_missing father_hom father_het")) == int(s["markers"])
        assert sum(integers(r, "mother_missing mother_het mother_hom")) == int(r["father_het"])
        assert sum(integers(r, "son_missing incompatible different both_hom both_het")) == int(r["mother_hom"])
        assert int(r["both_het"]) == int(s["primary"])
        assert sum(integers(r, "shared_father_hom shared_father_het")) == int(s["all_shared"])
        if (w, k) == ("96-100", "all"):
            assert integers(r, "father_hom father_het both_het") == (1469, 2, 0)
        if (w, k) == ("100-104", "all"):
            assert integers(r, "father_hom father_het both_het") == (1304, 152, 58)
    for kind in ("all", "tv"):
        for width in (1, 2, 4):
            parts = [bins[f"{i}-{i+width}", kind] for i in range(92, 108, width)]
            for key in ("markers", "primary", "same", "different", "all_shared", "all_split"):
                assert sum(int(p[key]) for p in parts) == int(bins["92-108", kind][key])
    assert len(table("joint")) == 26 and len(table("siblings")) == 52 and len(table("different")) == 78
    assert all(int(r["calls"]) == int(r["first"]) + int(r["second"]) for r in table("different"))
    assert integers(table("joint")[0], "all_called agree_0 agree_1 agree_2 agree_3") == (18, 9, 7, 1, 1)
    for r in table("joint"):
        assert int(r["all_called"]) == sum(int(r[f"agree_{i}"]) for i in range(4))

    results = table("contrasts")
    assert len(results) == 90 and all(r["interpretation"] == "diagnostic_only" for r in results)
    expected = [(37, 8, 7, 3, 30, 23, 4, 4, 15), (28, 10, 3, 0, 14, 3, 2, 0, 1),
                (46, 6, 10, 1, 4, 4, 0, 0, 4)]
    pairs = table("pairs")
    assert len(pairs) == len({r["peer"] for r in pairs}) == 105
    assert {r["peer"] for r in pairs} == {g for g, r in roster.items() if r["role"] == "peer"}
    for r in results:
        assert int(r["wins"]) + int(r["ties"]) + int(r["losses"]) == int(r["usable"])
        assert int(r["matches"]) <= int(r["calls"]) <= int(r["sites"])
        assert int(r["tv_matches"]) <= int(r["tv_calls"]) <= int(r["tv_sites"])
        if r["window"] != "96-104" or r["markers"] != "primary":
            continue
        t, pool = r["target"], r["pool"]
        selected = [q for q in pairs if q["target"] == t and
                    (pool == "all_assays" or roster[q["peer"]]["same_assay"] == "1") and
                    (pool != "other_sites" or roster[q["peer"]]["same_site"] == "0")]
        eligible = [q for q in selected if int(q["common"]) >= 10 and int(q["tv_common"]) >= 3]
        assert integers(r, "peers usable") == (len(selected), len(eligible))
        for prefix in ("", "tv_"):
            differences = [Fraction(int(q[prefix + "person_match"]) - int(q[prefix + "peer_match"]),
                                    int(q[prefix + "common"])) for q in eligible]
            assert abs(float(r[prefix + "difference"]) - sum(differences) / len(eligible)) < 5.1e-9
            if not prefix:
                assert int(r["wins"]) == sum(d > 0 for d in differences)
        if pool == "same_assay":
            assert integers(r, "calls matches tv_calls tv_matches peers usable wins ties losses") == expected[TARGETS.index(t)]
        assert r["criterion"] == ("sparse" if t == "VLI076.AG" else "unmet")
    counts = []
    for t in TARGETS:
        rows = [r for r in table("recovery") if r["target"] == t]
        assert {r["substitute"] for r in rows} == {
            g for g, r in roster.items() if r["target"] == t and r["role"] == "peer" and r["same_assay"] == "1"}
        counts.append((sum(r["criterion"] == "met" for r in rows), sum(int(r["draws"]) for r in rows),
                       sum(int(r["recovered"]) for r in rows if r["draws"] != "0")))
    assert counts == [(0, 15000, 14079), (2, 7000, 5956), (0, 4000, 3794)]
    print("Verified 114 people, 22 chromosomes, 58 reserved positions, 105 peer comparisons and 26,000 draws.")
    print("Both hidden-father controls failed. Two targets missed the criterion and one was sparse.")


def recount(prepared, out):
    """Scalar reconstruction from local calls, without the transmission or scoring functions."""
    import numpy as np
    from extract import versions
    assert versions() == read(out / "versions.tsv")
    with np.load(prepared / "interval.npz", allow_pickle=False) as data:
        genotypes = data["family"].astype(int).T.tolist()
        cm, tv = data["cm"], data["tv"]
        calls = dict(zip(data["gids"], data["single"].tolist()))
    sites = []
    controls = [[], []]
    original = []
    for i, (f, m, a, b) in enumerate(genotypes):
        if f in (0, 2) and m in (0, 2):
            for j, child in enumerate((a, b)):
                if child == 1:
                    controls[j].append((f != m, tv[i]))
        if f == a == b == 1 and m in (0, 2) and 96 <= cm[i] <= 104:
            sites.append((i, 2 - m))
        if f == 1 and m in (0, 2) and a < 3 and b < 3 and 96 <= cm[i] <= 104:
            original.append((a != b, a != 2 - m and b != 2 - m))
    assert len(sites) == 58 and all(101 <= cm[i] <= 104 for i, y in sites)
    assert len(original) == 76 and sum(diff for diff, ok in original) == 6
    assert sum(ok for diff, ok in original) == 74 and sum(diff and ok for diff, ok in original) == 4
    for checks, row in zip(controls, read(out / "controls.tsv")):
        assert (len(checks), sum(m for m, v in checks), sum(v for m, v in checks),
                sum(m and v for m, v in checks)) == integers(row, "checks correct tv_checks tv_correct")
    for row in read(out / "pairs.tsv"):
        a, b = calls[row["target"]], calls[row["peer"]]
        for prefix in ("", "tv_"):
            common = [(i, y) for i, y in sites if a[i] != 3 and b[i] != 3 and (not prefix or tv[i])]
            assert (len(common), sum(a[i] == y for i, y in common), sum(b[i] == y for i, y in common)) == tuple(
                int(row[prefix + k]) for k in ("common", "person_match", "peer_match"))
    print("Independent recount of family controls, sibling differences and peer counts passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, help="Recount the local interval on the compute host")
    parser.add_argument("--out", type=Path, default=HERE / "outputs")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are required")
    verify_tables(args.out)
    if args.prepared:
        recount(args.prepared, args.out)
    else:
        verify_inputs(args.out)
