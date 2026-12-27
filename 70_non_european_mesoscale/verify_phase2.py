"""Offline consistency tests for the public Phase 2 releases, using only the standard library."""
import csv
import hashlib
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"


def read(name):
    path = ROOT / "phase2_runs.tsv" if name == "runs" else OUT / f"p2_{name}.tsv"
    with path.open(encoding="utf-8") as f:
        data = list(csv.DictReader(f, delimiter="\t"))
    assert data and all(None not in row and None not in row.values() for row in data), path
    return data


def assets(inputs):
    checked = {r["input_id"]: r["sha256"] for r in inputs}
    assert checked["p2_references.tsv"] == hashlib.sha256((OUT / "p2_references.tsv").read_bytes()).hexdigest()
    refs = {r["filename"]: r for r in read("references")}
    for r in refs.values():
        assert int(r["size_bytes"]) > 0 and re.fullmatch("[0-9a-f]{64}", r["sha256"])
    assert sum(r["group"] == "GLIMPSE2_binary" for r in refs.values()) == 1029
    for name in ("I11095.npz", "beagle.27Feb25.75f.jar"):
        assert checked[name] == refs[name]["sha256"]
    assert len(read("versions")) == 5
    caches = {r["file"]: r["sha256"] for r in read("checkpoints")}
    assert len(caches) == 35 and all(re.fullmatch("[0-9a-f]{64}", v) for v in caches.values())
    sources = read("sources")
    assert len({r["run"] for r in sources}) == len({r["sha256"] for r in sources}) == len(sources) == 9
    assert sum(int(r["size_bytes"]) for r in sources) == 1058480888
    for m, r in zip(read("runs"), sources, strict=True):
        assert all(r[k] == v for k, v in m.items())
        assert re.fullmatch("[0-9a-f]{32}", r["md5"])
        ext = ".sra" if r["sample"] == "EPS001" else ".bam"
        assert checked[r["run"] + ext] == r["sha256"]
        assert r["run"] in r["url"] and re.fullmatch("[0-9a-f]{64}", r["bam_sha256"])
        if ext == ".bam":
            assert r["sha256"] == r["bam_sha256"] and r["bam_bytes"] == r["size_bytes"]
    names = {r["sample"]: r["genetic_id"] for r in sources}
    identity = {(r["sample"], r["compared"]): r for r in read("identity")}
    assert len(identity) == 81
    reads = read("reads")
    assert len(reads) == len({r["master"] for r in reads}) == 9
    for r in reads:
        sid = r["sample_id"]
        assert sid == r["master"] and names[sid] == r["genetic_id"]
        assert r["build"] == "GRCh37" and r["trim_bp"] == "7"
        assert caches[f"counts/{sid}.npz"] == r["counts_sha256"]
        rates = {}
        for other in names:
            d = identity[sid, other]
            rates[other] = int(d["agreements"])/max(int(d["sites"]), 1)
            assert round(rates[other], 6) == float(d["concordance"])
        assert identity[sid, sid]["sites"] == r["tv_compared"] and int(r["tv_compared"]) >= 1000
        assert max(rates, key=rates.get) == sid
        assert round(rates.pop(sid), 6) == float(r["tv_concordance"])
        assert round(max(rates.values()), 6) == float(r["best_other"]) < float(r["tv_concordance"])
    assert len(read("imputation")) == 2
    checks = read("allele_qc")
    assert len(checks) == 8
    for s in checks:
        if s["scope"] == "all_autosomes":
            ref = identity[s["sample"], s["sample"]]
            assert ref["sites"] == s["compared_tv"]
            assert int(s["different_tv"]) == int(ref["sites"]) - int(ref["agreements"])
        elif s["scope"] == "inside":
            assert int(s["different_tv"]) == int(s["two_reads_mixed_tv"]) == 0
            assert int(s["compared_tv"]) >= 400 and int(s["two_reads_tv"]) >= 75
        else:
            assert s["scope"] == "rest_chr" and int(s["two_reads_mixed_tv"]) > 0
    for r in read("imputation"):
        sid = r["sample"]
        assert caches[f"checkpoints/{sid}.npz"] == r["sha256"]
        assert 0 < int(r["called"]) <= int(r["grid_sites"])
        high = int(r["gp99"]) / int(r["called"])
        tv = int(r["concordant_tv"]) / int(r["compared_tv"])
        assert round(high, 6) == float(r["gp99_frac"]) and round(tv, 6) == float(r["tv_agreement"])
        assert int(r["eligible"]) == (high >= .65 and tv >= .99)
    print("[OK] Nine public archives, 81 identity comparisons, reference and checkpoint hashes.")
    return refs, caches


def check_measurements(r):
    n, v, hom, opp = (int(r[k]) for k in ("het", "tv_het", "tv_hom", "tv_opp"))
    assert 0 <= opp <= hom <= int(r["hom"]) and 0 <= v <= n and opp <= int(r["opp"]) <= int(r["hom"])
    copy_ok = v > 0
    for name in ("ref", "core"):
        a, b = int(r[name+"_0"]), int(r[name+"_tv0"])
        assert 0 <= b <= a <= n and 0 <= v-b <= n-a
        assert int(r[name+"_1"]) == n-a and int(r[name+"_tv1"]) == v-b
        assert int(r[name+"_tv_best"]) == min(b, v-b)
        assert int(r[name+"_copy"]) == int(2*b > v)
        direction = (2*a - n)*(2*b - v) > 0
        assert int(r[name+"_direction"]) == direction
        copy_ok = copy_ok and direction and 20*min(b, v-b) <= v
    assert 0 <= int(r["phase_disagree_tv"]) <= v and 0 <= int(r["phase_disagree"]) <= n
    good = hom >= 80 and v >= 20
    low = hom > 0 and 200*opp <= 3*hom
    assert int(r["coverage"]) == good and int(r["low_opp"]) == low and int(r["fixed_copy"]) == copy_ok
    assert int(r["strong"]) == (good and low and copy_ok)


def loci(phase1, panel):
    candidates = {r["modern_id"]: r for r in phase1}
    assert len(candidates) == 3
    peers, focal, neighbors = read("peers"), read("loci"), read("neighbors")
    assert len(peers) == 576 and len(focal) == 3 and len(neighbors) == 14
    for r in peers + neighbors + read("discovery"):
        check_measurements(r)
    assert {r["target"] for r in focal} == set(candidates)
    counts = {
        "HGDP01197.DG": (3, 333, 27, 30, 68),
        "HGDP01196.DG": (2, 333, 16, 25, 52),
        "HGDP00868.DG": (1, 373, 4, 16, 43),
    }
    assert sum(int(r["strong"]) for r in peers) == 0
    assert sum(int(r["coverage"]) for r in neighbors) == 7
    assert not any(int(r["strong"]) for r in neighbors)
    for r in read("discovery"):
        h = candidates[r["target"]]
        assert r["tv_hom"] == h["in_tv_hom"] and r["tv_opp"] == h["in_tv_oh"]
        assert (r["lo_cm"], r["hi_cm"]) == (h["lo_cm"], h["hi_cm"])
    for r in focal:
        h = candidates[r["target"]]
        assert tuple(int(r[k]) for k in ("tv_opp", "tv_hom", "ref_tv_best", "core_tv_best",
                                         "tv_het")) == counts[r["target"]]
        assert int(r["tv_opp_rank"]) == 1 and r["coverage"] == r["low_opp"] == "1"
        assert r["modern"] == r["target"] and r["ancient"] + ".AG" == h["ancient_id"]
        assert r["chrom"] == h["chrom"] and r in peers
        lo, hi = (round(float(h[k])*1e6) for k in ("lo_mb", "hi_mb"))
        assert (int(r["lo_bp"]), int(r["hi_bp"])) == (lo, hi)
        block = [p for p in peers if p["target"] == r["target"]]
        assert {p["modern"] for p in block} == set(panel)
        group = [p for p in block if p["panel"] == r["panel"]]
        assert len(group) == int(r["panel_n"])
        for metric, denom in (("tv_opp", "tv_hom"), ("ref_tv_best", "tv_het"), ("core_tv_best", "tv_het")):
            def rate(p):
                return Fraction(int(p[metric]), int(p[denom])) if int(p[denom]) else 2
            assert int(r[metric+"_rank"]) == 1 + sum(rate(p) < rate(r) for p in group)
        bins = [b for b in read("bins") if b["target"] == r["target"]]
        assert int(bins[0]["start"]) == lo-3000000 and int(bins[-1]["end"]) == hi+3000000
        assert all(int(a["end"])+1 == int(b["start"]) for a, b in zip(bins, bins[1:]))
        inside = [b for b in bins if b["region"] == "inside"]
        assert int(inside[0]["start"]) == lo and int(inside[-1]["end"]) == hi
        for key in ("hom", "opp", "tv_hom", "tv_opp", "het", "tv_het"):
            assert sum(int(b[key]) for b in inside) == int(r[key])
        for name in ("ref", "core"):
            for subset in ("", "tv"):
                column = name+"_"+subset+r[name+"_copy"]
                count = name+("_tv" if subset else "")+"_mismatch"
                assert sum(int(b[count]) for b in inside) == int(r[column])
        seen = {p["neighbor"] for p in neighbors if p["target"] == r["target"]}
        assert seen == ({s["sample"] for s in read("runs")[2:]} if r["chrom"] == "20" else set())
    print(f"[OK] Three frozen windows, 576 phase comparisons, flanks, 14 neighbor checks. "
          f"{sum(int(r['strong']) for r in focal)} pass the fixed-copy criteria.")
    return focal


def genome(refs, caches, panel, focal):
    rows = read("segments")
    grouped = defaultdict(list)
    by_chr = Counter()
    for s in rows:
        ch = int(s["chrom"])
        assert 1 <= ch <= 22 and int(s["hi_bp"]) > int(s["lo_bp"])
        assert float(s["cm"]) >= 4
        assert abs(int(s["sites"])/float(s["cm"]) - float(s["sites_cm"])) < .002
        assert int(s["dense"]) == (float(s["sites_cm"]) >= 220)
        by_chr[s["ancient"], ch] += 1
        if int(s["dense"]):
            grouped[s["ancient"], s["modern"]].append(s)
    scan = read("scan")
    assert len(scan) == len({(r["sample"], r["chrom"]) for r in scan}) == 66
    assert sum(by_chr.values()) == sum(int(r["calls"]) for r in scan)
    for r in scan:
        sid, ch = r["sample"], int(r["chrom"])
        assert sid in {"I11095", "HuaqiaoNL26", "EPS001"} and 1 <= ch <= 22
        assert int(r["calls"]) == by_chr[sid, ch]
        assert int(r["pairs"]) == (1 if sid == "I11095" else 192)
        assert r["modern"] == caches[f"modern_ckpts/modern_chr{ch}.npz"]
        anc = refs["I11095.npz"]["sha256"] if sid == "I11095" else caches[f"checkpoints/{sid}.npz"]
        assert r["ancient"] == anc and r["template"] == refs[f"ch{ch}.h5"]["sha256"]
        assert r["caller"] == refs["stage2_ancient_bam_and_ibd.py"]["sha256"]
    controls = grouped["I11095", "HGDP00623.DG"]
    assert any(s["chrom"] == "13" and 23.99 <= float(s["cm"]) <= 24.02 and
               int(s["lo_bp"]) <= 99320000 and int(s["hi_bp"]) >= 74110000 for s in controls)
    eligible = {s["sample"]: int(s["eligible"]) for s in read("imputation")}
    pairs = read("genome_pairs")
    assert {(p["ancient"], p["modern"]) for p in pairs} == (
        {(sid, m) for sid in eligible for m in panel} | {("I11095", "HGDP00623.DG")})
    assert len(pairs) == 385
    summaries = read("regions")
    groups = {m["genetic_id"]: m["group"] for m in read("modern_panel")}
    assert len(summaries) == 2*(len(set(groups.values())) + 4)
    for row in summaries:
        if row["ancient"] == "EPS001" and row["group"] == "all":
            expected = (20, 27, 17, 26, 0) if row["panel"] == "Americas" else (0, 0, 0, 0, 0)
            assert tuple(int(row[k]) for k in ("people_ge8", "calls_ge8", "spans_ge8",
                                               "raw_lower_ge8", "calls_ge12")) == expected
        if row["ancient"] == "HuaqiaoNL26" and row["group"] in ("all", "China_Miao"):
            expected = (75, 171, 5, 6, 5) if row["panel"] == "East" else (0, 0, 0, 0, 0)
            if row["group"] == "China_Miao":
                expected = (10, 55, 3, 4, 3)
            assert tuple(int(row[k]) for k in ("people_ge4", "calls_ge4", "people_ge8",
                                               "calls_ge8", "spans_ge8")) == expected
        who = {m for m, region in panel.items() if region == row["panel"]
               and row["group"] in ("all", groups[m])}
        part = [r for r in pairs if r["ancient"] == row["ancient"] and r["modern"] in who]
        assert len(who) == len(part) == int(row["tested"]) > 0
        for val in (4, 8, 12):
            assert sum(int(r[f"n{val}"]) for r in part) == int(row[f"calls_ge{val}"])
            if val < 12:
                assert sum(int(r[f"n{val}"]) > 0 for r in part) == int(row[f"people_ge{val}"])
        assert int(row["raw_lower_ge8"]) <= int(row["raw_tested_ge8"]) <= int(row["calls_ge8"])
        long = sorted([s for m in who for s in grouped[row["ancient"], m] if float(s["cm"]) >= 8],
                      key=lambda t: (t["chrom"], int(t["lo_bp"])))
        end, spans = {}, 0
        for s in long:
            c = s["chrom"]
            if int(s["lo_bp"]) > end.get(c, 0):
                spans += 1
            end[c] = max(int(s["hi_bp"]), end.get(c, 0))
        assert spans == int(row["spans_ge8"])
    for p in pairs:
        assert int(p["eligible"]) == eligible.get(p["ancient"], 1)
        kept = []
        for s in sorted(grouped[p["ancient"], p["modern"]], key=lambda x: -float(x["cm"])):
            if all(t["chrom"] != s["chrom"] or int(s["lo_bp"]) > int(t["hi_bp"])
                   or int(t["lo_bp"]) > int(s["hi_bp"]) for t in kept):
                kept.append(s)
        for level in (4, 8, 12):
            assert sum(float(s["cm"]) >= level for s in kept) == int(p[f"n{level}"])
        assert max((float(s["cm"]) for s in kept), default=0) == float(p["max_cm"])
        assert abs(sum(float(s["cm"]) for s in kept if float(s["cm"]) >= 8)
                   - float(p["total_ge8_cm"])) < .00001
    checks = read("conflicts")
    assert len(checks) == 12
    overlaps = read("overlaps")
    assert len(overlaps) == 3
    cores = read("cores")
    assert len(cores) == 2
    assert {r["modern"] for r in cores} == {"HGDP01196.DG", "HGDP01197.DG"}
    for c in cores:
        check_measurements(c)
        assert c["tv_opp"] == c["strong"] == "0"
        assert c["coverage"] == "1" and int(c["tv_hom"]) in (268, 269)
        t, = [s for s in grouped[c["ancient"], c["modern"]] if
              all(s[k] == c[k] for k in ("chrom", "lo_bp", "hi_bp"))]
        assert t["gp_opp"] == "0" and t["raw_tv_hom"] == c["tv_hom"]
    gaps = read("marker_gaps")
    assert len(gaps) == 33
    for g in gaps:
        assert int(g["step_bp"]) == int(g["gap_right_bp"]) - int(g["gap_left_bp"])
        assert abs(sum(float(g[k]) for k in ("left_cm", "gap_cm", "right_cm")) - float(g["cm"])) < .001
    for sid, n, people in (("EPS001", 19, 15), ("HuaqiaoNL26", 5, 5)):
        kept = [r for r in gaps if r["ancient"] == sid and int(r["step_bp"]) < 1000000]
        assert len(kept) == n and len({r["modern"] for r in kept}) == people
    for h in focal:
        r, = [r for r in overlaps if r["modern"] == h["target"]]
        assert all(r[k] == h[k] for k in ("ancient", "chrom", "lo_bp", "hi_bp"))
        for field in ("tv_hom", "tv_opp"):
            assert r["raw_"+field] == h[field]
        a, b = int(r["lo_bp"]), int(r["hi_bp"])
        calls = [s for s in grouped[r["ancient"], r["modern"]] if s["chrom"] == r["chrom"]]
        length = max([0] + [min(b, int(s["hi_bp"])) - max(a, int(s["lo_bp"])) + 1 for s in calls])
        assert length == int(r["overlap_bp"]) and round(length/(b-a+1), 6) == float(r["fraction"])
        assert int(r["half"]) == (eligible[r["ancient"]] and 2*length >= b-a+1)
        assert int(r["half"]) == (r["ancient"] == "HuaqiaoNL26")
        assert (round(float(r["call_cm"]), 2), round(float(r["fraction"])*100, 1)) == {
            "HGDP01197.DG": (7.12, 82.8), "HGDP01196.DG": (6.96, 82.5),
            "HGDP00868.DG": (0, 0)}[r["modern"]]
        split = [x for x in checks if x["modern"] == h["target"]]
        assert {x["direct_2M"] for x in split} == {"ancient", "modern", "both", "neither"}
        for col in ("gp_hom", "gp_opp", "gp_tv_hom", "gp_tv_opp"):
            assert sum(int(x[col]) for x in split) == int(r[col])
        for x in split:
            assert int(x["tv_reads_support_ancient_gp"]) <= int(x["tv_conflicts_with_reads"]) <= int(x["gp_tv_opp"])
    print(f"[OK] All 22 autosomes and 385 pairs, positive control recovered, {len(rows)} calls audited. "
          f"{sum(int(s['half']) for s in overlaps)} of 3 intervals have half coverage.")


def verify(inputs, hits, moderns):
    refs, caches = assets(inputs)
    panel = {p["genetic_id"]: p["panel"] for p in read("modern_panel")}
    assert Counter(panel.values()) == dict(East=107, Americas=64, distant=20, control=1)
    assert set(panel) <= {s["genetic_id"] for s in moderns if s["in_unrel_core"] == "1"}
    assert {int(c["chrom"]) for c in read("modern_qc")} == set(range(1, 23))
    assert all(float(c["typed_conc"]) >= .995 for c in read("modern_qc"))
    assert {int(c["chrom"]) for c in read("rephase_qc")} == {8, 20}
    assert all(float(c["concordance"]) >= .995 and int(c["panel"]) == 3121 for c in read("rephase_qc"))
    focal = loci(hits, panel)
    genome(refs, caches, panel, focal)
    for ext in ("png", "pdf"):
        assert (ROOT / "figures" / f"study70_reads_and_phase.{ext}").stat().st_size > 15000
