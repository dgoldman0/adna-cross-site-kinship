"""Recover the positive control and search both focal genomes against the moderns."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import h5py
import numpy as np

from phase2_common import CTRL, HAP, HITS, OUT, PREV, RUNS, WORK, read, roster, sha, write
from phase2_reads import majority
from phase2_loci import bounds
import stage2_ancient_bam_and_ibd as s52

CONTROL = "I11095"
CTRL_MOD = "HGDP00623.DG"
ANCIENTS = {r["sample"]: r["genetic_id"] for r in RUNS[:2]} | {CONTROL: "I11095.AG"}
SCANS = WORK / "scans"
CHRS = [13, 8, 20] + [c for c in range(1, 23) if c not in (8, 13, 20)]


def anc_dir(sid):
    return (CTRL if sid == CONTROL else WORK) / "checkpoints"


def run_one(job):
    sid, ch = job
    dst = SCANS / sid
    dst.mkdir(exist_ok=True, parents=True)
    index = dst / f"chr{ch}.json"
    mpath = WORK / f"modern_ckpts/modern_chr{ch}.npz"
    inputs = dict(ancient=sha(anc_dir(sid) / f"{sid}.npz"), modern=sha(mpath),
                  template=sha(CTRL / f"ancibd_h5/ch{ch}.h5"),
                  caller=sha(PREV / "stage2_ancient_bam_and_ibd.py"))
    if index.is_file():
        info = json.loads(index.read_text())
        assert inputs == info["inputs"], "Changed file under saved ancIBD result"
        return sid, ch, len(info["records"])
    ids = [r["genetic_id"] for r in roster()[1]]
    with np.load(mpath) as z:
        assert z["gids"].tolist() == ids and z["typed_conc"] >= .995
    ancient = ANCIENTS[sid]
    recs = [dict(genetic_id=ancient, sample_id=sid)]
    # The Study 52 writer uses the chromosome 1 sample order. Check each file above.
    # One worker handles just one chromosome at a time, allowing partial restarts.
    s52.h5py = h5py
    s52.AUTOSOMES = [ch]
    samples = s52.build_joint_hdf5(CTRL / "ancibd_h5", recs, anc_dir(sid),
                                   WORK / "modern_ckpts", HAP, dst)
    assert samples == [ancient] + ids
    pairs = [(ancient, g) for g in ([CTRL_MOD] if sid == CONTROL else ids)]
    _, calls = s52._ancibd_chr_worker((ch, str(dst / "ch"), samples, pairs, 4.0))
    records = []
    for t in calls:
        assert t["iid1"] == ancient and (ancient, t["iid2"]) in pairs and int(t["ch"]) == ch
        length = 100 * float(t["lengthM"])
        if length < 4:
            continue
        density = int(t["length"]) / length
        records.append(dict(ancient=sid, modern=t["iid2"], chrom=ch, lo_bp=int(t["StartBP"]),
                            hi_bp=int(t["EndBP"]), cm=round(length, 6), sites=int(t["length"]),
                            sites_cm=round(density, 4), dense=int(density >= 220),
                            kind=t["segment_type"]))
    temp = index.with_suffix(".tmp")
    temp.write_text(json.dumps(dict(inputs=inputs, pairs=len(pairs), records=records), indent=2))
    temp.replace(index)
    return sid, ch, len(records)


def audit(sid, ch, intervals, ids):
    """Use original GP arrays, excluding prior substitutions in the joint HDF5s."""
    with h5py.File(HAP / f"chr{ch}.hdf5") as f:
        bp = f["variants/POS"][:]
        ref = s52.decode_allele_arr(f["variants/REF"][:])
        alt = s52.decode_allele_arr(f["variants/ALT"][:])
        tv = np.array([(a+b) not in ("AG", "GA", "CT", "TC") for a, b in zip(ref, alt)])
    with np.load(anc_dir(sid) / f"{sid}.npz") as z:
        agp = z[f"gp_{ch}"]
    with np.load(WORK / f"modern_ckpts/modern_chr{ch}.npz") as z:
        mgp = z["gp"]
        assert z["gids"].tolist() == ids
    if sid != CONTROL:
        with np.load(WORK / f"counts/{sid}.npz") as z:
            raw = majority(z[str(ch)])
        with np.load(WORK / f"slices/modern{ch}.npz") as z:
            rpos, rtv, g = z["bp"], z["tv"], z["G"]
            assert z["gids"].tolist() == ids
    for r in intervals:
        k = ids.index(r["modern"])
        a, b = r["lo_bp"], r["hi_bp"]
        p = mgp[:, k, :]
        inside = (bp >= a) & (bp <= b)
        hom = ((agp[:, 0] >= .99) | (agp[:, 2] >= .99)) & ((p[:, 0] >= .99) | (p[:, 2] >= .99))
        opp = ((agp[:, 0] >= .99) & (p[:, 2] >= .99)) | ((agp[:, 2] >= .99) & (p[:, 0] >= .99))
        r.update(grid=int(inside.sum()), called=int((inside & np.isfinite(agp).all(axis=1)).sum()),
                 gp99=int((inside & (agp.max(axis=1) >= .99)).sum()),
                 gp99_het=int((inside & (agp[:, 1] >= .99)).sum()),
                 gp_hom=int((inside & hom).sum()), gp_opp=int((inside & opp).sum()),
                 gp_tv_hom=int((inside & tv & hom).sum()), gp_tv_opp=int((inside & tv & opp).sum()),
                 outside_gp_hom=int((~inside & hom).sum()), outside_gp_opp=int((~inside & opp).sum()))
        if sid == CONTROL:
            r.update(raw_tv_hom="NA", raw_tv_opp="NA", outside_raw_tv_hom="NA", outside_raw_tv_opp="NA")
            continue
        within = (rpos >= a) & (rpos <= b)
        comp = rtv & (raw >= 0) & ((g[k] == 0) | (g[k] == 2))
        wrong = comp & (2*raw != g[k])
        r.update(raw_tv_hom=int((within & comp).sum()), raw_tv_opp=int((within & wrong).sum()),
                 outside_raw_tv_hom=int((~within & comp).sum()), outside_raw_tv_opp=int((~within & wrong).sum()))


def independent(rows):
    # Count overlapping calls once per pair. Prefer the longest retained call.
    keep = []
    for row in sorted((r for r in rows if r["dense"]), key=lambda r: -r["cm"]):
        if not any(row["chrom"] == k["chrom"] and k["lo_bp"] <= row["hi_bp"]
                   and row["lo_bp"] <= k["hi_bp"] for k in keep):
            keep.append(row)
    return keep


def summarize(sid, panel, calls):
    """Descriptive counts. A merged span may contain several distinct haplotypes."""
    grouped = [(p["panel"], p["group"], p["genetic_id"]) for p in panel]
    for region, group in sorted({(p, g) for p, g, _ in grouped} | {(p, "all") for p, _, _ in grouped}):
        moderns = {m for p, g, m in grouped if p == region and group in (g, "all")}
        kept = [r for m in sorted(moderns)
                for r in independent([t for t in calls if t["ancient"] == sid and t["modern"] == m])]
        long = [r for r in kept if r["cm"] >= 8]
        spans = 0
        end = {}
        comparable = closer = 0
        for s in sorted(long, key=lambda t: (t["chrom"], t["lo_bp"])):
            ch = s["chrom"]
            spans += s["lo_bp"] > end.get(ch, 0)
            end[ch] = max(end.get(ch, 0), s["hi_bp"])
            if s["raw_tv_hom"] and s["outside_raw_tv_hom"]:
                comparable += 1
                closer += (s["raw_tv_opp"] * s["outside_raw_tv_hom"]
                           < s["outside_raw_tv_opp"] * s["raw_tv_hom"])
        yield dict(ancient=sid, panel=region, group=group, tested=len(moderns),
                   people_ge4=len({r["modern"] for r in kept}), calls_ge4=len(kept),
                   people_ge8=len({r["modern"] for r in long}), calls_ge8=len(long),
                   spans_ge8=spans, raw_tested_ge8=comparable, raw_lower_ge8=closer,
                   calls_ge12=sum(r["cm"] >= 12 for r in long),
                   longest_cm=max((r["cm"] for r in kept), default=0))


def report():
    panel = roster()[1]
    ids = [p["genetic_id"] for p in panel]
    calls, fixed, checks, pairs = [], [], [], []
    for sid, ancient in ANCIENTS.items():
        eligible = int(sid == CONTROL or read(WORK / f"reports/{sid}_gp.tsv")[0]["eligible"] == "1")
        for ch in range(1, 23):
            result = json.loads((SCANS / sid / f"chr{ch}.json").read_text())
            rows = result["records"]
            checks.append(dict(sample=sid, chrom=ch, pairs=result["pairs"], calls=len(rows),
                               **result["inputs"]))
            frozen = []
            for h in HITS:
                if h["ancient_id"] != ancient or int(h["chrom"]) != ch:
                    continue
                a, b = bounds(h)
                same = [r for r in rows if r["modern"] == h["modern_id"] and r["dense"]]
                def overlap(t):
                    return max(0, min(b, t["hi_bp"]) - max(a, t["lo_bp"]) + 1)
                best = max(same, key=lambda t: (overlap(t), t["cm"]), default=None)
                length = overlap(best) if best else 0
                frozen.append(dict(ancient=sid, modern=h["modern_id"], chrom=ch, lo_bp=a, hi_bp=b,
                                   overlap_bp=length, fraction=round(length/(b-a+1), 6),
                                   call_cm=best["cm"] if length else 0,
                                   call_lo=best["lo_bp"] if length else "", call_hi=best["hi_bp"] if length else "",
                                   eligible=eligible, half=int(eligible and 2*length >= b-a+1)))
            if rows or frozen:
                audit(sid, ch, rows + frozen, ids)
            fixed.extend(frozen)
            calls.extend(rows)
        for p in panel:
            m = p["genetic_id"]
            if sid == CONTROL and m != CTRL_MOD:
                continue
            seg = independent([r for r in calls if r["ancient"] == sid and r["modern"] == m])
            pairs.append(dict(ancient=sid, modern=m, group=p["group"], panel=p["panel"],
                              eligible=eligible, n4=len(seg), n8=sum(t["cm"] >= 8 for t in seg),
                              n12=sum(t["cm"] >= 12 for t in seg),
                              max_cm=max((t["cm"] for t in seg), default=0),
                              total_ge8_cm=round(sum(t["cm"] for t in seg if t["cm"] >= 8), 5)))
    assert any(r["ancient"] == CONTROL and r["chrom"] == 13 and r["dense"] and r["cm"] >= 12
               and r["lo_bp"] <= 99320000 and r["hi_bp"] >= 74110000 for r in calls)
    write(OUT / "p2_scan.tsv", checks)
    write(OUT / "p2_segments.tsv", calls)
    write(OUT / "p2_genome_pairs.tsv", pairs)
    write(OUT / "p2_regions.tsv", [r for rec in RUNS[:2] for r in summarize(rec["sample"], panel, calls)])
    write(OUT / "p2_overlaps.tsv", fixed)
    print("Segments", len(calls), "pairs", len(pairs), "fixed", fixed)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", choices=ANCIENTS)
    ap.add_argument("--chrom", type=int, choices=CHRS)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--report", action="store_true")
    args = ap.parse_args()
    if args.report:
        report()
    else:
        assert 1 <= args.workers <= 16
        jobs = [(s, c) for s in ANCIENTS if not args.sample or s == args.sample
                for c in CHRS if not args.chrom or args.chrom == c]
        with ProcessPoolExecutor(args.workers) as pool:
            for done in pool.map(run_one, jobs):
                print("Finished", done, flush=True)
