"""Audit the locations of segment positives without changing the fitted model."""
import argparse
from collections import defaultdict
from pathlib import Path

from adaptive import PILOT_FILE, segment_support
from benchmark import OUT, key
from panels import read, write
from regional import REGIONS, STUDIES
from study_paths import regional_dir
from regional_segments import MODES, FLAGS, replay

DEST = OUT / "location"
MINIMUM = 1200  # hundredths of a centimorgan
FIELDS = ("llr_all", "llr_tv", "tract_k1_alt_all", "tract_k1_ref_all")


def coincident(tracts):
    """Return the union of intersections in integer hundredths of a centimorgan."""
    grouped = defaultdict(list)
    for r in tracts:
        a, b = (round(float(r[f+"_cm"])*100) for f in ("start", "end"))
        if b < a or r["mode"] not in ("all", "tv"):
            raise ValueError("Invalid tract")
        grouped[int(r["chrom"]), r["mode"]].append((a, b))
    intervals = sorted((c, max(x, u), min(y, v)) for (c, mode), track in grouped.items()
                       if mode == "all" for x, y in track for u, v in grouped.get((c, "tv"), ())
                       if max(x, u) < min(y, v))
    parts = []
    for c, a, b in intervals:
        if parts and parts[-1][0] == c and parts[-1][2] >= a:
            _, lo, hi = parts.pop()
            a, b = lo, max(b, hi)
        parts.append((c, a, b))
    return parts


def audit(h, tracts, disposition):
    """The original disposition includes the identity and allele checks."""
    if disposition != "segment":
        return None
    parts = coincident(tracts)
    lengths = [b-a for _, a, b in parts if b-a >= MINIMUM]
    total = sum(lengths)/100
    longest = max(lengths, default=0)/100
    revised = dict(h, ibd_cm_all=total, ibd_cm_tv=total,
                   max_tract_all=longest, max_tract_tv=longest)
    return dict(overlaps=",".join(f"{c}:{a/100:.2f}-{b/100:.2f}" for c, a, b in parts) or "none",
                total_cm=total, longest_cm=longest, **{k: h[k] for k in FIELDS},
                any_12=int(bool(lengths)), joint=int(segment_support(revised)))


def location_disposition(h, tracts, disposition):
    """Opt in to the joint-length requirement after the usual segment checks."""
    measurements = audit(h, tracts, disposition)
    return "genome" if measurements and not measurements["joint"] else disposition


def compare(name, snp, pilot, workers):
    records, _ = replay(name, snp, pilot, workers, audit=audit)
    baseline = {key(r): r for r in read(regional_dir(name)/"checks.tsv")}
    if len(records) != len(baseline):
        raise ValueError("Changed number of comparisons")
    positives = []
    groups = defaultdict(list)
    for k in sorted(records):
        row = records[k]
        saved = baseline.pop(key(row))
        for field, value in row.items():
            if not field.endswith("_audit") and str(value) != saved[field]:
                raise ValueError((name, k, field, value, saved[field]))
        for tag in saved["groups"].split(","):
            groups[tag].append(row)
        for mode in MODES:
            item = row[mode+"_audit"]
            if item:
                trigger = row["new_pass" if mode.endswith("regional") else "base_pass"]
                positives.append(dict(study=name, id1=row["id1"], id2=row["id2"],
                                      variant=mode, trigger=trigger, **item))
    summary = []
    for r in read(REGIONS/"calls.tsv"):
        if r["study"] != name:
            continue
        subset = groups[r["group"]]
        possible, scored = int(r["possible"]), int(r["scored"])
        for mode in MODES:
            local = mode.endswith("regional")
            trigger = "new_pass" if local else "base_pass"
            hits = [x for x in subset if x[mode] == "segment"]
            screened = [x for x in hits if x[trigger]]
            flags = sum(x[mode] in FLAGS and x[trigger] for x in subset)
            if mode in ("original", "regional"):
                prefix = "new_" if local else "old_"
                if len(screened) != int(r[prefix+"segments"]) or flags != int(r[prefix+"flags"]):
                    raise ValueError((name, mode, r["group"], "original controls"))
            row = dict(study=name, group=r["group"], variant=mode, possible=possible,
                       unscored=possible-scored, scored=scored, inspected=len(subset), flags=flags)
            for label, series in (("screen", screened), ("direct", hits)):
                complete = label == "screen" or len(subset) == scored
                row[label+"_before"] = len(series) if complete else "NA"
                for rule in ("any_12", "joint"):
                    row[label+"_"+rule] = (sum(x[mode+"_audit"][rule] for x in series)
                                            if complete else "NA")
            summary.append(row)
    return positives, summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=6)
    args = cli.parse_args()
    positives, summaries = [], []
    for name in STUDIES:
        rows, stats = compare(name, args.snp, args.pilot, args.workers)
        positives.extend(rows)
        summaries.extend(stats)
    write(DEST/"summary.tsv", summaries)
    write(DEST/"positives.tsv", positives)
