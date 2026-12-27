"""Run the fixed chromosome 2 comparisons. Never promote a result across a failed control."""
import argparse
from pathlib import Path
import shutil

import numpy as np

from cohort import TARGETS, read, write, record
from extract import versions
from inheritance import infer, intervals

FLOORS = {"primary": (20, 5, 10, 3), "shared": (50, 10, 25, 5)}


def contrast(x, peers, tv, floors, rng=None):
    """Entries are 1 for agreement, 0 for disagreement and -1 for missing."""
    min_n, min_tv, pair_n, pair_tv = floors
    present = x >= 0
    common = (peers >= 0) & present
    counts = common.sum(axis=1)
    ntv = common[:, tv].sum(axis=1)
    usable = (counts >= pair_n) & (ntv >= pair_tv)
    n, v = int(present.sum()), int((present & tv).sum())
    enough = n >= min_n and v >= min_tv and usable.sum() >= 3
    matches = common & (x == 1)
    ref = common & (peers == 1)
    details = dict(common=counts, person_match=matches.sum(axis=1), peer_match=ref.sum(axis=1),
                   tv_common=ntv, tv_person_match=matches[:, tv].sum(axis=1),
                   tv_peer_match=ref[:, tv].sum(axis=1), usable=usable.astype(int))
    wins = ties = losses = 0
    delta = delta_tv = "."
    qualified = False
    recovered = "."
    if usable.any():
        joint = common[usable]
        ref_n = details["peer_match"][usable]
        ref_v = details["tv_peer_match"][usable]
        diff = details["person_match"][usable] - ref_n
        diff_v = details["tv_person_match"][usable] - ref_v
        wins, ties, losses = (int(z.sum()) for z in (diff > 0, diff == 0, diff < 0))
        delta = float(np.mean(diff / counts[usable]))
        delta_tv = float(np.mean(diff_v / ntv[usable]))
        qualified = enough and 5 * wins >= 4 * len(diff) and delta > 1e-12 and delta_tv > 1e-12
        if rng is not None and enough:
            # Keep peer calls, linkage and missingness on the background chromosome.
            # At each observed position sample either that allele or the predicted one.
            simulated = np.broadcast_to(x == 1, (1000, len(x))).copy()
            simulated[:, present] |= rng.random((1000, n)) < .5
            d = simulated.astype(np.int32) @ joint.T.astype(np.int32) - ref_n
            dt = simulated[:, tv].astype(np.int32) @ joint[:, tv].T.astype(np.int32) - ref_v
            ok = ((5 * (d > 0).sum(axis=1) >= 4 * len(diff)) &
                  ((d / counts[usable]).mean(axis=1) > 1e-12) &
                  ((dt / ntv[usable]).mean(axis=1) > 1e-12))
            recovered = int(ok.sum())
    row = dict(sites=len(x), calls=n, matches=int((x == 1).sum()),
               tv_sites=int(tv.sum()), tv_calls=v, tv_matches=int(((x == 1) & tv).sum()),
               peers=len(peers), usable=int(usable.sum()), wins=wins, ties=ties, losses=losses,
               difference=round(delta, 8) if delta != "." else ".",
               tv_difference=round(delta_tv, 8) if delta_tv != "." else ".",
               criterion=("sparse" if not enough else "met" if qualified else "unmet"))
    return row, details, recovered


def select_peers(roster, target, pool):
    return sorted(r["genetic_id"] for r in roster if r["target"] == target and r["role"] == "peer"
                  and (pool == "all_assays" or r["same_assay"] == "1")
                  and (pool != "other_sites" or r["same_site"] == "0"))


def compare(prepared, out):
    assert __debug__
    assert versions() == read(prepared / "versions.tsv")
    out.mkdir(parents=True, exist_ok=False)
    roster = read(prepared / "roster.tsv")
    for path in sorted(prepared.glob("*.tsv")):
        shutil.copyfile(path, out / path.name)
    inputs = read(out / "inputs.tsv")
    for name in ("cohort.py", "extract.py", "inheritance.py", "compare.py", "CONTROL_REVIEW.md"):
        inputs.append(record(Path(__file__).parent / name, name, "Study 63 chromosome 2"))
    write(out / "inputs.tsv", inputs)
    with np.load(prepared / "interval.npz", allow_pickle=False) as data:
        passed, p = infer(data, out)
        cm, tv = data["cm"], data["tv"]
        assert data["gids"].tolist() == [r["genetic_id"] for r in roster]
        calls = {g: x for g, x in zip(data["gids"], data["single"])}
    status = "controls_passed" if passed else "diagnostic_only"
    core = (cm >= 96) & (cm <= 104)
    regions = [("96-104", core), *intervals(cm, 4), *intervals(cm, 2)]
    summaries, pairs, calibration, joint, relatives, split = [], [], [], [], [], []
    rng = np.random.default_rng(6302)
    for label, region in regions:
        for kind in ("primary", "shared"):
            mask = region & p[kind]
            compared = {g: np.where(y[mask] == 3, -1, (y[mask] == p["first"][mask]).astype(np.int8))
                        for g, y in calls.items()}
            tv_m = tv[mask]
            keys = dict(window=label, markers=kind)
            if kind == "primary":
                tg = np.stack([compared[g] for g in TARGETS])
                all_called = (tg >= 0).all(axis=0)
                for cls, keep in (("all", all_called), ("tv", all_called & tv_m)):
                    hits = tg[:, keep].sum(axis=0)
                    joint.append(dict(window=label, kind=cls, all_called=int(keep.sum()),
                                      **{f"agree_{n}": int((hits == n).sum()) for n in range(4)}))
            for t in TARGETS:
                pools = ["same_assay"]
                if label == "96-104":
                    pools.extend(["all_assays", "other_sites"])
                for pool in pools:
                    names = select_peers(roster, t, pool)
                    peers = np.stack([compared[g] for g in names])
                    result, details, _ = contrast(compared[t], peers, tv_m, FLOORS[kind])
                    summaries.append(dict(**keys, target=t, pool=pool, **result, interpretation=status))
                    if kind == "primary" and label == "96-104" and pool == "all_assays":
                        for i, g in enumerate(names):
                            pairs.append(dict(target=t, peer=g,
                                              **{k: int(v[i]) for k, v in details.items()}))
            for r in roster:
                if r["role"] == "sibling":
                    y = compared[r["genetic_id"]]
                    relatives.append(dict(**keys, target=r["target"], sibling=r["genetic_id"],
                                          calls=int((y >= 0).sum()), matches=int((y == 1).sum()),
                                          tv_calls=int((y[tv_m] >= 0).sum()),
                                          tv_matches=int((y[tv_m] == 1).sum())))
            if kind == "primary" and label == "96-104":
                for t in sorted(TARGETS):
                    names = select_peers(roster, t, "same_assay")
                    for g in names:
                        peers = np.stack([compared[h] for h in names if g != h])
                        summary, _, recovered = contrast(compared[g], peers, tv_m, FLOORS[kind], rng)
                        calibration.append(dict(target=t, substitute=g, **summary,
                                                draws=1000 if recovered != "." else 0, recovered=recovered))
        for t in TARGETS:
            for cls, mask in (("all", region & p["split"]), ("tv", region & p["split"] & tv)):
                seen = mask & (calls[t] != 3)
                split.append(dict(window=label, target=t, kind=cls, positions=int(mask.sum()),
                                  calls=int(seen.sum()), first=int((calls[t][seen] == p["first"][seen]).sum()),
                                  second=int((calls[t][seen] == p["second"][seen]).sum())))
    for name, rows in [("contrasts", summaries), ("pairs", pairs), ("recovery", calibration),
                       ("joint", joint), ("siblings", relatives), ("different", split)]:
        write(out / (name + ".tsv"), rows)
    primary = [r for r in summaries if r["markers"] == "primary" and r["window"] == "96-104"
               and r["pool"] == "same_assay"]
    print(status, "targets meeting criterion", sum(r["criterion"] == "met" for r in primary),
          "of", len(primary))
    for row in primary:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    compare(args.prepared, args.out)
