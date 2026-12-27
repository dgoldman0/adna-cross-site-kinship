"""Test the nested maternal match with direct observations, using the Study 13 grid."""
from collections import defaultdict
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from interval_review import SNP, Review, archive, cli, controls, read, record, write
from family import Grid
from identity import PRIOR
from search import Panel, TARGET

OVERLAP = (57306910, 90082265)
DAUGHTER = (30575473, 90868442)
LEFT = (DAUGHTER[0], OVERLAP[0]-1)
OTHER = (39316732, 49178311)


def region(g, limits):
    return (g.pos >= limits[0]) & (g.pos <= limits[1])


def run(args):
    assert __debug__
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    prev = HERE.parent/"outputs"
    pins = read(args.prepared/"prepared.tsv")
    hashes = {r["input_id"]: r["sha256"] for r in pins}
    for path, name in ((args.snp, SNP), (args.genotypes, "viking_aadr_2m.npz")):
        assert record(path, name, "")["sha256"] == hashes[name]
    for name in ("roster", "identity", "roles"):
        shutil.copyfile(args.prepared/(name+".tsv"), out/(name+".tsv"))
    versions = read(args.prepared/"versions.tsv")
    for pkg, v in (("python_analysis", sys.version.split()[0]), ("numpy_analysis", np.__version__),
                   ("h5py_analysis", h5py.__version__)):
        versions.append(dict(package=pkg, version=v))
    write(out/"versions.tsv", versions)
    archived = {r["file"]: r for r in read(prev/"inputs.tsv")}
    roster = {r["genetic_id"]: r for r in read(out/"roster.tsv")}
    peers = [g for g,r in roster.items() if r["role"] == "peer"]
    pools = dict(primary=[g for g in peers if roster[g]["country"] == "Russia"],
                 full_panel=peers, same_site=[g for g in peers if roster[g]["locality"] == roster[TARGET]["locality"]])
    assert len(peers) == 69 and len(pools["primary"]) == 7
    tables = defaultdict(list)
    panel = Panel(args.genotypes, args.snp, PRIOR, tables)
    assert tables["candidates"] == read(prev/"candidates.tsv")
    previous = {(int(r["chrom"]),r["iid2"]):(int(r["start_bp"]),int(r["end_bp"]))
                for r in read(PRIOR/"k1_ancibd_tracts.tsv")
                if r["dataset"] == "anc5_chr14_22" and r["iid1"] == "VK20"}
    assert previous[14,"mbv250"] == OVERLAP and previous[14,"wes056"] == DAUGHTER
    assert previous[22,"wes056"] == OTHER and (22,"mbv250") not in previous
    primary, availability, direction = [], [], []
    for ch in (14,22):
        for prefix in ("anc5", "full111"):
            name = f"{prefix}_ch{ch}.h5"
            archive(args.archive/name, name, archived[name]["source"], pins, archived[name]["sha256"])
        g = Grid(args.archive/f"anc5_ch{ch}.h5", True)
        Grid(args.archive/f"full111_ch{ch}.h5").match(g)
        ix, data = panel.direct(ch, g, tables)
        assert {k:str(v) for k,v in tables["orientation"][-1].items()} == read(prev/"orientation.tsv")[ch-1]
        for threshold in (.99, .999):
            if ch == 22 and threshold != .99:
                continue
            f, m, a, b = [g.calls(i, threshold) for i in (3,2,1,4)]
            fam = [f,m,a,b]
            if ch == 14 and threshold == .99:
                review = Review(out, controls(fam, g.tv, region(g, DAUGHTER)))
            if threshold == .99:
                checks = controls(fam, g.tv, g.ok)
                for row, child in zip(checks, ["wes056", "mbv250"]):
                    old = next(r for r in read(prev/"validation.tsv") if r["chrom"]==str(ch)
                          and r["markers"]=="all" and r["child"]==child and r["gp"]=="0.99"
                          and r["transmission"]=="distinct" and r["hidden"]=="mbv111")
                    assert (row["checks"], row["correct"]) == (int(old["checked"]), int(old["agree"]))
            valid = np.isin(f, [0,2]) & (m == 1) & (a == 1)
            classes = {"shared": valid & (b == 1), "different": valid & (b == f)}
            for label, allowed in classes.items():
                bounds = OTHER if ch == 22 else OVERLAP if label=="shared" else LEFT
                whole = region(g, bounds)
                masks = {"":whole}
                base = ch == 14 and threshold == .99
                if base:
                    split = sum(bounds)/2
                    masks.update(left=whole & (g.pos < split), right=whole & (g.pos >= split))
                for part, mask in masks.items():
                    key = (label if base else label+("_gp999" if ch == 14 else "_chr22"))
                    if part:
                        key += "_"+part
                    selected = allowed & mask
                    here = selected[ix]
                    # If the father carries 0/0, the daughter's maternal allele is 1.
                    predicted = 1-f[ix[here]]//2
                    assert np.all((a[ix[here]] == 1) & (m[ix[here]] == 1))
                    assert (predicted + f[ix[here]]//2 == a[ix[here]]).all()
                    other = b[ix[here]]-f[ix[here]]//2
                    assert np.all(other == (predicted if label=="shared" else 1-predicted))
                    calls, tv = data[here], g.tv[ix[here]]
                    obs = {person: np.where(calls[:, j]<0, -1, calls[:, j]==predicted).astype("i1")
                           for j in [panel.target]+[i for i,x in enumerate(panel.ids) if x in peers]
                           for person in [panel.ids[j]]}
                    assert next(iter(obs)) == TARGET
                    availability.append(dict(comparison=key, chrom=ch, gp=threshold, start=int(g.pos[mask][0]),
                        end=int(g.pos[mask][-1]), markers=int(mask.sum()), eligible=int((mask & g.ok).sum()),
                        confident=int((mask & (np.stack(fam)>=0).all(axis=0)).sum()),
                        predictions=int(selected.sum()), tv_predictions=int((selected & g.tv).sum()),
                        aligned=len(tv), aligned_tv=int(tv.sum())))
                    for pool in pools if base and not part else ["primary"]:
                        main = base and not part and pool=="primary"
                        seed = (1314 if label=="shared" else 1315) if main else None
                        r = review.test(key, pool, obs, tv, pools[pool], seed)
                        if main:
                            primary.append(r)
                        if label=="different" and pool=="primary":
                            direction.append(dict(comparison=key, daughter=r["matches"], son=r["calls"]-r["matches"],
                                       tv_daughter=r["tv_matches"], tv_son=r["tv_calls"]-r["tv_matches"]))
    assert [(r["calls"],r["tv_calls"]) for r in primary] == [(169,38),(151,29)]
    write(out/"orientation.tsv", tables["orientation"])
    write(out/"markers.tsv", availability)
    write(out/"direction.tsv", direction)
    d = next(r for r in direction if r["comparison"] == "different")
    review.finish(pins, primary, d["daughter"]>d["son"] and d["tv_daughter"]>d["tv_son"])


if __name__ == "__main__":
    run(cli("prepared","archive","snp","genotypes"))
