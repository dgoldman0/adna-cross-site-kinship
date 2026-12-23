"""Public chromosome 20, extended pedigree, and Västerhus preparation. No scoring."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
STUDY38 = ROOT.parent / "38_shared_copy"
STUDY39 = ROOT.parent / "39_phased_copy"
sys.path.insert(0, str(STUDY38))
from prepare import FROZEN, digest, pedigree, read, require, save  # noqa: E402
from simulate import hashed, windows, frequency  # noqa: E402
from families import group_ids, label, one, transmitted  # noqa: E402

SEED = 40020
TRAIN = ("JPT", "TSI")
TEST = ("CDX", "FIN", "STU", "ACB")
LENGTHS = (5, 10)
LAYOUTS = ("PDS", "PSS", "PDDS", "PPS")
PRIMARY_LAYOUTS = ("PDS", "PSS", "PDDS")
BIN_CM = 0.125


def record(path, source, name=None):
    return dict(
        file=name or path.name,
        source=source,
        bytes=path.stat().st_size,
        sha256=digest(path),
    )


def extended_pedigree(root):
    """Parse complete 3,202-sample pedigree, including 3-gen and half-sib links."""
    lines = (root / "pedigree.txt").read_text().splitlines()[1:]
    parents = {}
    sex = {}
    for line in lines:
        child, father, mother, s = line.split()
        parents[child] = (father, mother)
        sex[child] = s
    require(len(parents) == 3202, "pedigree length")

    # Three-generation lineages: (grandparent_pair, intermediate_parent, other_parent, grandchild, aunt_uncles)
    kids_by_pair = defaultdict(list)
    kids_by_parent = defaultdict(list)
    for child, (f, m) in parents.items():
        if f != "0" and m != "0":
            kids_by_pair[(f, m)].append(child)
        if f != "0":
            kids_by_parent[f].append(child)
        if m != "0":
            kids_by_parent[m].append(child)

    three_gen = []
    for gc, (pf, pm) in sorted(parents.items()):
        if pf == "0" or pm == "0":
            continue
        for role_idx, (mid, spouse) in enumerate(((pf, pm), (pm, pf))):
            gpf, gpm = parents[mid]
            if gpf == "0" and gpm == "0":
                continue
            # Full siblings of mid (aunts/uncles of gc)
            if gpf != "0" and gpm != "0":
                aunts = sorted(x for x in kids_by_pair[(gpf, gpm)] if x != mid)
            else:
                known_gp = gpf if gpf != "0" else gpm
                aunts = sorted(x for x in kids_by_parent[known_gp] if x != mid)
            three_gen.append(
                dict(
                    grandchild=gc,
                    mid_parent=mid,
                    other_parent=spouse,
                    mid_role=("father", "mother")[role_idx],
                    gp_father=gpf,
                    gp_mother=gpm,
                    aunts=aunts,
                )
            )

    # Half-siblings sharing exactly one recorded parent
    half_sibs = []
    for shared_p, kids in sorted(kids_by_parent.items()):
        if len(kids) < 2:
            continue
        ks = sorted(kids)
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                a, b = ks[i], ks[j]
                pa, pb = parents[a], parents[b]
                if set(pa) != set(pb):
                    other_a = pa[1] if pa[0] == shared_p else pa[0]
                    other_b = pb[1] if pb[0] == shared_p else pb[0]
                    half_sibs.append(
                        dict(
                            shared_parent=shared_p,
                            child_a=a,
                            other_a=other_a,
                            child_b=b,
                            other_b=other_b,
                        )
                    )
    return parents, sex, three_gen, half_sibs


def thin_indices(pos, cm, tv, step_cm=0.01):
    """Deterministic marker thinning on buckets 3 and 4 by substitution class."""
    key = hashed(pos)
    bucket = key % 5
    pool = np.flatnonzero(bucket >= 3)
    pool = pool[np.argsort(key[pool], kind="stable")]
    q = np.floor(cm[pool] / step_cm).astype(np.int64) * 2 + tv[pool].astype(np.int64)
    _, first = np.unique(q, return_index=True)
    return np.sort(pool[first])


def prepare(inputs, out):
    from cyvcf2 import VCF

    out.mkdir(exist_ok=True, parents=True)
    files = [
        record(inputs / k, src)
        for k, src in [
            ("pedigree.txt", "PRJEB55077"),
            ("population.tsv", "1000 Genomes Phase 3"),
            ("chr20.vcf.gz", "PRJEB55077 GRCh38"),
        ]
    ]
    for r in files[:2]:
        require(r["sha256"] == FROZEN[r["file"]], r)
    files.extend(
        record(STUDY38 / (s + ".py"), "Study 38")
        for s in ("prepare", "simulate", "likelihood", "families")
    )
    files.append(record(STUDY39 / "model.py", "Study 39"))

    people, pool, pops, families = pedigree(inputs)
    _, _, three_gen, half_sibs = extended_pedigree(inputs)
    counts = Counter(pops[p][0] for p in pool)
    inventory = []
    for pop in (*TRAIN, *TEST):
        split = "train" if pop in TRAIN else "test"
        require(counts[pop] >= 48, f"{pop}: only {counts[pop]} eligible")
        inventory.append(
            dict(
                pop=pop,
                split=split,
                superpop=next(pops[p][1] for p in pool if pops[p][0] == pop),
                eligible=counts[pop],
                frequency=40,
                donors=counts[pop] - 40,
            )
        )

    panel = VCF(str(inputs / "chr20.vcf.gz"), lazy=True)
    names = panel.samples
    require(sorted(names) == people, "pedigree alignment")
    pos, cm, tv, h = [], [], [], []
    for s in panel:
        if not s.is_snp or len(s.ALT) != 1:
            continue
        q = s.INFO.get("AF")
        x = s.INFO.get("CM")
        if q is None or not 0.05 <= q <= 0.95 or x is None or not np.isfinite(x):
            continue
        a, b = s.REF, s.ALT[0]
        if a not in "ACGT" or b not in "ACGT" or a == b:
            continue
        g = s.genotype.array()
        if g.shape != (len(names), 3) or g[:, :2].min() < 0 or g[:, :2].max() > 1:
            continue
        require(
            s.CHROM in ("20", "chr20") and np.all((g[:, 2] == 1) | (g[:, 0] == g[:, 1])),
            "phase",
        )
        pos.append(s.POS)
        cm.append(x)
        tv.append((a in "AG") != (b in "AG"))
        h.append(g[:, :2].astype(np.int8))
    panel.close()

    unique = np.diff(pos) > 0
    ok = np.r_[True, unique] & np.r_[unique, True]
    meta = {k: np.array(v)[ok] for k, v in dict(pos=pos, cm=cm, tv=tv).items()}
    require(ok.sum() > 50000 and (np.diff(meta["cm"]) >= 0).all(), "chromosome map")
    chrom = np.stack(h)[ok]
    del h
    ids = {
        sha256(chrom[:, i].sum(axis=1, dtype=np.int8).tobytes()).digest()
        for i in range(len(names))
    }
    require(len(ids) == len(names), "duplicate chromosome")

    np.savez(out / "chr20.npz", **meta, h=chrom, names=names)
    win = windows(meta)
    info = dict(
        chrom=20,
        records=len(pos),
        unique=int(ok.sum()),
        cm_min=round(float(meta["cm"].min()), 4),
        cm_max=round(float(meta["cm"].max()), 4),
        people=len(names),
        unrelated=len(pool),
        families=len(set(group_ids(families).values())),
        pairs=len(families),
        trios=sum(map(len, families.values())),
        siblings=sum(len(k) == 2 for k in families.values()),
        three_gen=len(three_gen),
        half_sibs=len(half_sibs),
        windows5=len(win[5]),
        windows10=len(win[10]),
    )
    print(info, flush=True)
    save(out / "inventory.tsv", inventory)
    save(out / "modern.tsv", [info])
    save(out / "sources.tsv", files)


class Panel:
    def __init__(self, inputs, folder):
        _, pool, pops, self.families = pedigree(inputs)
        self.parents, self.sex, self.three_gen, self.half_sibs = extended_pedigree(inputs)
        with np.load(folder / "chr20.npz") as z:
            self.h = z["h"]
            self.names = z["names"].tolist()
            self.idx = {p: i for i, p in enumerate(self.names)}
            self.meta = {k: z[k] for k in ("pos", "cm", "tv")}
        self.win = windows(self.meta)
        # Precompute sparser thinned indices for marker-density sensitivity
        self.thin05 = thin_indices(self.meta["pos"], self.meta["cm"], self.meta["tv"], 0.05)
        self.thin10 = thin_indices(self.meta["pos"], self.meta["cm"], self.meta["tv"], 0.10)
        self.pops = pops
        self.eligible = pool
        self.refs, self.donors = {}, {}
        for pop in TRAIN + TEST:
            ix = [self.idx[p] for p in pool if pops[p][0] == pop]
            require(len(ix) >= 48, pop)
            self.refs[pop] = frequency(self.h, ix[:40])
            self.donors[pop] = np.array(ix[40:])
        self.pooled = frequency(
            self.h, [self.idx[p] for p in pool if pops[p][0] in TRAIN]
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    prepare(args.inputs, args.out)
