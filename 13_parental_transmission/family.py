"""Inference has exactly two inputs. Evaluation alone sees the missing parent."""
import csv
from itertools import product

import h5py
import numpy as np

from reads import START, END, LEFT, RIGHT, PERCENT, require

PEOPLE = ["VK20", "wes056", "mbv111", "mbv190", "mbv250"]
LOW, CONFLICT, AMBIGUOUS, SAME, DISTINCT = range(5)
STATES = ("low", "conflict", "ambiguous", "same", "distinct")


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(folder, name, data):
    require(data, name)
    with (folder/(name+".tsv")).open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


class Grid:
    def __init__(self, path, five=False):
        with h5py.File(path) as f:
            names = list(f["samples"].asstr()[:])
            require(names == (PEOPLE if five else PEOPLE[:3]), names)
            self.pos, self.ref, self.alt, self.af, morgans = (
                f["variants/"+field][:] for field in ("POS", "REF", "ALT", "AF_ALL", "MAP"))
            self.gt, self.gp = (f["calldata/"+field][:] for field in ("GT", "GP"))
        self.cm = morgans*100
        require((np.diff(self.pos) > 0).all() and np.isfinite(self.cm).all(), path)
        require(np.isin(self.gt, [0, 1]).all() and np.isfinite(self.gp).all(), path)
        self.d = self.gt.sum(axis=2, dtype=np.int8)
        self.q = np.take_along_axis(self.gp, self.d[:, :, None], axis=2)[:, :, 0]
        self.maxq = self.gp.max(axis=2)
        dna = [b"A", b"C", b"G", b"T"]
        self.common = (self.af >= .05) & (self.af <= .95)
        self.ok = (self.common & np.isin(self.ref, dna) & np.isin(self.alt, dna)
                   & (self.ref != self.alt))
        self.tv = self.ok & (np.isin(self.ref, [b"A", b"G"]) != np.isin(self.alt, [b"A", b"G"]))
        self.major = (self.af > .5).astype(np.int8)

    def match(self, other):
        for key in ("pos", "ref", "alt", "cm", "af", "gt", "gp"):
            x, y = getattr(self, key), getattr(other, key)
            if key in ("gt", "gp"):
                y = y[:, :3]
            require(np.array_equal(x, y), "different archives for "+key)

    def calls(self, i, threshold):
        return np.where(self.ok & (self.q[:, i] >= threshold), self.d[:, i], -1)


def infer(child, known):
    """Dosages 0/1/2. Missing dosages and unassigned transmissions are -1."""
    state = np.full(child.shape, LOW, dtype=np.int8)
    allele = np.full_like(state, -1)
    both = (child >= 0) & (known >= 0)
    state[both & (abs(child-known) == 2)] = CONFLICT
    state[both & (child == 1) & (known == 1)] = AMBIGUOUS
    same = both & (child != 1) & (abs(child-known) <= 1)
    distinct = both & (child == 1) & (known != 1)
    state[same], state[distinct] = SAME, DISTINCT
    allele[same] = child[same]//2
    allele[distinct] = 1-known[distinct]//2
    return state, allele


def test_infer():
    for c, p in product(range(-1, 3), repeat=2):
        state, allele = infer(np.array([c]), np.array([p]))
        pairs = {(a, b) for a, b in product((0, 1), repeat=2)
                 if a+b == c and p-a in (0, 1)}
        expected = (LOW if min(c, p) < 0 else CONFLICT if not pairs else
                    AMBIGUOUS if len(pairs) > 1 else DISTINCT if c == 1 else SAME)
        require(state[0] == expected and allele[0] == (
            next(iter(pairs))[1] if expected >= SAME else -1), (c, p))


def summary(checked, prediction, truth, major):
    return dict(checked=int(checked.sum()), agree=int((checked & (prediction == truth)).sum()),
                major_agree=int((checked & (major == truth)).sum()))


def masks(out, g, key, checked, hits):
    blocks = np.floor(g.cm).astype(int)
    counts = np.bincount(blocks, weights=checked).astype(int)
    correct = np.bincount(blocks, weights=hits).astype(int)
    # All members of this family lose the same stretches in a replicate.
    rng = np.random.default_rng(130000+key["chrom"])
    draws = rng.random((100, len(counts)))
    for keep in (50, 25, 10):
        for k, take in enumerate(draws < keep/100, 1):
            out.append(dict(**key, keep_pct=keep, mask=k, checked=int(counts[take].sum()),
                            agree=int(correct[take].sum())))


def withhold(ch, g, tables):
    for known, hidden in ((2, 3), (3, 2)):
        for threshold in (.99, .95, .999):
            observed = g.calls(known, threshold)
            predictions = [infer(g.calls(child, threshold), observed) for child in (1, 4)]
            withheld = g.calls(hidden, threshold)
            unique = (withheld == 0) | (withheld == 2)
            truth = withheld//2
            for marker, eligible in (("all", g.ok), ("tv", g.tv)):
                base = dict(chrom=ch, known=PEOPLE[known], hidden=PEOPLE[hidden],
                            gp=threshold, markers=marker)
                for child, (state, pred) in zip((1, 4), predictions):
                    key = dict(**base, child=PEOPLE[child])
                    counts = {s: int((eligible & (state == i)).sum()) for i, s in enumerate(STATES)}
                    tables["yield"].append(dict(**key, grid=int(eligible.sum()), **counts))
                    for kind in (DISTINCT, SAME):
                        sel = eligible & (state == kind)
                        checked = sel & unique
                        tables["validation"].append(dict(
                            **key, transmission=STATES[kind], predicted=int(sel.sum()),
                            hidden_low=int((sel & (withheld < 0)).sum()),
                            hidden_het=int((sel & (withheld == 1)).sum()),
                            **summary(checked, pred, truth, g.major)))
                        if kind == DISTINCT and threshold == .99:
                            masks(tables["thin"], g, key, checked, checked & (pred == truth))
                (_, a), (_, b) = predictions
                opposite = eligible & (a >= 0) & (b >= 0) & (a != b)
                tables["siblings"].append(dict(
                    **base, daughter=int((eligible & (a >= 0)).sum()),
                    son=int((eligible & (b >= 0)).sum()),
                    extra=int((eligible & (a < 0) & (b >= 0)).sum()),
                    opposite=int(opposite.sum()), low=int((opposite & (withheld < 0)).sum()),
                    heterozygous=int((opposite & (withheld == 1)).sum()),
                    homozygous=int((opposite & unique).sum())))


def compare_reads(g, cache, archived, tables):
    with np.load(cache) as z:
        for key in ("pos", "ref", "alt"):
            require(np.array_equal(z[key].astype(getattr(g, key).dtype), getattr(g, key)), key)
        counts = z["counts"]
        reduced = z["reduced"]
        tables["slice"].append({k: int(z[k]) for k in ("blocks", "records", "first_bp", "last_bp")})
    require(counts.shape == (len(g.pos), 2) and (counts >= 0).all(), "pileup")
    depth = counts.sum(axis=1)
    unanimous = counts.min(axis=1) == 0
    raw = counts.argmax(axis=1)
    inside = (g.pos >= LEFT) & (g.pos <= RIGHT)
    span = (g.pos >= START) & (g.pos <= END)
    state, pred = infer(g.calls(1, .99), g.calls(2, .99))
    regions = (("inside", inside), ("flanks", span & ~inside))
    for prior, (name, region) in zip(archived[:2], regions):
        # Study 1's legacy control used maximum GP, even when GT was not modal.
        use = region & g.common & (depth > 0) & (g.maxq[:, :2] >= .99).all(axis=1)
        p = counts[use, 1] / depth[use]
        v = g.d[use, 0]/2
        f = g.af[use].astype(float)
        mismatch = (p*(1-v)+(1-p)*v).sum()
        denom = (2*f*(1-f)).sum()
        result = dict(region=name, n_sites=int(use.sum()), raw_R_vs_VK20=round(mismatch/denom, 4))
        for i in (0, 1):
            hom = use & (depth >= 4) & unanimous & (g.d[:, i] != 1)
            n = int(hom.sum())
            errors = int((hom & (g.d[:, i] != raw*2)).sum())
            result["n_hom_vs_"+PEOPLE[i]] = n
            result["opposite_vs_"+PEOPLE[i]] = errors
            result["raw_ibs0_vs_"+PEOPLE[i]] = round(errors/n, 5)
        print("Study 1 read control", result)
        require(all(float(prior[k]) == v for k, v in result.items() if k in prior), prior)
        tables["read_control"].append(result)
    for name, region in regions:
        for marker, valid in (("all", g.ok), ("tv", g.tv)):
            sel = region & valid & (state == DISTINCT)
            for minimum in (6, 4, 8):
                enough = sel & (depth >= minimum)
                tables["reads"].append(dict(
                    region=name, markers=marker, min_reads=minimum, predicted=int(sel.sum()),
                    shallow=int((sel & ~enough).sum()), mixed=int((enough & ~unanimous).sum()),
                    **summary(enough & unanimous, pred, raw, g.major)))
    check_depth(g, regions, counts, reduced, tables)


def check_depth(g, regions, counts, reduced, tables):
    previous = counts
    full_mixed = counts.min(axis=1) > 0
    require(reduced.shape == (len(PERCENT)-1, *counts.shape), "depth grid")
    for pct, current in zip(PERCENT, (counts, *reduced)):
        require(((current <= previous) & (current >= 0)).all(), "nested samples")
        previous = current
        depth = current.sum(axis=1)
        unanimous = current.min(axis=1) == 0
        child = g.calls(1, .99)
        for minimum in (6, 3, 1):
            use = (depth >= minimum) & unanimous
            known = np.where(use, 2*current.argmax(axis=1), -1)
            state, pred = infer(child, known)
            mother = g.calls(2, .99)
            for name, region in regions:
                for marker, valid in (("all", g.ok), ("tv", g.tv)):
                    grid = region & valid
                    target = grid & (child == 1)
                    assigned = grid & (state == DISTINCT)
                    checked = assigned & ((mother == 0) | (mother == 2))
                    hidden_mix = checked & full_mixed
                    tables["depth"].append(dict(
                        region=name, markers=marker, retained_pct=pct, min_reads=minimum,
                        sites=int(grid.sum()), bases=int(depth[grid].sum()),
                        child_het=int(target.sum()), shallow=int((target & (depth < minimum)).sum()),
                        mixed=int((target & (depth >= minimum) & ~unanimous).sum()),
                        predicted=int(assigned.sum()), hidden_low=int((assigned & (mother < 0)).sum()),
                        hidden_het=int((assigned & (mother == 1)).sum()),
                        checked=int(checked.sum()), agree=int((checked & (pred == mother//2)).sum()),
                        full_mixed=int(hidden_mix.sum()),
                        full_mixed_errors=int((hidden_mix & (pred != mother//2)).sum())))
