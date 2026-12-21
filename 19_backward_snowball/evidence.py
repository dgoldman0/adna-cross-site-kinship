"""Joint rankings use other chromosomes. Modern evidence uses only the source at a locus."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import sys

import numpy as np

from registry import STAGED, WEST, PACKED, check, read, old

sys.path[:0] = [str(STAGED), str(STAGED/"04_backward")]
import historical_screen as hs
from genetic_kinship.experimental import Comparison, Fit, Pedigree
from genetic_kinship.reporting import assess


def raw(packed, index):
    return (packed[..., index//4] >> (6-2*(index % 4)).astype("u1")) & 3


def pack(g):
    g = np.pad(g, ((0, 0), (0, -g.shape[1] % 4)), constant_values=3)
    return (g[:, ::4] << 6) | (g[:, 1::4] << 4) | (g[:, 2::4] << 2) | g[:, 3::4]


def grid(args, people):
    west = [p for p in people if not people[p]["family"]]
    islands = [p for p in people if people[p]["family"]]
    with np.load(args.matrix, allow_pickle=False) as z:
        ch, bp, cm, tv = (z[k] for k in ("chrom", "bp37", "cm", "is_tv"))
        names = z["genetic_id"].tolist()
        ref = z["packed_mat"][[names.index(p) for p in west]]
    with np.load(args.modern/"map.npz", allow_pickle=False) as z:
        q = z["q"]
        check(np.array_equal(tv, z["tv"]) and np.array_equal(cm, z["cm"]), "Marker maps")
    key = ch.astype("i8")*10**9 + bp
    check(len(key) == 1145078 and (np.diff(key) > 0).all(), "GRCh37 coordinate order")
    one, two = np.zeros((2, len(key)), "S1")
    indices = np.zeros(len(key), int)
    j = 0
    with args.snp.open("rb") as f:
        for i, line in enumerate(f):
            _, c, _, b, x, y = line.split()
            if int(c)*10**9 + int(float(b)) == key[j]:
                check(tv[j] == (x+y not in (b"AG", b"GA", b"CT", b"TC")), "Mutation type")
                one[j], two[j], indices[j] = x, y, i
                j += 1
                if j == len(key):
                    break
    check(j == len(key), "SNP coverage")
    with np.load(args.pacific, allow_pickle=False) as z:
        names = z["genetic_id"].tolist()
        pac = z["packed_mat"][[names.index(p) for p in islands]]
    blocks = dict(zip(west, ref, strict=True))
    blocks.update(zip(islands, pack(raw(pac, indices)), strict=True))
    matrix = np.stack([blocks[p] for p in people])
    # Check both order and allele coding against the two earlier direct-source replays.
    class HashWriter:
        def __init__(self):
            self.h = sha256()
        def write(self, b):
            self.h.update(b)
            return len(b)
    out = HashWriter()
    np.save(out, matrix, allow_pickle=False)
    check(out.h.hexdigest() == PACKED, "Study 12 historical matrix")
    return ch, bp, cm, tv, q, key, one, two, blocks


def transmissions(folder, key, one, two, cm, tv):
    """Recover unique child transmissions and independently check the archive's labels."""
    sources, data, audit = {}, {}, []
    for row in read(STAGED/"products.tsv"):
        fam, child, parent, role = (row[k] for k in ("family", "child", "parent", "sampled_role"))
        for who, other, kind in ((child, parent, "both"), (parent, child, role)):
            sources[who] = fam, other, kind
        if fam not in data:
            data[fam] = np.full((2, len(key)), -1, "i1")
        z = np.load(folder/row["file"], allow_pickle=False)
        c = int(row["chrom"])
        coords = c*10**9 + z["bp37"].astype("i8")
        ix = np.searchsorted(key, coords)
        check(len(ix) == int(row["records"]) and np.array_equal(coords, key[ix]) and
              np.array_equal(tv[ix], z["tv"]) and np.max(abs(cm[ix]-z["cm"])) < .01, "Transmission map")
        flip = (one[ix] == z["ref"]) & (two[ix] == z["alt"])
        same = (two[ix] == z["ref"]) & (one[ix] == z["alt"])
        check((flip ^ same).all() and np.min(z["child_gp"]) >= .99 and
              np.min(z["sampled_gp"]) >= .99, "Alignment or quality")
        x, p = z["child_dose"], z["sampled_dose"]
        state = np.select([abs(x-p) == 2, (x == 1) & (p == 1), x == 1], [0, 1, 3], default=2)
        ok = state >= 2
        known = np.where(x == 1, p//2, x//2)
        alleles = {role: known, "father" if role == "mother" else "mother": x-known}
        check(np.array_equal(state, z["state"]), "Mendelian status")
        for j, k in enumerate(("mother", "father")):
            check(np.array_equal(np.where(ok, alleles[k], -1), z[k]), "Transmission "+k)
            data[fam][j, ix[ok]] = alleles[k][ok] ^ flip[ok]
        audit.append(dict(family=fam, child=child, parent=parent, role=role, chrom=c, sites=len(ix),
                          conflict=sum_int(state == 0), ambiguous=sum_int(state == 1),
                          equal=sum_int(state == 2), distinct=sum_int(state == 3)))
    check(len(audit) == 44 and len(sources) == 4, "Public parental pairs")
    return sources, data, audit


def sum_int(v):
    return int(np.count_nonzero(v))


def histories():
    base = (("B", "A"), ("B", "C"))
    yield Pedigree("down", (("A", "B"), ("B", "C")))
    yield Pedigree("up", (("C", "B"), ("B", "A")))
    yield Pedigree("parents", (("A", "B"), ("C", "B")))
    yield Pedigree("half", base)
    yield Pedigree("full", base + (("U", "A"), ("U", "C")))
    two = base + (("U", "A"), ("V", "C"))
    yield Pedigree("siblings_as_parents", two + tuple((p, x) for p in "GH" for x in "UV"))
    yield Pedigree("older_U", two + (("U", "V"),))
    yield Pedigree("older_V", two + (("V", "U"),))


def omit(fit, chromosome):
    other = tuple(c for c in fit.chromosomes if c != chromosome)
    vectors = {}
    for k, x in fit.contributions.items():
        v = x.copy()
        v[chromosome-1] = 0.
        vectors[k] = v
    return Fit(fit.sites, fit.fewest_calls, other, vectors)


def trios(d, people):
    links = defaultdict(set)
    known = {}
    for r in old("arms"):
        if r["evidence"] == "parent_child":
            a, b = r["a"], r["b"]
            links[a].add(b)
            links[b].add(a)
            if r["parent"] != "unknown":
                known[frozenset((a, b))] = r["parent"]
    ref = {r["genetic_id"] for r in read(WEST) if r["site"].startswith("Erfurt")}
    valid = ~(((d.ch == 6) & (d.bp >= 25000000) & (d.bp <= 35000000)) |
              ((d.ch == 8) & (d.bp >= 7000000) & (d.bp <= 13000000)))
    sites = np.flatnonzero(valid)
    options = {h.name: h for h in histories()}
    comp = Comparison(tuple("ABC"), options.values())
    results, details = {}, []
    for b in sorted(links):
        for a, c in combinations(sorted(links[b]), 2):
            ids = (a, b, c)
            groups = {people[x]["family"] for x in ids}
            outside = (ref-set(ids) if not people[b]["family"] else
                       {p for p in people if people[p]["representative"] == "1"
                        and people[p]["family"] not in groups})
            check(set(ids).isdisjoint(outside) and len(outside) >= 14, "Outside families")
            ones, zeros = np.zeros((2, len(sites)), "i4")
            for p in sorted(outside):
                x = raw(d.blocks[p], sites)
                # A diploid reference supplies both alleles if both were called.
                if (x == 1).any():
                    ones += np.where(x < 3, x, 0).astype("i4")
                    zeros += np.where(x < 3, 2-x, 0).astype("i4")
                else:
                    ones += x == 2
                    zeros += x == 0
            obs = np.column_stack([raw(d.blocks[p], sites) for p in ids])
            check(not (obs == 1).any(), "Expected single-allele trio")
            calls = np.where(obs == 3, 2, obs//2).astype("u1")
            fits, _ = comp.fit(dict(people=tuple("ABC"), marker_stage="unspaced", chrom=d.ch[sites],
                                    bp=d.bp[sites], cm=d.cm[sites], tv=d.tv[sites], calls=calls,
                                    ones=ones, zeros=zeros))
            need = set()
            for pair in ((a, b), (b, c)):
                parent = known.get(frozenset(pair))
                if parent:
                    need.add((parent, next(p for p in pair if p != parent)))
            for chrom in range(1, 23):
                reduced = {k: omit(f, chrom) for k, f in fits.items()}
                report = assess(reduced)
                winner = report.preference
                status = report.status
                if winner:
                    edges = {(ids[ord(p)-65], ids[ord(q)-65]) for p,q in options[winner].edges
                             if p in "ABC" and q in "ABC"}
                    if not need <= edges:
                        winner, status = None, "role_conflict"
                for x,y in combinations(ids, 2):
                    coefficient = 0
                    if winner:
                        coefficient = (.5 if b in (x,y) or winner == "full" else
                                       .25 if winner in ("half", "up", "down") else
                                       0 if winner == "parents" else .375)
                    results[frozenset((x, y)), chrom] = coefficient
                for mode, view in (("all", report.all), ("tv", report.tv)):
                    details.append(dict(a=a, b=b, c=c, references=len(outside), omitted=chrom,
                                        mode=mode, leaders=",".join(view.leaders) or "none",
                                        retained=",".join(view.retained) or "none",
                                        sensitive=",".join(map(str, view.changed_retained)) or "none",
                                        status=status, preference=winner or "none",
                                        **{k:repr(v) for k,v in reduced[mode].scores().items()}))
    check(len(details) == 4*22*2, "Reviewed trio inventory")
    return results, details


def contrast(x, y, p, q, tv):
    n, nt, z, ztv = hs.metrics(x, y, p, q, tv)[:4]
    return int(n), int(nt), float(z), float(ztv)


def qualifies(result, threshold=2.):
    n, nt, z, ztv = result
    return n >= 20 and nt >= 5 and z >= threshold and ztv > 0


class Measurements:
    """No destination screen is opened when building nominations."""

    def __init__(self, args, people):
        self.ch, self.bp, self.cm, self.tv, self.q, key, one, two, self.blocks = grid(args, people)
        self.tx, self.copies, self.audit = transmissions(args.transmissions, key, one, two, self.cm, self.tv)
        self.grids = {}
        self.neutral = np.full_like(self.q, .5)
        for kind in ("AA", "AB", "BB"):
            with np.load(args.modern/(kind+".npz")) as z:
                self.grids[kind] = (z["loc"], z["g"], z["p"])
        self.outside = (self.q >= .05) & (self.q <= .95)
        self.outside[np.load(args.modern/"both_arrays.npy")] = False
        check(not any(self.outside[ix].any() for ix,_,_ in self.grids.values()), "Array exclusion")
        self.seeds = {r["seed"]:r for r in read(args.modern/"all.tsv")}
        self.windows = {r["window"]:[int(r[k]) for k in ("left","mid","right")]
                        for r in read(args.modern/"windows.tsv")}
        check(len(self.seeds) == 41315 and {r[k] for r in self.seeds.values() for k in "ab"} <=
              {r["person"] for r in old("participants")}, "Modern starts")
        self.people = people

    @lru_cache(None)
    def template(self, seed):
        return hs.template(self.seeds[seed], self.grids, self.windows, self.q)

    @lru_cache(40000)
    def portion(self, seed, bounds):
        i, _, x, p = self.template(seed)
        left, right, low, high = bounds
        keep = ((self.bp[i] >= left) & (self.bp[i] <= right) &
                (self.cm[i] >= low) & (self.cm[i] <= high))
        return i[keep], x[keep], p[keep]

    @lru_cache(50000)
    def local(self, seed, who, bounds):
        i, x, p = self.portion(seed, bounds)
        return contrast(x, hs.fraction(raw(self.blocks[who], i)), p, self.q[i], self.tv[i])

    @lru_cache(None)
    def parent(self, origin, target, seed, bounds):
        if origin not in self.tx:
            return "unavailable", 0., "-"
        family, other, role = self.tx[origin]
        if target == other:
            return "target_masked", 0., "-"
        i, x, p = self.portion(seed, bounds)
        mother, father = self.copies[family][:, i]
        ok = mother >= 0
        informative = sum_int(ok & (mother != father))
        if informative < 3 or sum_int(ok) < 20 or sum_int(ok & self.tv[i]) < 5:
            return "insufficient", 0., str(informative)
        supported, audit = {}, []
        for side, copy in (("mother", mother), ("father", father)):
            if role in ("both", side):
                score = contrast(x[ok], copy[ok], p[ok], self.q[i[ok]], self.tv[i[ok]])
                audit.append(f"{side}/{score[0]}/{score[1]}/{score[2]:.7f}/{score[3]:.7f}/{informative}")
                if qualifies(score):
                    supported[side] = score[2]
        return ",".join(supported) or "below", max(supported.values(), default=0.), ";".join(audit)

    @lru_cache(None)
    def partner(self, origin, seed, new, bounds):
        i, x, _ = self.portion(seed, bounds)
        j, y, _ = self.portion(new, bounds)
        if min(len(i), len(j)) < 20:
            return None
        positions, a, b = np.intersect1d(i, j, assume_unique=True, return_indices=True)
        if len(positions) < 20 or sum_int(self.tv[positions]) < 5:
            return None
        agree = sum_int(x[a] == y[b])
        if agree*20 < 19*len(positions):
            return None
        left, right = (self.local(s, origin, bounds) for s in (seed, new))
        if qualifies(left) and qualifies(right):
            return left[2], right[2], len(positions), agree
        return None

    @lru_cache(None)
    def direct(self, seed, who, local=False):
        """Recompute the direct result, including rejected and untestable windows."""
        if local:
            i, mid, x, p = hs.template(self.seeds[seed], self.grids, self.windows, self.neutral)
            refs = [raw(self.blocks[k], i) for k, r in self.people.items()
                    if r["representative"] == "1" and r["family"] != self.people[who]["family"]]
            g = np.asarray(refs)
            n = (g != 3).sum(0)
            q = np.where(g == 3, 0, g).sum(0) / np.maximum(1, 2*n)
            bad = (n < 10) | (q < .05) | (q > .95)
            y = hs.fraction(raw(self.blocks[who], i))
            y[bad], q[bad] = np.nan, .5
        else:
            i, mid, x, p = self.template(seed)
            q, y = self.q[i], hs.fraction(raw(self.blocks[who], i))
        v = hs.both(x, y, p, q, self.tv[i], mid)
        enough, passed = hs.assess(v)
        if not enough.all():
            return "insufficient", None
        if not passed.all():
            return "below", None
        r = hs.detail(self.seeds[seed], who, v, x, y, q, self.tv[i], self.cm[i], mid)
        if not (r["priority"] and r["balanced"]):
            return "below", None
        return "pass", (min(r["left_z"], r["right_z"]), min(r["left_ztv"], r["right_ztv"]),
                        r["gain"], r["tv_gain"], min(r["post_left"], r["post_right"]))

    @lru_cache(None)
    def independent(self, origin, target, window, bounds):
        left, right, low, high = bounds
        start, _, stop = self.windows[window]
        i = np.arange(start, stop)
        i = i[(self.bp[i] >= left) & (self.bp[i] <= right) & (self.cm[i] >= low) &
              (self.cm[i] <= high) & self.outside[i]]
        x, y = [hs.fraction(raw(self.blocks[person], i)) for person in (origin, target)]
        q, tv, cm = self.q[i], self.tv[i], self.cm[i]
        n, nt, z, ztv = contrast(x, y, q, q, tv)
        status, gains, halves = "insufficient", ("NA","NA"), ("NA","NA")
        if n >= 100 and nt >= 20:
            status = "below"
            if z >= 3 and ztv >= 2:
                mid = np.searchsorted(cm, (low+high)/2)
                halves = tuple(hs.both(x, y, q, q, tv, mid)[:, 2])
                if min(halves) > 0:
                    gains = hs.fit(x, y, q, tv, cm, mid)[:2]
                    if min(gains) > 0:
                        status = "pass"
        return dict(historical=status, n=n, tv=nt, z=z, ztv=ztv,
                    left_z=halves[0], right_z=halves[1], gain=gains[0], tv_gain=gains[1])
