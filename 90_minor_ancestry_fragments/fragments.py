"""Study 90 definitions, independent of large genotype inputs."""
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent / "89_mini_y_demographic_profiles"
DESIGN = "66da3f9e1a9627afa121da1d650d2b6b4817384d56a57f025ebfe6c3d9c9ceed"
FRACTIONS = (.02, .05, .10)
REPEATS = 128
LOW, HIGH, EPS = np.log(1.1), np.log(3.), 1e-10
EU = "Europe_and_PonticSteppe"
CA = "CentralAsia_Steppe_Xinjiang"
SC = "South_Caucasus"
AE = "Anatolia_Aegean"
PAIRS = {
    "DE_CZ": (("Germany", EU), ("Czechia", EU)),
    "HU_HR": (("Hungary", EU), ("Croatia", EU)),
    "RU_UA": (("Russia", EU), ("Ukraine", EU)),
    "UK_DK": (("United Kingdom", EU), ("Denmark", EU)),
    "IT_ES": (("Italy", EU), ("Spain", EU)),
    "KZ_MN": (("Kazakhstan", CA), ("Mongolia", CA)),
    "CN_RU": (("China", "East_SE_Asia"), ("Russia", "Siberia_FarEast")),
    "AM_GE": (("Armenia", SC), ("Georgia", SC)),
    "AR_CO": (("Argentina", "Americas"), ("Colombia", "Americas")),
    "TR_GR": (("Turkey", AE), ("Greece", AE)),
}
GROUPS = {g: (pair, sign) for pair, choices in PAIRS.items()
          for sign, g in zip((1, -1), choices, strict=True)}
VIEWS = ("regional", "all_clusters", "mixed", "retained", "common")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(file):
    return sha256(Path(file).read_bytes()).hexdigest()


def read(file):
    with Path(file).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(file, rows):
    def fmt(x):
        if isinstance(x, (float, np.floating)):
            return f"{x:.14g}" if np.isfinite(x) else "NA"
        return x
    with Path(file).open("x", encoding="utf8", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        names = None
        for r in rows:
            if names is None:
                names = list(r)
                out.writerow(names)
            require(names == list(r), file)
            out.writerow([fmt(x) for x in r.values()])
        require(names is not None, file)


def participants(roster):
    users, histories, backgrounds = [], defaultdict(list), []
    sites = defaultdict(set)
    for i, r in enumerate(roster):
        require(int(r["row"]) == i, "Row order")
        role = r["role"]
        if role == "calibration" and r["country"] == "France":
            backgrounds.append(i)
        if role == "excluded" or not r["site"]:
            continue
        sites[role].add(r["site"])
        source = GROUPS.get((r["country"], r["region"]))
        if source is None:
            continue
        if role == "history":
            histories[source].append(i)
        if role == "evaluation":
            users.append(dict(row=i, master=r["master"], pair=source[0], side=source[1],
                              site=r["site"], country=r["country"], period=r["period"],
                              assay=r["assay"], treatment=r["treatment"]))
    require(len(set().union(*sites.values())) == sum(map(len, sites.values())), "Site leakage")
    require(len(backgrounds) == 20 and len(GROUPS) == len(histories) == 20, "Sources")
    require(len({u["site"] for u in users}) == len({(u["site"], u["pair"], u["side"]) for u in users}),
            "Conflicting site labels")
    return users, histories, np.array(backgrounds)


def starts(c, n):
    return np.random.default_rng([9001, c]).random((n, REPEATS))


def extent(start, lo, hi):
    """Fraction of a circular map needed to include a whole linear interval."""
    return (lo-start) % 1.0 + (hi-lo)


def circular_sums(values, coords, start, width):
    """Sum per-person contributions on half-open intervals, splitting wraps."""
    require(np.all(np.diff(coords) >= 0), "Map order")
    prefix = np.column_stack([np.zeros(len(values)), np.cumsum(values, axis=1)])
    a = np.searchsorted(coords, start)
    stop = start+width
    b = np.searchsorted(coords, stop % 1.0)
    i = np.arange(len(start))[:, None]
    return prefix[i, b]-prefix[i, a]+(stop >= 1)*prefix[:, -1:]


def weak(x):
    return (np.abs(x) >= LOW) & (np.abs(x) < HIGH)


def win(score):
    return (np.asarray(score) > EPS).astype(float) + .5*(np.abs(score) <= EPS)


def combine(values):
    """Donor-oriented scores in ascending chromosome order, chromosome last."""
    n = (values != 0).sum(axis=-1)
    total = values.sum(axis=-1)
    best = np.take_along_axis(values, np.argmax(abs(values), axis=-1)[..., None], axis=-1)[..., 0]
    wins = np.sum((values > 0), axis=-1)
    return n, win(total), win(best), wins/np.maximum(1, n)


def select(events, column):
    chosen = {}
    for e in sorted(events, key=lambda x: x["state"]):
        v = e[column]
        c = e["chrom"]
        if weak(v) and (c not in chosen or abs(v) > abs(chosen[c][column])):
            chosen[c] = e
    return [chosen[k] for k in sorted(chosen)]


def site_table(rows, fields):
    """One observation per distinct donor site, grouped by source."""
    group = defaultdict(list)
    for r in rows:
        group[r["pair"], r["side"], r["site"]].append([r[k] for k in fields])
    sites = defaultdict(list)
    for (pair, side, _), data in sorted(group.items()):
        sites[pair, side].append(np.mean(data, axis=0))
    return {k: np.array(v) for k, v in sites.items()}


def complete(sites, minimum=1):
    return [pair for pair in PAIRS if all(len(sites.get((pair, side), ())) >= minimum
                                         for side in (1, -1))]


def balance(sites, pairs):
    return np.mean([sites[p, s].mean(axis=0) for p in pairs for s in (1, -1)], axis=0)


def bootstrap(sites, pairs, rng, n=9999):
    groups = []
    for p in pairs:
        for side in (1, -1):
            v = sites[p, side]
            groups.append(v[rng.integers(len(v), size=(n, len(v)))].mean(axis=1))
    return np.mean(groups, axis=0)
