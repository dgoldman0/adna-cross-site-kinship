"""Recount sampling opportunities for Study 72. No genotype scores or pair ranks."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from statistics import median
import unicodedata

COLLECTION = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
BUNDLE = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
STORE = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
ROLES = ("catalog", "fit", "reference")
PERIOD = 500
RADIUS_KM = 250
MIN_DISTANCE_KM = 500
LAGS = (1, 2, 3)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", strict=True))


def keyed(items, field):
    result = {}
    for row in items:
        key = row[field]
        require(key and key not in result, f"Empty or duplicate {field}: {key!r}")
        result[key] = row
    return result


def table(columns, data):
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(columns.split())
    writer.writerows(data)
    return stream.getvalue()


def inputs(registry, store):
    """Check the two manifest roots, consumed files and explicit panel binding."""
    release = registry / "releases" / COLLECTION
    pins = []

    def checked(root, file, digest, source, size=None):
        path = root / file
        n = path.stat().st_size
        require(size is None or n == int(size), f"Wrong size for {file}")
        require(sha256(path.read_bytes()).hexdigest() == digest, f"Changed {file}")
        pins.append((file, source, n, digest))
        return path

    network = f"Genetic Networks collection {COLLECTION}"
    atlas = f"Genetic Pattern Atlas atlas-catalog {STORE}"
    checksums = checked(release, "checksums.tsv", COLLECTION, network)
    files = keyed(rows(checksums), "file")
    manifest = json.loads(checked(store, "manifest.json", STORE, atlas).read_bytes())
    meta = manifest["metadata"]
    require(meta["source_collection"] == COLLECTION and
            meta["source_release"] == files["merged.jsonl"]["sha256"],
            "Atlas and registry release differ")
    atlas_files = keyed(manifest["files"], "file")

    def release_file(name):
        pin = files[name]
        return checked(release, name, pin["sha256"], network, pin["bytes"])

    profiles = rows(release_file("context/merged/historical_profiles.tsv"))
    pedigree = release_file("context/merged/pedigrees.jsonl")
    with pedigree.open(encoding="utf-8") as fh:
        births = keyed((r for r in map(json.loads, fh) if r["kind"] == "birth"), "person")
    require(all(r["release"] == meta["source_release"] for r in births.values()),
            "Birth records belong to a different graph")
    name = "person_registry.jsonl.gz"
    a = atlas_files[name]
    with gzip.open(checked(store, name, a["sha256"], atlas, a["bytes"]), "rt") as fh:
        people = list(map(json.loads, fh))
    require(len(people) == a["rows"], "Atlas roster count changed")

    # Genotype verification is the registry's separate full-stream check.
    # The coverage census reads only the bindings, never the matrix.
    binding = keyed((r for r in rows(registry / "genotype_bundles.tsv")
                     if r["collection_sha256"] == COLLECTION and r["bundle_id"] == BUNDLE),
                    "file")
    require(set(binding) == {"markers.snp", "merge_manifest.tsv", "panel.npz", "panel.tsv"},
            "Incomplete complete_45panel binding")
    local = meta["local_population"]
    require(local["collection"] == COLLECTION and local["merge_manifest.tsv"] == BUNDLE,
            "Wrong catalog genotype binding")
    for name, record in sorted(binding.items()):
        key = "markers" if name == "markers.snp" else name
        require(record["role"] == "complete_45panel" and record["sha256"] == local[key],
                f"Atlas and registry disagree on {name}")
        source = f"Genetic Networks complete_45panel {BUNDLE}"
        if name == "markers.snp":
            source += " AADR v66.p1 2M compatibility GRCh37 doi:10.7910/DVN/FFIDCW"
        pins.append((name, source, int(record["bytes"]), record["sha256"]))
    return profiles, births, people, table("input_id public_source_accession size_bytes sha256", pins)


def normalize(value):
    return " ".join(unicodedata.normalize("NFC", value).casefold().split())


def coordinate(value, limit):
    if value.strip() in ("", ".."):
        return None
    x = float(value)
    require(math.isfinite(x) and abs(x) <= limit, "Invalid coordinate")
    return x


def distance(a, b):
    """Great-circle distance in kilometres."""
    lat1, lon1 = map(math.radians, a)
    lat2, lon2 = map(math.radians, b)
    h = (math.sin((lat2 - lat1) / 2) ** 2
         + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2)
    return 12742 * math.asin(math.sqrt(min(1.0, h)))


@dataclass(frozen=True)
class Sample:
    site: tuple[str, str]
    point: tuple[float, float]
    early: int
    late: int
    role: str

    @property
    def period(self):
        return (self.early + self.late) // (2 * PERIOD)


def representatives(people):
    """Match the atlas family collapse before excluding poorly dated burials."""
    by_person = keyed(people, "person_id")
    chosen = {}
    for pid, r in sorted(by_person.items()):
        family = r["family_unit"]
        require(family and r["split_role"] in ROLES, "Bad family or split")
        first = chosen.setdefault(family, r)
        require(first["split_role"] == r["split_role"], "Family crosses roles")
    return chosen.values()


def roster(profiles, births, people):
    by_master = keyed(profiles, "master_id")
    by_genetic = keyed(profiles, "genetic_id")
    require(by_genetic.keys() == births.keys(), "Birth and profile rosters differ")
    counts = {r: Counter() for r in ROLES}
    samples = []
    for row in people:
        counts[row["split_role"]]["people"] += 1
        require(row["person_id"] in by_master, "Unmapped atlas person")
    for row in representatives(people):
        profile = by_master[row["person_id"]]
        role = row["split_role"]
        c = counts[role]
        c["families"] += 1
        c["with_link"] += profile["has_measured_link"] == "yes"
        site = normalize(profile["country"]), normalize(profile["site"])
        point = coordinate(profile["lat"], 90), coordinate(profile["lon"], 180)
        birth = births[profile["genetic_id"]]
        lo, hi = birth["early"], birth["late"]
        require(isinstance(lo, int) and isinstance(hi, int) and lo <= hi,
                "Invalid inclusive birth bounds")
        if any(s in ("", "..", "unknown") for s in site) or None in point:
            c["unlocated"] += 1
        elif hi - lo > PERIOD:
            c["broad_dates"] += 1
        else:
            samples.append(Sample(site, point, lo, hi, role))
            c["retained"] += 1
    columns = ("people", "families", "with_link", "unlocated", "broad_dates", "retained")
    return samples, table("role " + " ".join(columns),
                          [(r, *(counts[r][k] for k in columns)) for r in ROLES])


@dataclass(frozen=True)
class Anchor:
    site: tuple[str, str]
    period: int
    point: tuple[float, float]
    first: int
    last: int


def anchors(samples):
    groups = defaultdict(list)
    for x in samples:
        if x.role == "catalog":
            groups[x.site, x.period].append(x)
    for (site, period), group in sorted(groups.items()):
        point = tuple(median(xs) for xs in zip(*(x.point for x in group)))
        if all(distance(point, x.point) <= 25 for x in group):
            yield Anchor(site, period, point, min(x.early for x in group),
                         max(x.late for x in group))


def neighbors(anchor, period, index, role):
    """Keep nearby independent sites separate from the nominated cemetery."""
    return Counter(x.site for x in index.get((period, role), ())
                   if x.site != anchor.site and distance(anchor.point, x.point) <= RADIUS_KM)


def opportunities(samples):
    """Count directed search opportunities, before genetic or prior-link screening."""
    index = defaultdict(list)
    for x in samples:
        index[x.period, x.role].append(x)
    sites = defaultdict(list)
    for a in anchors(samples):
        sites[a.period].append(a)

    # Evaluate each neighborhood once per period and role.
    support = {}

    def enough(a, t, role):
        key = a, t, role
        if key not in support:
            counts = neighbors(a, t, index, role)
            minimum, n_sites = (20, 3) if role == "catalog" else (5, 2)
            support[key] = sum(counts.values()) >= minimum and len(counts) >= n_sites
        return support[key]

    for lag in LAGS:
        c = Counter()
        destinations = set()
        for t, later in sites.items():
            earlier = sites.get(t - lag, ())
            for b in later:
                for a in earlier:
                    if a.site == b.site or distance(a.point, b.point) < MIN_DISTANCE_KM:
                        continue
                    c["distant"] += 1
                    if a.last >= b.first:
                        continue
                    c["ordered"] += 1
                    if not enough(b, t - lag, "catalog"):
                        continue
                    c["local"] += 1
                    if not all(enough(anchor, period, "fit")
                               for anchor in (a, b) for period in (t - lag, t)):
                        continue
                    c["four_cells"] += 1
                    if not enough(a, t - lag, "catalog"):
                        continue
                    c["both_baselines"] += 1
                    destinations.add((b.site, t))
        yield (lag, lag * PERIOD, c["distant"], c["ordered"], c["local"],
               c["four_cells"], c["both_baselines"], len(destinations))


def render(registry, store):
    profiles, births, people, pins = inputs(registry, store)
    samples, coverage = roster(profiles, births, people)
    counts = table("lag_bins bin_center_gap_years distant ordered local four_cells both_baselines destinations",
                   opportunities(samples))
    return {"inputs.tsv": pins, "coverage.tsv": coverage, "opportunities.tsv": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New directory for aggregate TSVs")
    args = parser.parse_args()
    reports = render(args.registry, args.store)
    args.out.mkdir(parents=True, exist_ok=False)
    for name, data in reports.items():
        (args.out / name).write_text(data, encoding="utf-8")


if __name__ == "__main__":
    main()
