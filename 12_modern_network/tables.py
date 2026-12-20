"""Small public tables shared by the study and its independent checker."""
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
WORK = HERE / "work"
MERGED = "bb4f2ccfce4f104d003531f1873fd51fb2088df532085c6f7f5bf5cf5f60a378"
RELEASE = "e4fd8a025aab71c722ca1e58b4da6250d72f65a3494a14ef84dd7a6750ca1045"
PLACEMENT = "c477d47614e3e3807d9678de4dc27ad62ff9866e"
ENGINE = "4ff2c5532cd690169dcfc71240a634ba5c84e5af"


def check(condition, item):
    if not condition:
        raise ValueError(item)


def digest(path):
    h = sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(4194304), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    with Path(path).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def rows(name):
    return read(OUT / (name + ".tsv"))


def save(name, data, fields=None, folder=OUT):
    data = list(data)
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / (name + ".tsv")).open('w', encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fields or list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def pair(a, b):
    return (a, b) if a < b else (b, a)


def components(people, pairs):
    sets = {x: {x} for x in people}
    for a, b in pairs:
        group = sets[a] | sets[b]
        for x in group:
            sets[x] = group
    return sorted({tuple(sorted(g)) for g in sets.values()})
