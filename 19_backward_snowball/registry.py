"""Public input identities and compact tabular records."""
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PREVIOUS = ROOT / "12_modern_network/outputs"
STUDY = "be74f388b9e5bde5750023f668adcbdf782efbd7"
DESIGN = "a4fb65773591ac87e31e17883f5bd68f754cb896"
ENGINE = "cbf3c53ef5d2d75bc9f9ebb3f617ee4976099569"
SOURCE = "c477d47614e3e3807d9678de4dc27ad62ff9866e"
FAMILY = "b88c9b9402e8e7df2571ad6f99f9a3d540d19dc1"
PACKED = "0d9109c3ba2f9d31d571bf4dc44f389796fe95a9c6f23cd89890e2c21c228aca"
PRODUCTS = "5785ca9fedb67d3e1e8afef1dfe5fce51ab25769a610072f5b7262b5fc3a5296"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
WEST = ROOT / "09_network_bridges/outputs/people.tsv"
ISLANDS = ROOT / "02_pacific/network/outputs/people.tsv"
STAGED = HERE / "work/public"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def old(name):
    return read(PREVIOUS / (name+".tsv"))


def save(folder, name, rows, fields=None):
    rows = list(rows)
    with (folder/(name+".tsv")).open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def identities():
    people = {r["person"]: r for r in old("people")}
    masters = {r["genetic_id"]: r["master_id"] for r in read(WEST)}
    islands = {r["person"]: r["master_id"] for r in read(ISLANDS)}
    check(len(masters) == 387 and len(islands) == 120 and set(masters) | set(islands) == set(people)
          and len(set(masters.values()) | set(islands.values())) == 507, "Historical identities")
    check(sum(r["date"] == "hold" and r["size"] == "1" for r in people.values()) == 2, "Date holds")
    return people


def source_files():
    for p in (WEST, ISLANDS, *(PREVIOUS/(k+".tsv") for k in
              ("inputs", "people", "arms", "continuations", "entries", "local", "windows", "participants"))):
        yield p, "study/"+str(p.relative_to(ROOT)), "adna-cross-site-kinship@"+STUDY
    yield HERE/"DESIGN.md", "design", "adna-cross-site-kinship@"+DESIGN
    for filename in ("registry.py", "stage.py", "evidence.py", "proposals.py", "run.py"):
        p = HERE/filename
        yield p, "analysis/"+p.name, "Study 19 source"


def sources(args):
    def item(path, name, source, expected=None):
        sha = digest(path)
        check(not expected or expected == sha, "Input mismatch "+name)
        return dict(input_id=name, public_source_accession=source, sha256=sha)
    for path, name, source in source_files():
        yield item(path, name, source)
    for p in sorted(STAGED.glob("genetic_kinship/**/*")):
        if p.suffix in (".py", ".cpp"):
            yield item(p, str(p.relative_to(STAGED)), "genetic-network-discovery@"+ENGINE)
    for r in old("inputs"):
        base, key = r["input_id"].split("/", 1)
        if base == "prepared" and key not in ("quality.tsv", "previous.tsv"):
            path = args.modern/key
        elif base == "placement" and key.endswith(".py"):
            path = STAGED/key
        elif base == "cache" and key in (SNP, args.matrix.name, args.pacific.name):
            path = {SNP: args.snp, args.matrix.name: args.matrix, args.pacific.name: args.pacific}[key]
        else:
            continue
        yield item(path, r["input_id"], r["public_source_accession"], r["sha256"])
    check(args.matrix.name == "medieval_jewish_and_hist_2m.npz" and args.pacific.name == "pacific.npz",
          "Archive file names")
    tx = STAGED/"products.tsv"
    yield item(tx, "transmissions/products.tsv", "Public modern placement 15@"+FAMILY, PRODUCTS)
    for r in read(tx):
        yield item(args.transmissions/r["file"], "transmissions/"+r["file"],
                   "PRJEB107193, PRJEB53475, PRJEB106907 / public transmission products@"+FAMILY, r["sha256"])
