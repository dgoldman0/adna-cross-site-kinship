"""Extract public positive assertions into the restricted area without loading scores."""
import argparse
from collections import Counter, defaultdict
import re
from pathlib import Path
from assemble import annotations, read, write, check, digest, HERE, ANNO
from sourcebook import rows


def citations(archive, sources):
    for group, row in annotations(archive):
        for label in row[31].split(","):
            if label == "..":
                continue
            kind, a, b = label.strip().split(":")
            term = kind.split()[0]
            check(term in ("0.5d","1.0d","1.5d","2.0d","2.5d","3.0d"), "Unknown archive degree")
            yield group, "AADR", row[0], a, b, term[0] if term.endswith(".0d") else "fractional"
    for n, r in rows(sources, "S", 9, 1):
        degree = {"1.PO":"1", "1.Sib":"1", "2":"2", "3":"3", "Inf":"none"}[r["H"]]
        yield "S", "ngsRelate", f"S9.{n}", r["A"], r["B"], degree
    for sheet in (1, 2, 3):
        # These are Excel row numbers, including the blank lines above the headers.
        for n, r in rows(sources, 4, sheet, 5 if sheet == 1 else 3):
            left, right = r["A"].split("_")
            a, b = left.split(".")[0], right.split(".")[0]
            check(re.fullmatch(r"[A-Z]{3}\d{3}", a) and re.fullmatch(r"[A-Z]{3}\d{3}", b),
                  "Unexpected source code")
            degree = {"pc":"1","sib":"1","sec":"2","deg3":"3","id":"identity","un":"none"}[r["B"]]
            label = f"S4.{sheet}.{n}"
            if degree not in ("none", "identity") and float(r["D"]) <= 3:
                degree = "weak"
            yield "V", "KIN", label, a, b, degree
            alternate = {"First_Degree":"1","Second_Degree":"2",
                         "Same_Twins":"identity","Unrelated":"none"}[r["E"]]
            yield "V", "BREADR", label, a, b, alternate


def freeze(work, archive):
    vault, sources = work/"restricted", work/"sources"
    for item in read(HERE/"outputs/inputs.tsv"):
        k = item["input_id"]
        if k == ANNO or k.startswith("41586"):
            path = (sources if k.startswith("41586") else archive)/k
            check(digest(path) == item["sha256"], "Changed label source")
    key = read(vault/"key.tsv")
    ids = {(r["pop"], r["master"]):r["code"] for r in key}
    lab = {(r["pop"], r["published"]):r["code"] for r in key}
    check(len(key) == len(ids) == len(lab), "Key collision")
    tally = Counter()
    evidence = defaultdict(lambda: defaultdict(set))
    ledger = []
    for pop, method, ref, x, y, degree in citations(archive, sources):
        lookup = ids if method == "AADR" else lab
        left, right = lookup.get((pop, x)), lookup.get((pop, y))
        state = "unmapped" if not left or not right else "self" if left == right else "mapped"
        tally[pop, method, state, degree] += 1
        if degree != "none":
            ledger.append(dict(pop=pop, source=method, entry=ref, first=x, second=y, degree=degree,
                               state=state, left=left or "NA", right=right or "NA"))
        if state == "mapped" and degree != "none":
            pair = tuple(sorted([left,right]))
            evidence[pair][method].add(degree)
    fields = []
    for (a,b), methods in sorted(evidence.items()):
        archive_set = methods["AADR"]
        paper_set = methods["ngsRelate"] | methods["KIN"]
        secondary = methods["BREADR"]
        hard = {"1","2","3"}
        union = (archive_set | paper_set) & hard
        if "identity" in (paper_set | secondary):
            status = "identity"
        elif len(union) > 1:
            status = "disagreement"
        elif "fractional" in archive_set:
            status = "fractional"
        elif not union:
            status = "weak_or_secondary"
        elif archive_set & hard and paper_set & hard:
            status = "shared"
        elif archive_set & hard:
            status = "archive_only"
        else:
            status = "paper_only"

        def single(terms):
            return next(iter(terms)) if len(terms) == 1 and terms <= hard else "NA"

        def describe(terms):
            return ",".join(sorted(terms)) or "NA"

        fields.append(dict(a=a,b=b,status=status,
                           degree=single(union) if status in ("archive_only","paper_only","shared") else "NA",
                           archive=single(archive_set), paper=single(paper_set-{"weak"}),
                           breadr=single(secondary), archive_terms=describe(archive_set),
                           paper_terms=describe(paper_set), secondary_terms=describe(secondary)))
    write(vault/"evidence.tsv", ledger)
    write(vault/"controls.tsv", fields)
    write(vault/"mapping.tsv", [dict(pop=p,source=m,state=s,degree=d,entries=v)
                               for (p,m,s,d),v in sorted(tally.items())])
    manifest = vault/"label_lock.tsv"
    check(not manifest.exists(), "Reference lock already exists")
    write(manifest, [dict(file=f, sha256=digest(vault/f)) for f in
                     ("assays.tsv","inventory.tsv","key.tsv","controls.tsv","evidence.tsv","mapping.tsv")])
    print("Reference package digest", digest(manifest))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    check(not (args.work/"restricted/label_lock.tsv").exists(), "Reference already sealed")
    freeze(args.work, args.archive)
