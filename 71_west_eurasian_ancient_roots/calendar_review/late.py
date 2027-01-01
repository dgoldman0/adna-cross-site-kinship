"""Apply the five date substitutions to Study 91's separate annotation reader."""
import csv
import io
import json
from pathlib import Path
import sys

import impact


def main():
    if sys.argv[1:3] != ["91", "mid"]:
        raise ValueError("Use 91 mid and the original Study 91 arguments")
    annotation = Path(sys.argv[sys.argv.index("--aadr-anno") + 1]).resolve()
    out = Path(sys.argv[sys.argv.index("--out-dir") + 1])
    impact.checked(annotation, "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a")
    source = impact.HERE / "outputs/calendar.tsv"
    impact.checked(source, impact.REVIEW)
    with source.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))[:5]
    years_bp = {r["person"]: 1950 - (int(r["early"]) + int(r["late"])) / 2 for r in rows}
    changes = {}

    def read_annotation(path, *args, **kwargs):
        if Path(path).resolve() != annotation or "b" in (args[0] if args else kwargs.get("mode", "r")):
            return open(path, *args, **kwargs)
        with open(path, *args, **kwargs) as src:
            lines = [next(src)]
            for line in src:
                assay = line.partition("\t")[0]
                if assay in years_bp:
                    fields = line.split("\t")
                    if assay in changes:
                        raise ValueError(assay)
                    changes[assay] = [fields[10], years_bp[assay], fields[23], fields[47]]
                    fields[10] = str(years_bp[assay])
                    line = "\t".join(fields)
                lines.append(line)
        if changes.keys() != years_bp.keys():
            raise ValueError(changes)
        return io.StringIO("".join(lines))

    sys.path.insert(0, str(impact.ROOT / impact.STUDIES["91"][0]))
    import run_triage
    run_triage.open = read_annotation
    impact.main()
    if not changes:
        raise ValueError("No annotation read")
    (out / "annotation.json").write_text(json.dumps(changes, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
