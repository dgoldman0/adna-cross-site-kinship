"""Replay a frozen pattern study with a date-only sensitivity, in a fresh process."""
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict, is_dataclass
from hashlib import sha256
import importlib
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GRAPH = "864a166452afc27435d96c154f44186f61eca4661d46756f2ae4a7568a5b6301"
ORIGINAL = "64117a95d34d46b0b06cd1caee1a596268cc18520b6b7c6a30c603bf5b6cfa3b"
REVIEW = "abd99d34ad86d7837d2b157e98455d274f6c1cd61d1bcb755dfcfb097c96e442"
STUDIES = {
    "73": ("73_regional_lineage_markers", "classify_lineage_markers"),
    "86": ("86_mini_y_lineage_benchmark", "run_study86"),
    "87": ("87_mini_y_time_depth", "run"),
    "91": ("91_mini_y_population_triage", "run_triage"),
}


def checked(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Changed input {path}")


def canonical(x):
    if isinstance(x, np.ndarray):
        return [x.dtype.str, x.shape, sha256(x.tobytes()).hexdigest()]
    if isinstance(x, np.generic):
        return x.item()
    if is_dataclass(x):
        return canonical(asdict(x))
    if isinstance(x, dict):
        return sorted((repr(k), canonical(v)) for k, v in x.items())
    if isinstance(x, (tuple, list)):
        return [canonical(v) for v in x]
    if isinstance(x, set):
        return sorted(map(repr, x))
    return x


class CheckedPool(ProcessPoolExecutor):
    """Check two small chromosomes before the parent discards the study arrays."""
    def map(self, fn, items, **kwargs):
        jobs = list(items)
        results = list(super().map(fn, jobs, **kwargs))
        chroms = sorted({getattr(j, "chrom", j) for j in jobs})[-2:]
        state = getattr(sys.modules[fn.__module__], "SHARED", {})
        old = state.get("work")
        with tempfile.TemporaryDirectory() as tmp:
            if old is not None:
                state["work"] = Path(tmp)
            try:
                for job, result in zip(jobs, results, strict=True):
                    chrom = getattr(job, "chrom", job)
                    if chrom not in chroms:
                        continue
                    if json.dumps(canonical(fn(job))) != json.dumps(canonical(result)):
                        raise ValueError(f"Serial disagreement on {chrom}")
            finally:
                if old is not None:
                    state["work"] = old
        print("Serial checks passed", chroms, flush=True)
        return iter(results)


def main():
    number, mode = sys.argv[1:3]
    del sys.argv[1:3]
    folder, module = STUDIES[number]
    sys.path.insert(0, str(ROOT / folder))
    study = importlib.import_module(module)
    study.ProcessPoolExecutor = CheckedPool
    source = HERE / "outputs/calendar.tsv"
    checked(source, REVIEW)
    with source.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))[:5]
    out = Path(sys.argv[sys.argv.index("--out" if number == "87" else "--out-dir") + 1])
    if out.exists():
        raise FileExistsError(out)
    if number == "87":
        if mode != "bounds":
            raise ValueError("Study 87 requires birth bounds")
        original = study.read_dates

        def with_bounds(path):
            checked(path, ORIGINAL)
            checked(path.parents[2] / "merged.jsonl", GRAPH)
            return original(path) + [dict(row, release=GRAPH) for row in rows]

        study.read_dates = with_bounds
    elif mode in {"early", "mid", "late"}:
        def point(r):
            return (int(r["early"]) + int(r["late"])) / 2 if mode == "mid" else int(r[mode])

        dates = {r["person"]: point(r) for r in rows}
        if number == "86":
            original = study.load_catalog

            def with_catalog(*args):
                cat = original(*args)
                for m in cat.cohort.members:
                    if m.genetic_id in dates:
                        m.registry["mean_ce"] = dates[m.genetic_id]
                return cat

            study.load_catalog = with_catalog
        else:
            from pattern_atlas.adapters import discovery
            original = discovery.read_intervals

            def with_intervals(*args, **kwargs):
                src = original(*args, **kwargs)
                if sys._getframe(1).f_globals is vars(study):
                    for person, value in dates.items():
                        src.panel.people[person]["mean_ce"] = value
                    print("Study calendar", dates, flush=True)
                    applied.append(True)
                return src

            applied = []
            discovery.read_intervals = with_intervals
    elif mode != "original":
        raise ValueError(mode)
    study.main()
    if number in ("73", "91") and mode != "original" and applied != [True]:
        raise ValueError("Missing or repeated point-date overlay")
    (out / "sensitivity.json").write_text(json.dumps(dict(
        study=number, mode=mode, review=REVIEW, graph=GRAPH,
        assays=[r["person"] for r in rows] if mode != "original" else [],
        runner=sha256(Path(__file__).read_bytes()).hexdigest()), sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
