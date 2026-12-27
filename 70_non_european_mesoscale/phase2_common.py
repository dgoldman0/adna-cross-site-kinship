"""Shared paths, frozen public inputs and helpers for Study 70 Phase 2."""
import csv
import hashlib
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
PREV = ROOT.parent / "52_levant_palestinian_mesoscale"
sys.path.insert(0, str(PREV))
OUT = ROOT / "outputs"
WORK = Path(os.environ.get("S70_WORK", ROOT / "work/phase2"))
HAP = Path(os.environ["REF"]) / "haproh_ref/1000g1240khdf5/all1240"
PANEL = Path(os.environ["REF"]) / "refs/1000g_phase3_b37"
AADR = Path(os.environ["AADR"])
JAR = Path(os.environ["BEAGLE"])
TOOLS = Path(os.environ["TOOLS"])
CTRL = Path(os.environ.get("S52_WORK", PREV / "work_stage2"))


def read(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".new")
    with temp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    temp.replace(path)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


RUNS = read(ROOT / "phase2_runs.tsv")
HITS = read(OUT / "module3c_roh_anchored_modern_hits.tsv")
EAST = "China_Miao China_DaiHGDP China_She China_Tujia China_HanHGDP China_Lahu China_Yi China_Naxi".split()
AMER = "Mexico_Mayan Mexico_Pima Brazil_Karitiana Brazil_Surui Colombia_Piapoco Mexico_Mixe Mexico_Nahua Mexico_Zapotec Peru_Quechua".split()


def roster():
    core = sorted((r for r in read(OUT / "module0_modern_qc_and_dedup.tsv")
                   if r["in_unrel_core"] == "1"), key=lambda r: r["genetic_id"])
    groups = {g: "East" for g in EAST} | {g: "Americas" for g in AMER}
    groups.update(Ref_Sardinian="distant", Nigeria_Yoruba="distant")
    selected = []
    for g, region in groups.items():
        subset = [r for r in core if r["stratum"] == "Mod_" + g]
        assert subset, g
        for r in subset[:10 if region == "distant" else None]:
            selected.append(dict(genetic_id=r["genetic_id"], group=g, panel=region))
    selected.append(dict(genetic_id="HGDP00623.DG", group="BedouinB", panel="control"))
    ids = [r["genetic_id"] for r in selected]
    assert len(ids) == len(set(ids)) and set(ids) <= {r["genetic_id"] for r in core}
    return core, selected
