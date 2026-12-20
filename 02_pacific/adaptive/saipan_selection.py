"""Recover which Saipan markers the frozen segment model actually examined."""
import ctypes as ct
from hashlib import sha256
from pathlib import Path
import tempfile

import numpy as np

import toolkit
from adaptive import pinned_model
from saipan_regions import STUDIES, focal
from stability import Selection, compile_priority, pointer
from stability_rules import DRAWS


def masks(p, use, api, sampler):
    """Use the same indices as the segment model before each likelihood evaluation."""
    groups = {}
    for c in range(1, 23):
        positions = np.flatnonzero(use & (p.chrom == c))
        for mode in ("all", "tv"):
            idx = positions if mode == "all" else positions[p.tv[positions]]
            cm = np.ascontiguousarray(p.cm[idx], np.float64)
            if len(cm) < 15 or np.any(np.diff(cm) < 0):
                raise ValueError("Changed marker order or density")
            groups[mode, c] = idx, cm

    for i in range(DRAWS+1):
        selected = np.zeros_like(use)
        sampler.begin("priority" if i else "forward", i)
        for (mode, c), (idx, cm) in groups.items():
            out = np.empty(len(idx), np.int32)
            source = cm.ctypes.data_as(ct.POINTER(ct.c_double))
            gap = api["LD_THIN_CM_"+mode.upper()]
            n = sampler.thin(mode, c, len(idx), source, gap, pointer(out))
            if n < 15 or np.any(np.diff(cm[out[:n]]) < gap):
                raise ValueError("Changed spacing or too few sites")
            selected[idx[out[:n]]] = True
        counts = sampler.counts()
        if i:
            # Density controls only re-use forward sites, so they cannot enlarge the union.
            sampler.begin("density", i)
            for (mode, c), (idx, cm) in groups.items():
                out = np.empty(len(idx), np.int32)
                n = sampler.thin(mode, c, len(idx), None, None, pointer(out))
                if not original[idx[out[:n]]].all():
                    raise ValueError("A density control introduced a marker")
            if sampler.counts() != counts:
                raise ValueError("Density controls changed size")
        else:
            original = selected
        yield i, selected, counts


def omitted(p, pairs, draws, pilot, matches=focal):
    expected = {(r["study"], 0): r for r in pairs if matches(r)}
    expected.update({(r["study"], int(r["draw"])): r for r in draws
                     if matches(r) and r["arm"] == "priority"})
    original = np.zeros_like(p.retained)
    ever = np.zeros_like(p.retained)
    records = []
    with tempfile.TemporaryDirectory() as tmp:
        api = pinned_model(pilot, Path(tmp))
        lib, priority = api["compile_hmm"](), compile_priority(tmp)
        for panel, use in zip(STUDIES, (p.retained, p.retained_late), strict=True):
            for i, selected, counts in masks(p, use, api, Selection(lib, priority)):
                row = expected.pop((panel, i))
                if any(int(row[k]) != v for k, v in counts.items()):
                    raise ValueError(f"Selection count changed for {panel} draw {i}")
                if not i:
                    original |= selected
                ever |= selected
                records.append(dict(study=panel, draw=i, **counts, union=int(selected.sum()),
                                    mask_sha256=sha256(np.packbits(selected).tobytes()).hexdigest()))
    if expected:
        raise ValueError("Unexpected marker selections")
    eligible = p.retained | p.retained_late
    return records, dict(skip_original=eligible & ~original, skip_every=eligible & ~ever)
