"""Reconstruct the preselected Anaguan intervals without looking at the reads."""
from decimal import Decimal

from saipan_download import IDS

STUDIES = ("pooled", "late")
CHROMS = (1, 2, 5, 11, 15, 16)
PAIR = tuple(x+".AG" for x in IDS)


def focal(r):
    return (r["id1"], r["id2"]) == PAIR


def decode(text):
    """Endpoints are integer hundredths of a centimorgan."""
    if text == "none":
        return []
    rows = []
    for part in text.split(","):
        c, x, y = part.split(":")
        a, b = Decimal(x)*100, Decimal(y)*100
        if a != int(a) or b != int(b) or b-a < 1200 or not 1 <= int(c) <= 22:
            raise ValueError("Unrecognized interval")
        rows.append((int(c), int(a), int(b)))
    return rows


def intersection(a, b):
    return [(c, max(x, lo), min(y, hi)) for c, x, y in a for d, lo, hi in b
            if c == d and max(x, lo) < min(y, hi)]


def intervals(pairs, draws):
    forward = {}
    for s in STUDIES:
        pair, = [r for r in pairs if r["study"] == s and focal(r)]
        forward[s] = decode(pair["baseline"])
        if ([c for c, _, _ in forward[s]] != list(CHROMS) or pair["priority_votes"] != "20"
                or pair["trigger"] != "1" or pair["joint"] != "1"):
            raise ValueError("The original screen changed")
    overlap = intersection(*forward.values())
    for s in STUDIES:
        selected = [r for r in draws if r["study"] == s and focal(r) and r["arm"] == "priority"]
        if sorted(int(r["draw"]) for r in selected) != list(range(1, 21)):
            raise ValueError("Missing marker selection")
        for r in selected:
            if r["joint"] != "1":
                raise ValueError("A marker selection lost joint support")
            overlap = intersection(overlap, decode(r["intervals"]))
    cores = [v for v in overlap if v[2]-v[1] >= 1200]
    if cores != [(2, 14343, 18048)]:
        raise ValueError("Unanimous 12 cM or longer target changed")
    return forward, cores[0]


def bins(lo, hi):
    """Integer half-open bins with the final right endpoint included."""
    for start in range(lo, hi, 500):
        stop = min(start+500, hi)
        yield start, stop, stop == hi


def check_specimens(people, profiles):
    out = []
    for i, (pid, code, sex) in enumerate(zip(IDS, ("P8364", "P8365"), "FM", strict=True)):
        row, = [r for r in people if r["master_id"] == pid and r["role"] == "PRIMARY"]
        if (row["genetic_id"] != PAIR[i] or code not in row["skeletal_code"] or row["sex"] != sex
                or "Saipan" not in row["locality"] or row["mt_haplo"] != "E1a1b"
                or row["y_haplo"] != ("n/a (female)", "O-Y45112")[i]
                or row["damage"] != "0" or row["full_date"] != "1300-1800 CE"
                or row["aadr_family_rel"] not in ("", "..") or row["assessment"] != "Pass"):
            raise ValueError("Specimen, date or quality metadata changed")
        out.append({f: row[f] for f in ("genetic_id", "master_id", "skeletal_code", "sex",
                                       "locality", "mt_haplo", "y_haplo", "full_date", "doi")})
    if len({r["skeletal_code"] for r in out}) != 2:
        raise ValueError("Duplicate burial identifier")
    for s in STUDIES:
        row, = [r for r in profiles[s] if focal(r)]
        ratios = [float(row["chr"+str(c)]) for c in range(1, 23)]
        if max(abs(x-.5) for x in ratios) < .12:
            raise ValueError("Possible repeated specimen")
    return out
