"""Read across the six Y profiles and recover the two earlier Hazor comparisons."""

from design import DEST, LEVANT, digest, gap, km, pair, read, require, roster, write
from report import decision

ORDER = ("I3966", "I10769", "I10770", "I15732", "I15733", "RISE423")


def matrix(src):
    calls = {(r["person"], r["pos"]): r for r in read(src / "y_calls.tsv")}
    for s in sorted(
        read(src / "y_sites.tsv"), key=lambda r: (int(r["depth"]), r["branch"], int(r["pos"]))
    ):
        item = dict(s)
        for person in ORDER:
            r = calls[person, s["pos"]]
            if r["state"] == "missing":
                item[person] = ".."
            else:
                counted = ",".join(b + r[b] for b in "ACGT" if int(r[b]))
                item[person] = counted if r["state"] in ("ancestral", "derived") else r["state"]
        if any(item[p] != ".." for p in ORDER):
            yield item


def hazor(src, people):
    # Inspected after noting the shared derived YP4759 observation.
    profiles = {
        p: {
            r["pos"]: r
            for r in read(src / "y_calls.tsv")
            if r["person"] == p and r["state"] in ("ancestral", "derived")
        }
        for p in ORDER[:3]
    }
    replay = {r["table"]: r["sha256"] for r in read(LEVANT / "replay.tsv")}
    for fit in ("local", "pooled"):
        name = fit + ".tsv"
        require(digest(LEVANT / name) == replay[name], "Study 4 score digest")
        for r in read(LEVANT / name):
            a, b = pair(r)
            if b != "I3966" or a not in ORDER[1:3]:
                continue
            x, y = profiles[a], profiles[b]
            joint = sorted(x.keys() & y.keys(), key=int)
            yield dict(
                a=a,
                b=b,
                site_a=people[a]["site"],
                site_b=people[b]["site"],
                burial_gap=gap(people[a], people[b]),
                km=round(km(people[a], people[b]), 1),
                joint_Y=len(joint),
                different=sum(x[j]["state"] != y[j]["state"] for j in joint),
                markers=",".join(x[j]["marker"] for j in joint),
                study=4,
                fit=fit,
                sha256=replay[name],
                **{k: r[k] for k in ("overlap", "tv", "z", "z_tv", "ratio", "ratio_tv", "joint")},
                lead=decision(r)["lead"],
            )


def evidence(src, out):
    write(out, "y_matrix", matrix(src))
    write(out, "hazor", hazor(src, roster()))


if __name__ == "__main__":
    evidence(DEST, DEST)
