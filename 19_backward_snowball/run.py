"""Reconstruct ranks before opening the archived test labels. Use a fresh output directory."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic

from evidence import Measurements, trios
from proposals import blind_routes, candidates, controls, select, selection_rows
from registry import check, identities, old, save, sources


def readback(people):
    full, local = ({(r["seed"], r["person"]): r for r in old(k)} for k in ("entries", "local"))
    retained = {k for k in full if not people[k[1]]["family"] or k in local}
    check((len(full), len(local), len(retained)) == (25653, 696, 11420), "Study 12 entries")
    routes = [r for r in old("continuations") if int(r["feasible"])]
    rows = []
    for view, labels, field, expected in [
            ("full", full, "destination", (728, 120, 225)),
            ("restricted", retained, "destination_retained", (297, 4, 23))]:
        items = [r for r in routes if (r["seed"], r["origin"]) in labels]
        valid = [r for r in items if (r["seed"], r["target"]) in labels]
        earlier = [r for r in items if int(r["older"])]
        both = [r for r in valid if int(r["older"])]
        def starts(rs):
            return len({r[k] for r in rs for k in "ab"})
        check(all(int(r[field]) == ((r["seed"], r["target"]) in labels) for r in items)
              and (starts(items), starts(earlier), starts(valid)) == expected, view)
        rows.append(dict(view=view, entries=len(labels), routes=len(items), starts=starts(items),
                         earlier_routes=len(earlier), earlier_starts=starts(earlier),
                         dual_routes=len(valid), dual_starts=starts(valid),
                         dual_earlier_routes=len(both), dual_earlier_starts=starts(both)))
    return full, local, retained, rows


def confirm(result, entry, label):
    status, scores = result
    check((status == "pass") == bool(entry), "Direct result changed "+label)
    if entry:
        names = ("minimum_z", "minimum_tv_z", "gain", "tv_gain", "peak_min")
        check(all(abs(float(entry[k])-x) <= 1e-7 for k, x in zip(names, scores, strict=True)),
              "Direct score changed "+label)
    return status


def outcomes(data, tests, matches, full, local, retained, reverse):
    rows = []
    for origin, target, seed, bounds in reversed(tests) if reverse else tests:
        key = seed, target
        label = seed+"/"+target
        direct = confirm(data.direct(*key), full.get(key), label)
        alternate = "NA"
        if data.people[target]["family"]:
            alternate = confirm(data.direct(*key, local=True), local.get(key), label+" local")
        r = data.seeds[seed]
        n, tv, z, ztv = data.local(seed, target, bounds)
        checkset = [(k,target) for k in matches[seed]]
        older = int(data.people[target]["late"]) < int(data.people[origin]["early"])
        rows.append(dict(test=tests[origin,target,seed,bounds], origin=origin, target=target, seed=seed,
                         a=r["a"], b=r["b"], grid=r["grid"], window=r["window"], chrom=r["chrom"],
                         start_bp=bounds[0], end_bp=bounds[1], start_cm=bounds[2], end_cm=bounds[3],
                         earlier=int(older), direct=direct, local=alternate, portion_n=n, portion_tv=tv,
                         portion_z=z, portion_ztv=ztv,
                         **data.independent(origin, target, r["window"], bounds),
                         background_n=len(checkset), background_full=sum(k in full for k in checkset),
                         background_restricted=sum(k in retained for k in checkset)))
    return sorted(rows, key=lambda r:r["test"])


def run(args):
    start = monotonic()
    def log(message):
        print(f"{monotonic()-start:.1f} s   {message}", flush=True)
    out = args.out
    out.mkdir(parents=True)
    save(out, "inputs", sorted(sources(args), key=lambda r:r["input_id"]))
    people = identities()
    d = Measurements(args, people)
    save(out, "transmissions", d.audit)
    log("Rebuilt historical calls and transmissions")
    joint, fits = trios(d, people)
    save(out, "pedigrees", fits)
    routes = blind_routes()
    check(len(routes) == 16524, "Route inventory")
    log("Fitted all trios and masked routes")
    queue, features, partners = candidates(d, joint, routes, args.reverse)
    save(out, "features", [r for r in features if r["trio"] != "NA" or r["side"] != "unavailable"])
    save(out, "partners", partners,
         "person origin target source partner a b window n agree original_z partner_z side score details".split())
    log(f"{len(queue)} nominations including {len(partners)} qualifying partner comparisons")
    chosen, opportunities = select(queue)
    tests = {key:i for i,key in enumerate(sorted({r.test() for *_,r in chosen}), 1)}
    save(out, "opportunities", opportunities)
    save(out, "choices", selection_rows(chosen, tests))
    nearest = controls(d.seeds)
    matches = {k:nearest(k) for k in sorted({r[2] for r in tests})}
    save(out, "matched", [dict(seed=k, controls=",".join(v) or "-") for k,v in matches.items()])
    pool = {k for v in matches.values() for k in v} | set(matches) | {r["partner"] for r in partners}
    save(out, "modern", [{name:d.seeds[k][name] for name in
                          ("seed","a","b","grid","window","left_lr","right_lr")} for k in sorted(pool)])
    log(f"Locked {len(chosen)} reviews and {len(tests)} distinct interval checks")
    full, local, retained, readout = readback(people)
    save(out, "readback", readout)
    results = outcomes(d, tests, matches, full, local, retained, args.reverse)
    save(out, "checks", results)
    log("Verified all reviewed direct scores and tested historical sharing outside both arrays")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("modern", "matrix", "snp", "pacific", "transmissions", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--reverse", action="store_true", help="Reverse nomination and validation order")
    run(parser.parse_args())
