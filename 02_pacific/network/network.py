"""Use the historical graph without issuing requests or promoting speculative links."""
from collections import defaultdict

from study import (ADAPT, CASES, LEAD, MODES, OLD, annotations, key, members, pair,
                   read, require, write)


def intersect(*layers, minimum=4):
    """Every surviving piece must occupy the same genetic and physical interval."""
    parts = min(layers, key=len)
    if not parts:
        return []
    # Repeated inputs are harmless. Each map has disjoint spans within a pair.
    remaining = list(layers)
    remaining.remove(parts)
    for others in sorted(remaining, key=len):
        parts = [common for a in parts for b in others if a.chrom == b.chrom
                 and (common := a.intersect(b, minimum))]
        if not parts:
            break
    return sorted(parts, key=lambda x: (-x.length, x))


def best(parts):
    return max((v.length for v in parts), default=0)


def compare(layers, *, minimum=4):
    """Compare three discovery maps with no exchange of boundaries between modes."""
    all_map, ts, tv = (intersect(*layers[m], minimum=minimum) for m in MODES)
    split = intersect(ts, tv, minimum=minimum)
    return {"all": all_map, "ts": ts, "tv": tv,
            "all_tv": intersect(all_map, tv, minimum=minimum), "split": split,
            "all_split": intersect(all_map, split, minimum=minimum)}


def lengths(overlaps):
    return {k+"_cm": best(parts) for k, parts in overlaps.items()}


class Study:
    def __init__(self, src, model, search):
        self.model, self.search = model, search
        self.people = members()
        self.known = set(annotations(self.people))
        self.held = {key(r) for r in read(src/"identity.tsv") if r["status"] != "usable"}
        self.shifts = {int(r["chrom"]): max(0, -model.number(r["start"]))
                       for r in read(OLD/"maps.tsv")}
        self.maps = {m: defaultdict(list) for m in MODES}
        self.markers = {}
        for row in read(src/"pairs.tsv"):
            if row["mode"] == "all":
                self.markers[key(row)] = int(row["markers"])
        for r in read(src/"segments.tsv"):
            if key(r) not in self.held:
                self.maps[r["mode"]][key(r)].append(self.span(r))
        require(len(self.markers) == 7140, "Incomplete comparison matrix")

    def span(self, r):
        chrom = int(r["chrom"])
        shift = self.shifts[chrom]
        cm = [self.model.number(r.get(k+"_cm", r.get(k))) + shift for k in ("start", "end")]
        return self.model.Span.parse([chrom, int(r["first_bp"]), int(r["last_bp"]), *cm])

    def coords(self, sp):
        offset = self.shifts[sp.chrom]
        return dict(chrom=sp.chrom, start_cm=sp.start_cm-offset, end_cm=sp.end_cm-offset,
                    first_bp=sp.start_bp, last_bp=sp.end_bp)

    def layers(self, pairs):
        return {mode: [maps.get(q, ()) for q in pairs] for mode, maps in self.maps.items()}

    def records(self):
        yield dict(kind="panel", schema=1, name="Marianas recorded pairs with archive stretches",
                   build="GRCh37", min_cm=4)
        for who, p in sorted(self.people.items()):
            yield dict(kind="person", id=who, assay=who, mean_ce=p["date_ce"], date=p["full_date"],
                       review=p["assessment"], reserved=False, root=any(who in q for q in CASES))
        for q in sorted(self.known):
            for link in self.links(q):
                yield dict(kind="link", a=link.a, b=link.b, span=link.span.values(), ref=link.ref)

    def links(self, q):
        for i, span in enumerate(self.maps["all"].get(q, ()), 1):
            ref = f"segments.tsv/{q[0]}/{q[1]}/all/{i}"
            yield self.model.Link(*q, span, ref)

    def read_checks(self):
        for q, case in CASES.items():
            archive = {m: maps.get(q, ()) for m, maps in self.maps.items()}
            reads = read(ADAPT/case/"segments.tsv")
            observed = [self.span(r) for r in reads if r["arm"] == "reads"]
            rtv = [self.span(r) for r in reads if r["arm"] == "tv"]
            for i, span in enumerate(archive["all"], 1):
                single = [span]
                yield dict(id1=q[0], id2=q[1], segment=i, **self.coords(span),
                           cm=span.length, tv_cm=best(intersect(single, archive["tv"])),
                           split_cm=best(intersect(single, archive["ts"], archive["tv"])),
                           read_cm=best(intersect(single, observed)),
                           read_and_read_tv_cm=best(intersect(single, observed, rtv)),
                           read_status="exploratory_identity" if case == "marianas" else "previous")

    def graph(self, dest):
        rows = list(self.records())
        panel = self.model.Panel(rows)
        (dest/"panel.jsonl").write_text("".join(self.model.encode(r)+"\n" for r in rows),
                                        encoding="utf-8")
        write(dest/"map.tsv", (dict(chrom=c, shift_cm=v) for c, v in self.shifts.items()))
        write(dest/"read_comparison.tsv", self.read_checks())
        controls, proposals, witnesses = [], [], []
        contacts = {}
        for minimum in (4, 12):
            baseline = [l for l in panel.links if l.span.length >= minimum]
            for hidden in sorted(self.known):
                found = self.search.signals(baseline, minimum, hidden=hidden)
                order = self.search.ranked(found)
                controls.append(self.decision(hidden, found.get(hidden, ()), order, minimum))
                if minimum == 4 and hidden in found:
                    contacts["hidden", hidden] = [c.person for c in found[hidden]]
            for scenario, additions in (("recorded", ()), ("provisional", tuple(CASES)),
                                        ("chromosome11", (LEAD,))):
                links = baseline+[l for q in additions for l in self.links(q)
                                  if l.span.length >= minimum]
                found = self.search.signals(links, minimum)
                order = self.search.ranked(found)
                for q in order:
                    if minimum == 4:
                        contacts[scenario, q] = [c.person for c in found[q]]
                    proposals.append(dict(scenario=scenario,
                                          **self.decision(q, found[q], order, minimum)))
                    for contact in found[q]:
                        description = dict(scenario=scenario, minimum=minimum, id1=q[0], id2=q[1],
                                           contact=contact.person, left=contact.left, right=contact.right)
                        pos = (self.coords(contact.best) if contact.best else
                               {f: "NA" for f in ("chrom", "start_cm", "end_cm", "first_bp", "last_bp")})
                        witnesses.append(dict(**description, **pos))
        write(dest/"controls.tsv", controls)
        write(dest/"suggestions.tsv", proposals)
        write(dest/"witnesses.tsv", witnesses)
        return contacts

    def decision(self, q, contacts, order, minimum):
        """The rank uses both existing links. The measurement of q enters only afterwards."""
        n, longest, total = self.search.strength(contacts)
        modes = []
        for contact in contacts:
            other = [pair(who, contact.person) for who in q]
            checks = compare(self.layers([q, *other]), minimum=minimum)
            direct = self.maps["all"].get(q, ())
            hit = max((best(intersect([span], direct, minimum=minimum))
                       for span in contact.overlaps), default=0)
            require(hit == best(checks["all"]), "Witness overlap mismatch")
            modes.append(lengths(checks))
        fields = {m+"_cm": max((r[m+"_cm"] for r in modes), default=0)
                  for m in ("all", "ts", "tv", "all_tv", "split", "all_split")}
        return dict(minimum=minimum, id1=q[0], id2=q[1], rank=order.index(q)+1 if contacts else "NA",
                    choices=len(order), contacts=total, overlapping=n, proposed_cm=longest,
                    direct_segments=len(self.maps["all"].get(q, ())), **fields)
