"""Audit the two public mitochondrial alignments by fragment, site, strand and end trim."""

import argparse
from collections import Counter, defaultdict
from hashlib import md5
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
from capture import extract
from xml.etree import ElementTree

from iron import BREF, digest, read, require, write

SAMPLES = {
    "ASH2-3": (
        "PRJEB31035",
        "ERR3134231",
        "SAMEA5311327",
        "ASH2-3.bam",
        "chrMT",
        15937536,
        "324ff017f1f0fb078b636ed37630c83c",
        "ash.tsv",
    ),
    "I18481": (
        "PRJEB54831",
        "ERR10043705",
        "SAMEA110396200",
        "I18481.MT.bam",
        "MT",
        3159974,
        "59f2c7ecb2577bee25062d1aa0f4ea46",
        "nor.tsv",
    ),
}
REFERENCE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1&rettype=fasta&retmode=text"
ENA = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields="
    "run_accession,sample_accession,sample_alias,experiment_alias,library_name,submitted_ftp,"
    "submitted_md5,submitted_bytes&format=tsv"
)
PATH = ("I1c", "I1c1", "I1c1a")
STAGES = (0, 3, 5)
INS = 0  # separate, one-based 455.1T
I1C = {8573, 16264, 16319, 16362, 9386, 16270, 6267, 6359}


def alignments(folder):
    for person, (project, run, sample, name, chrom, size, checksum, f) in SAMPLES.items():
        rows = read(folder / f)
        (r,) = [x for x in rows if x["run_accession"] == run]
        require(
            len(rows) == (10 if person == "ASH2-3" else 1)
            and r["sample_accession"] == sample
            and r["sample_alias"] == person
            and r["library_name"]
            == ("ASH002.A0101/ASH003.A0101" if person == "ASH2-3" else "I18481.MT"),
            "ENA sample",
        )
        url = "https://ftp.sra.ebi.ac.uk/vol1/run/" + run[:6] + "/" + run + "/" + name
        parts = list(
            zip(
                *(r[k].split(";") for k in ("submitted_ftp", "submitted_md5", "submitted_bytes")),
                strict=True,
            )
        )
        require((url[8:], checksum, str(size)) in parts, "ENA file")
        p = folder / name
        require(p.stat().st_size == size and md5(p.read_bytes()).hexdigest() == checksum, name)
        yield dict(
            person=person,
            project=project,
            run=run,
            sample=sample,
            library=r["library_name"],
            url=url,
            bytes=size,
            md5=checksum,
            sha256=digest(p),
            contig=chrom,
        )


def reference(folder, tree):
    fasta = folder / "rcrs.fa"
    seq = "".join(fasta.read_text().splitlines()[1:]).upper()
    require(
        len(seq) == 16569 and md5(seq.encode()).hexdigest() == "c68f52674c9fb33aef52dcf399755519",
        "rCRS",
    )
    require(
        digest(tree) == next(r["sha256"] for r in read(BREF) if r["input_id"] == "mt.xml"), "Tree"
    )
    root = ElementTree.parse(tree).find(".//haplogroup[@name='I1']")
    markers = {}
    for node in root.iter("haplogroup"):
        branch = node.get("name")
        if branch not in ("I1", "I1c1", "I1c1a") and node not in root.findall("haplogroup"):
            continue
        for item in node.findall("details/poly"):
            label = item.text
            if label == "455.1T":
                pos, target, kind = INS, "+T", "insertion"
            else:
                poly = label.rstrip("!")
                pos, target = int(poly[:-1]), poly[-1]
                if label.endswith("!"):
                    target = {16311: "C", 16391: "G"}[pos]
                change = seq[pos - 1] + target
                kind = (
                    "reversion"
                    if label.endswith("!")
                    else "transition"
                    if change in ("AG", "GA", "CT", "TC")
                    else "transversion"
                )
            require(pos not in markers, "Repeated site")
            markers[pos] = dict(
                branch=branch,
                marker=label,
                position=pos or "455.1",
                change=kind,
                rcrs=seq[pos - 1] if pos else "none",
                target=target,
            )
    require(
        {k for k, r in markers.items() if r["branch"] in PATH} == I1C
        and all(markers[p]["change"] == "transition" for p in I1C),
        "Path",
    )
    return seq, markers


def fragments(file, person, seq, markers, reverse):
    import pysam

    chrom = "MT" if person == "I18481.1240K" else SAMPLES[person][4]
    pile = {trim: defaultdict(Counter) for trim in STAGES}
    raw, ref_calls, lib = Counter(), defaultdict(set), Counter()
    audit = []
    with pysam.AlignmentFile(file, "rb") as bam:
        require(
            bam.get_reference_length(chrom) == len(seq) and bam.header["HD"]["SO"] == "coordinate",
            "Build",
        )
        selected = (r for r in bam if r.reference_name == chrom and not r.flag & 0xF04)
        last = -1
        for start, at_start in groupby(selected, key=lambda r: r.reference_start):
            require(start >= last, "Read order")
            last = start
            reads = list(at_start)
            seen = defaultdict(set)
            for r in reversed(reads) if reverse else reads:
                require(not r.is_paired and r.has_tag("MD"), "Review fragment convention")
                end = r.reference_end
                strand = "-" if r.is_reverse else "+"
                rg = r.get_tag("RG")
                sample = rg.split("_S0_")[0].split("-")[-1] if person == "ASH2-3" else "I18481"
                require(
                    (
                        sample in ("ASH002", "ASH003")
                        if person == "ASH2-3"
                        else "S18481.Y1.E1.L1" in rg
                    ),
                    "Read group",
                )
                lib[sample] += 1
                bases, qual = r.query_sequence, r.query_qualities
                mq = r.mapping_quality
                aligned = r.get_reference_sequence().upper()
                require(len(aligned) == end - start, "Unexpected reference span")
                positions = r.get_aligned_pairs(matches_only=True)

                def observe(pos, base, bq, edge, ref):
                    raw[pos] += 1
                    if person == "ASH2-3" and pos in markers:
                        audit.append(
                            dict(
                                marker=markers[pos]["marker"],
                                library=sample,
                                start=start + 1,
                                end=end,
                                strand=strand,
                                base=base,
                                mapq=mq,
                                baseq=bq,
                                end_distance=edge,
                                alignment_reference=ref,
                            )
                        )
                    if (
                        mq < 30
                        or bq < 30
                        or base not in ("A", "C", "G", "T", "+T", "none")
                        or ref == "N"
                    ):
                        return
                    for trim in STAGES:
                        if edge >= trim:
                            seen[trim, pos, end, strand].add(base)

                for q, idx in positions:
                    pos = idx + 1
                    ref = aligned[idx - start]
                    ref_calls[pos].add(ref)
                    if pos == 3107:
                        continue
                    observe(pos, bases[q], qual[q], min(q, len(bases) - 1 - q), ref)
                if start < 450 and end >= 456:
                    # Anchor on both sides of the T run so equivalent alignments agree.
                    indices = {idx + 1: q for q, idx in positions}
                    if 450 in indices and 456 in indices:
                        a, b = indices[450], indices[456]
                        motif = bases[a : b + 1]
                        ref = seq[449:456]
                        call = {ref: "none", ref[:-1] + "T" + ref[-1]: "+T"}.get(motif, "other")
                        observe(INS, call, min(qual[a : b + 1]), min(a, len(bases) - 1 - b), ref)
            for (trim, pos, end, strand), states in seen.items():
                if len(states) == 1:
                    pile[trim][pos][next(iter(states)), strand] += 1
    require(
        sum(lib.values()) == {"ASH2-3": 215, "I18481": 94663, "I18481.1240K": 84889}[person],
        "Mapped molecule census",
    )
    refs = {p: "".join(sorted(states - {"N"})) or "N" for p, states in ref_calls.items()}
    require(all(len(v) == 1 for v in refs.values()), "Conflicting alignment reference")
    differences = {p: v for p, v in refs.items() if v != "N" and v != seq[p - 1]}
    require(
        (len(differences) == 53 if person == "I18481" else set(differences) == {3107})
        and not I1C.intersection(differences),
        "Compare reference coordinates",
    )
    return pile, raw, refs, lib, sorted(audit, key=lambda r: tuple(r.values()))


def numbers(obs):
    return sum(n for (base, strand), n in obs.items())


def call(obs):
    counts = Counter()
    for (base, strand), n in obs.items():
        counts[base] += n
    n = numbers(obs)
    if n < 3:
        return ".."
    base, count = counts.most_common(1)[0]
    return base if count * 5 >= 4 * n else ".."


def consensus(pile, p):
    a, b = (call(pile[t].get(p, {})) for t in (3, 5))
    return a if a == b else ".."


def counts(obs):
    return (
        ",".join(
            f"{b}:{obs.get((b, '+'), 0)}/{obs.get((b, '-'), 0)}"
            for b in sorted({b for b, s in obs})
        )
        or ".."
    )


def both(obs, base):
    return int(base != ".." and all(obs.get((base, s), 0) > 0 for s in ("+", "-")))


def compare(folder, tree, out, reverse=False):
    seq, markers = reference(folder, tree)
    write(out, "alignments", alignments(folder))
    sites, totals, refs_out, shared = [], [], [], []
    piles = {}
    for person in (*SAMPLES, "I18481.1240K"):
        if person in SAMPLES:
            pile, raw, refs, lib, audit = fragments(
                folder / SAMPLES[person][3], person, seq, markers, reverse
            )
            piles[person] = pile
        else:
            with TemporaryDirectory() as tmp:
                path = Path(tmp) / "mt.bam"
                extract(folder, path)
                pile, raw, refs, lib, audit = fragments(path, person, seq, markers, reverse)
        if person == "ASH2-3":
            write(out, "infant_reads", audit)
        for k, ref in sorted(refs.items()):
            if seq[k - 1] != ref and ref != "N":
                refs_out.append(
                    dict(person=person, position=k, rcrs=seq[k - 1], alignment_reference=ref)
                )
        for pos, m in markers.items():
            stable = consensus(pile, pos)
            primary = pile[3][pos]
            sites.append(
                dict(
                    person=person,
                    **m,
                    alignment_reference=refs.get(pos, "..") if pos else seq[449:456],
                    spanning=raw[pos],
                    untrimmed=counts(pile[0][pos]),
                    trim3=counts(primary),
                    trim5=counts(pile[5][pos]),
                    depth3=numbers(primary),
                    depth5=numbers(pile[5][pos]),
                    robust=stable,
                    both_strands=both(pile[5][pos], stable),
                    outcome="uncalled"
                    if stable == ".."
                    else "derived"
                    if stable == m["target"]
                    else "other",
                )
            )
        totals.append(
            dict(
                person=person,
                aligned_reads=sum(lib.values()),
                libraries=",".join(f"{k}={lib[k]}" for k in sorted(lib)),
                covered3=sum(1 for p, n in pile[3].items() if p and n),
                robust_snps=sum(consensus(pile, p) != ".." for p in range(1, len(seq) + 1)),
                masked_reference=sum(r == "N" for r in refs.values()),
            )
        )
    for pos in range(1, len(seq) + 1):
        a, b = [consensus(piles[k], pos) for k in SAMPLES]
        if ".." in (a, b):
            continue
        x, y = [v[5][pos] for v in piles.values()]
        shared.append(
            dict(
                position=pos,
                rcrs=seq[pos - 1],
                infant=a,
                noratus=b,
                infant_counts=counts(x),
                noratus_counts=counts(y),
                both_strands=both(x, a) * both(y, b),
                state="same"
                if a == b
                else "transition"
                if a + b in ("AG", "GA", "CT", "TC")
                else "transversion",
            )
        )
    write(out, "mt_sites", sites)
    write(out, "mt_summary", totals)
    write(out, "mt_reference", refs_out)
    write(
        out,
        "mt_shared",
        shared,
        "position rcrs infant noratus infant_counts noratus_counts both_strands state".split(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "tree", "out"):
        cli.add_argument("--" + k, required=True, type=Path)
    cli.add_argument("--reverse", action="store_true")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    compare(**vars(args))
