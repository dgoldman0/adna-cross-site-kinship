"""Check the two less specific network assignments using public mitochondrial reads."""
from collections import Counter, defaultdict
from hashlib import md5
from pathlib import Path
import re
import struct
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

import pysam
from xigao import ROOT, item, require, table, write

IRON = ROOT / "04_eastern_mediterranean/levant/iron_age"
sys.path.append(str(IRON))
from capture import blocks  # checks BGZF block integrity through zlib

KFJ = "KFJ036.A0101.TF1_rmdup.bam"
INDEX = KFJ + ".bai"
RANGES = {"KFJ036.header.part": (0, 99999), "KFJ036.MT.part": (478009538, 478169211)}
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR12669451&result=read_run"
       "&fields=run_accession,sample_accession,sample_alias,library_name,experiment_alias,"
       "submitted_ftp,submitted_md5,submitted_bytes,bam_ftp,bam_md5,bam_bytes&format=tsv&limit=0")
PINS = {
    "KFJ036-ERR12669451.tsv": "9205e78cf3e2047b69e33ecbd6b0c680e553fcccf6862ec39987673473a1213f",
    INDEX: "3b26824688a6da224236bd7069f045b8ca78bdfed8138e1289f0352a6b003ba4",
    "KFJ036.header.part": "7ff0bc5b9e852cd3d2e6bf4e9ca6f470b79d833809348d32f0b6cb1746826b1b",
    "KFJ036.MT.part": "1ae9751df352251b3f59220633a971997019b7b0135fda7a3f69febd20dcd1f0",
    "ASH033.bam": "3b7d35890cd7b931753a52cb29a5e8b4e358c91cbe02dbe68c82c2ea5467077b",
}
TRIMS = (0, 3, 5)
# Back mutations use the resulting base in the printed Build 17 B and G trees.
REVERSE = {152: "C", 15301: "G", 16129: "A", 16189: "C", 16278: "T"}
NODES = {
    "KFJ036": ("G2a", "G2a1", "G2a+152C!", "G2a2", "G2a3", "G2a4", "G2a5"),
    "ASH033": ("N", "R", "R+16189T!", "B4'5", "B4", "B4+16261", "B4h"),
}
LIB = {"ASH033": ("chrMT", "ASH33_concat"), "KFJ036": ("MT", "KFJ036.A0101.TF1")}


def sources(folder, inputs):
    for r in table(IRON / "outputs/inputs.tsv"):
        if r["input_id"] in ("rcrs.fa", "ash.tsv"):
            inputs.append(item(folder / r["input_id"], r["public_source_accession"], r["sha256"]))
    meta = "KFJ036-ERR12669451.tsv"
    inputs.append(item(folder / meta, ENA, PINS[meta]))
    for report, run, sample, library in [
        (meta, "ERR12669451", "SAMEA115300997", "KFJ036.A0101"),
        ("ash.tsv", "ERR3134224", "SAMEA5311320", "ASH033.A0101"),
    ]:
        (r,) = [r for r in table(folder / report) if r["run_accession"] == run]
        require(r["sample_accession"] == sample and r["library_name"] == library and
                r["sample_alias"] in (library, library.split(".")[0]), "Library")
        files = zip(*(r[k].split(";") for k in ("submitted_ftp", "submitted_md5",
                                                "submitted_bytes")), strict=True)
        for loc, checksum, size in files:
            url = "https://" + loc
            file = Path(loc).name
            if file == KFJ:
                require(int(size) == 479981662 and checksum == "545a70ec813af9451a6338539e67faaf",
                        "Indexed alignment metadata")
                for part, (a, b) in RANGES.items():
                    require((folder / part).stat().st_size == b-a+1, "Range length")
                    inputs.append(item(folder / part, f"{url} bytes={a}-{b}", PINS[part]))
            elif file == INDEX or file == "ASH033.bam":
                f = folder / file
                require(f.stat().st_size == int(size) and md5(f.read_bytes()).hexdigest() == checksum,
                        "ENA MD5 " + file)
                inputs.append(item(f, url, PINS[file]))
    require(set(PINS) <= {i["input_id"] for i in inputs}, "All source pieces")


def kfj_slice(folder, target):
    """Use the ENA index to recover exactly the MT records, even across BGZF boundaries."""
    header = b"".join(raw for _, raw in blocks((folder / "KFJ036.header.part").read_bytes()))
    index = (folder / INDEX).read_bytes()
    require(header[:4] == b"BAM\x01" and index[:4] == b"BAI\x01", "File formats")

    def u32(buf, pos):
        return struct.unpack_from("<I", buf, pos)[0]

    cursor = u32(header, 4) + 8
    n = u32(header, cursor)
    require(n == u32(index, 4), "Reference counts")
    cursor += 4
    offset, spans = 8, []
    for _ in range(n):
        length = u32(header, cursor)
        chrom = header[cursor + 4:cursor + length + 3]
        cursor += length + 8
        bins = u32(index, offset)
        offset += 4
        for _ in range(bins):
            bin_id, count = struct.unpack_from("<II", index, offset)
            offset += 8
            if chrom == b"MT" and bin_id == 37450:
                require(count == 2, "Index summary")
                spans.append(struct.unpack_from("<QQQQ", index, offset))
            offset += 16 * count
        offset += 4 + 8 * u32(index, offset)
    ((start, stop, mapped, unmapped),) = spans
    require((start >> 16, (stop >> 16) + 65535) == RANGES["KFJ036.MT.part"]
            and (mapped, unmapped) == (2015, 0), "MT interval")
    with pysam.BGZFile(str(target), "wb") as out:
        out.write(header[:cursor])
        for pos, raw in blocks((folder / "KFJ036.MT.part").read_bytes()):
            end = pos + (start >> 16) == stop >> 16
            out.write(raw[(start & 65535 if pos == 0 else 0):(stop & 65535 if end else None)])
            if end:
                break
        else:
            raise ValueError("Incomplete MT records")
    with pysam.AlignmentFile(target, "rb") as bam:
        require(sum(r.reference_name == "MT" for r in bam) == mapped, "Indexed reads")


def markers(folder, who, seq):
    nodes = {n.get("name").strip(): n for n in ET.parse(folder / "mt.xml").iter("haplogroup")}
    sites = {}
    for branch in NODES[who]:
        changes = [i.text for i in nodes[branch].findall("details/poly")]
        if branch == "B4'5":
            require(changes == [f"{i}d" for i in range(8281, 8290)], "B deletion")
            sites[0] = (branch, "8281-8289d", "2copies", "1copy", "repeat")
            continue
        for value in changes:
            pos, base, back = re.fullmatch(r"(\d+)([ACGT])(!?)", value).groups()
            pos = int(pos)
            require(pos not in sites, "Repeated position")
            target = REVERSE[pos] if back else base
            sites[pos] = (branch, value, seq[pos-1], target, "reversion" if back else "substitution")
    return sites


def repeat(read, trim, mapping, seq):
    """Compare the motif between two 3-base flanks. Count either equivalent gap placement."""
    left, right = mapping.get(8269), mapping.get(8292)
    if left is None or right is None or left < trim or right >= read.query_length-trim:
        return None
    if min(read.query_qualities[left:right+1]) < 30:
        return None
    observed = read.query_sequence[left:right+1]
    expected = seq[8268:8292]
    if observed == expected:
        return "2copies"
    if observed == expected[:3] + expected[12:]:
        return "1copy"
    return "other"


def collect(bam, who, sites, seq):
    chrom, sample = LIB[who]
    obs = defaultdict(lambda: defaultdict(set))
    strands = defaultdict(set)
    count = passed = 0
    with pysam.AlignmentFile(bam, "rb") as f:
        groups = {r["ID"]:r["SM"] for r in f.header.to_dict()["RG"]}
        require(set(groups.values()) == {sample} and f.get_reference_length(chrom) == 16569
                and f.header["HD"]["SO"] == "coordinate", "Alignment identity")
        for r in f:
            if r.reference_name != chrom:
                continue
            count += 1
            if r.flag & 0xF04 or not 30 <= r.mapping_quality < 255:
                continue
            require(groups[r.get_tag("RG")] == sample and r.query_qualities is not None, sample)
            if r.has_tag("MD"):
                ref = r.get_reference_sequence().upper()
                require(all(a == b or "N" in (a, b) for a, b in
                            zip(ref, seq[r.reference_start:r.reference_end], strict=True)),
                        "Reference coordinates")
            passed += 1
            mapping = {x+1:q for q, x in r.get_aligned_pairs(matches_only=True)}
            for pos in sites.keys() & mapping.keys():
                q = mapping[pos]
                base = r.query_sequence[q]
                if r.query_qualities[q] < 30 or base not in "ACGT":
                    continue
                for trim in TRIMS:
                    if trim <= q < r.query_length-trim:
                        obs[trim,pos][r.query_name].add(base)
                        strands[trim,pos,r.query_name].add("-" if r.is_reverse else "+")
            if 0 in sites and 8269 in mapping:
                for trim in TRIMS:
                    state = repeat(r, trim, mapping, seq)
                    if state:
                        obs[trim,0][r.query_name].add(state)
                        strands[trim,0,r.query_name].add("-" if r.is_reverse else "+")
    print(who, count, "records,", passed, "passed alignment filters")
    # Independent alignment traversal using htslib pileup instead of CIGAR pairs.
    check = defaultdict(lambda: defaultdict(set))
    with pysam.AlignmentFile(bam, "rb") as f:
        for col in f.pileup(stepper="nofilter", min_base_quality=0, ignore_overlaps=False,
                            ignore_orphans=False, compute_baq=False, max_depth=100000):
            pos = col.reference_pos + 1
            if col.reference_name != chrom or pos not in sites:
                continue
            for p in col.pileups:
                r, q = p.alignment, p.query_position
                if (q is None or r.flag & 0xF04 or r.mapping_quality < 30 or r.mapping_quality == 255
                        or r.query_qualities[q] < 30 or r.query_sequence[q] not in "ACGT"):
                    continue
                for trim in TRIMS:
                    if min(q, r.query_length-1-q) >= trim:
                        check[trim,pos][r.query_name].add(r.query_sequence[q])
    require(dict(check) == {k:v for k,v in obs.items() if k[1]}, "Pileup disagreement")
    for pos, (branch, marker, reference, target, kind) in sites.items():
        for trim in TRIMS:
            names = obs[trim,pos]
            calls = Counter(next(iter(v)) if len(v) == 1 else "mixed" for v in names.values())
            direct = Counter("".join(sorted(strands[trim,pos,k])) for k in names)
            if not names:
                state = "missing"
            elif len(calls) > 1 or "mixed" in calls:
                state = "mixed"
            elif len(names) == 1:
                state = "single"
            elif "other" in calls:
                state = "other"
            else:
                state = "supports" if calls[target] else "contrary"
            yield dict(person=who, branch=branch, marker=marker, type=kind,
                       position=pos or "8281-8289", rCRS=reference, target=target, trim=trim,
                       fragments=len(names), forward=direct["+"], reverse=direct["-"],
                       both=direct["+-"], bases=",".join(f"{b}={n}" for b,n in sorted(calls.items()))
                       or "..", status=state)


def inspect(folder, inputs, out):
    sources(folder, inputs)
    seq = "".join((folder / "rcrs.fa").read_text().splitlines()[1:]).upper()
    require(md5(seq.encode()).hexdigest() == "c68f52674c9fb33aef52dcf399755519"
            and seq[8271:8289] == "CCCCCTCTA"*2, "Reference")
    with TemporaryDirectory() as tmp:
        file = Path(tmp) / "mt.bam"
        kfj_slice(folder, file)
        rows = []
        for who, bam in [("KFJ036",file), ("ASH033",folder / "ASH033.bam")]:
            rows.extend(collect(bam, who, markers(folder, who, seq), seq))
    write(out / "markers.tsv", rows)
    summaries = []
    for person, control, branch in [("KFJ036", "G2a", "G2a5"), ("ASH033", "N", "B4h")]:
        def stable(node, status):
            def sites(t):
                return {r["position"] for r in rows if r["person"] == person and
                        r["branch"] == node and r["trim"] == t and
                        r["type"] == "substitution" and r["status"] == status}
            return len(sites(3) & sites(5))
        n = stable(control, "supports")
        agree, disagree = stable(branch, "supports"), stable(branch, "contrary")
        summaries.append(dict(person=person, control=control, stable_controls=n,
                              test=branch, stable_support=agree, stable_contrary=disagree,
                              control_pass=int(n >= 2)))
    write(out / "checks.tsv", summaries)
