#!/usr/bin/env python3
"""Study 43 Phase 1 (Track 1): Fast MT-only HTTP range streaming, NUMT-gap-aware
HaploGrep 3 (PhyloTree 17.3) classification, and official genetic-network-lineages
projection against all 30 medieval Jewish roots across target PRJEB53564 burials.

Zero full BAM downloads (~0.90 GB total .bai + MT contig slices for 119 genomes).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

POLY_MASK_RANGES = (
    (303, 315),
    (514, 524),
    (3105, 3109),
    (16180, 16195),
)


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def select_target_roster(anno_path: Path, ena_tsv: Path, merged_jsonl: Path) -> tuple[list[dict], list[dict]]:
    """Return (all_184_pass_prjeb, 119_mt_targets) strictly from public AADR + ENA metadata."""
    ena: dict[str, dict] = {}
    with ena_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ena[r["sample_alias"]] = r

    merged_mids: set[str] = set()
    with merged_jsonl.open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                merged_mids.add(rec.get("master_id") or rec["id"].split(".")[0])

    by_mid: dict[str, list[tuple[int, list[str]]]] = defaultdict(list)
    with anno_path.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 48:
                continue
            mid = c[2]
            if mid not in ena:
                continue
            if c[47].upper() != "PASS":
                continue
            snps = int(c[26]) if c[26].isdigit() else 0
            by_mid[mid].append((snps, c))

    all_pass: list[dict] = []
    mt_targets: list[dict] = []
    for mid, lst in sorted(by_mid.items()):
        lst.sort(reverse=True)
        snps, c = lst[0]
        er = ena[mid]
        ftps = er["submitted_ftp"].split(";")
        bbytes = er["submitted_bytes"].split(";")
        md5s = er["submitted_md5"].split(";")
        bam_url = bai_url = bam_md5 = bai_md5 = ""
        bam_bytes = bai_bytes = 0
        for u, b, m in zip(ftps, bbytes, md5s):
            if u.endswith(".bam"):
                bam_url = "http://" + u if not u.startswith("http") else u
                bam_bytes = int(b)
                bam_md5 = m
            elif u.endswith(".bai"):
                bai_url = "http://" + u if not u.startswith("http") else u
                bai_bytes = int(b)
                bai_md5 = m
        try:
            mean_ce = round(1950.0 - float(c[10]), 1)
        except ValueError:
            mean_ce = None
        grp = c[14]
        country = c[16]
        loc = c[15].strip('"')
        in_s16 = int(mid in merged_mids)

        reasons: list[str] = []
        if any(k in grp.lower() for k in ("levant", "africa", "neareast", "aegean")):
            reasons.append("outlier_med_lev")
        if country in ("France", "Austria", "Italy", "Portugal"):
            reasons.append(f"core_{country}")
        if country in ("Lebanon", "Syria", "Algeria"):
            reasons.append(f"east_south_med_{country}")
        if country in ("Croatia", "Slovenia", "Serbia", "Montenegro", "Germany") and mean_ce is not None and 300.0 <= mean_ce <= 1475.0:
            reasons.append(f"late_ant_{country}")

        row = dict(
            master_id=mid,
            genetic_id=c[0],
            run_accession=er["run_accession"],
            country=country,
            locality=loc,
            aadr_group=grp,
            date=c[12],
            mean_ce="" if mean_ce is None else str(mean_ce),
            sex=c[30],
            snps_1240k=snps,
            y_terminal=c[34],
            y_isogg=c[35],
            archive_mt=c[38],
            in_study16=in_s16,
            is_mt_target=int(bool(reasons)),
            target_reason="+".join(reasons) if reasons else "background_only",
            bam_url=bam_url,
            bai_url=bai_url,
            bam_bytes=bam_bytes,
            bai_bytes=bai_bytes,
            bam_md5=bam_md5,
            bai_md5=bai_md5,
        )
        all_pass.append(row)
        if reasons:
            mt_targets.append(row)

    return all_pass, mt_targets


def in_poly_mask(pos: int) -> bool:
    return any(lo <= pos <= hi for lo, hi in POLY_MASK_RANGES)


def build_depth_ranges_and_qc(mt_bam: Path, samtools: str, hs37_fa: Path) -> dict:
    """Compute MT coverage, contiguous depth>=2 HSD ranges, and >=10x non-damage heteroplasmy proxy."""
    out = subprocess.check_output(
        [samtools, "depth", "-a", "-q", "20", "-Q", "20", "-r", "MT", str(mt_bam)],
        text=True,
    )
    cov_sum = 0
    n_ge1 = n_ge2 = n_ge5 = 0
    pos_ge2: list[int] = []
    for line in out.splitlines():
        _, pos_s, d_s = line.split("\t")
        d = int(d_s)
        cov_sum += d
        if d >= 1:
            n_ge1 += 1
        if d >= 2:
            n_ge2 += 1
            pos_ge2.append(int(pos_s))
        if d >= 5:
            n_ge5 += 1

    ranges: list[str] = []
    s = e = None
    for p in pos_ge2:
        if s is None:
            s = e = p
        elif p == e + 1:
            e = p
        else:
            ranges.append(f"{s}-{e}")
            s = e = p
    if s is not None:
        ranges.append(f"{s}-{e}")
    hsd_range = ";".join(ranges) if ranges else "1-1"

    # Compute >=10x non-damage, non-poly-C heteroplasmy fraction (contamination proxy)
    mp = subprocess.check_output(
        [samtools, "mpileup", "-f", str(hs37_fa), "-r", "MT", "-q", "25", "-Q", "25", "-B", str(mt_bam)],
        text=True,
        stderr=subprocess.DEVNULL,
    )
    n_10x = 0
    n_het_non_dmg = 0
    n_het_all = 0
    for line in mp.splitlines():
        cols = line.split("\t")
        if len(cols) < 5:
            continue
        pos = int(cols[1])
        if in_poly_mask(pos):
            continue
        ref = cols[2].upper()
        dp = int(cols[3])
        if dp < 10 or ref not in "ACGT":
            continue
        bases = cols[4]
        counts = Counter()
        i = 0
        L = len(bases)
        while i < L:
            ch = bases[i]
            if ch == "^":
                i += 2
                continue
            if ch in "$*#":
                i += 1
                continue
            if ch in "+-":
                i += 1
                j = i
                while j < L and bases[j].isdigit():
                    j += 1
                indel_len = int(bases[i:j]) if j > i else 0
                i = j + indel_len
                continue
            if ch in ".,":
                counts[ref] += 1
            elif ch.upper() in "ACGT":
                counts[ch.upper()] += 1
            i += 1
        tot = sum(counts.values())
        if tot < 10:
            continue
        n_10x += 1
        ranked = counts.most_common(2)
        if len(ranked) >= 2:
            maj_b, _ = ranked[0]
            min_b, min_c = ranked[1]
            if min_c >= 2 and (min_c / tot) >= 0.15:
                n_het_all += 1
                pair = {maj_b, min_b}
                if pair not in ({"C", "T"}, {"G", "A"}):
                    n_het_non_dmg += 1

    return dict(
        mt_cov_mean=round(cov_sum / 16569.0, 2),
        mt_pct_ge1x=round(100.0 * n_ge1 / 16569.0, 2),
        mt_pct_ge2x=round(100.0 * n_ge2 / 16569.0, 2),
        mt_pct_ge5x=round(100.0 * n_ge5 / 16569.0, 2),
        mt_sites_10x_clean=n_10x,
        mt_het_non_dmg_n=n_het_non_dmg,
        mt_het_non_dmg_frac=round(n_het_non_dmg / n_10x, 5) if n_10x >= 100 else "NA",
        mt_het_all_frac=round(n_het_all / n_10x, 5) if n_10x >= 100 else "NA",
        hsd_range=hsd_range,
    )


def parse_hg3_tsv(path: Path) -> dict:
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return rows[0] if rows else {}


def process_one_sample(
    rec: dict,
    work_mt: Path,
    samtools: str,
    bcftools: str,
    haplogrep3: str,
    hs37_fa: Path,
) -> dict:
    mid = rec["master_id"]
    sdir = work_mt / mid
    sdir.mkdir(parents=True, exist_ok=True)
    done_json = sdir / f"{mid}.mt_done.json"
    if done_json.exists():
        return json.loads(done_json.read_text(encoding="utf-8"))

    mt_bam = sdir / f"{mid}.MT.bam"
    vcf_raw = sdir / f"{mid}.MT.raw.vcf.gz"
    vcf_filt = sdir / f"{mid}.MT.filt.vcf.gz"
    hg3_raw = sdir / f"{mid}.raw.hg3.txt"
    hsd_path = sdir / f"{mid}.numt_aware.hsd"
    hg3_numt = sdir / f"{mid}.numt_aware.hg3.txt"

    # 1. Stream MT-only slice directly from ENA BAM+BAI via HTTP range requests (retries for transient ENA drops)
    if not (mt_bam.exists() and mt_bam.stat().st_size > 200 and Path(str(mt_bam) + ".bai").exists()):
        ok = False
        last_err = ""
        for attempt in range(1, 7):
            tmp_bam = sdir / f"{mid}.MT.tmp.bam"
            with tmp_bam.open("wb") as out_f:
                res = subprocess.run(
                    [samtools, "view", "-b", "-X", rec["bam_url"], rec["bai_url"], "MT"],
                    stdout=out_f,
                    stderr=subprocess.PIPE,
                )
            if res.returncode == 0 and tmp_bam.stat().st_size > 200:
                idx = subprocess.run([samtools, "index", str(tmp_bam)], stderr=subprocess.PIPE)
                if idx.returncode == 0:
                    tmp_bam.replace(mt_bam)
                    Path(str(tmp_bam) + ".bai").replace(Path(str(mt_bam) + ".bai"))
                    ok = True
                    break
            last_err = res.stderr.decode("utf-8", "ignore")[-300:]
            time.sleep(5 * attempt)
        if not ok:
            raise RuntimeError(f"samtools view -X failed for {mid}: {last_err}")

    # 2. Coverage, exact depth>=2 ranges, and heteroplasmy contamination proxy
    qc = build_depth_ranges_and_qc(mt_bam, samtools, hs37_fa)

    # 3. Call haploid MT consensus variants (MAPQ>=25, BQ>=25, require DP>=2 & ALT allele frac >= 0.70)
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-Ou", "-f", str(hs37_fa), "-r", "MT", "-q", "25", "-Q", "25", "-d", "2000", "-a", "FORMAT/AD,FORMAT/DP", str(mt_bam)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen(
        [bcftools, "call", "-mv", "--ploidy", "1", "-Oz", "-o", str(vcf_raw)],
        stdin=p1.stdout,
        stderr=subprocess.DEVNULL,
    )
    assert p1.stdout is not None
    p1.stdout.close()
    rc2 = p2.wait()
    rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"bcftools calling failed for {mid} ({rc1}, {rc2})")

    # Filter VCF strictly: keep ALT calls where DP>=2 and ALT/(REF+ALT) >= 0.70 (blocks low-AF damage/contamination)
    subprocess.run(
        [
            bcftools, "view", "-i",
            'FMT/DP>=2 && (FMT/AD[0:1] / (FMT/AD[0:0] + FMT/AD[0:1] + 0.0001)) >= 0.70',
            "-Oz", "-o", str(vcf_filt), str(vcf_raw),
        ],
        check=True,
        stderr=subprocess.DEVNULL,
    )

    # 4. Run HaploGrep 3 on filtered VCF (for full-range reference & normalized rCRS Input_Sample)
    subprocess.run(
        [haplogrep3, "classify", "--in", str(vcf_filt), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_raw)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    raw_res = parse_hg3_tsv(hg3_raw)
    input_polys = raw_res.get("Input_Sample", "").strip()
    poly_tokens = [tok for tok in input_polys.split() if tok]

    # 5. Re-classify with exact depth>=2 HSD covered Range (NUMT-gap-aware!)
    with hsd_path.open("w", encoding="utf-8") as f:
        f.write("SampleId\tRange\tHaplogroup\tPolymorphisms\n")
        f.write(f"{mid}\t{qc['hsd_range']}\t?\t" + "\t".join(poly_tokens) + "\n")
    subprocess.run(
        [haplogrep3, "classify", "--in", str(hsd_path), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_numt)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    numt_res = parse_hg3_tsv(hg3_numt)

    hg_numt = numt_res.get("Haplogroup", "").strip()
    q_numt = float(numt_res.get("Quality", "0") or 0.0)
    hg_raw = raw_res.get("Haplogroup", "").strip()
    q_raw = float(raw_res.get("Quality", "0") or 0.0)

    het_f = qc["mt_het_non_dmg_frac"]
    het_ok = (het_f == "NA") or (float(het_f) < 0.02)
    if qc["mt_cov_mean"] >= 5.0 and qc["mt_pct_ge2x"] >= 75.0 and q_numt >= 0.85 and het_ok:
        tier = "HIGH"
    elif qc["mt_cov_mean"] >= 2.0 and q_numt >= 0.75:
        tier = "MODERATE"
    else:
        tier = "LOW_QC"

    out = dict(
        master_id=mid,
        genetic_id=rec["genetic_id"],
        run_accession=rec["run_accession"],
        country=rec["country"],
        locality=rec["locality"],
        aadr_group=rec["aadr_group"],
        date=rec["date"],
        mean_ce=rec["mean_ce"],
        sex=rec["sex"],
        snps_1240k=rec["snps_1240k"],
        y_terminal=rec["y_terminal"],
        in_study16=rec["in_study16"],
        target_reason=rec["target_reason"],
        mt_cov_mean=qc["mt_cov_mean"],
        mt_pct_ge1x=qc["mt_pct_ge1x"],
        mt_pct_ge2x=qc["mt_pct_ge2x"],
        mt_pct_ge5x=qc["mt_pct_ge5x"],
        mt_sites_10x_clean=qc["mt_sites_10x_clean"],
        mt_het_non_dmg_n=qc["mt_het_non_dmg_n"],
        mt_het_non_dmg_frac=qc["mt_het_non_dmg_frac"],
        mt_haplogroup_numt_aware=hg_numt,
        mt_quality_numt_aware=round(q_numt, 4),
        mt_haplogroup_full_range=hg_raw,
        mt_quality_full_range=round(q_raw, 4),
        mt_qc_tier=tier,
        n_polys=len(poly_tokens),
        not_found_polys=numt_res.get("Not_Found_Polys", "").strip(),
        remaining_polys=numt_res.get("Remaining_Polys", "").strip(),
        found_polys=numt_res.get("Found_Polys", "").strip(),
        bam_bytes=rec["bam_bytes"],
        bai_bytes=rec["bai_bytes"],
    )
    done_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def load_phylotree_rsrs_parents(rsrs_xml: Path) -> dict[str, str]:
    """Parse official PhyloTree RSRS tree.xml into {child: parent} (root -> '')."""
    import xml.etree.ElementTree as ET
    root = ET.parse(rsrs_xml).getroot()
    parents: dict[str, str] = {}
    def walk(el, par: str | None) -> None:
        nm = el.attrib.get("name", "").strip()
        if nm:
            if par is None:
                parents[nm] = ""
            else:
                parents[nm] = par
            for ch in el.findall("haplogroup"):
                walk(ch, nm)
        else:
            for ch in el.findall("haplogroup"):
                walk(ch, par)
    walk(root, None)
    return parents


def project_lineages_against_jewish_roots(
    mt_rows: list[dict],
    all_pass: list[dict],
    net_dir: Path,
    toolkit_dir: Path,
    rsrs_xml: Path | None,
    anno_sha: str,
    mt_calls_sha: str,
) -> list[dict]:
    """Run official genetic_network.lineages.report (--projection) with recovered PRJEB53564 mt + archive Y
    against all 30 medieval Jewish roots, annotating global carrier rarity in genetic-networks."""
    sys.path.insert(0, str(toolkit_dir.resolve()))
    from genetic_network.lineages import read as read_jsonl, report
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.lineages.projection import projection_header
    from genetic_network.model import Panel

    jewish_panel_path = net_dir / "jewish.jsonl"
    jewish_lin_path = net_dir / "context/jewish/lineages.jsonl"
    proj_path = net_dir / "context/merged/projection.jsonl"
    merged_panel = Panel.read(net_dir / "merged.jsonl")
    merged_calls = read_jsonl(net_dir / "context/merged/lineages.jsonl")

    proj_recs = read_jsonl(proj_path)
    base_trees: dict[str, dict] = {}
    base_proj_obs: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    for r in proj_recs:
        if r.get("kind") == "tree":
            base_trees[r["system"]] = dict(r, parents=dict(r["parents"]))
        elif r.get("kind") == "project":
            base_proj_obs[r["system"]] = dict(r["observations"])

    # Extend mt projection tree cleanly with full PhyloTree RSRS 17.2 parent map if available
    if rsrs_xml is not None and rsrs_xml.exists():
        rsrs_par = load_phylotree_rsrs_parents(rsrs_xml)
        mt_par = base_trees["mt"]["parents"]
        for node, par in rsrs_par.items():
            if node not in mt_par:
                mt_par[node] = par if par else None

    # Compute global 15-panel non-root carrier rarity across all 15 source panels
    PANELS_15 = (
        "jewish", "pacific", "mediterranean", "lake_sevan", "middle_east",
        "dulan", "xinjiang", "xiongnu_mongolia", "iron_age_kazakhstan",
        "roman_iberia", "roman_italy", "roman_balkans", "roman_anatolia",
        "punic_greek_med", "carpathian_migration",
    )
    sources_15 = {
        nm: (Panel.read(net_dir / f"{nm}.jsonl"), read_jsonl(net_dir / f"context/{nm}/lineages.jsonl"))
        for nm in PANELS_15
    }
    ev_15 = Evidence(merged_panel, merged_calls, sources_15)

    jewish_roots_set: set[str] = set()
    root_meta: dict[str, dict] = {}
    with jewish_panel_path.open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person" and r.get("root"):
                jewish_roots_set.add(r["id"])
                root_meta[r["id"]] = r
    assert len(jewish_roots_set) == 30, f"Expected 30 Jewish roots, got {len(jewish_roots_set)}"

    global_carriers: dict[tuple[str, str], set[str]] = defaultdict(set)
    for key, obs in ev_15.observations.items():
        pid = obs["person"]
        if pid in jewish_roots_set or obs.get("flags") or not obs.get("branch"):
            continue
        sys_nm = obs["system"]
        pnode = base_proj_obs.get(sys_nm, {}).get(key, "")
        if pnode:
            global_carriers[(sys_nm, pnode)].add(pid)
        global_carriers[(sys_nm, obs["branch"])].add(pid)

    mt_by_gid = {r["genetic_id"]: r for r in mt_rows}
    all_by_gid = {r["genetic_id"]: r for r in all_pass}

    with TemporaryDirectory(prefix="s43_lin_") as td:
        tmp = Path(td)
        jew_lines = jewish_panel_path.read_text(encoding="utf-8").splitlines()
        jew_hdr = json.loads(jew_lines[0])
        jew_root_lines = [l for l in jew_lines[1:] if json.loads(l).get("kind") == "person" and json.loads(l).get("root")]

        p_out_lines = [json.dumps(jew_hdr, sort_keys=True)] + jew_root_lines
        for r in all_pass:
            gid = r["genetic_id"]
            if gid in jewish_roots_set:
                continue
            p_out_lines.append(json.dumps({
                "kind": "person",
                "id": gid,
                "master_id": r["master_id"],
                "site": r["locality"],
                "date": r["date"],
                "mean_ce": r["mean_ce"],
                "assay": "Shotgun",
                "root": False,
                "reserved": False,
                "review": "none",
            }, sort_keys=True))
        comb_panel_path = tmp / "comb_panel.jsonl"
        comb_panel_path.write_text("\n".join(p_out_lines) + "\n", encoding="utf-8")
        comb_panel = Panel.read(comb_panel_path)

        # Retain all jewish root lineage records cleanly with exact official schema
        jew_lin_recs = read_jsonl(jewish_lin_path)
        comb_lin_recs = [{"kind": "lineages", "schema": 1, "release": comb_panel.digest}]
        for r in jew_lin_recs[1:]:
            if r.get("kind") == "observation" and r.get("person") in jewish_roots_set:
                comb_lin_recs.append(dict(r))

        mt_parents = base_trees["mt"]["parents"]
        y_parents = base_trees["Y"]["parents"]

        def map_to_tree(sys_nm: str, raw_label: str) -> str:
            par_map = mt_parents if sys_nm == "mt" else y_parents
            cand = raw_label.strip().replace("*", "")
            if cand in par_map:
                return cand
            base = re.split(r"[+@\s]", cand)[0]
            if base in par_map:
                return base
            if sys_nm == "mt":
                # Walk back to deepest valid PhyloTree ancestor and register leaf under it if needed
                for L in range(len(base) - 1, 0, -1):
                    if base[:L] in par_map:
                        par_map[base] = base[:L]
                        return base
            return ""

        raw_hg_for_gid: dict[tuple[str, str], str] = {}
        for r in all_pass:
            gid = r["genetic_id"]
            if gid in jewish_roots_set:
                continue
            yt = r["y_terminal"].strip()
            if yt and yt not in ("..", "n/a", "n/a (female)", "n/a (sex unknown)"):
                yn = map_to_tree("Y", yt)
                comb_lin_recs.append({
                    "kind": "observation",
                    "person": gid,
                    "system": "Y",
                    "assay": "Shotgun",
                    "id": f"{gid}/Y",
                    "source": "AADR v66.p1 doi:10.7910/DVN/FFIDCW v66.p1_1240K.aadr.PUB.anno",
                    "source_sha256": anno_sha,
                    "method": "archive",
                    "tree": "YFull",
                    "version": "12.03",
                    "branch": yn if yn else yt,
                    "resolution": "automatic terminal notation",
                    "support": "reported",
                    "flags": [],
                })
                raw_hg_for_gid[(gid, "Y")] = yt
            if gid in mt_by_gid:
                mr = mt_by_gid[gid]
                hg = mr["mt_haplogroup_numt_aware"]
                if hg and mr["mt_qc_tier"] in ("HIGH", "MODERATE"):
                    mn = map_to_tree("mt", hg)
                    comb_lin_recs.append({
                        "kind": "observation",
                        "person": gid,
                        "system": "mt",
                        "assay": "Shotgun",
                        "id": f"{gid}/mt",
                        "source": "ENA:PRJEB53564 MT HaploGrep3 phylotree-rcrs@17.3 (NUMT-aware)",
                        "source_sha256": mt_calls_sha,
                        "method": "archive",
                        "tree": None,
                        "version": None,
                        "branch": mn if mn else hg,
                        "resolution": f"HaploGrep3 {hg} ({mr['mt_qc_tier']}, cov={mr['mt_cov_mean']}x, q={mr['mt_quality_numt_aware']})",
                        "support": "reported",
                        "flags": [],
                    })
                    raw_hg_for_gid[(gid, "mt")] = hg

        # Build exact official projection object via Evidence + projection_header!
        ev_comb = Evidence(comb_panel, comb_lin_recs)
        proj_obs_by_sys: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
        for k, call in ev_comb.observations.items():
            if call["method"] != "archive" or call["support"] != "reported" or call["flags"]:
                continue
            sys_nm = call["system"]
            par_map = y_parents if sys_nm == "Y" else mt_parents
            if call["branch"] in par_map:
                # Ensure consistent source tree for Y (YFull 12.03) and mt (None None)
                if (sys_nm == "mt" and call["tree"] is None and call["version"] is None) or (
                    sys_nm == "Y" and call["tree"] == "YFull" and call["version"] == "12.03"
                ):
                    proj_obs_by_sys[sys_nm][k] = call["branch"]

        proj_records = [projection_header(comb_panel, ev_comb)]
        for sys_nm in ("Y", "mt"):
            if proj_obs_by_sys[sys_nm]:
                t_row = base_trees[sys_nm]
                proj_records.append(t_row)
                proj_records.append({
                    "kind": "project",
                    "system": sys_nm,
                    "tree": t_row["tree"],
                    "version": t_row["version"],
                    "observations": proj_obs_by_sys[sys_nm],
                })

        # Run official genetic_network.lineages.report() from each of the 30 medieval Jewish roots!
        seen_best: dict[tuple[str, str, str], dict] = {}
        rank_map = {"same_branch": 3, "same_label": 3, "descendant": 2, "ancestor": 1}
        for rid in sorted(jewish_roots_set):
            res = report(comb_panel, comb_lin_recs, start=rid, projection=proj_records)
            obs_by_key = {o["key"]: o for o in res["observations"][0]}
            for cmp in res["comparisons"][0]:
                if cmp.get("a", rid) != rid:
                    continue
                tid = cmp["b"]
                if tid == rid or tid in jewish_roots_set or tid not in all_by_gid:
                    continue
                if cmp["finding"] not in ("compatible", "label_only"):
                    continue
                sys_nm = cmp["system"]
                oa = obs_by_key.get(cmp.get("left", ""), {})
                ob = obs_by_key.get(cmp.get("right", ""), {})
                tr = all_by_gid[tid]
                mr = mt_by_gid.get(tid, {})
                rm = root_meta[rid]
                l_branch = cmp.get("branch_a") or oa.get("branch", "")
                r_branch = raw_hg_for_gid.get((tid, sys_nm), cmp.get("branch_b") or ob.get("branch", ""))
                l_proj = proj_obs_by_sys[sys_nm].get(cmp.get("left", ""), "")
                r_proj = proj_obs_by_sys[sys_nm].get(cmp.get("right", ""), "")
                node_shared = cmp.get("shared") or r_proj or r_branch
                n_global = len(global_carriers.get((sys_nm, node_shared), set()))
                try:
                    ce_gap = round(abs(float(rm.get("mean_ce", "nan")) - float(tr["mean_ce"])), 1)
                except ValueError:
                    ce_gap = "NA"
                rec_m = dict(
                    root_id=rid,
                    root_site=rm.get("site", ""),
                    root_mean_ce=rm.get("mean_ce", ""),
                    target_id=tid,
                    target_master_id=tr["master_id"],
                    target_country=tr["country"],
                    target_locality=tr["locality"],
                    target_aadr_group=tr["aadr_group"],
                    target_mean_ce=tr["mean_ce"],
                    in_study16=tr["in_study16"],
                    system=sys_nm,
                    finding=cmp["finding"],
                    state=cmp["state"],
                    root_branch=l_branch,
                    target_branch=r_branch,
                    projected_a=l_proj,
                    projected_b=r_proj,
                    shared_node=node_shared,
                    mt_qc_tier=mr.get("mt_qc_tier", "NA") if sys_nm == "mt" else "NA",
                    mt_cov_mean=mr.get("mt_cov_mean", "NA") if sys_nm == "mt" else "NA",
                    mt_quality=mr.get("mt_quality_numt_aware", "NA") if sys_nm == "mt" else "NA",
                    global_15panel_nonroot_carriers=n_global,
                    mean_ce_gap=ce_gap,
                    _rk=(rank_map.get(cmp["state"], 0), -n_global),
                )
                k3 = (rid, tid, sys_nm)
                if k3 not in seen_best or rec_m["_rk"] > seen_best[k3]["_rk"]:
                    seen_best[k3] = rec_m

        matches = [{k: v for k, v in r.items() if k != "_rk"} for r in seen_best.values()]
        matches.sort(key=lambda r: (
            r["system"] != "mt",
            r["state"] not in ("same_label", "same_branch"),
            r["global_15panel_nonroot_carriers"],
            r["target_id"],
            r["root_id"],
        ))
        return matches


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory holding v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--ena-tsv", type=Path, required=True, help="PRJEB53564 ENA filereport TSV")
    ap.add_argument("--net-dir", type=Path, required=True, help="genetic-networks/current directory")
    ap.add_argument("--toolkit", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--bio-bin", type=Path, required=True, help="Directory with samtools and bcftools")
    ap.add_argument("--haplogrep3", type=Path, required=True, help="Path to haplogrep3 executable")
    ap.add_argument("--hs37-fa", type=Path, required=True, help="Path to hs37d5.fa reference")
    ap.add_argument("--work-dir", type=Path, required=True, help="Working directory for resumable MT slices")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for TSVs")
    ap.add_argument("--rsrs-xml", type=Path, default=None, help="Optional PhyloTree RSRS 17.2 tree.xml for full MT projection")
    ap.add_argument("--workers", type=int, default=4, help="Concurrent HTTP MT streaming workers")
    args = ap.parse_args()

    t0 = time.time()
    anno = args.archive / "v66.p1_1240K.aadr.PUB.anno"
    all_pass, mt_targets = select_target_roster(anno, args.ena_tsv, args.net_dir / "merged.jsonl")
    log(f"PRJEB53564 PASS={len(all_pass)} (absent_from_S16={sum(1 for r in all_pass if r['in_study16']==0)}), MT targets={len(mt_targets)} (BAI={sum(r['bai_bytes'] for r in mt_targets)/1e6:.1f} MB)")

    write_tsv(
        args.out_dir / "phase1_mt_provenance.tsv",
        all_pass,
        ["master_id", "genetic_id", "run_accession", "country", "locality", "aadr_group", "date", "mean_ce",
         "sex", "snps_1240k", "y_terminal", "y_isogg", "archive_mt", "in_study16", "is_mt_target", "target_reason",
         "bam_url", "bai_url", "bam_bytes", "bai_bytes", "bam_md5", "bai_md5"],
    )

    work_mt = args.work_dir / "mt_slices"
    work_mt.mkdir(parents=True, exist_ok=True)
    samtools = str(args.bio_bin / "samtools")
    bcftools = str(args.bio_bin / "bcftools")
    hg3 = str(args.haplogrep3)

    mt_rows: list[dict] = []
    done_cnt = 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process_one_sample, rec, work_mt, samtools, bcftools, hg3, args.hs37_fa): rec["master_id"] for rec in mt_targets}
        for fut in as_completed(futs):
            mid = futs[fut]
            res = fut.result()
            mt_rows.append(res)
            done_cnt += 1
            if done_cnt % 15 == 0 or done_cnt == len(mt_targets):
                log(f"  [MT] {done_cnt}/{len(mt_targets)} completed ({(time.time()-t0)/60:.1f} min) | latest {mid}: {res['mt_haplogroup_numt_aware']} (q={res['mt_quality_numt_aware']}, cov={res['mt_cov_mean']}x, {res['mt_qc_tier']})")

    mt_rows.sort(key=lambda r: (r["country"], r["master_id"]))
    write_tsv(
        args.out_dir / "phase1_mt_calls.tsv",
        mt_rows,
        ["master_id", "genetic_id", "run_accession", "country", "locality", "aadr_group", "date", "mean_ce",
         "sex", "snps_1240k", "y_terminal", "in_study16", "target_reason",
         "mt_cov_mean", "mt_pct_ge1x", "mt_pct_ge2x", "mt_pct_ge5x",
         "mt_sites_10x_clean", "mt_het_non_dmg_n", "mt_het_non_dmg_frac",
         "mt_haplogroup_numt_aware", "mt_quality_numt_aware",
         "mt_haplogroup_full_range", "mt_quality_full_range", "mt_qc_tier",
         "n_polys", "not_found_polys", "remaining_polys", "found_polys", "bam_bytes", "bai_bytes"],
    )
    qc_cnt = Counter(r["mt_qc_tier"] for r in mt_rows)
    log(f"[MT] All {len(mt_rows)} targets called in {(time.time()-t0)/60:.1f} min | QC tiers: {dict(qc_cnt)}")

    log("[Lineages] Running official genetic_network.lineages.report (--projection) against all 30 medieval Jewish roots...")
    lin_rows = project_lineages_against_jewish_roots(
        mt_rows, all_pass, args.net_dir, args.toolkit, args.rsrs_xml,
        sha256_file(anno), sha256_file(args.out_dir / "phase1_mt_calls.tsv"),
    )
    write_tsv(
        args.out_dir / "phase1_lineage_matches.tsv",
        lin_rows,
        ["root_id", "root_site", "root_mean_ce", "target_id", "target_master_id", "target_country",
         "target_locality", "target_aadr_group", "target_mean_ce", "in_study16",
         "system", "finding", "state", "root_branch", "target_branch", "projected_a", "projected_b", "shared_node",
         "mt_qc_tier", "mt_cov_mean", "mt_quality", "global_15panel_nonroot_carriers", "mean_ce_gap"],
    )
    mt_m = [r for r in lin_rows if r["system"] == "mt"]
    y_m = [r for r in lin_rows if r["system"] == "Y"]
    exact_mt = [r for r in mt_m if r["state"] in ("same_label", "same_branch")]
    log(f"[Lineages] Complete in {(time.time()-t0)/60:.1f} min | total={len(lin_rows)} (mt={len(mt_m)}, exact_mt={len(exact_mt)}, Y={len(y_m)})")


if __name__ == "__main__":
    main()
