#!/usr/bin/env python3
"""Fetch the public Akbari data. Leave interrupted transfers available for resumption."""
import argparse
import os
from pathlib import Path
import subprocess

from ingest import GENO_BYTES, PREFIX, verify_geno
from roster import require

DATAVERSE = "https://dataverse.harvard.edu/api/access/datafile/"
TABLES = ("https://media.springernature.com/full/springer-static/esm/"
          "art%3A10.1038%2Fs41586-026-10358-1/MediaObjects/41586_2026_10358_MOESM3_ESM.xlsx")
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB106907&result=read_run"
       "&fields=run_accession,sample_accession,sample_alias,library_name,submitted_ftp,"
       "submitted_bytes,submitted_md5&format=tsv&download=true&limit=0")


def obtain(dest, url, *, size=None, verify=None):
    if dest.exists():
        if verify:
            verify(dest)
        return
    part = dest.with_name(dest.name + ".part")
    if not (size and part.exists() and part.stat().st_size == size):
        print(f"Fetching {dest.name}", flush=True)
        cmd = ["curl", "--fail", "--silent", "--show-error", "--location",
               "--proto", "=https", "--connect-timeout", "30", "--speed-limit", "10000",
               "--speed-time", "120", "--user-agent",
               "adna-cross-site-kinship/1.0 (https://github.com/dgoldman0/adna-cross-site-kinship)",
               "--output", str(part)]
        if size:
            cmd += ["--continue-at", "-", "--max-filesize", str(size)]
        result = subprocess.run(cmd + [url])
        if result.returncode:
            if url.startswith(DATAVERSE):
                page = "https://dataverse.harvard.edu/file.xhtml?fileId=" + url.rsplit("/", 1)[1]
                raise SystemExit(f"Transfer failed. The public file page is {page}. "
                                 f"Save the original file as {dest} to resume the import.")
            raise SystemExit(f"Transfer failed for {url}")
    if size:
        require(part.stat().st_size == size, f"Incomplete download: {part}")
    if verify:
        verify(part)
    os.link(part, dest)
    part.unlink()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    base = ap.parse_args().directory
    base.mkdir(parents=True, exist_ok=True)
    obtain(base / (PREFIX + ".geno"), DATAVERSE + "13596747", size=GENO_BYTES, verify=verify_geno)
    obtain(base / (PREFIX + ".ind"), DATAVERSE + "13596743", size=546475)
    obtain(base / (PREFIX + ".snp"), DATAVERSE + "13596746", size=77679819)
    obtain(base / "supp.xlsx", TABLES, size=5365772)
    obtain(base / "ena.tsv", ENA)


if __name__ == "__main__":
    main()
