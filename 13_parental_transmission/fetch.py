"""Read only the portion of ENA run ERR16680394 spanning the archived paternal check."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys
import time

URL = ("ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR166/ERR16680394/"
       "mbv190_merged.6files.040822.hs37d5.fa.cons.90perc.bam")
# Boundary probes located chr1:164799908 near the first offset and
# chr1:206744909 near the last. The alignment is coordinate sorted.
START, STOP, CHUNK = 1390000000, 1780000000, 8*1024*1024
RANGES = [(0,65536)] + [(i,min(i+CHUNK,STOP)) for i in range(START,STOP,CHUNK)]


def path(folder, lo, hi):
    return folder / f"read_{lo}_{hi}.bgzf"


def download(folder, bounds, deadline):
    lo,hi = bounds
    dest = path(folder,lo,hi)
    if dest.exists():
        if dest.stat().st_size != hi-lo:
            raise ValueError(dest)
        return dest
    temp = dest.with_suffix(".partial")
    for attempt in range(5):
        first = lo + (temp.stat().st_size if temp.exists() else 0)
        if time.monotonic() >= deadline or first >= hi:
            break
        with temp.open("ab") as f:
            result = subprocess.run(["curl","-fsS","--connect-timeout","15","--max-time","105",
                                     "--range",f"{first}-{hi-1}",URL],stdout=f)
        if temp.stat().st_size == hi-lo and result.returncode == 0:
            temp.rename(dest)
            return dest
        time.sleep(1+attempt)
    raise OSError(f"Unfinished range {lo} to {hi}. Partial data retained.")


def fetch(folder):
    folder.mkdir(exist_ok=True,parents=True)
    start = time.monotonic()
    before = sum(p.stat().st_size for p in folder.glob("read_*"))
    total = sum(b-a for a,b in RANGES)
    print("Before",before,"of",total,"bytes")
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(download,folder,k,start+900) for k in RANGES]
        for i,done in enumerate(as_completed(futures),1):
            done.result()
            if i%4 == 0 or i == len(futures):
                size = sum(p.stat().st_size for p in folder.glob("read_*"))
                elapsed = time.monotonic()-start
                print(i,len(futures),size,"bytes",round(elapsed,1),"s",
                      round((size-before)/max(.01,elapsed)/1e6,3),"MB/s")


if __name__ == "__main__":
    fetch(Path(sys.argv[1]))
