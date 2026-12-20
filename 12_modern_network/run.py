"""Rebuild the score tables from prepared public inputs in a separate work area."""
import os
from pathlib import Path
import subprocess
import sys
import time

from tables import HERE, WORK, check


def run(prepared, matrix, pacific, cache):
    check(os.getpriority(os.PRIO_PROCESS, 0) >= 15, "Use nice -n 15")
    check(all(p.exists() for p in [prepared, matrix, pacific, cache, WORK/"merged.jsonl"]),
          "Run prepare.py and check the public argument paths")
    settings = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                    OMP_THREAD_LIMIT="4", OPENBLAS_NUM_THREADS="1")
    start = time.monotonic()
    for script, args in [("align", [prepared,matrix,pacific,cache]), ("score", [prepared]),
                         ("continuity", [prepared]), ("families", []), ("reach", []),
                         ("cross", [prepared]), ("compact", []), ("bridge_check", [prepared]),
                         ("sensitivity", [])]:
        print(script, round(time.monotonic()-start,1), "s", flush=True)
        subprocess.run([sys.executable,"-Bu",HERE/(script+".py"),*args],env=settings,check=True)
    print("complete",round(time.monotonic()-start,1),"s")


if __name__ == "__main__":
    run(*(Path(x).resolve() for x in sys.argv[1:]))
