"""Measure one fresh calibration stage in its own Linux cgroup."""
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


def main():
    stage, *cmd = sys.argv[1:]
    group = Path("/sys/fs/cgroup" + Path("/proc/self/cgroup").read_text().strip().split("::")[1])
    if int((group / "memory.max").read_text()) != 32 * 1024**3 or os.getpriority(os.PRIO_PROCESS, 0) != 15:
        raise RuntimeError("Wrong resource limits")
    with open(stage + ".time.tsv", "x") as out:
        started = datetime.now(timezone.utc).isoformat(timespec="seconds")
        start = time.monotonic()
        code = subprocess.run(cmd).returncode
        elapsed = time.monotonic() - start
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        row = dict(stage=stage, utc=started, exit_code=code, wall_s=f"{elapsed:.3f}",
                   cpu_s=f"{usage.ru_utime + usage.ru_stime:.3f}",
                   peak_group_bytes=int((group / "memory.peak").read_text()),
                   largest_process_kib=usage.ru_maxrss)
        writer = csv.DictWriter(out, fieldnames=row.keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
        print(row, flush=True)
    raise SystemExit(code)


if __name__ == "__main__":
    main()
