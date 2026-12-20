"""Resume the two Epi alignments at byte boundaries. Keep part files for recovery."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
from pathlib import Path
import shutil
import time
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
CACHE = ROOT/"work/epi_reads"
FILES = (
    ("ERR2307912", "I4096_all.1240k.bam", 1754000881, "07dc5559b39b03961c85e995a4c3e87d"),
    ("ERR2307912", "I4096_all.1240k.bam.bai", 6442880, "96dacda429bd95bdda5cabdd98ceee2e"),
    ("ERR2307917", "I4106_all.1240k.bam", 1958818752, "722af15612defce72e8d9db0e133c7d9"),
    ("ERR2307917", "I4106_all.1240k.bam.bai", 6542744, "849a18cb4219fa0a427133619a062ad6"),
)
CHUNK = 32 << 20


def url(run, filename):
    return f"https://ftp.sra.ebi.ac.uk/vol1/run/{run[:6]}/{run}/{filename}"


def length(path):
    return path.stat().st_size if path.exists() else 0


def resume(job):
    path, source, start, stop, size = job
    failures = 0
    while start + length(path) < stop:
        position = start + length(path)
        end = min(stop, position + CHUNK)-1
        request = Request(source, headers={"Accept-Encoding": "identity", "Range": f"bytes={position}-{end}"})
        try:
            with urlopen(request, timeout=45) as response:
                expected = f"bytes {position}-{end}/{size}"
                if response.status != 206 or response.headers.get("Content-Range") != expected:
                    raise ValueError(f"Unexpected range for {path.name}, expected {expected}")
                with path.open("ab") as out:
                    left = end+1-position
                    while left:
                        data = response.read(min(1 << 20, left))
                        if not data:
                            raise OSError("Premature end of response")
                        out.write(data)
                        left -= len(data)
            failures = 0
        except OSError as exc:
            failures += 1
            print(path.name, position, exc, flush=True)
            if failures >= 8:
                raise
            time.sleep(min(15, 2*failures))
    if length(path) != stop-start:
        raise ValueError(f"Unexpected length of {path.name}")
    return path


def check(path, size, md5):
    if length(path) != size:
        raise ValueError(f"Incomplete {path.name}")
    with path.open("rb") as f:
        if file_digest(f, "md5").hexdigest() != md5:
            raise ValueError(f"Checksum mismatch for {path.name}")


def download(cache=CACHE, files=FILES):
    cache.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    jobs, ranges = [], {}
    for run, filename, size, md5 in files:
        target = cache/filename
        offset = length(target)
        print("Continuing", filename, "from", offset, "of", size, flush=True)
        ranges[target] = []
        # Fixed chunk boundaries let a restart reuse parts after any partial append.
        for boundary in range((offset//CHUNK)*CHUNK, size, CHUNK):
            stop = min(boundary+CHUNK, size)
            if stop <= offset:
                continue
            if boundary < offset or stop == size and boundary == 0:
                path, start = target, 0
            else:
                path, start = cache/f"{filename}.{boundary}.part", boundary
                ranges[target].append((path, start))
            jobs.append((path, url(run, filename), start, stop, size))
    jobs.sort(key=lambda item: (item[2], item[0].name))
    with ThreadPoolExecutor(4) as pool:
        for index, path in enumerate(pool.map(resume, jobs), 1):
            if index <= 4 or index % 8 == 0 or index == len(jobs):
                print(index, "/", len(jobs), path.name, round(time.monotonic()-started), "seconds", flush=True)
    for _, filename, size, md5 in files:
        target = cache/filename
        for part, start in ranges[target]:
            if length(target) != start:
                raise ValueError("Concurrent or out of order append")
            with part.open("rb") as f, target.open("ab") as out:
                shutil.copyfileobj(f, out, 1 << 20)
        check(target, size, md5)
        print("Verified", filename, round(time.monotonic()-started), "seconds", flush=True)


if __name__ == "__main__":
    download()
