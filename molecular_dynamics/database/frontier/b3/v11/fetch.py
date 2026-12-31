"""Retrieve only public deposited experimental structures, retaining hashes."""

from catalog import HERE, table, write
from pathlib import Path
import gzip, hashlib, sys, subprocess, time
from concurrent.futures import ThreadPoolExecutor

root = Path(sys.argv[1])
root.mkdir(exist_ok=True)


def fetch(r):
    k = r["pdb"]
    dest = root / (k + ".pdb")
    start = time.perf_counter()
    for suffix in (".pdb.gz", ".pdb"):
        url = "https://files.rcsb.org/download/" + k + suffix
        if not dest.exists():
            q = subprocess.run(
                ["curl", "-fsSL", "--max-time", "20", "--retry", "1", url], capture_output=True
            )
            if q.returncode:
                continue
            try:
                raw = gzip.decompress(q.stdout) if suffix.endswith(".gz") else q.stdout
            except OSError:
                continue
            if not raw.startswith(b"HEADER") or raw[62:66].decode().upper() != k:
                continue
            dest.write_bytes(raw)
        return dict(
            pdb=k,
            url=url,
            sha=hashlib.sha256(dest.read_bytes()).hexdigest(),
            wall_s=round(time.perf_counter() - start, 3),
        )
    return dict(pdb=k, url=url, sha="", wall_s=round(time.perf_counter() - start, 3))


lo, hi = map(int, sys.argv[2:4])
extra = sys.argv[4:]==["extra"]
allrows = table(HERE / ("supplement.csv" if extra else "catalog.csv"))
items = [r for t in ("nmr", "crystal") for r in [p for p in allrows if p["kind"] == t][lo:hi]]
with ThreadPoolExecutor(5) as ex:
    rows = list(ex.map(fetch, items))
write(root / ("fetch-extra.csv" if extra else f"fetch{lo:03d}.csv"), rows)
print("downloaded", sum(bool(r["sha"]) for r in rows), "of", len(items))
