"""Record only aggregate counts of concurrent project jobs, never command contents."""

import subprocess
import sys
from datetime import datetime
from time import sleep

print("local_time,b2,other_v17,other_e1", flush=True)
while True:
    rows = subprocess.check_output(["ps", "-axo", "args"], text=True).splitlines()
    python = [r for r in rows if "MacOS/Python " in r and not r.startswith("/bin/")]
    counts = [
        sum(p in r for r in python)
        for p in (f" {sys.argv[1]} ", "/v17/device17.py ", "/e1/v1/worker.py ")
    ]
    print(datetime.now().astimezone().isoformat(timespec="seconds"), *counts, sep=",", flush=True)
    if not counts[0]:
        break
    sleep(2)
