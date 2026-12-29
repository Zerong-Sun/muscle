"""Two fresh launches for each preselected local center. Does not access hidden states."""

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from evidence import START, guard, read
from search_atomic import Model, delta, save_csv, sha, wells


def launch(args):
    src, out, rank, index, q = args
    t, c = time.monotonic(), time.process_time()
    tag = 970000 + rank * 10 + index
    key = int(q["site"]), int(q["state"])
    m = Model(START, tag)
    with np.load(src / q["trial"] / "trace.npz") as z:
        x = z["frames"][int(q["center"]), -1].astype(float)
    frames, v, energy = m.run(x, None, tag + 2000, n=50)
    valid, labels, _, ang = m.describe(frames)
    k = int(np.flatnonzero(m.sites == key[0])[0])
    track = ang[:, k]
    hard = np.abs(delta(track, key[1])) <= 40
    stay = wells(track) == key[1]
    path = out / f"{tag}.npz"
    np.savez_compressed(path, frames=frames.astype("f4"), initial=x, energy=energy, chi1=track)
    return dict(
        **q,
        stream=tag,
        velocity=tag + 2000,
        valid=int(valid),
        tail4=int(key in labels),
        all_core=int(hard.all()),
        all_well=int(stay.all()),
        well_frames=int(stay.sum()),
        first_exit_ps=(int(np.argmax(~stay)) + 1) / 10 if not stay.all() else "",
        steps=2500,
        cpu_s=time.process_time() - c,
        wall_s=time.monotonic() - t,
        filename=path.name,
        sha256=sha(path),
    )


def main(src, pred, out, receipt):
    guard(src, pred, receipt)
    t = time.monotonic()
    out.mkdir()
    q = read(pred / "extension.csv")
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(launch, [(src, out, i, j, r) for i, r in enumerate(q) for j in (1, 2)]))
    if rows:
        save_csv(out / "costs.csv", rows)
    else:
        (out / "costs.csv").write_text("site,state,tail4\n")
    header = dict(
        receipt=receipt,
        workers=4,
        code=sha(__file__),
        wall_s=time.monotonic() - t,
        costs=sha(out / "costs.csv"),
    )
    (out / "freeze.json").write_text(json.dumps(header, indent=2) + "\n")
    print("extra", len(rows), sha(out / "freeze.json"))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:4]), sys.argv[4])
