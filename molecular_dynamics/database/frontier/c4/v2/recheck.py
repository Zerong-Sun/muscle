"""Independent reference at higher precision, reusing the C4-003 scorer and predictions."""

import argparse
import json
import shutil
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from ..v1.evaluate import reference
from ..v1.model import CFG, fragments, moments, process, stream
from ..v1.predict import cost, digest, write_json, write_table
from ..v1.run import checksums, compare_tables, rows
from ..v1.shoots import launch
from .supplement import HERE, NAME, RESULT, check_predictions, score

OUTPUT = HERE / "results" / "2026-12-29" / "C4-004"
BATCHES = 8


def provenance():
    check_predictions(RESULT)
    if checksums(RESULT) != json.loads((RESULT / "manifest.json").read_text())["sha256"]:
        raise ValueError("C4-003 archive changed")
    return dict(
        parent_manifest=digest(RESULT / "manifest.json"),
        script=digest(Path(__file__)),
        protocol=digest(HERE / "RECHECK.md"),
        batches=BATCHES,
        per_batch=CFG["test_per_origin"],
    )


def draw(out):
    labels, p, mu = process(NAME)
    q, m = reference(labels, p)
    records = []
    for repeat in range(BATCHES):
        with cost(out, "reference", NAME, repeat) as used:
            hit, steps = launch(
                p,
                labels.a,
                labels.b,
                labels.starts,
                CFG["test_per_origin"],
                stream(NAME, 30, repeat),
            )
            used.update(launches=steps.size, steps=int(steps.sum()))
            records.append((hit, steps))
    hits, steps = (np.column_stack(a) for a in zip(*records, strict=True))
    with cost(out, "residuals", NAME) as used:
        lag = max(CFG["check_lags"])
        paths = fragments(p, labels.starts, CFG["short_per_origin"], lag, stream(NAME, 31))
        used.update(launches=len(paths), steps=lag * len(paths))
        data = dict(hits=hits, steps=steps, q=q, m=m, mu=mu)
        for h in CFG["check_lags"]:
            for k, value in enumerate(moments(labels, paths[:, : h + 1])):
                data[f"h{h}_{k}"] = value
        np.savez_compressed(out / "validation.npz", **data)


def rescore(out, dest):
    expected = json.loads((out / "inputs.json").read_text())
    current = provenance()
    if current["script"] != expected["script"]:
        # C4-004 predates the replay directory fix. Authenticate its archived
        # script and ensure the independent draw routine is still identical.
        old = HERE / "history/recheck_C4-004.py.txt"
        if old.read_bytes().split(b"def rescore(")[0] != Path(__file__).read_bytes().split(
            b"def rescore("
        )[0]:
            raise ValueError("recheck sampling changed")
        current["script"] = digest(old)
    if current != expected:
        raise ValueError("recheck inputs changed")
    with tempfile.TemporaryDirectory() as tmp:
        packet = Path(tmp)
        for key in ("inputs.json", "operator.npz", "frozen.json"):
            shutil.copyfile(RESULT / key, packet / key)
        shutil.copyfile(out / "validation.npz", packet / "validation.npz")
        score(packet, dest)
    labels, _, _ = process(NAME)
    starts = []
    for original in (RESULT, out):
        with np.load(original / "validation.npz") as ref:
            qs = ref["hits"].mean(axis=1)
            t = ref["steps"] * labels.dt
            for j, i in enumerate(labels.starts):
                starts.append(
                    dict(
                        run=original.name,
                        index=i,
                        n=t.shape[1],
                        q_exact=ref["q"][i],
                        q=qs[j],
                        m_exact=ref["m"][i],
                        m=t[j].mean(),
                        m_se=t[j].std(ddof=1) / np.sqrt(t.shape[1]),
                        m_log=abs(np.log(t[j].mean() / ref["m"][i])),
                    )
                )
    write_table(dest / "references.csv", starts)


def run(out):
    t, c = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "inputs.json", provenance())
    draw(out)
    with cost(out, "score"):
        rescore(out, out)
    files = checksums(out)
    write_json(
        out / "manifest.json",
        dict(
            finished=datetime.now().astimezone().isoformat(),
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - c,
            gpu_s=0,
            fee="unknown",
            bytes_before_manifest=sum((out / k).stat().st_size for k in files),
            sha256=files,
        ),
    )


def verify(out, replay):
    if checksums(out) != json.loads((out / "manifest.json").read_text())["sha256"]:
        raise ValueError("modified recheck archive")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        rescore(out, dest)
        compare_tables(out, dest)
        if replay:
            # The directory name is a recorded field in references.csv.
            replay_dir = dest / "replay" / out.name
            run(replay_dir)
            compare_tables(out, replay_dir)
            with (
                np.load(out / "validation.npz") as a,
                np.load(replay_dir / "validation.npz") as b,
            ):
                for k in a:
                    np.testing.assert_allclose(a[k], b[k], atol=1e-9, rtol=1e-9)
    print("C4-004 verified", rows(out / "validation.csv")[-1])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--replay", action="store_true")
    args = cli.parse_args()
    if args.out:
        run(args.out)
    verify(args.out or OUTPUT, args.replay)
