"""Read-only verification. No call to propagation, search or scoring drivers."""

import csv
import hashlib
import importlib.util
import json
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HOME = HERE.parent
OLD = HOME.parent / "v1"
RUNS = HOME / "results/2026-12-29"
sys.path[:0] = [str(HOME), str(OLD)]
import stage  # noqa: E402
from model import Geometry, rms  # noqa: E402
from readback import decode, read  # noqa: E402


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_text())


def verify():
    receipt = load(RUNS / "blind/receipts.json")
    assert receipt["protocol"] == sha(HOME / "protocol.json")
    protocol = load(HOME / "protocol.json")
    assert (
        protocol["methods"] == ["base", "selective", "adaptive"]
        and protocol["primary"] == "selective"
    )
    assert receipt["panels"] == protocol["panels"]
    assert set(receipt["search"]) == {
        p + "-" + m for p in ("experimental", "trajectory") for m in protocol["methods"]
    }
    for key, digest in receipt["search"].items():
        assert sha(RUNS / "blind" / key / "freeze.json") == digest
    for p, d in receipt["panels"].items():
        assert sha(stage.PANELS[p] / "seal.sha256") == d
    for name, d in protocol["files"].items():
        if name.startswith("../v1/") or name == "stage.py" or name.endswith("generator.py"):
            assert sha(HOME / name) == d
    return [RUNS / "development" / ("last-" + m) for m in protocol["methods"][1:]] + [
        RUNS / "blind" / k for k in receipt["search"]
    ]


def selected(pool, features):
    ok, ret, _, rad = features.T
    valid = np.flatnonzero((ok > 0) & (ret >= 0.7) & (rad <= 0.6))
    if not len(valid):
        return [-1] * 8
    x = pool[valid, 3:-3].astype(float).reshape(len(valid), -1)
    gram = x @ x.T
    d = gram.diagonal()[:, None] + gram.diagonal() - 2 * gram
    best = np.full(len(valid), np.inf)
    indices = []
    for t in range(min(8, len(valid))):
        objective = np.minimum(best, d).sum(axis=1) if t < 6 else -best
        objective[indices] = np.inf
        i = int(objective.argmin())
        best = np.minimum(best, d[i])
        indices.append(i)
    return valid[indices].tolist() + [-1] * (8 - len(indices))


def witness(origin, other, nodes, xyz):
    return (
        other % 8 < 4
        and nodes[other]["gate"] == "pass"
        and nodes[origin]["root"] != nodes[other]["root"]
        and np.max(rms(xyz[other, -3:], xyz[origin, -1])) <= 0.10
    )


def inspect(batch, controls, pairs):
    panel, method = batch.name.split("-")
    path = stage.PANELS[panel]
    lock = load(batch / "freeze.json")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        stage.make(Path(tmp), method)
        assert lock["code"] == {name: sha(Path(tmp) / name) for name in stage.FILES}
        old = (OLD / "policy.py").read_text()
        new = (Path(tmp) / "policy.py").read_text()
        assert new.startswith(old[: old.index("def proposals(")]) and new.endswith(
            old[old.index("def select(") :]
        )
        for name in set(stage.FILES) - {"policy.py"}:
            assert lock["code"][name] == sha(OLD / name)
    assert lock["inputs"] == {p.name: sha(p) for p in (path / "public").glob("*.npy")}
    for name in ["costs.csv", "rounds.csv", "segments.csv"]:
        assert sha(batch / name) == lock["tables"][name]
    spec = importlib.util.spec_from_file_location("judge_" + panel, path / "judge.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    groups = defaultdict(list)
    for r in read(batch / "rounds.csv"):
        assert r["path"] == r["run"] + "_" + r["round"] + ".npz"
        assert sha(batch / "predictions" / r["path"]) == r["sha256"]
        groups[r["run"]].append(r)
    expected = {
        f"{Path(k).stem}_{s}_{arm}"
        for k in lock["inputs"]
        for s in range(31901, 31907)
        for arm in ("restart", "frontier", "reap_like", "direct", "hybrid")
    }
    assert set(groups) == expected
    costs = read(batch / "costs.csv")
    assert (
        len(costs) == len(expected)
        and {c["run"] for c in costs if int(c["steps"]) == 5120} == expected
    )
    scores = {s["run"]: s for s in read(batch / "scores/discoveries.csv")}
    assert set(scores) == expected
    tally = Counter()
    pools = {}
    for run, rows in groups.items():
        assert [int(r["steps"]) for r in rows] == [1280, 2560, 3840, 5120]
        assert [int(r["round"]) for r in rows] == [1, 2, 3, 4]
        a, x, n, pool, chosen, features = decode(batch, path / "public", rows)
        assert x.shape == (32, 5, *a.shape) and len(n) == 32
        task = rows[0]["case"]
        arm = rows[0]["arm"]
        if arm in ("direct", "hybrid"):
            assert pool.shape == (64, *a.shape) and len(chosen) == 8
            assert selected(pool, features) == chosen.tolist(), (
                run,
                chosen,
                selected(pool, features),
            )
            key = (task, rows[0]["seed"])
            sig = hashlib.sha256(pool.tobytes() + chosen.tobytes() + features.tobytes()).digest()
            assert pools.setdefault(key, sig) == sig
            assert [
                i["proposal"] for i in n if i["source"] in ("proposal", "fallback_A")
            ] == chosen.tolist()
            tally["pools"] += 1
            tally["fallback"] += int((chosen < 0).sum())
        else:
            assert not len(pool) and not len(chosen)
            sig = [r["sha256"] for r in rows]
            assert controls.setdefault((panel, run), sig) == sig
        kind, mask, err = module.judge(task, x.reshape(-1, *a.shape))
        hits = mask.reshape(32, 5)[:, -3:].all(axis=1)
        first = []
        alerts = 0
        nominated = both = repeated = 0
        for i, node in enumerate(n):
            parent = node["parent"]
            assert node["id"] == i and (parent < 0 or parent < i and parent % 8 < 4)
            assert node["root"] == (i if parent < 0 else n[parent]["root"])
        for t in range(0, 32, 8):
            cand = sorted(
                [i for i in range(t, t + 4) if n[i]["gate"] == "pass"],
                key=lambda i: (-n[i]["contacts"], -n[i]["pose"]),
            )[:2]
            for j in range(2):
                tests = [t + 4 + j * 2, t + 5 + j * 2]
                if j >= len(cand):
                    assert all(n[i]["source"] == "calibration_A" for i in tests)
                    continue
                k = cand[j]
                assert all(n[i]["parent"] == k and n[i]["source"] == "challenge" for i in tests)
                nominated += 1
                if any(n[i]["gate"] != "pass" for i in tests):
                    continue
                both += 1
                others = [i for i in range(32) if witness(k, i, n, x)]
                if not others:
                    continue
                repeated += 1
                alerts += kind == "control"
                g = Geometry(a)
                for i in [k] + tests + others:
                    assert g.gate(x[i, -3:], x[k if i in tests else i, -1]) == "pass"
                assert not witness(k, k, n, x)
                assert not witness(k, tests[0], n, x)
                for i in others:
                    if kind != "positive" or not hits[[k, *tests, i]].all():
                        continue
                    first.append(max(i, k) // 8 + 1)
                    roots = [n[b]["root"] for b in (k, i)]
                    idx = [n[b]["proposal"] for b in roots]
                    u, v = [pool[b].astype(float) if b >= 0 else a for b in idx]
                    center = x[k, -1]
                    pairs.append(
                        dict(
                            batch=batch.name,
                            run=run,
                            node=k,
                            launch1=tests[0],
                            launch2=tests[1],
                            other=i,
                            root1=roots[0],
                            root2=roots[1],
                            index1=idx[0],
                            index2=idx[1],
                            start_rms_nm=rms(u, v),
                            start1_center_nm=rms(u, center),
                            start2_center_nm=rms(v, center),
                            other_tail_max_nm=rms(x[i, -3:], center).max(),
                            max_judge_nm=err.reshape(32, 5)[[k, *tests, i], -3:].max(),
                            round=first[-1],
                        )
                    )
        s = scores[run]
        assert kind == s["kind"]
        assert (nominated, both, repeated) == tuple(
            int(s[k]) for k in ["nominated", "both_pass", "independent_repeat"]
        )
        assert int(s["confirmed"] or 0) == bool(first) and int(s["alert"] or 0) == bool(alerts)
        assert int(s["first_round"] or 0) == min(first, default=0)
        tally.update(
            {
                kind: 1,
                "nominated": nominated,
                "both": both,
                "repeated": repeated,
                "confirmed": int(bool(first)),
                "alert": int(bool(alerts)),
            }
        )
    out = dict(
        batch=batch.name,
        freeze=sha(batch / "freeze.json"),
        runs=len(groups),
        **{
            k: tally[k]
            for k in [
                "positive",
                "control",
                "pools",
                "fallback",
                "nominated",
                "both",
                "repeated",
                "confirmed",
                "alert",
            ]
        },
    )
    print(out, flush=True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    controls, pairs = {}, []
    reports = [inspect(p, controls, pairs) for p in verify()]
    dest = HERE / "results/2026-12-29" / sys.argv[1]
    dest.mkdir(parents=True, exist_ok=False)
    for name, rows in [("summary", reports), ("pairs", pairs)]:
        with (dest / (name + ".csv")).open("x") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
