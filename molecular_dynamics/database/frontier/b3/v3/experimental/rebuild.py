"""Generate the pair screen and all C-alpha arrays from pinned experimental sources."""

import argparse
import csv
import io
import json
import subprocess
import tarfile
from pathlib import Path

import numpy as np
from select_pairs import AA, HERE, collect, compare, sha, squared_errors


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compact(raw):
    lines = raw.splitlines(keepends=True)
    return b"".join(
        line
        for line in lines
        if line.startswith((b"MODEL ", b"SEQRES"))
        or line.startswith(b"ATOM  ")
        and line[12:16] == b" CA "
        and line[16] in b" A"
    )


def archive(folder):
    selected = {r[key][:4] for r in load(HERE / "cases.csv") for key in "AB"}
    records = []
    (HERE / "sealed").mkdir(exist_ok=True)
    with (
        tarfile.open(HERE / "sealed/sources.tar.gz", "x:gz") as full,
        tarfile.open(HERE / "sealed/screen.tar.gz", "x:gz") as small,
    ):
        for p in sorted(folder.glob("*.pdb")):
            k = p.stem
            raw = p.read_bytes()
            assert raw[:6] == b"HEADER" and raw[62:66].decode() == k
            mini = compact(raw)
            title = " ".join(
                line[10:].strip()
                for line in raw.decode("ascii").splitlines()
                if line.startswith("TITLE ")
            )
            records.append(
                dict(
                    pdb=k,
                    record="https://www.rcsb.org/structure/" + k,
                    download=f"https://files.rcsb.org/download/{k}.pdb",
                    sha256=sha(raw),
                    compact=sha(mini),
                    chosen=int(k in selected),
                    title=title,
                )
            )
            for target, data in ((small, mini), (full, raw)):
                if target == full and k not in selected:
                    continue
                item = tarfile.TarInfo(p.name)
                item.size = len(data)
                target.addfile(item, io.BytesIO(data))
    write(HERE / "sources.csv", records)


def sources(fetch=False):
    with (
        tarfile.open(HERE / "sealed/sources.tar.gz", "r:gz") as full,
        tarfile.open(HERE / "sealed/screen.tar.gz", "r:gz") as small,
    ):
        for r in load(HERE / "sources.csv"):
            name = r["pdb"] + ".pdb"
            part = small.extractfile(name).read()
            assert sha(part) == r["compact"]
            if fetch:
                raw = subprocess.check_output(
                    ["curl", "-fsSL", "--retry", "3", "--max-time", "120", r["download"]]
                )
                assert sha(raw) == r["sha256"] and compact(raw) == part, name
            if r["chosen"] == "1":
                raw = full.extractfile(name).read()
                assert sha(raw) == r["sha256"] and compact(raw) == part, name
                yield r["pdb"], raw
            else:
                yield r["pdb"], part


def prior():
    public = HERE / "../../../a1/v1/results/2026-12-29/run-01/public/split.json"
    for d in json.loads(public.read_text())["cases"]:
        seq = d["sequence"]
        observed = "".join(seq[i - 1] for i in d.get("residue_ids", range(1, len(seq) + 1)))
        assert len(observed) == len(d["a_nm"])
        yield d["id"], sha(seq.encode()), sha(observed.encode()), np.array(d["a_nm"])
    paths = {}
    for stem in ("v1/panel", "v1/replication", "v1/midrange", "v2/heldout"):
        for p in (HERE / "../.." / stem / "public").glob("*.npy"):
            paths[p.stem] = p
    for row in load(HERE / "../../v2/overlap/chain_hashes.csv"):
        p = paths.pop(row["id"])
        assert sha(p.read_bytes()) == row["a_sha256"]
        yield row["id"], row["seq_sha256"], row["observed_sha256"], np.load(p, allow_pickle=False)
    assert not paths
    raw = (HERE / "../../v2/atomic/reference/public/start.pdb").read_text()
    lines = [
        line for line in raw.splitlines() if line.startswith("ATOM  ") and line[12:16] == " CA "
    ]
    h = sha("".join(AA[line[17:20]] for line in lines).encode())
    yield (
        "v2-atomic",
        h,
        h,
        np.array([[float(line[i : i + 8]) / 10 for i in (30, 38, 46)] for line in lines]),
    )


def check_overlap(data):
    old = list(prior())
    assert len(old) == 41
    rows = []
    for case, seq, x in data:
        h = sha(seq.encode())
        for name, s, t, y in old:
            assert h != s and h != t
            rms = peak = ""
            if x.shape == y.shape:
                err = np.sqrt(squared_errors(x[None], y)[0])
                rms = f"{np.sqrt(np.mean(err**2)):.8f}"
                peak = f"{err.max():.8f}"
                assert float(rms) > 0.03 or float(peak) >= 0.10
            rows.append(
                dict(
                    case=case,
                    prior=name,
                    n=len(x),
                    old_n=len(y),
                    full_equal=int(s == h),
                    observed_equal=int(t == h),
                    inner_rms_nm=rms,
                    inner_peak_nm=peak,
                )
            )
        old.append((case, h, h, x))
    return rows


def rebuild(out, fetch=False):
    valid, status = collect(sources(fetch))
    index = {k + c + str(m): (seq, x) for seq, data in valid.items() for k, c, m, x in data}
    cases = load(HERE / "cases.csv")
    chosen = {(r["A"][:4], r["B"][:4]): r for r in cases}
    screen = []
    selected = set()
    for pair in compare(valid):
        a, b = pair["A"], pair["B"]
        rule = chosen.get((a[:4], b[:4]))
        if pair["label"] == "other":
            reason = "geometry"
        elif pair["n"] > 220:
            reason = "length"
        elif pair["label"] == "positive" and float(pair["middle"]) < 0.70:
            reason = "peripheral"
        elif pair["label"] == "control" and float(pair["rms_nm"]) < 0.001:
            reason = "copy"
        elif rule is None or pair["label"] != rule["label"]:
            reason = "other_source"
        elif rule["case"] in selected:
            reason = "same_source"
        else:
            assert (a, b) == (rule["A"], rule["B"]), (pair, rule)
            reason = rule["case"]
            selected.add(reason)
        screen.append(dict(**pair, reason=reason))
    assert len(selected) == len(cases)
    overlap = []
    for row in cases:
        for side, key in (("public", "A"), ("sealed", "B")):
            seq, xyz = index[row[key]]
            if key == "A":
                overlap.append((row["case"], seq, xyz))
            path = out / side
            path.mkdir(parents=True, exist_ok=True)
            with (path / (row["case"] + ".npy")).open("xb") as f:
                np.save(f, xyz, allow_pickle=False)
    write(out / "chains.csv", status)
    write(out / "pairs.csv", screen)
    write(out / "overlap.csv", check_overlap(overlap))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if args.archive:
        archive(args.archive)
    rebuild(args.out, args.fetch)
