"""Generate the pair screen and all C-alpha arrays from pinned experimental sources."""

import argparse
import csv
import io
import json
import subprocess
import tarfile
from pathlib import Path

import numpy as np
from select_pairs import AA, HERE, choose, records, sha, squared_errors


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
        if line.startswith((b"HEADER", b"SOURCE", b"EXPDTA", b"MODEL ", b"SEQRES"))
        or line.startswith(b"ATOM  ")
        and line[12:16] == b" CA "
        and line[16] in b" A"
    )


def archive(folder):
    raw_files = {p.stem: p.read_bytes() for p in folder.glob("*.pdb")}
    cases = choose(raw_files, True)[2]
    selected = {r[key][:4] for r in cases for key in "AB"}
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
            assert all(len(line) == 80 for line in raw.splitlines()), k
            assert raw[-81:].startswith(b"END "), k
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
                    source=" ".join(
                        line.split(":")[-1].strip()
                        for line in raw.decode("ascii").splitlines()
                        if line.startswith("SOURCE") and "ORGANISM_SCIENTIFIC" in line
                    ),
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

    old = HERE / "../../v3/experimental"
    cases = load(old / "cases.csv")
    with tarfile.open(old / "sealed/sources.tar.gz", "r:gz") as archive:
        for c in cases:
            k = c["A"][:4]
            raw = archive.extractfile(k + ".pdb").read()
            lines = raw.decode("ascii").splitlines()
            seq = "".join(
                AA[a]
                for line in lines
                if line.startswith("SEQRES") and line[11] == c["A"][4]
                for a in line[19:].split()
            )
            y = np.load(old / "public" / (c["case"] + ".npy"), allow_pickle=False)
            assert len(seq) == len(y)
            h = sha(seq.encode())
            yield c["case"], h, h, y

    old = HERE / "../../v3/domains"
    hashes = {r["chain"]: r["seq_sha256"] for r in load(old / "chains.csv")}
    for c in load(old / "cases.csv"):
        y = np.load(old / "public" / (c["case"] + ".npy"), allow_pickle=False)
        yield c["case"], hashes[c["A"]], c["seq_sha256"], y


def check_overlap(data):
    old = list(prior())
    assert len(old) == 54
    rows = []
    for case, seq, x, full in data:
        h = sha(seq.encode())
        for name, s, t, y in old:
            assert not {h, sha(full.encode())} & {s, t}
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
                    full_equal=int(s == sha(full.encode())),
                    observed_equal=int(t == h),
                    inner_rms_nm=rms,
                    inner_peak_nm=peak,
                )
            )
        old.append((case, sha(full.encode()), h, x))
    return rows


def occupancy(case, raw, xyz):
    masks = []
    row = dict(case=case["case"])
    for key in "AB":
        k, c = case[key][:4], case[key][4]
        data = raw[k]
        meta = next(r for r, d in records(k, data) if r["chain"] == k + c)
        lines = [
            line
            for line in data.decode("ascii").splitlines()
            if line.startswith("ATOM  ")
            and line[12:16] == " CA "
            and line[16] in " A"
            and line[21] == c
            and float(line[54:60]) > 0
        ]
        pos = case["left"] - meta["left"]
        lines = lines[pos : pos + case["n"]]
        atoms = {
            (r[22:27], r[12:16].strip()): [float(r[i : i + 8]) / 10 for i in (30, 38, 46)]
            for r in data.decode("ascii").splitlines()
            if r.startswith("ATOM  ") and r[21] == c and r[16] in " A" and float(r[54:60]) > 0
        }
        cn = np.array(
            [
                [atoms[l1[22:27], "C"], atoms[l2[22:27], "N"]]
                for l1, l2 in zip(lines[:-1], lines[1:], strict=True)
            ]
        )
        lengths = np.linalg.norm(cn[:, 1] - cn[:, 0], axis=1)
        row[key + "_min_cn_nm"] = f"{lengths.min():.6f}"
        row[key + "_max_cn_nm"] = f"{lengths.max():.6f}"
        mask = np.array([float(line[54:60]) > 0 for line in lines])
        assert mask.all() and len(mask) == case["n"]
        row[key + "_first"] = int(lines[0][22:26])
        row[key + "_last"] = int(lines[-1][22:26])
        row[key + "_zero_count"] = int((~mask).sum())
        row[key + "_zero_auth"] = " ".join(
            line[22:26].strip() for line, ok in zip(lines, mask, strict=True) if not ok
        )
        masks.append(mask)
    valid = masks[0] & masks[1]
    valid[:3] = valid[-3:] = False
    x, y = xyz

    # Check the exact target on the selected positive-occupancy interior.
    def padded(z):
        return np.pad(z[valid], ((3, 3), (0, 0)))

    delta = squared_errors(padded(x)[None], padded(y))[0]
    i, j = np.triu_indices(len(x), 4)
    keep = valid[i] & valid[j]
    d, e = (np.linalg.norm(z[i[keep]] - z[j[keep]], axis=1) for z in xyz)
    row.update(
        observed_interior=int(valid.sum()),
        rms_nm=f"{np.sqrt(delta.mean()):.6f}",
        moving=int((delta >= 0.15**2).sum()),
        lost=int(((d <= 0.77) & (e >= 0.83)).sum()),
        gained=int(((d >= 0.83) & (e <= 0.77)).sum()),
        retained=f"{(e[d <= 0.77] <= 0.95).mean():.6f}",
    )
    return row


def rebuild(out, fetch=False):
    raw = dict(sources(fetch))
    strict = out / "preregistered_empty"
    strict.mkdir(parents=True)
    chains, pairs, cases, chosen, comparisons = choose(raw)
    assert not cases
    write(strict / "pairs.csv", pairs)
    write(strict / "neighbors.csv", comparisons)
    write(strict / "chains.csv", chains)
    out = out / "exploratory"
    chains, pairs, cases, chosen, comparisons = choose(raw, True)
    overlap = []
    occ = []
    for case in cases:
        name = case["case"]
        seq, x, y, full = chosen[name]
        overlap.append((name, seq, x, full))
        occ.append(occupancy(case, raw, (x, y)))
        for side, xyz in (("public", x), ("sealed", y)):
            path = out / side
            path.mkdir(parents=True, exist_ok=True)
            with (path / (name + ".npy")).open("xb") as f:
                np.save(f, xyz, allow_pickle=False)
    write(out / "chains.csv", chains)
    write(out / "pairs.csv", pairs)
    write(out / "cases.csv", cases)
    write(out / "occupancy.csv", occ)
    write(out / "overlap.csv", check_overlap(overlap))
    write(out / "neighbors.csv", comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if args.archive:
        archive(args.archive)
    rebuild(args.out, args.fetch)
