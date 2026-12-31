"""Reconcile the upstream revision graph, archived LFS object and MDRepo structures."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import h5py


def save(p, rows):
    with p.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(src, ref, dest):
    def git(*cmd):
        return subprocess.check_output(
            ["git", "--git-dir", str(src / "md.git"), *cmd], text=True
        ).strip()

    def data(key):
        return json.loads((src / (str(key) + ".response")).read_bytes())

    target = "data/mdcath_dataset_1kwgA03.h5"
    head = git("rev-parse", "HEAD")
    assert head == data("hftree")["branches"][0]["targetCommit"]
    objects = git("rev-list", "--objects", head).splitlines()
    hits = [r for r in objects if "1kwga03" in r.lower()]
    change = git("log", head, "--format=%H", "--", target).splitlines()
    blob = git("rev-parse", head + ":" + target)
    assert hits == [blob + " " + target] and len(change) == 1
    pointer = git("cat-file", "blob", blob).splitlines()
    sha = hashlib.sha256(ref.read_bytes()).hexdigest()
    assert pointer[1] == "oid sha256:" + sha and pointer[2] == "size " + str(ref.stat().st_size)
    save(
        dest / "history.csv",
        [
            dict(
                head=head,
                commits=git("rev-list", "--count", head),
                domain_objects=len(hits),
                path=target,
                upload=change[0],
                blob=blob,
                size=ref.stat().st_size,
                sha256=sha,
            )
        ],
    )
    with h5py.File(ref) as h:
        d = h["1kwgA03"]
        protein = d["pdbProteinAtoms"][()]
        full = d["pdb"][()]
    rows = []
    for r in data("mdrepo")["results"]:
        if "1kwgA03" not in r["description"]:
            continue
        rec = data(r["id"])
        (pdb,) = [f for f in rec["uploaded_files"] if f["filename"] == "1kwgA03.pdb"]
        assert any(target in link["url"] for link in rec["external_links"])
        assert (
            pdb["file_size_bytes"] == len(protein)
            and pdb["md5_hash"] == hashlib.md5(protein).hexdigest()
        )
        assert len(full) > len(protein)
        rows.append(
            dict(
                record=rec["slug"],
                K=rec["temperature"],
                replicas=rec["num_replicates"],
                file_id=pdb["id"],
                bytes=len(protein),
                full_bytes=len(full),
                protein_md5=pdb["md5_hash"],
                url="https://mdrepo.org/api/v1/simulation_view/" + str(r["id"]),
            )
        )
    assert len(rows) == 5
    save(dest / "mdrepo.csv", sorted(rows, key=lambda x: x["K"]))
    records = data("zenmd3")["hits"]
    assert records["total"] == len(records["hits"])
    save(
        dest / "zenodo.csv",
        [
            dict(
                id=r["id"],
                title=r["metadata"]["title"],
                files=len(r.get("files", [])),
                url="https://zenodo.org/records/" + str(r["id"]),
            )
            for r in records["hits"]
        ],
    )
    release = next(r for r in records["hits"] if r["id"] == 23858418)
    matches = []
    for entry in release["files"]:
        if not entry["key"].endswith(".tsv"):
            continue
        raw = (src / entry["key"]).read_bytes()
        assert "md5:" + hashlib.md5(raw).hexdigest() == entry["checksum"]
        for line in raw.decode().splitlines():
            if "1kwga03" not in line.lower():
                continue
            fields = line.split("\t")
            matches.append(
                dict(
                    manifest=entry["key"],
                    checksum=entry["checksum"],
                    file=fields[-1],
                    bytes=fields[1],
                    url=entry["links"]["self"],
                )
            )
    assert len(matches) == 4
    save(dest / "manifest.csv", matches)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
