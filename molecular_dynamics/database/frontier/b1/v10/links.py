"""Reconcile public 450 K index with MDRepo and the original production inventory."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v9"))
from archive import write


def compare(cache):
    def response(i):
        record = json.loads((cache / f"mdr{i}").read_text())
        return json.loads(record["content"][0]["text"])

    snapshot = subprocess.check_output(
        ["git", "-C", str(cache / "MannnBeo.git"), "show", "HEAD:mdcath450/index.json"]
    )
    systems = json.loads(snapshot)["systems"]
    direct = json.loads((cache / "mdrepo-1kwgA03").read_text())["results"]
    ids = {x["id"] for x in direct}
    assert ids == {x["id"] for x in response(3)["results"]}
    details = [response(i) for i in range(8, 13)]
    assert ids == {r["id"] for r in details} and len(ids) == 5
    with h5py.File(cache / "compsciencelab/data/mdcath_dataset_1kwgA03.h5") as data:
        for d in details:
            temp = int(d["temperature"])
            source = d["external_links"][0]["url"]
            assert source.endswith("/mdcath_dataset_1kwgA03.h5")
            runs = data[f"1kwgA03/{temp}"]
            counts = [runs[f"{i}/coords"].shape[0] for i in range(len(runs))]
            assert len(counts) == d["num_replicates"] == 5
            hits = [v for v in systems if v["system_id"] == f"mdrepo_{d['id']}"]
            index = []
            if hits:
                (x,) = hits
                meta = x["meta"]
                assert meta["mdrepo"]["id"] == d["id"] and meta["temperature_K"] == temp
                assert x["seq"] == "".join(d["fasta_sequence"].splitlines()[1:])
                index = [n for k, n in sorted(meta["xtc_frames"].items())]
                assert counts == index and sum(index) == x["T"]
            yield dict(
                slug=d["slug"],
                temperature=temp,
                original=source,
                replicas=len(counts),
                frames=" ".join(map(str, counts)),
                total=sum(counts),
                uploaded=len(d["uploaded_files"]),
                processed=len(d["processed_files"]),
                systems=len(systems),
                index_sha=hashlib.sha256(snapshot).hexdigest(),
                index_matches=len(hits),
                index_counts=" ".join(map(str, index)),
                identical_sequence="yes" if hits else "",
                reason="same_source_no_new_run_ids" if temp in (320, 348) else "wrong_temperature",
            )


if __name__ == "__main__":
    cache, out = map(Path, sys.argv[1:])
    write(out / "links.csv", list(compare(cache)))
