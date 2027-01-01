"""Resolve the original domain against public MDposit project and chain references."""

import json, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from directories import look, write

cache, out = map(Path, sys.argv[1:])
seqs = set()
inventory = []
for i in range(8, 13):
    d = json.loads(json.loads((cache / f"mdr{i}").read_text())["content"][0]["text"])
    seqs.add("".join(d["fasta_sequence"].splitlines()[1:]))
    inventory.append(
        dict(
            id=d["slug"],
            temperature=d["temperature"],
            replicas=d["num_replicates"],
            source=d["external_links"][0]["url"],
            solute_only="799 solute" in d["description"],
            files=len(d["uploaded_files"]),
            superseded=d["superseding_simulation_id"],
            promoted=d["promoted_to_production_id"],
        )
    )
write(out / "mdrepo.csv", inventory)
(seq,) = seqs
assert len(seq) == 50


def check(target):
    category, key = target
    u = "https://mdposit.mddbr.eu/api/rest/v2/" + category + "/"
    for kind, needle in [
        ("pdbs", "1kwg"),
        ("pdbs", "1KWG"),
        ("proteins", "O69315"),
        ("chains", seq),
    ]:
        tag = category + "-" + kind + ("-lower" if needle == "1kwg" else "")
        row = look(cache, tag, u + kind + "/" + needle)
        yield row


with ThreadPoolExecutor(2) as t:
    data = list(t.map(lambda c: list(check(c)), [("pointers", 1), ("references", 1)]))
write(out / "mdposit.csv", sum(data, []))
