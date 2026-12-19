"""Prepare partial skeletons of the disclosed synthetic Fab-capture TPR reference."""

import json
from hashlib import sha256
from pathlib import Path

from Bio import Align
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1, seq3

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "outputs/alkali-db-v0.1/curated/repligen_ch1_us20250059258a1.json"
WORK = ROOT / "outputs/alkaliprotein/ch1-stage2-2026-12-14"
TEMPLATES = ("2FO7", "2HYZ")
SOURCE_SHA = "fc926a8aaf4da42dc3b0cb89e6be29410ba85d8cb36e806d25cf8a09f25cb536"


def read_panel():
    data = SOURCES.read_bytes()
    if sha256(data).hexdigest() != SOURCE_SHA:
        raise ValueError("Patented synthetic TPR archive changed")
    rows = json.loads(data)["records"]
    if len(rows) != 20 or any(r["scaffold_family"] != "synthetic_tpr" for r in rows):
        raise ValueError("Unexpected scaffold")
    parent = [r["sequence"] for r in rows if r["construct_id"] == "US20250059258A1:SEQID181"]
    if len(parent) != 1 or len(parent[0]) != 240:
        raise ValueError("Unexpected parent")
    return parent[0], rows


def prepare():
    parent, _ = read_panel()
    aligner = Align.PairwiseAligner(scoring="blastp")
    aligner.mode = "local"
    atom_names = ("N", "CA", "C", "O")
    audit = {}
    for template in TEMPLATES:
        pdb = WORK / f"{template}.pdb"
        if pdb.read_text().splitlines()[0][62:66].strip() != template:
            raise ValueError("PDB ID mismatch")
        chain = PDBParser(QUIET=True).get_structure(template, pdb)[0]["A"]
        observed = [r for r in chain if all(x in r for x in atom_names)]
        seq = seq1("".join(r.resname for r in observed))
        best = aligner.align(parent, seq)
        aln = best[0]
        window = list(zip(*aln.indices, strict=True))
        if window != [(i, i - 4) for i in range(4, 109)] or len(best) != 1:
            raise ValueError("Unexpected TPR alignment")
        target_path = WORK / f"{template}_tpr_projection.pdb"
        idx = 0
        with target_path.open("w") as stream:
            for position, source in window:
                for name in atom_names:
                    x, y, z = observed[source][name].coord
                    idx += 1
                    three_letter = seq3(parent[position]).upper()
                    stream.write(
                        f"ATOM  {idx:5d} {name:^4s} {three_letter} A{position + 1:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}          {name[0]:>2s}\n"
                    )
            stream.write("TER\nEND\n")
        audit[template] = {
            "coordinate_sha256": sha256(pdb.read_bytes()).hexdigest(),
            "projected_sha256": sha256(target_path.read_bytes()).hexdigest(),
            "template_chain": "A",
            "parent_positions_inclusive": [5, 109],
            "residues": len(window),
            "identical": sum(parent[i] == seq[j] for i, j in window),
            "interpretation": "Partial unrelaxed homologous TPR backbone projection",
        }
    (WORK / "templates.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    prepare()
