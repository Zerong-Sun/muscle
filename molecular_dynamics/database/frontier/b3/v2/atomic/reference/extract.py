"""Extract only atomic records of MODEL 1. Additional models are never consulted."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[3] / "generation" / "villin_four_19001.pdb"


def first_model(source=SOURCE):
    lines = []
    inside = False
    with source.open() as file:
        for line in file:
            if line.startswith("MODEL "):
                assert not inside and int(line.split()[1]) == 1
                inside = True
            elif inside and line.startswith("ENDMDL"):
                break
            elif inside and line.startswith(("ATOM  ", "TER   ")):
                lines.append(line)
        else:
            raise ValueError("missing first ENDMDL")
    assert sum(line.startswith("ATOM  ") for line in lines) == 582
    return ("".join(lines) + "END\n").encode("ascii")


if __name__ == "__main__":
    with Path(sys.argv[1]).open("xb") as out:
        out.write(first_model())
