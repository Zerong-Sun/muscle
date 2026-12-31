"""Record discrepancies between BioStudies display sizes and retrieved content."""

import json
import sys
import time
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import literature as lib


def sources():
    root = lib.cache
    for k in ["8862438", "3206723", "11952339"]:
        f = json.loads((root / (k + "-biostudies")).read_text())["section"]["files"][0]
        for n in range(3):
            name = k + "-compare" + str(n)
            item = lib.fetch(
                (name, "https://www.ebi.ac.uk/biostudies/files/S-EPMC" + k + "/" + f["path"])
            )
            p = root / name
            pmc = root / (k + "-extra")
            item.update(declared=f["size"], same_bytes="", same_text="")
            if p.exists() and item["status"] == "200":
                if pmc.exists():
                    item["same_bytes"] = pmc.read_bytes() == p.read_bytes()
                    if zipfile.is_zipfile(p):

                        def text(x):
                            with zipfile.ZipFile(x) as z:
                                return " ".join(
                                    ET.fromstring(z.read("word/document.xml")).itertext()
                                )

                        item["same_text"] = text(pmc) == text(p)
                yield item
                break
            yield item
            time.sleep(2)


if __name__ == "__main__":
    lib.cache = Path(sys.argv[1])
    lib.save(Path(sys.argv[2]) / "mirrors.csv", list(sources()))
