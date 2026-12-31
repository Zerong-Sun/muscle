"""Check repository discussions, author uploads, and the screened access response."""

import json
import re
import sys
from pathlib import Path

from directories import look

from archive import write

root, out = map(Path, sys.argv[1:])
rows = []
for key, url in [
    ("author", "https://huggingface.co/api/datasets?author=compsciencelab&limit=100"),
    ("discussions", "https://huggingface.co/api/datasets/compsciencelab/mdCATH/discussions"),
    ("mirror", "https://huggingface.co/api/datasets?search=mdCATH&limit=100"),
    ("structure", "https://huggingface.co/api/datasets?search=1kwg&limit=100"),
    ("doi", "https://api.datacite.org/clients/gdcc.harvard-dv"),
    ("metadata-index", "https://dataverse.harvard.edu/oai?verb=Identify"),
    (
        "backbone-card",
        "https://huggingface.co/datasets/Xu-AI4Science/mdcath-backbone/raw/main/README.md",
    ),
]:
    r = look(root, key, url)
    rows.append(r)
    if r["status"] != "200":
        continue
    f = root / key
    if key in ("author", "mirror", "structure"):
        data = json.loads(f.read_text())
        r.update(count=len(data), notes=" | ".join(x["id"] for x in data))
    if key == "doi":
        r.update(notes=json.loads(f.read_text())["data"]["attributes"]["name"])
    if key == "discussions":
        d = json.loads(f.read_text())
        r.update(count=d["count"], notes=" | ".join(str(x["num"]) for x in d["discussions"]))
        for item in d["discussions"]:
            tag = "post-" + str(item["num"])
            a = look(root, tag, url + "/" + str(item["num"]))
            if a["status"] == "200":
                txt = (root / tag).read_text()
                words = re.findall(
                    r"1kwg|o69315|solvent|restart|equilibr\w*|initial state|additional replicas",
                    txt.lower(),
                )
                a.update(count=len(words), notes=" | ".join(words))
            rows.append(a)
write(out / "origin.csv", rows)
