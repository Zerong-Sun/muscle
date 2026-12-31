"""Inspect the public OAI directory of sets. No inference of file-level absence."""

import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import urlencode

from directories import look

from archive import write

if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    endpoint = "https://dataverse.harvard.edu/oai?"
    rows = []
    for action in ["Identify", "ListMetadataFormats", "ListSets"]:
        r = look(root, "oai-" + action, endpoint + urlencode({"verb": action}))
        rows.append(r)
        if r["status"] != "200":
            continue
        doc = ET.parse(root / r["query"])
        if action == "Identify":
            r.update(notes=doc.findtext(".//{*}repositoryName"))
        if action == "ListMetadataFormats":
            formats = [v.text for v in doc.findall(".//{*}metadataPrefix")]
            r.update(count=len(formats), notes=" | ".join(formats))
        if action == "ListSets":
            sets = doc.findall(".//{*}set")
            tokens = doc.findtext(".//{*}resumptionToken")
            hit = [
                v.findtext("{*}setSpec")
                for v in sets
                if re.search(
                    "1kwg|O69315|mdCATH|molecular dynamics|protein dynamics",
                    " ".join(v.itertext()),
                    re.I,
                )
            ]
            r.update(
                count=len(sets), notes="more=" + str(bool(tokens)) + " matches=" + " | ".join(hit)
            )
        time.sleep(2)
    write(out / "oai.csv", rows)
