"""Check DOI metadata separately from the file search."""

from pathlib import Path
import sys
from urllib.parse import urlencode

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v9"))
from directories import look, write

cache, out = map(Path, sys.argv[1:])
queries = [
    ("harvard", dict(query="O69315", **{"client-id": "gdcc.harvard-dv"})),
    ("domain", dict(query='"1kwgA03"')),
    ("restart", dict(query="mdCATH AND (checkpoint OR restart OR equilibration)")),
]
write(
    out / "retry.csv",
    [
        look(cache, "retry-" + k, "https://api.datacite.org/dois?" + urlencode(q))
        for k, q in queries
    ],
)
