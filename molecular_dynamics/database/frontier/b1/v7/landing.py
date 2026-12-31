"""Cross-check file fingerprints on public record pages after API rate limits."""

import re, html
from retry import fetch, save, Path, sys, time


def pages(out):
    for k, name in [
        (24715518, "ensembles_atlas_mdcath.zip"),
        (24680907, "md-nmr-relax-data-code.zip"),
    ]:
        r, d = fetch("https://zenodo.org/records/" + str(k))
        if r["status"] == "200":
            page = html.unescape(d.decode())
            found = [s for s in re.findall("<tr.*?</tr>", page, re.S) if name in s]
            r["n"] = len(found)
            r["title"] = (
                name + " " + " ".join(sorted(set(re.findall(r"md5:[0-9a-f]{32}", " ".join(found)))))
            )
        yield r
        time.sleep(2)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    save(out / "landing.csv", pages(out))
