"""Public Git filenames, branch tips and release assets. No credentials required."""

import json, re, sys, subprocess, time
from pathlib import Path
from retry import fetch, save

remote = "https://github.com/compsciencelab/mdCATH.git"
api = "https://api.github.com/repos/compsciencelab/mdCATH"
pattern = re.compile(
    r"1kwg|O69315|restart|equilibr|\.(?:coor|vel|chk|cpt|xtc|dcd|xsc|trr|h5|hdf5|psf|pdb|npz)(?:\.gz)?$",
    re.I,
)


def probe(root):
    subprocess.run(
        ["git", "clone", "--quiet", "--bare", "--filter=blob:none", remote, str(root)], check=True
    )

    def git(*args):
        return subprocess.check_output(["git", "-C", str(root), *args], text=True).splitlines()

    refs = git("for-each-ref", "--format=%(refname) %(objectname)")
    commits = git("rev-list", "--all")
    paths = set(git("log", "--all", "--pretty=format:", "--name-only")) - {""}
    for k, values in [("refs", refs), ("commits", commits), ("filenames", sorted(paths))]:
        yield dict(
            source=remote,
            scope=k,
            total=len(values),
            matches=" | ".join(values if k == "refs" else [v for v in values if pattern.search(v)]),
        )


def extra():
    for query in ["/releases?per_page=100", "/forks?per_page=100"]:
        r, d = fetch(api + query)
        if r["status"] == "200":
            data = json.loads(d)
            r["n"] = len(data)
            r["title"] = " | ".join(
                [f["full_name"] for f in data]
                if "forks" in query
                else [a["name"] for row in data for a in row["assets"]]
            )
        yield r
    for url in ["https://api.datacite.org/dois?query=O69315&prefix=10.7910&page%5Bsize%5D=5"] + [
        "https://api.openaire.eu/graph/v1/researchProducts?type=dataset&search=" + x
        for x in ["1kwgA03", "1kwg", "O69315", "mdCATH"]
    ]:
        r, d = fetch(url)
        if r["status"] == "200":
            j = json.loads(d)
            r["n"] = j.get("meta", j.get("header", {})).get("total", "")
            r["title"] = " | ".join(
                str(x.get("mainTitle", x.get("id", ""))) for x in j.get("results", [])
            )[:1500]
        yield r
        time.sleep(1)


if __name__ == "__main__":
    target = Path(sys.argv[1])
    save(target / "git.csv", probe(Path(sys.argv[2])))
    save(target / "extra.csv", extra())
