"""Check all advertised branches and tags of the authors' repository and forks."""

import csv
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path


def write(out, rows):
    with out.open("x") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def git_check(project):
    dest = cache / project.split("/")[0]
    url = f"https://github.com/{project}.git"

    def git(*args):
        return subprocess.run(
            ["git", *args],
            capture_output=True,
            text=True,
            check=True,
            timeout=100,
            env={**os.environ, "GIT_TERMINAL_PROMPT": "0"},
        ).stdout.splitlines()

    item = dict(
        time=now(),
        url=url,
        status="ok",
        heads="",
        tags="",
        commits="",
        paths="",
        matches="",
        tips="",
    )
    try:
        git("clone", "--quiet", "--bare", "--filter=blob:none", url, str(dest))

        def query(*args):
            return git("-C", str(dest), *args)

        heads = query("for-each-ref", "--format=%(refname:short)=%(objectname)", "refs/heads")
        tags = query("tag", "-l")
        names = sorted(set(query("log", "--all", "--pretty=format:", "--name-only")) - {""})
        pattern = r"1kwg|O69315|restart|equilibr|\.((coor|vel|chk|cpt|xtc|dcd|xsc|trr|h5|hdf5|psf|pdb|npz|tar|zip)(\.gz)?)$"
        item.update(
            heads=len(heads),
            tags=len(tags),
            paths=len(names),
            commits=len(query("rev-list", "--all")),
            matches=" | ".join(x for x in names if re.search(pattern, x, re.I)),
            tips=" | ".join(heads),
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as e:
        item.update(status=type(e).__name__)
    return item


if __name__ == "__main__":
    cache, out = map(Path, sys.argv[1:])
    cache.mkdir(exist_ok=True)
    old = Path(__file__).parent / "../v7/results/2027-01-01/forks.csv"
    projects = ["compsciencelab/mdCATH"] + [
        r["url"].split("repos/")[1].split("/git/")[0]
        for r in csv.DictReader(old.open())
        if r["scope"] == "fork_tree"
    ]
    with ThreadPoolExecutor(3) as pool:
        write(out / "history.csv", list(pool.map(git_check, projects)))
