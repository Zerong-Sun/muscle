"""Inventory all public advertised branches, tags and pull request refs, without LFS checkout."""

from pathlib import Path
import sys, re, subprocess, os
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from archive import now, write

root, out = map(Path, sys.argv[1:])
repos = [
    "compsciencelab/mdCATH",
    "jiangzhongxu/mdCATH",
    "qyp111/mdCATH",
    "Camille1054/mdCATH",
    "MannnBeo/mdcath450",
]


def check(repo):
    url = "https://huggingface.co/datasets/" + repo
    dest = root / (repo.split("/")[0] + ".git")

    def git(*args):
        return subprocess.check_output(
            ["git", *args],
            stderr=subprocess.PIPE,
            env={**os.environ, "GIT_TERMINAL_PROMPT": "0", "GIT_LFS_SKIP_SMUDGE": "1"},
            text=True,
            timeout=160,
        )

    def show(*args):
        return git("-C", str(dest), *args)

    stamp = now()
    refs = []
    hits = []
    row = dict(
        time=stamp,
        url=url,
        status="",
        refs="",
        commits="",
        history_paths="",
        lfs_or_blobs="",
        path_hits="",
    )
    try:
        names = [
            l.split()
            for l in git("ls-remote", url).splitlines()
            if "\trefs/" in l and not l.endswith("^{}")
        ]
        row.update(refs=len(names))
        if not dest.exists():
            git("clone", "--quiet", "--mirror", url, str(dest))
        for h, r in names:
            assert show("rev-parse", r).strip() == h
            files = show("ls-tree", "-r", "--name-only", r).splitlines()
            match = [x for x in files if "1kwga03" in x.lower()]
            refs.append(dict(repo=repo, ref=r, head=h, count=len(files), domain=" | ".join(match)))
        paths = set(show("log", "--all", "--pretty=format:", "--name-only").splitlines()) - {""}
        pattern = r"1kwg|O69315|restart|equilibr|\.(?:coor|vel|chk|cpt|xtc|dcd|xsc|trr)(?:\.gz)?$"
        objects = show("rev-list", "--objects", "--all").splitlines()
        for item in objects:
            h, _, path = item.partition(" ")
            if not re.search(pattern, path, re.I):
                continue
            kind = show("cat-file", "-t", h).strip()
            if kind != "blob":
                continue
            info = dict(
                repo=repo,
                path=path,
                blob=h,
                bytes=show("cat-file", "-s", h).strip(),
                sha256="",
                size="",
            )
            if int(info["bytes"]) < 300:
                pointer = show("cat-file", "blob", h)
                match = re.search(r"oid sha256:(\w+)\nsize (\d+)", pointer)
                if match:
                    info.update(sha256=match[1], size=match[2])
            hits.append(info)
        row.update(
            status="ok",
            commits=show("rev-list", "--count", "--all").strip(),
            history_paths=len(paths),
            lfs_or_blobs=len(hits),
            path_hits=" | ".join(sorted(k for k in paths if re.search(pattern, k, re.I)))[:1500],
        )
    except Exception as e:
        row["status"] = type(e).__name__
    return row, refs, hits


with ThreadPoolExecutor(3) as pool:
    batch = list(pool.map(check, repos))
for i, k in enumerate(["branches", "refs", "objects"]):
    rows = [r for pack in batch for r in ([pack[0]] if not i else pack[i])]
    if rows:
        write(out / (k + ".csv"), rows)
