"""Check public releases and default fork trees via gh, with response status."""

from upstream import pattern, save, Path, sys, subprocess, json, time


def get(route):
    proc = subprocess.run(["gh", "api", route], capture_output=True)
    if proc.returncode:
        return None
    return json.loads(proc.stdout)


def inventory():
    route = "repos/compsciencelab/mdCATH/"
    for name in ["releases", "forks"]:
        path = route + name + "?per_page=100"
        items = get(path)
        row = dict(url="https://api.github.com/" + path, scope=name, total="", matches="")
        if items is None:
            yield row
            continue
        row.update(total=len(items))
        if name == "releases":
            row["matches"] = " | ".join(a["name"] for m in items for a in m["assets"])
        yield row
        if name != "forks":
            continue
        for f in items:
            branch = (
                "repos/" + f["full_name"] + "/git/trees/" + f["default_branch"] + "?recursive=1"
            )
            tree = get(branch)
            count = ""
            hits = ""
            if tree and not tree["truncated"]:
                count = len(tree["tree"])
                hits = " | ".join(x["path"] for x in tree["tree"] if pattern.search(x["path"]))
                branch = branch.replace(
                    "/trees/" + f["default_branch"] + "?", "/trees/" + tree["sha"] + "?"
                )
            yield dict(
                url="https://api.github.com/" + branch, scope="fork_tree", total=count, matches=hits
            )
            time.sleep(0.6)


if __name__ == "__main__":
    save(Path(sys.argv[1]) / "forks.csv", inventory())
