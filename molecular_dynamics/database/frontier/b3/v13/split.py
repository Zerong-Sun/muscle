"""Predeclare one complete-family holdout from previously disclosed data."""

from catalog import B, HERE, table, write

DEV = (
    ["n01", "n02", "n03", "n04", "a05", "r01", "r02"]
    + [f"p{i:02d}" for i in range(1, 7)]
    + ["z06", "z07", "u01"]
)
TEST = (
    [f"q{i:02d}" for i in range(1, 8)]
    + [f"z{i:02d}" for i in range(1, 6)]
    + [f"w{i:02d}" for i in range(1, 8)]
    + [f"u{i:02d}" for i in range(2, 8)]
)


def rows():
    known = {r["case"]: r for r in table(B / "v12/results/2027-01-01/analysis/exposed.csv")}
    seen = set()
    for panel, keys in [("dev", DEV), ("transfer", TEST)]:
        for key in keys:
            alias = "v7_n" + key[1:] if key.startswith("r") else key
            r = known[alias]
            assert r["family"] not in seen | {"unknown", ""} and key not in ("n05", "p07")
            seen.add(r["family"])
            yield dict(
                panel=panel,
                case=key,
                registry=alias,
                kind=r["kind"],
                family=r["family"],
                source=r["source"],
                sha=r["start_sha"],
            )


if __name__ == "__main__":
    out = list(rows())
    for t in ("dev", "transfer"):
        assert sum(r["panel"] == t and r["kind"] == "positive" for r in out) == (
            9 if t == "dev" else 13
        )
    write(HERE / "split.csv", out)
