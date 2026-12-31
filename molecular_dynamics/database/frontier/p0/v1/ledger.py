"""One record per archived run. Deduplicate by the four raw payloads plus public input."""

from collections import Counter, defaultdict
from hashlib import sha256

from records import OUT, ROOT, load, read, save, sha

home = ROOT / "b3/v4"
path = home / "results/2026-12-30"
panels = {r["case"]: r for r in read(OUT / "a1_exposed.csv")}
proofs = []
for split in ("blind", "extension"):
    receipt = load(path / split / "receipts.json")
    assert receipt["protocol"] == sha(home / "protocol.json")
    for name, digest in receipt["search"].items():
        assert sha(path / split / name / "freeze.json") == digest
        proofs.append(
            dict(
                split=split,
                batch=name,
                freeze=digest,
                receipt=sha(path / split / "receipts.json"),
                new_blind=False,
            )
        )
assert len(proofs) == 9
all_runs = read(path / "combined/discoveries.csv")
assert len(all_runs) == len({(r["source"], r["run"]) for r in all_runs}) == 3810
seen, groups = {}, {}
ledger, counts, performance = [], [], []
for summary in sorted(read(path / "combined/summary.csv"), key=lambda r: -int(r["reused"])):
    source = summary["source"]
    d = home / source
    assert sha(d / "freeze.json") == summary["receipt"]
    lock = load(d / "freeze.json")
    for table, h in lock["tables"].items():
        assert sha(d / table) == h
    costs = {r["run"]: r for r in read(d / "costs.csv")}
    rounds, nodes = defaultdict(list), defaultdict(list)
    for r in read(d / "rounds.csv"):
        rounds[r["run"]].append(r)
    for r in read(d / "segments.csv"):
        nodes[r["run"]].append(r)
    subset = [r for r in all_runs if r["source"] == source]
    assert set(costs) == set(rounds) == set(nodes) == {r["run"] for r in subset}
    assert len(costs) == len(subset) == int(summary["runs"])
    status = Counter()
    for r in subset:
        run, k = r["run"], r["case"]
        panel = panels[k]
        assert (panel["panel"], panel["kind"]) == (r["panel"], r["kind"])
        assert lock["inputs"][k + ".npy"] == panel["start_sha"]
        assert all(costs[run][f] == r[f] for f in ("case", "seed", "arm"))
        assert int(costs[run]["steps"]) == 5120
        assert [int(s["steps"]) for s in rounds[run]] == [1280, 2560, 3840, 5120]
        parts = []
        for j, s in enumerate(rounds[run], 1):
            assert s["path"] == f"{run}_{j}.npz" and s["sha256"] == sha(
                d / "predictions" / s["path"]
            )
            parts.append(s["sha256"])
        parents = {}
        for j, node in enumerate(nodes[run]):
            i, parent, root = map(int, (node["id"], node["parent"], node["root"]))
            assert i == j and -1 <= parent < i
            assert root == (i if parent < 0 else parents[parent])
            parents[i] = root
        assert len(parents) == 32
        payload = sha256((panel["start_sha"] + "".join(parts)).encode()).hexdigest()
        uid = r["panel"] + "/" + r["method"] + "/" + run
        original = seen.setdefault(payload, uid)
        assert groups.setdefault(payload, panel["component"]) == panel["component"]
        reason = (
            "historical"
            if int(summary["reused"])
            else "duplicate"
            if original != uid
            else "new_audit_only"
        )
        status[reason] += 1
        ledger.append(
            dict(
                id=uid,
                source=source,
                run=run,
                case=k,
                group=panel["component"],
                pool=(r["method"] + "/" + k + "/" + r["seed"])
                if r["arm"] in ("direct", "hybrid")
                else "",
                roots=len(set(parents.values())),
                payload=payload,
                original=original,
                decision=reason,
                valid_time=False,
                valid_population=False,
                valid_force=False,
                train=False,
            )
        )
    counts.append(
        dict(
            source=source,
            runs=len(subset),
            historical=status["historical"],
            duplicate=status["duplicate"],
            new_audit_only=status["new_audit_only"],
        )
    )
    for case in sorted({r["case"] for r in subset}):
        sub = [r for r in subset if r["case"] == case]
        assert len(sub) == 30

        def total(field, rows=sub):
            return sum(int(r[field] or 0) for r in rows)

        performance.append(
            dict(
                split=summary["split"],
                panel=summary["panel"],
                case=case,
                kind=panels[case]["kind"],
                method=summary["method"],
                runs=len(sub),
                no_nomination=sum(int(r["nominated"]) == 0 for r in sub),
                nominated=total("nominated"),
                both=total("both_pass"),
                rejected=total("rejected"),
                unassigned=total("unassigned"),
                confirmed=total("confirmed"),
                alerts=total("alert"),
                steps=sum(int(costs[r["run"]]["steps"]) for r in sub),
                cpu_s=round(sum(float(costs[r["run"]]["cpu_s"]) for r in sub), 6),
                wall_s=round(sum(float(costs[r["run"]]["wall_s"]) for r in sub), 6),
            )
        )
assert len(ledger) == 3810 and len(seen) == len(groups)
save("a1_receipts", proofs)
save("a2_sources", counts)
save("a2_new", [r for r in ledger if r["decision"] == "new_audit_only"])
save("a2_excluded", [r for r in ledger if r["decision"] != "new_audit_only"])
save("b3_cases", performance)
print(Counter(r["decision"] for r in ledger))
