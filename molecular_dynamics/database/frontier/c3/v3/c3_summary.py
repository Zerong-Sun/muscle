"""Denominator-preserving descriptions of the two stages. Never refit or change a gate."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from c3_shared import AGES, ARCHIVE, MIN_OBS, read, rows, save_json, sha, table, timer
from design import REPS


def grade(x):
    if not x["group_failed"]:
        return "joint"
    if {"insufficient_evidence", "exit_tv", "history_gap"}.intersection(x["group_failed"]):
        return "abstain"
    return "exit_only"


def summarize(out, root=ARCHIVE):
    out.mkdir(parents=True, exist_ok=False)
    with timer(out, "describe"):
        items = rows(root / "release.csv")
        gate = read(root / "calibration/gate.json")
        blind = read(root / "test/gate.json")
        trials = rows(root / "test/trials.csv")
        stats = rows(root / "test/scores.csv")
        counts, ages, subset = [], [], []
        pre_age, post_age = [defaultdict(set) for _ in range(2)]
        evidence = defaultdict(list)
        for record in rows(root / "test/conditional.csv"):
            evidence[record["group"], int(record["age"])].append(record)
        for group, steps in gate.items():
            selected = [r for r in items if r["group"] == group]
            summary = [r for r in trials if r["group"] == group]
            choices = Counter(x["choice"] for x in summary)
            kind = Counter(x["kind"] for x in summary)
            means = {r["metric"]: float(r["upper95"]) for r in stats if r["group"] == group}
            if len(selected) != REPS or len(summary) != REPS:
                raise ValueError("incomplete input")
            for pre, post in zip(steps, blind[group], strict=True):
                for rec, ledger in [(pre, pre_age), (post, post_age)]:
                    for a, k in rec["residual"]:
                        ledger[group, a].add((rec["repeat"], k))
            row = dict(
                group=group,
                repeats=REPS,
                pooled=choices["pooled"],
                history=choices["history"],
                unusable=REPS - choices["pooled"] - choices["history"],
                constant=kind["constant"],
                shared=kind["shared"],
                by_state=kind["by_state"],
                calibration_group=grade(steps[0]),
                test_group=grade(blind[group][0]),
                **{
                    m: means.get(m)
                    for m in ("exit_tv", "survival_sup", "cif", "tail", "lag_tv", "mfpt_log")
                },
                planned_joint=sum(r["before"] == "joint" for r in selected),
                joint=sum(r["released"] == "joint" for r in selected),
                exit_only=sum(r["released"] == "exit_only" for r in selected),
                abstain=sum(r["released"] == "abstain" for r in selected),
            )
            counts.append(row)
            planned = [r for r in summary if steps[int(r["repeat"])]["mode"] == "joint"]
            for metric in (
                "exit_tv",
                "survival_sup",
                "cif",
                "tail",
                "lag_tv",
                "mfpt_log",
                "coverage",
            ):
                x = [float(r[metric]) for r in planned]
                subset.append(
                    dict(
                        group=group,
                        metric=metric,
                        offered=len(x),
                        total=REPS,
                        mean_on_offered=np.mean(x) if x else None,
                        maximum_on_offered=max(x) if x else None,
                    )
                )
            denom = REPS * (8 if group.startswith(("double/", "outside/")) else 24)
            for a in AGES[1:]:
                obs = evidence[group, a]
                offers = pre_age[group, a]
                retained = offers & post_age[group, a]
                matched = [r for r in obs if (int(r["repeat"]), int(r["entry"])) in offers]
                if len(offers) != len(matched):
                    raise ValueError("unmatched continuation")
                ages.append(
                    dict(
                        group=group,
                        age=a,
                        total=denom,
                        evaluated=len(obs),
                        unsupported=sum(int(r["support"]) < MIN_OBS for r in obs),
                        offered=len(offers),
                        released=len(retained),
                        local_failure_on_offered=sum(bool(x["fail"]) for x in matched),
                        global_only_loss=len(offers)
                        - len(retained)
                        - sum(bool(x["fail"]) for x in matched),
                    )
                )
        table(out / "panel.csv", counts)
        table(out / "ages.csv", ages)
        table(out / "independent.csv", subset)
        save_json(
            out / "sources.json",
            dict(
                archive_manifest=sha(root / "manifest.json"),
                code=sha(Path(__file__)),
                post_review=True,
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    summarize(parser.parse_args().output)
