"""Compare archived out-of-fold predictions using the original same-condition audit."""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

repo = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(repo / "datasets/alkaliprotein"))
import audit_condition_preferences as audit


def main():
    root = repo / "outputs/alkali-mac-training"
    folder = root / "ephod/matched-baselines"
    frozen, groups, _, _, _ = audit._read_inputs(root.parent)
    with (root / "views/constructs.csv").open() as stream:
        chains = {r["construct_id"]: json.loads(r["chains_json"]) for r in csv.DictReader(stream)}
    seq = {k: v[0]["sequence_sha256"] for k, v in chains.items() if len(v) == 1}
    predictions = defaultdict(dict)
    with (folder / "development_predictions.csv").open() as stream:
        for row in csv.DictReader(stream):
            if (row["protocol"], row["cohort"], row["task_id"]) != ("joint_strict", "matched_ephod", audit.TASK):
                continue
            obs = row["observation_id"]
            model = row["model"]
            assert obs not in predictions[model] and row["group_id"] == groups[obs]
            predictions[model][obs] = float(row["prediction"])
    assert all(set(values) == set(frozen) for values in predictions.values())
    audit.MODELS = tuple(predictions)
    scores = audit.audit_task(list(frozen.values()), seq, groups, predictions)
    assert scores["M3_35M"]["correct"] == 20 and scores["M1"]["ties"] == 51
    metrics = json.loads((folder / "development_metrics.json").read_text())["metrics"]
    errors = {(r["model"],r["protocol"]): r["research"]["macro"]["interval_distance_mae"]["value"]
              for r in metrics if r["cohort"] == "matched_ephod" and r["task_id"] == audit.TASK}
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["model","strict_mae_pp","family_mae_pp","correct","incorrect","ties","study_macro_pct"])
    for m in predictions:
        s = scores[m]
        writer.writerow([m, *(round(errors[m,p],2) for p in ("joint_strict","same_family_new_variant")),
                         s["correct"],s["incorrect"],s["ties"],f'{100*s["study_macro_concordance"]:.2f}'])


if __name__ == "__main__":
    main()
