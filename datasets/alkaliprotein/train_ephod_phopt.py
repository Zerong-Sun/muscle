"""Fit and validate a sequence-only model of catalytic pH optimum on EpHod v2."""

import argparse
import csv
import json
import subprocess
import tempfile
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

import joblib
import numpy as np
import sklearn
from mac_training_baselines import AMINO_ACIDS, LOCAL_MOTIFS
from mac_training_ephod_import import digest
from mac_training_phenv_audit import EVALUE, FULL_COVERAGE, PREFILTER_CAP, SENSITIVITY
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

DIMERS = tuple("".join(pair) for pair in product(AMINO_ACIDS, repeat=2))
PKA_ACIDIC = (("D", 3.9), ("E", 4.1), ("C", 8.3), ("Y", 10.1))
PKA_BASIC = (("H", 6.0), ("K", 10.5), ("R", 12.5))
TRAINING_SPLITS = {"training", "validation", "testing"}


def load_data(manifest_path):
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    table = manifest_path.parent / manifest["table"]["path"]
    if (
        manifest["task_id"] != "enzyme_catalytic_ph_optimum"
        or digest(table) != manifest["table"]["sha256"]
    ):
        raise ValueError("Expected a checksummed EpHod catalytic pH optimum table")
    rows = defaultdict(list)
    memberships = defaultdict(set)
    with table.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            split = row["fit_split"]
            if split == "excluded":
                continue
            key, sequence = row["sequence_sha256"], row["sequence"]
            if key != sha256(sequence.encode("ascii")).hexdigest():
                raise ValueError(f"Unexpected sequence bytes on EpHod row {row['source_row']}")
            memberships[key].add(split)
            rows[split].append(row)
    if set(rows) != TRAINING_SPLITS or any(len(splits) != 1 for splits in memberships.values()):
        raise ValueError("Training, validation and test must have disjoint exact-sequence groups")
    counts = {split: len(rows[split]) for split in rows}
    if counts != {split: manifest["fit_split_rows"][split] for split in TRAINING_SPLITS}:
        raise ValueError("Observed scoreable split counts differ from the data manifest")
    return table, rows


def features(sequence):
    counts = Counter(sequence)
    length = len(sequence)
    composition = [counts[aa] / length for aa in AMINO_ACIDS]
    baseline = [np.log1p(length), *composition]
    charge = []
    for ph in (4, 7, 9, 11, 13):
        positive = sum(counts[aa] / (1 + 10 ** (ph - pka)) for aa, pka in PKA_BASIC)
        negative = sum(counts[aa] / (1 + 10 ** (pka - ph)) for aa, pka in PKA_ACIDIC)
        charge.append((positive - negative) / length)
    pairs = Counter(a + b for a, b in zip(sequence, sequence[1:], strict=False))
    n_pairs = max(1, length - 1)
    local = [
        *baseline,
        *charge,
        1 - sum(composition),
        *(pairs[pair] / n_pairs for pair in LOCAL_MOTIFS),
    ]
    return baseline, local, [*local, *(pairs[pair] / n_pairs for pair in DIMERS)]


def arrays(rows):
    base, local, pair = zip(*(features(row["sequence"]) for row in rows), strict=True)
    labels = np.array([float(row["phopt"]) for row in rows])
    weights = np.array([float(row["sample_weight"]) for row in rows])
    return {
        "x": {
            key: np.asarray(value)
            for key, value in zip(
                ("composition", "local", "dipeptides"), (base, local, pair), strict=True
            )
        },
        "y": labels,
        "w": weights,
    }


def scalar_metrics(truth, prediction, weights):
    absolute_error = np.abs(truth - prediction)
    return {
        "rows": len(truth),
        "mae_ph": float(np.mean(absolute_error)) if len(truth) else None,
        "rmse_ph": float(np.sqrt(np.mean(absolute_error**2))) if len(truth) else None,
        "weighted_mae_ph": float(np.average(absolute_error, weights=weights))
        if len(truth)
        else None,
        "mean_error_ph": float(np.mean(prediction - truth)) if len(truth) else None,
    }


def score(data, prediction):
    truth, weights = data["y"], data["w"]
    return scalar_metrics(truth, prediction, weights)


def fit_variant(train, validation, model, input_kind):
    weights = train["w"] / train["w"].mean()
    model.fit(train["x"][input_kind], train["y"], regression__sample_weight=weights)
    prediction = model.predict(validation["x"][input_kind])
    return model, input_kind, prediction


def fitted_candidates(train, validation):
    base = fit_variant(train, validation, ridge(100.0), "composition")
    round_one = {"composition_ridge": base}
    for input_kind, alpha in product(("local", "dipeptides"), (20.0, 100.0, 500.0)):
        round_one[f"{input_kind}_ridge_{int(alpha)}"] = fit_variant(
            train, validation, ridge(alpha), input_kind
        )
    for input_kind, leaves in product(("local", "dipeptides"), (15, 31)):
        learner = HistGradientBoostingRegressor(
            learning_rate=0.07,
            max_iter=180,
            max_leaf_nodes=leaves,
            min_samples_leaf=20,
            l2_regularization=3.0,
            early_stopping=False,
            random_state=17,
            loss="absolute_error",
        )
        round_one[f"{input_kind}_boosted_{leaves}"] = fit_variant(
            train, validation, Pipeline([("regression", learner)]), input_kind
        )
    return round_one


def ridge(alpha):
    return Pipeline([("scale", StandardScaler()), ("regression", Ridge(alpha=alpha))])


def stage_fasta(path, rows):
    sequences = {row["sequence_sha256"]: row["sequence"] for row in rows}
    with path.open("w", encoding="ascii") as stream:
        for key, sequence in sequences.items():
            stream.write(f">{key}\n{sequence}\n")
    return sequences


def read_neighbors(source, query, training):
    neighbors = defaultdict(dict)
    with source.open(encoding="ascii", newline="") as stream:
        for qid, tid, identity, qcov, tcov, expect in csv.reader(stream, delimiter="\t"):
            similarity, qcov, tcov, expect = map(float, (identity, qcov, tcov, expect))
            if qid not in query or tid not in training or not 0 <= similarity <= 1:
                raise ValueError("Invalid MMseqs2 alignment")
            if min(qcov, tcov) < FULL_COVERAGE or expect > EVALUE:
                continue
            neighbors[qid][tid] = max(neighbors[qid].get(tid, 0), similarity)
    return {
        qid: sorted(hits.items(), key=lambda hit: (-hit[1], hit[0]))
        for qid, hits in neighbors.items()
    }


def search_neighbors(binary, root, stage, train_path, train_sequences, query_rows, threads):
    query_path, hits_path = root / f"{stage}.fasta", root / f"{stage}.tsv"
    query = stage_fasta(query_path, query_rows)
    subprocess.run(
        [
            binary,
            "easy-search",
            query_path,
            train_path,
            hits_path,
            root / f"search-{stage}",
            "--search-type",
            "1",
            "-s",
            str(SENSITIVITY),
            "--alignment-mode",
            "3",
            "--cov-mode",
            "0",
            "-c",
            str(FULL_COVERAGE),
            "-e",
            str(EVALUE),
            "--max-seqs",
            str(PREFILTER_CAP),
            "--threads",
            str(threads),
            "--split-memory-limit",
            "2G",
            "--format-output",
            "query,target,fident,qcov,tcov,evalue",
            "--remove-tmp-files",
            "1",
            "-v",
            "1",
        ],
        check=True,
    )
    return read_neighbors(hits_path, query, train_sequences)


def reference_targets(train):
    totals = defaultdict(list)
    for row in train:
        totals[row["sequence_sha256"]].append((float(row["phopt"]), float(row["sample_weight"])))
    return {
        key: float(np.average(labels, weights=weights))
        for key, pairs in totals.items()
        for labels, weights in [zip(*pairs, strict=True)]
    }


def blend_predictions(rows, point, hits, targets, threshold, top_k, blend):
    prediction = point.copy()
    for idx, row in enumerate(rows):
        candidates = hits.get(row["sequence_sha256"], [])[:top_k]
        matches = [(key, similarity) for key, similarity in candidates if similarity >= threshold]
        if matches:
            local = np.average(
                [targets[key] for key, _ in matches],
                weights=[identity**8 for _, identity in matches],
            )
            prediction[idx] = (1 - blend) * point[idx] + blend * local
    return prediction


def tuned_blend(rows, data, base, hits, targets):
    scores = {}
    choices = [(0.25, 3, 0.0), *product((0.25, 0.45, 0.65), (3, 10), (0.5, 0.75, 1.0))]
    for threshold, top_k, blend in choices:
        pred = blend_predictions(rows, base, hits, targets, threshold, top_k, blend)
        scores[(threshold, top_k, blend)] = score(data, pred)
    locked = min(scores, key=lambda key: scores[key]["mae_ph"])
    return locked, [
        {"min_identity": key[0], "top_k": key[1], "blend": key[2], **value}
        for key, value in scores.items()
    ]


def test_slices(data, rows, prediction, test_hits):
    identity = np.array([test_hits.get(row["sequence_sha256"], [("", 0.0)])[0][1] for row in rows])
    truth = data["y"]
    tests = {
        "all": np.ones(len(rows), dtype=bool),
        "ph_at_least_9": truth >= 9,
        "ph_at_least_10": truth >= 10,
        "source_flagged_lt20_identity": np.array(
            [r["official_test_lt20_to_train"].casefold() == "true" for r in rows]
        ),
        "no_detected_full_coverage_hit_ge30_identity": identity < 0.3,
        "has_detected_full_coverage_hit_ge30_identity": identity >= 0.3,
    }
    return {
        key: scalar_metrics(truth[keep], prediction[keep], data["w"][keep])
        for key, keep in tests.items()
    }, identity


def write_predictions(output, rows, predictions, identity):
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["source_row", "sequence_sha256", "phopt", "max_detected_train_identity", *predictions]
        )
        for idx, row in enumerate(rows):
            writer.writerow(
                [
                    row["source_row"],
                    row["sequence_sha256"],
                    row["phopt"],
                    identity[idx],
                    *(values[idx] for values in predictions.values()),
                ]
            )


def train(manifest_path, output, mmseqs, threads):
    table, rows = load_data(manifest_path)
    training, validation = arrays(rows["training"]), arrays(rows["validation"])
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output, prefix=".phopt-training-") as temporary:
        work = Path(temporary)
        train_path = work / "train.fasta"
        train_sequences = stage_fasta(train_path, rows["training"])
        with threadpool_limits(limits=threads):
            fitted = fitted_candidates(training, validation)
        r1_scores = {name: score(validation, result[2]) for name, result in fitted.items()}
        r1 = min(r1_scores, key=lambda name: r1_scores[name]["mae_ph"])
        base_model, base_input, validation_base = fitted[r1]
        targets = reference_targets(rows["training"])
        valid_hits = search_neighbors(
            mmseqs, work, "validation", train_path, train_sequences, rows["validation"], threads
        )
        locked, r2_scores = tuned_blend(
            rows["validation"], validation, validation_base, valid_hits, targets
        )
        # Test labels are used only after the validation-selected recipe is locked.
        testing = arrays(rows["testing"])
        test_hits = search_neighbors(
            mmseqs, work, "test", train_path, train_sequences, rows["testing"], threads
        )
        base_point = base_model.predict(testing["x"][base_input])
        predictions = {
            "composition_ridge": fitted["composition_ridge"][0].predict(
                testing["x"]["composition"]
            ),
            "round_one_selected": base_point,
            "round_two_selected": blend_predictions(
                rows["testing"], base_point, test_hits, targets, *locked
            ),
        }
        test = {
            key: test_slices(testing, rows["testing"], pred, test_hits)[0]
            for key, pred in predictions.items()
        }
        _, identity = test_slices(testing, rows["testing"], base_point, test_hits)
        recipe = dict(zip(("min_identity", "top_k", "blend"), locked, strict=True))
        joblib.dump(
            {
                "model": base_model,
                "model_name": r1,
                "input_kind": base_input,
                "neighbor_recipe": recipe,
            },
            work / "model.joblib",
        )
        write_predictions(work / "test_predictions.csv", rows["testing"], predictions, identity)
        summary = {
            "scope": "Catalytic pH optimum prediction in units of pH.",
            "data_manifest_sha256": digest(manifest_path),
            "data_table_sha256": digest(table),
            "versions": {
                "numpy": np.__version__,
                "scikit_learn": sklearn.__version__,
                "mmseqs": subprocess.check_output([mmseqs, "version"], text=True).strip(),
            },
            "rows": {key: len(value) for key, value in rows.items()},
            "selection_metric": "Validation MAE. Fitting uses official sample weights.",
            "baseline_validation": r1_scores["composition_ridge"],
            "round_one": {"candidates": r1_scores, "chosen": r1},
            "round_two": {"candidates": r2_scores, "chosen": recipe},
            "test": test,
            "homology_definition": (
                "MMseqs2 E<=0.001 and at least 80% coverage of both sequences. "
                "No detected full-coverage hit is search-dependent and can miss shared domains."
            ),
            "artifacts": {
                filename: digest(work / filename)
                for filename in ("model.joblib", "test_predictions.csv")
            },
        }
        (work / "training_report.json").write_text(
            json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        for filename in ("model.joblib", "test_predictions.csv", "training_report.json"):
            (work / filename).replace(output / filename)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--mmseqs", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    summary = train(args.manifest, args.output, args.mmseqs, args.threads)
    print(json.dumps(summary["test"]["round_two_selected"], indent=2))


if __name__ == "__main__":
    main()
