"""Benchmark a fixed random forest against the archived Morgan ridge predictions."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import rdBase
from sklearn import __version__ as sklearn_version
from sklearn.ensemble import RandomForestRegressor
from threadpoolctl import threadpool_limits

from compare_training_policies import (
    FOLDS, MEMBERSHIP, PRIMARY, RECORDS, RIDGE_SETTINGS, ROOT, SCHEMES, SPLIT_SUMMARY,
    evaluate_scheme, hash_file, read_assignments, read_cohorts, read_frozen, read_table,
    summarize_scheme, weighted_median, write_table,
)
from matched_comparison import (
    REFERENCE, match_molecules, match_predictions, plot_comparison, report_comparisons,
)
from molecular_similarity import FINGERPRINT, morgan_fingerprints

ARCHIVE = ROOT / "results/training-policy-001"
FOREST = "morgan_random_forest"
FOREST_SETTINGS = {
    "n_estimators": 300,
    "criterion": "squared_error",
    "max_features": 0.30,
    "min_samples_leaf": 2,
    "max_depth": None,
    "bootstrap": True,
    "max_samples": None,
    "random_state": 42,
    "n_jobs": 1,
}


def forest_predictions(training, evaluation, features):
    model = RandomForestRegressor(**FOREST_SETTINGS)
    model.fit(
        np.stack([features[row["canonical_smiles"]] for row in training]),
        np.array([row["energy_ev"] for row in training]),
        sample_weight=np.array([float(row["weight"]) for row in training]),
    )
    return model.predict(np.stack([features[row["canonical_smiles"]] for row in evaluation]))


def predict_forest(training, evaluation, features):
    return {
        REFERENCE: np.full(len(evaluation), weighted_median(training)),
        FOREST: forest_predictions(training, evaluation, features),
    }


def run(output):
    inputs, frozen = read_frozen(RECORDS, MEMBERSHIP, FOLDS, SPLIT_SUMMARY)
    archive_summary = ARCHIVE / "summary.json"
    archive_records = ARCHIVE / "record_predictions.csv"
    archive_molecules = ARCHIVE / "molecule_errors.csv"
    previous = json.loads(archive_summary.read_text(encoding="utf-8"))
    versions = {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "scikit_learn": sklearn_version}
    if (
        previous["input_sha256"] != inputs or previous["ridge_settings"] != RIDGE_SETTINGS
        or previous["fingerprint"] != FINGERPRINT or previous["software"] != versions
    ):
        raise ValueError("Archived predictions disagree with the locked inputs, representation, or environment.")

    cohorts = read_cohorts(RECORDS, MEMBERSHIP)
    folds = read_assignments(FOLDS, cohorts, frozen["n_folds"])
    molecules = sorted(folds[PRIMARY])
    features = dict(zip(
        molecules, (np.asarray(fp, dtype=np.uint8) for fp in morgan_fingerprints(molecules)),
        strict=True,
    ))
    predictions = []
    molecule_rows = []
    forest_results = {}
    with threadpool_limits(limits=1):
        for scheme in SCHEMES:
            rows, errors, by_fold = evaluate_scheme(
                scheme, folds[scheme], cohorts, features, frozen["schemes"][scheme]["folds"],
                predictor=predict_forest, ridge_model=FOREST,
            )
            predictions.extend(rows)
            molecule_rows.extend(errors)
            forest_results[scheme] = summarize_scheme(
                errors, by_fold, frozen["verified_molecules"], models=(REFERENCE, FOREST)
            )

    match_predictions(predictions, read_table(archive_records), FOREST)
    matched = match_molecules(molecule_rows, read_table(archive_molecules), FOREST, "forest")
    summary = {
        "protocol": "model-protocol-003",
        "input_sha256": inputs,
        "archived_result_sha256": {path.name: hash_file(path) for path in
                                   (archive_summary, archive_records, archive_molecules)},
        "software": versions,
        "fingerprint": FINGERPRINT,
        "forest_settings": FOREST_SETTINGS,
        "ridge_settings": RIDGE_SETTINGS,
        "primary_scheme": PRIMARY,
        "verified_records": previous["evaluated_verified_rows"],
        "verified_molecules": frozen["verified_molecules"],
        "results": report_comparisons(forest_results, previous["results"], matched, FOREST, "forest"),
        "forest_training_policy_contrasts": {
            scheme: result["paired"][FOREST] for scheme, result in forest_results.items()
        },
    }

    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "record_predictions.csv", predictions)
    write_table(output / "matched_molecule_errors.csv", matched)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_comparison(output / "morgan_model_mae.png", summary["results"], "forest", "Morgan random forest",
                    "Random forest and ridge on matched Morgan fingerprints")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/morgan-models-003")
    run(parser.parse_args().output)
