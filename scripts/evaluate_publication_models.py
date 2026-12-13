"""Fit the fixed baselines on the publication-disjoint folds of protocol 004."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import rdBase
from sklearn import __version__ as sklearn_version
from threadpoolctl import threadpool_limits

from compare_morgan_models import FOREST, FOREST_SETTINGS, forest_predictions
from compare_training_policies import (
    MEMBERSHIP, RECORDS, RIDGE_SETTINGS, ROOT, VERIFIED, evaluate_scheme,
    predict, read_assignments, read_cohorts, read_frozen, summarize_scheme, write_table,
)
from matched_comparison import MORGAN, REFERENCE, match_molecules, plot_comparison, report_comparisons
from molecular_similarity import FINGERPRINT, morgan_fingerprints

SPLIT_DIR = ROOT / "results/publication-splits-004"
FOLDS = SPLIT_DIR / "molecule_folds.csv"
SPLIT_SUMMARY = SPLIT_DIR / "summary.json"
FROZEN_MANIFEST = "54049ccd93f61c836f191bd200f65c20c09bdb1d5ecacfaa6b2728c6e8925b2f"
SCHEME_LABELS = {
    "publication_only": "Publication only",
    "publication_similarity_065": "Publication + similarity",
}
MODELS = (REFERENCE, MORGAN, FOREST)


def predict_models(training, evaluation, features):
    predictions = predict(training, evaluation, features)
    predictions[FOREST] = forest_predictions(training, evaluation, features)
    return predictions


def check_publication_separation(assignments, cohorts):
    for scheme, fold_by_molecule in assignments.items():
        for rows in cohorts.values():
            fold_by_doi = {}
            for row in rows:
                fold = fold_by_molecule[row["canonical_smiles"]]
                doi = row["measurement_doi"]
                if fold_by_doi.setdefault(doi, fold) != fold:
                    raise ValueError(f"Measurement DOI {doi} crosses folds in {scheme}.")


def load_publication_inputs():
    inputs, frozen = read_frozen(
        RECORDS, MEMBERSHIP, FOLDS, SPLIT_SUMMARY,
        expected_manifest=FROZEN_MANIFEST, protocol="004",
    )
    versions = {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "scikit_learn": sklearn_version}
    if (
        frozen["manifest_sha256"] != FROZEN_MANIFEST or frozen["development_source_partition"] != "train"
        or frozen["fingerprint"] != FINGERPRINT
        or any(frozen["software"][name] != version for name, version in versions.items())
    ):
        raise ValueError("Split metadata disagree with the locked development protocol.")

    cohorts = read_cohorts(RECORDS, MEMBERSHIP)
    folds = read_assignments(FOLDS, cohorts, frozen["n_folds"], schemes=SCHEME_LABELS)
    check_publication_separation(folds, cohorts)
    return inputs, versions, frozen, cohorts, folds


def run(output):
    inputs, versions, frozen, cohorts, folds = load_publication_inputs()
    molecules = sorted(folds["publication_only"])
    features = dict(zip(
        molecules, (np.asarray(fp, dtype=np.uint8) for fp in morgan_fingerprints(molecules)), strict=True,
    ))

    predictions = []
    molecule_errors = []
    model_results = {}
    with threadpool_limits(limits=1):
        for scheme in SCHEME_LABELS:
            rows, errors, by_fold = evaluate_scheme(
                scheme, folds[scheme], cohorts, features, frozen["schemes"][scheme]["folds"],
                predictor=predict_models,
            )
            predictions.extend(rows)
            molecule_errors.extend(errors)
            model_results[scheme] = summarize_scheme(
                errors, by_fold, frozen["verified_molecules"], models=MODELS,
            )

    paired = match_molecules(molecule_errors, molecule_errors, FOREST, "forest")
    summary = {
        "protocol": "publication-protocol-004",
        "input_sha256": inputs,
        "software": versions,
        "fingerprint": FINGERPRINT,
        "ridge_settings": RIDGE_SETTINGS,
        "forest_settings": FOREST_SETTINGS,
        "primary_scheme": "publication_only",
        "verified_records": len(cohorts[VERIFIED]),
        "verified_molecules": frozen["verified_molecules"],
        "results": report_comparisons(
            model_results, model_results, paired, FOREST, "forest", schemes=SCHEME_LABELS,
        ),
        "training_policy_contrasts": {scheme: result["paired"] for scheme, result in model_results.items()},
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "record_predictions.csv", predictions)
    write_table(output / "matched_molecule_errors.csv", paired)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_comparison(output / "publication_model_mae.png", summary["results"], "forest", "Morgan random forest",
                    "Morgan model error under publication holdout", scheme_labels=SCHEME_LABELS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/publication-models-004")
    run(parser.parse_args().output)
