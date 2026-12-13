"""Evaluate fixed residual prediction intervals with disjoint calibration folds."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import ceil
from pathlib import Path
from statistics import mean, median

import numpy as np
from threadpoolctl import threadpool_limits

from compare_training_policies import BROADER, ROOT, VERIFIED, write_table
from evaluate_publication_models import (
    FOREST, MORGAN, SCHEME_LABELS, load_publication_inputs, predict_models,
)
from molecular_similarity import FINGERPRINT, morgan_fingerprints, similarity_matrix

import matplotlib.pyplot as plt

NOMINAL = Fraction(9, 10)
MODELS = (MORGAN, FOREST)
SIMILARITY_BANDS = ((0.0, 0.45), (0.45, 0.60), (0.60, 1.0))


def divide_roles(cohorts, fold_by_molecule, evaluation_fold, calibration_fold):
    roles = {"training": [], "calibration": [], "evaluation": []}
    for row in cohorts[BROADER]:
        fold = fold_by_molecule[row["canonical_smiles"]]
        if fold != evaluation_fold and fold != calibration_fold:
            roles["training"].append(row)
    for row in cohorts[VERIFIED]:
        fold = fold_by_molecule[row["canonical_smiles"]]
        if fold == calibration_fold:
            roles["calibration"].append(row)
        if fold == evaluation_fold:
            roles["evaluation"].append(row)
    for first, second in combinations(roles.values(), 2):
        for key in ("canonical_smiles", "measurement_doi"):
            if {row[key] for row in first} & {row[key] for row in second}:
                raise ValueError(f"Cross-role {key} overlap.")
    return roles


def conformity_scores(records, predictions):
    residuals = defaultdict(list)
    for row, prediction in zip(records, predictions, strict=True):
        residuals[row["canonical_smiles"]].append(abs(row["energy_ev"] - float(prediction)))
    return {molecule: max(errors) for molecule, errors in residuals.items()}


def make_intervals(base, records, predictions, radius, nearest):
    evaluation_rows = []
    grouped = defaultdict(list)
    for row, predicted in zip(records, predictions, strict=True):
        value = float(predicted)
        lower, upper = value - radius, value + radius
        molecule = row["canonical_smiles"]
        result = base | {
            "canonical_smiles": molecule,
            "record_id": row["upstream_id"],
            "measurement_doi": row["measurement_doi"],
            "measured_ev": row["energy_ev"],
            "predicted_ev": value,
            "lower_ev": lower,
            "upper_ev": upper,
            "width_ev": 2 * radius,
            "covered": int(lower <= row["energy_ev"] <= upper),
            "nearest_training_tanimoto": nearest[molecule],
        }
        evaluation_rows.append(result)
        grouped[molecule].append(result)
    molecule_rows = [
        base | {
            "canonical_smiles": molecule,
            "verified_records": len(items),
            "covered_records": sum(item["covered"] for item in items),
            "all_records_covered": int(all(item["covered"] for item in items)),
            "width_ev": 2 * radius,
            "nearest_training_tanimoto": nearest[molecule],
        }
        for molecule, items in sorted(grouped.items())
    ]
    return evaluation_rows, molecule_rows


def stats(rows):
    records = sum(row["verified_records"] for row in rows)
    covered = sum(row["all_records_covered"] for row in rows)
    return {
        "molecules": len(rows),
        "molecules_covered": covered,
        "molecule_coverage": covered / len(rows) if rows else None,
        "verified_records": records,
        "verified_records_covered": sum(row["covered_records"] for row in rows),
        "record_coverage": sum(row["covered_records"] for row in rows) / records if records else None,
        "mean_width_ev": mean(row["width_ev"] for row in rows) if rows else None,
        "median_width_ev": median(row["width_ev"] for row in rows) if rows else None,
    }


def check_coverage(molecule_rows, n_verified, models=MODELS):
    results = {}
    for scheme in SCHEME_LABELS:
        by_model = {}
        for model in models:
            chosen = [row for row in molecule_rows if row["scheme"] == scheme and row["model"] == model]
            if len(chosen) != n_verified or len({row["canonical_smiles"] for row in chosen}) != n_verified:
                raise ValueError("Each verified molecule must be scored once per scheme and model.")
            by_model[model] = stats(chosen) | {
                "similarity_bands": [
                    {"lower": low, "upper": high} | stats([
                        row for row in chosen
                        if low <= row["nearest_training_tanimoto"]
                        and (row["nearest_training_tanimoto"] < high or high == 1.0)
                    ])
                    for low, high in SIMILARITY_BANDS
                ],
            }
        results[scheme] = by_model
    return results


def plot_intervals(path, results):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), sharey=True, layout="constrained")
    fig.suptitle("Coverage and width of nominal 90% prediction intervals", fontsize=15, fontweight="bold")
    labels = list(SCHEME_LABELS.values())
    y = np.arange(len(labels))
    for model, label, color, offset in (
        (MORGAN, "Morgan ridge", "#00767a", -0.12),
        (FOREST, "Morgan random forest", "#ae4e30", 0.12),
    ):
        selected = [results[scheme][model] for scheme in SCHEME_LABELS]
        axes[0].scatter([100 * row["molecule_coverage"] for row in selected], y + offset,
                        color=color, s=58, label=label)
        axes[1].scatter([row["mean_width_ev"] for row in selected], y + offset, color=color, s=58)
    axes[0].axvline(90, color="#59636d", linestyle="--", linewidth=1)
    axes[0].set_xlabel("Verified molecules covered (%)")
    lowest_coverage = min(row["molecule_coverage"] for models in results.values() for row in models.values())
    axes[0].set_xlim(min(80, 100 * lowest_coverage - 5), 102)
    axes[1].set_xlabel("Mean interval width (eV)")
    max_width = max(row["mean_width_ev"] for models in results.values() for row in models.values())
    axes[1].set_xlim(0, max_width * 1.12)
    for ax in axes:
        ax.set_yticks(y, labels)
        ax.grid(axis="x", alpha=0.22)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(1.45, -0.45)
    handles, legend = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend, loc="outside lower center", ncols=2, frameon=False)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def run(output):
    inputs, versions, frozen, cohorts, assignments = load_publication_inputs()
    molecules = sorted(assignments["publication_only"])
    fingerprints = morgan_fingerprints(molecules)
    features = dict(zip(
        molecules, (np.asarray(fp, dtype=np.uint8) for fp in fingerprints), strict=True,
    ))
    similarities = similarity_matrix(molecules)
    index = {molecule: position for position, molecule in enumerate(molecules)}
    record_rows = []
    molecule_rows = []
    calibration_rows = []
    fold_metrics = []
    with threadpool_limits(limits=1):
        for scheme, fold_by_molecule in assignments.items():
            for evaluation_fold in range(1, frozen["n_folds"] + 1):
                calibration_fold = evaluation_fold % frozen["n_folds"] + 1
                roles = divide_roles(cohorts, fold_by_molecule, evaluation_fold, calibration_fold)
                calibration, evaluation = roles["calibration"], roles["evaluation"]
                training = roles["training"]
                train_molecules = {row["canonical_smiles"] for row in training}
                evaluated = {row["canonical_smiles"] for row in evaluation}
                train_indices = [index[value] for value in sorted(train_molecules)]
                nearest = {
                    value: float(similarities[index[value], train_indices].max()) for value in evaluated
                }

                # Concatenate records so each model is fitted exactly once for this three-way split.
                estimates = predict_models(training, calibration + evaluation, features)
                for model in MODELS:
                    predictions = estimates[model]
                    if not np.isfinite(predictions).all():
                        raise ValueError("A fitted model produced non-finite predictions.")
                    scores = conformity_scores(calibration, predictions[:len(calibration)])
                    rank = ceil((len(scores) + 1) * NOMINAL)
                    if rank > len(scores):
                        raise ValueError("Frozen calibration is too small for a finite 90% interval.")
                    radius = sorted(scores.values())[rank - 1]
                    base = {
                        "scheme": scheme, "model": model, "evaluation_fold": evaluation_fold,
                        "calibration_fold": calibration_fold,
                    }
                    calibration_rows.extend(
                        base | {"canonical_smiles": molecule, "max_abs_residual_ev": score}
                        for molecule, score in sorted(scores.items())
                    )
                    records_out, molecules_out = make_intervals(
                        base, evaluation, predictions[len(calibration):], radius, nearest,
                    )
                    record_rows.extend(records_out)
                    molecule_rows.extend(molecules_out)
                    fold_metrics.append(base | {
                        "training_molecules": len(train_molecules),
                        "training_records": len(training),
                        "calibration_molecules": len(scores),
                        "calibration_records": len(calibration),
                        "calibration_rank": rank,
                        "interval_radius_ev": radius,
                    } | stats(molecules_out))

    results = check_coverage(molecule_rows, frozen["verified_molecules"])
    summary = {
        "protocol": "interval-protocol-005",
        "input_sha256": inputs,
        "software": versions,
        "fingerprint": FINGERPRINT,
        "training_policy": BROADER,
        "nominal_coverage": float(NOMINAL),
        "results": results,
        "folds": fold_metrics,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "calibration_scores.csv", calibration_rows)
    write_table(output / "record_intervals.csv", record_rows)
    write_table(output / "molecule_intervals.csv", molecule_rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_intervals(output / "interval_coverage_width.png", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/prediction-intervals-005")
    run(parser.parse_args().output)
