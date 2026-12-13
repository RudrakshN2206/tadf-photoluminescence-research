"""Isolate the change from excluding the DI-PI solvent conflict after study 011."""

import argparse
import json
from math import isclose, isfinite
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from compare_morgan_models import FOREST_SETTINGS
from compare_training_policies import BROADER, RIDGE_SETTINGS, ROOT, VERIFIED, evaluate_scheme, hash_file, read_table, write_table
from evaluate_publication_models import MODELS, SCHEME_LABELS, load_publication_inputs, predict_models
from evaluate_source_quality import MODEL_LABELS, filter_cohorts, fold_expectations, score_rows
from molecular_similarity import FINGERPRINT, morgan_fingerprints

import matplotlib.pyplot as plt

BASELINE = ROOT / "results/source-quality-011"
UPDATED = ROOT / "results/emitter-measurement-013"
PROTOCOL = ROOT / "docs/source-quality-protocol-014.md"
HELD = "358"
ARM = "di_pi_hold"
BASELINE_ARM = "all_three"
TOLERANCE = 1e-12
FROZEN_SHA256 = {
    BASELINE / "retained_predictions.csv": "bae996920b81be1301c22715ba9a57dc74b6b7ee718ac14216a26f2d85126431",
    BASELINE / "cohort_manifest.csv": "5417f895991153663776f3e41313c5ce63ded00ae68af9b33bdbcc48ee5403c1",
    BASELINE / "pooled_scores.csv": "384479ae602557456a6ce461c9863c2324540d712afde92e5c41022211a2413c",
    BASELINE / "summary.json": "cf7a8da23981bce765888908bffdde70b20e38734109312ab8789a6d1c9f39ba",
    UPDATED / "cohort_manifest.csv": "a6ab4d116ca8ace7d35ab5c20132724d04f50323d319dd95e698edcb8803b00b",
    UPDATED / "source_holds.csv": "c013455301e672844de9f15995b1a80c87f0d84631f5449a0fa20049ef179dc8",
}


def compare_manifest(expected, path, arm):
    """Verify every inclusion, weight and frozen assignment before reusing a cohort."""
    actual = [row for row in read_table(path) if row["arm"] == arm]
    expected_rows = {(r["candidate"], r["record_id"]): r for r in expected}
    if len(actual) != len(expected_rows) or {(r["candidate"], r["record_id"]) for r in actual} != expected_rows.keys():
        raise ValueError(f"Incomplete {arm} membership.")
    for row in actual:
        target = expected_rows[row["candidate"], row["record_id"]]
        if any(row[field] != str(value) for field, value in target.items()):
            raise ValueError(f"Unexpected membership for {arm} record {row['record_id']}.")


def prediction_key(row):
    return row["scheme"], row["model"], row["record_id"]


def load_baseline(cohorts, folds, versions, inputs):
    archive = json.loads((BASELINE / "summary.json").read_text(encoding="utf-8"))
    settings = {"software": versions, "fingerprint": FINGERPRINT, "ridge_settings": RIDGE_SETTINGS,
                "forest_settings": FOREST_SETTINGS}
    if (any(archive[name] != value for name, value in settings.items())
            or any(archive["input_sha256"][name] != value for name, value in inputs.items())):
        raise ValueError("Archived 011 settings differ from the requested replay.")
    rows = [row for row in read_table(BASELINE / "retained_predictions.csv")
            if row["arm"] == BASELINE_ARM and row["candidate"] == BROADER]
    expected = {r["upstream_id"]: r for r in cohorts[VERIFIED]}
    keys = {(scheme, model, identity) for scheme in folds for model in MODELS for identity in expected}
    indexed = {prediction_key(row): row for row in rows}
    if len(rows) != len(indexed) or indexed.keys() != keys:
        raise ValueError("Archived predictions must cover every expected scheme, model and evaluation row.")
    for row in rows:
        record = expected[row["record_id"]]
        molecule = record["canonical_smiles"]
        estimate = float(row["predicted_ev"])
        if (row["canonical_smiles"] != molecule or row["measurement_doi"] != record["measurement_doi"]
                or int(row["fold"]) != folds[row["scheme"]][molecule] or not isfinite(estimate)
                or float(row["actual_ev"]) != record["energy_ev"]
                or float(row["absolute_error_ev"]) != abs(estimate - record["energy_ev"])):
            raise ValueError(f"Inconsistent archived prediction for {row['record_id']}.")
    return rows


def refit_predictions(retained, frozen, folds):
    molecules = sorted(folds["publication_only"])
    features = dict(zip(molecules, (np.asarray(fp, dtype=np.uint8) for fp in morgan_fingerprints(molecules)), strict=True))
    with threadpool_limits(limits=1):
        for scheme, assignments in folds.items():
            expected = fold_expectations(retained, assignments, frozen["schemes"][scheme]["folds"])
            predictions, _, _ = evaluate_scheme(scheme, assignments, retained, features, expected,
                                                predictor=predict_models, training_candidates=(BROADER,))
            yield from predictions


def plot_pooled_change(path, pooled):
    figure, axes = plt.subplots(1, 2, figsize=(10.2, 3.8), sharex=True, sharey=True)
    figure.subplots_adjust(left=0.20, right=0.975, top=0.79, bottom=0.25, wspace=0.11)
    figure.suptitle("Effect of withholding the DI-PI record", fontsize=15, fontweight="bold", y=0.95)
    positions = np.arange(len(MODELS))
    for ax, (scheme, label) in zip(axes, SCHEME_LABELS.items(), strict=True):
        rows = {row["model"]: row for row in pooled if row["scheme"] == scheme}
        for field, series, color, marker, offset in (
            ("evaluation_exclusion_delta_ev", "Evaluation exclusion", "#006b74", "o", -0.20),
            ("retraining_delta_ev", "Retraining", "#a54a32", "s", 0.0),
            ("total_delta_ev", "Total", "#363450", "D", 0.20),
        ):
            ax.scatter([1000 * rows[model][field] for model in MODELS], positions + offset,
                       label=series, color=color, marker=marker, s=42, zorder=3)
        ax.axvline(0, color="#777777", linewidth=1, linestyle="--")
        ax.set_title(label, loc="left", fontsize=11, fontweight="bold")
        ax.set_yticks(positions, [MODEL_LABELS[model] for model in MODELS])
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", color="#dddddd", linewidth=0.7)
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].invert_yaxis()
    figure.supxlabel("Change in molecule-weighted MAE (meV)", y=0.12)
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncols=3, frameon=False)
    figure.savefig(path, dpi=180, facecolor="white")
    plt.close(figure)


def run(output):
    if any(hash_file(path) != expected for path, expected in FROZEN_SHA256.items()):
        raise ValueError("An input differs from the archived 011 or frozen 013 artifact.")
    inputs, versions, frozen, cohorts, folds = load_publication_inputs()
    decisions = {row["record_id"]: row for row in read_table(UPDATED / "source_holds.csv")}
    if decisions.keys() != {"94", HELD, "741", "870"} or decisions[HELD]["evidence_status"] != "confirmed_discrepancy":
        raise ValueError("Review 013 must add exactly the DI-PI solvent hold.")
    previous_decisions = {identity: row for identity, row in decisions.items() if identity != HELD}
    baseline, baseline_manifest = filter_cohorts(BASELINE_ARM, set(previous_decisions), cohorts, folds, previous_decisions)
    retained, updated_manifest = filter_cohorts("review_013_holds", set(decisions), cohorts, folds, decisions)
    compare_manifest(baseline_manifest, BASELINE / "cohort_manifest.csv", BASELINE_ARM)
    compare_manifest(updated_manifest, UPDATED / "cohort_manifest.csv", "review_013_holds")
    held_record = next(row for row in baseline[VERIFIED] if row["upstream_id"] == HELD)
    held_folds = {scheme: assignments[held_record["canonical_smiles"]] for scheme, assignments in folds.items()}
    archived = load_baseline(baseline, folds, versions, inputs)
    held_predictions = [row for row in archived if row["record_id"] == HELD]
    common = [row for row in archived if row["record_id"] != HELD]
    by_key = {prediction_key(row): row for row in common}
    refitted = list(refit_predictions(retained, frozen, folds))
    if len(refitted) != len(common) or {prediction_key(row) for row in refitted} != by_key.keys():
        raise ValueError("The two fits have different matched evaluation rows.")

    paired = []
    for row in refitted:
        previous = by_key[prediction_key(row)]
        for field in ("actual_ev", "fold"):
            if row[field] != float(previous[field]):
                raise ValueError(f"Matched evaluation row differs for {row['record_id']}.")
        for field in ("canonical_smiles", "measurement_doi"):
            if row[field] != previous[field]:
                raise ValueError(f"Matched evaluation molecule differs for {row['record_id']}.")
        baseline_prediction = float(previous["predicted_ev"])
        if row["fold"] == held_folds[row["scheme"]] and not isclose(
            row["predicted_ev"], baseline_prediction, abs_tol=TOLERANCE, rel_tol=0,
        ):
            raise ValueError("The DI-PI evaluation fold must replay because its training data are identical.")
        paired.append(row | {"review_011_predicted_ev": baseline_prediction,
                             "review_011_absolute_error_ev": float(previous["absolute_error_ev"])})

    scores = score_rows(ARM, archived, common, refitted)
    pooled = [row for row in scores if row["fold"] == "all"]
    baseline_scores = {(row["scheme"], row["model"]): float(row["retained_refit_mae_ev"])
                       for row in read_table(BASELINE / "pooled_scores.csv")
                       if row["arm"] == BASELINE_ARM and row["candidate"] == BROADER}
    for row in pooled:
        if not isclose(row["original_mae_ev"], baseline_scores[row["scheme"], row["model"]],
                       abs_tol=TOLERANCE, rel_tol=0):
            raise ValueError("Archived pooled score could not be reproduced.")

    summary = {
        "protocol": PROTOCOL.stem,
        "baseline": "source-quality-011/all_three",
        "training_policy": BROADER,
        "updated_membership": "emitter-measurement-013/review_013_holds",
        "held_record_id": HELD,
        "held_evaluation_folds": held_folds,
        "training_pool_records_before": len(baseline[BROADER]),
        "training_pool_records_after": len(retained[BROADER]),
        "verified_evaluation_records_before": len(baseline[VERIFIED]),
        "verified_evaluation_records_after": len(retained[VERIFIED]),
        "frozen_cohort_input_sha256": inputs,
        "input_sha256": {str(path.relative_to(ROOT)): hash_file(path) for path in (*FROZEN_SHA256, PROTOCOL)},
        "software": versions, "fingerprint": FINGERPRINT, "ridge_settings": RIDGE_SETTINGS,
        "forest_settings": FOREST_SETTINGS,
        "pooled_scores": pooled,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "retained_predictions.csv", paired)
    write_table(output / "held_record_predictions_011.csv", held_predictions)
    write_table(output / "pooled_scores.csv", pooled)
    write_table(output / "fold_scores.csv", [row for row in scores if row["fold"] != "all"])
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_pooled_change(output / "di_pi_hold_effect.png", pooled)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/source-quality-014")
    run(parser.parse_args().output)
