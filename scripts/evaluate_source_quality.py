"""Evaluate targeted source-quality holds on the frozen publication splits."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import isclose, isfinite
from pathlib import Path
from statistics import mean

import numpy as np
from threadpoolctl import threadpool_limits

from compare_morgan_models import FOREST_SETTINGS
from compare_training_policies import (
    BROADER, COHORTS, RIDGE_SETTINGS, ROOT, VERIFIED, evaluate_scheme, hash_file, read_table, write_table,
)
from evaluate_publication_models import MODELS, SCHEME_LABELS, load_publication_inputs, predict_models
from molecular_similarity import FINGERPRINT, morgan_fingerprints

import matplotlib.pyplot as plt

ARCHIVE = ROOT / "results/publication-models-004"
EVIDENCE = ROOT / "data/curation/fold_source_review_010.tsv"
EXCLUSIONS = ROOT / "data/curation/source_quality_exclusions_011.tsv"
ARCHIVED_SHA256 = {
    "record_predictions.csv": "001aed88dbf35e344f7fd801b77321ef82018c4e86952fa3b17d0eda296821ee",
    "summary.json": "549d1db5647c7b092b927e0684cbb9933064df689a70dcb00694d31c445284fe",
}
ARM_IDS = {
    "all_three": {"94", "741", "870"},
    "confirmed_only": {"741", "870"},
}
MODEL_LABELS = dict(zip(MODELS, ("Weighted median", "Morgan ridge", "Morgan random forest"), strict=True))


def load_exclusions(cohorts, folds):
    with EVIDENCE.open(encoding="utf-8", newline="") as source:
        conflicts = {row["record_id"]: row for row in csv.DictReader(source, delimiter="\t")
                     if row["wavelength_status"] == "source_conflict"}
    with EXCLUSIONS.open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source, delimiter="\t"))
    decisions = {row["record_id"]: row for row in rows}
    confirmed = {row["record_id"] for row in rows if row["evidence_status"] == "confirmed_discrepancy"}
    if (len(rows) != len(decisions) or set(decisions) != set(conflicts)
            or set(decisions) != ARM_IDS["all_three"] or confirmed != ARM_IDS["confirmed_only"]):
        raise ValueError("Source conflict records disagree with protocol 011.")
    for cohort in cohorts.values():
        by_id = {row["upstream_id"]: row for row in cohort}
        for identity, decision in decisions.items():
            row = by_id[identity]
            if (row["measurement_doi"] != decision["measurement_doi"]
                    or decision["measurement_doi"] != conflicts[identity]["measurement_doi"]
                    or row["author_verified"] != "1"
                    or any(fold[row["canonical_smiles"]] != 4 for fold in folds.values())):
                raise ValueError(f"Source decision disagrees with saved cohort for record {identity}.")
    return decisions


def load_archived_predictions(inputs, versions, cohorts, folds):
    if any(hash_file(ARCHIVE / name) != digest for name, digest in ARCHIVED_SHA256.items()):
        raise ValueError("Archived results disagree with protocol 011.")
    summary = json.loads((ARCHIVE / "summary.json").read_text(encoding="utf-8"))
    expected_settings = {
        "input_sha256": inputs, "software": versions, "fingerprint": FINGERPRINT,
        "ridge_settings": RIDGE_SETTINGS, "forest_settings": FOREST_SETTINGS,
    }
    if any(summary[key] != value for key, value in expected_settings.items()):
        raise ValueError("Archived model settings disagree with the replay configuration.")
    rows = read_table(ARCHIVE / "record_predictions.csv")
    indexed = {(r["scheme"], r["candidate"], r["model"], r["record_id"]): r for r in rows}
    verified = {r["upstream_id"]: r for r in cohorts[VERIFIED]}
    expected_keys = {(s, c, m, i) for s in folds for c in COHORTS for m in MODELS for i in verified}
    if len(rows) != len(indexed) or set(indexed) != expected_keys:
        raise ValueError("Archived predictions must cover the full verified cohort exactly once per fit.")
    for (scheme, _, _, identity), row in indexed.items():
        record = verified[identity]
        actual = float(row["actual_ev"])
        predicted = float(row["predicted_ev"])
        error = float(row["absolute_error_ev"])
        if (record["canonical_smiles"] != row["canonical_smiles"] or record["measurement_doi"] != row["measurement_doi"]
                or folds[scheme][row["canonical_smiles"]] != int(row["fold"])
                or actual != record["energy_ev"] or not isfinite(predicted) or error != abs(actual - predicted)):
            raise ValueError(f"Invalid archived prediction for record {identity}.")
    return rows, indexed


def filter_cohorts(arm, excluded, cohorts, folds, decisions):
    retained = {}
    manifest = []
    for candidate, rows in cohorts.items():
        counts = Counter(row["canonical_smiles"] for row in rows if row["upstream_id"] not in excluded)
        kept = []
        for row in rows:
            identity = row["upstream_id"]
            smiles = row["canonical_smiles"]
            included = identity not in excluded
            weight = Fraction(1, counts[smiles]) if included else Fraction()
            if included:
                kept.append(row | {"weight": weight})
            manifest.append({
                "arm": arm, "candidate": candidate, "record_id": identity,
                "included": int(included), "eligible_for_evaluation": int(included and candidate == VERIFIED),
                "measurement_weight": str(weight), "canonical_smiles": smiles, "measurement_doi": row["measurement_doi"],
                **{f"{scheme}_fold": assignment[smiles] for scheme, assignment in folds.items()},
                "source_evidence_status": decisions.get(identity, {}).get("evidence_status", ""),
            })
        retained[candidate] = kept
    return retained, manifest


def fold_expectations(cohorts, assignment, frozen_folds):
    expected = []
    for info in frozen_folds:
        fold = info["fold"]
        evaluation = [row for row in cohorts[VERIFIED] if assignment[row["canonical_smiles"]] == fold]
        expected.append({
            "fold": fold, "evaluated_verified_rows": len(evaluation),
            "evaluated_verified_molecules": len({row["canonical_smiles"] for row in evaluation}),
            "verified_training_rows": len(cohorts[VERIFIED]) - len(evaluation),
            "broader_training_rows": sum(assignment[row["canonical_smiles"]] != fold for row in cohorts[BROADER]),
        })
    return expected


def molecule_errors(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["scheme"], row["candidate"], row["model"], int(row["fold"]), row["canonical_smiles"])].append(
            float(row["absolute_error_ev"])
        )
    return {key: mean(values) for key, values in grouped.items()}


def score_rows(arm, full, common, refitted):
    datasets = tuple(map(molecule_errors, (full, common, refitted)))
    grouped = []
    for data in datasets:
        groups = defaultdict(list)
        for (scheme, candidate, model, fold, _), error in data.items():
            groups[scheme, candidate, model, "all"].append(error)
            groups[scheme, candidate, model, fold].append(error)
        grouped.append(groups)
    if datasets[1].keys() != datasets[2].keys() or any(dataset.keys() != grouped[0].keys() for dataset in grouped):
        raise ValueError("Training impact requires matched retained evaluation records and folds.")
    scored = []
    for key, original_errors in grouped[0].items():
        scheme, candidate, model, fold = key
        original, rescore, refit = (mean(groups[key]) for groups in grouped)
        scored.append({
            "arm": arm, "scheme": scheme, "candidate": candidate, "model": model, "fold": fold,
            "original_evaluation_molecules": len(original_errors),
            "retained_evaluation_molecules": len(grouped[1][key]),
            "original_mae_ev": original, "retained_archived_mae_ev": rescore, "retained_refit_mae_ev": refit,
            "evaluation_exclusion_delta_ev": rescore - original,
            "retraining_delta_ev": refit - rescore, "total_delta_ev": refit - original,
        })
    return scored


def plot_broader_scores(path, pooled):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), sharex=True, sharey=True, layout="constrained")
    fig.suptitle("Broader training after holding out three flagged records", fontsize=15, fontweight="bold")
    for ax, (scheme, label) in zip(axes, SCHEME_LABELS.items(), strict=True):
        selected = {row["model"]: row for row in pooled if row["arm"] == "all_three"
                    and row["scheme"] == scheme and row["candidate"] == BROADER}
        for field, legend, marker, color, offset in (
            ("evaluation_exclusion_delta_ev", "Evaluation exclusion", "o", "#006b74", -0.17),
            ("retraining_delta_ev", "Retraining", "s", "#a54a32", 0),
            ("total_delta_ev", "Total", "D", "#363450", 0.17),
        ):
            ax.scatter([selected[model][field] for model in MODELS],
                       np.arange(len(MODELS)) + offset, marker=marker, color=color, label=legend, zorder=3)
        ax.axvline(0, color="#555555", linewidth=1, linestyle="--")
        ax.set_title(label, loc="left", fontsize=11)
        ax.set_yticks(range(len(MODELS)), MODEL_LABELS.values())
        ax.set_xlabel("Change in molecule-weighted MAE (eV)", fontsize=10)
        ax.grid(axis="x", alpha=0.22)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=3, frameon=False)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def run(output):
    inputs, versions, frozen, cohorts, folds = load_publication_inputs()
    decisions = load_exclusions(cohorts, folds)
    archived, indexed = load_archived_predictions(inputs, versions, cohorts, folds)
    molecules = sorted(folds["publication_only"])
    features = dict(zip(
        molecules, (np.asarray(fp, dtype=np.uint8) for fp in morgan_fingerprints(molecules)), strict=True,
    ))
    manifest = []
    predictions = []
    scores = []
    sizes = {}
    with threadpool_limits(limits=1):
        for arm, excluded in ARM_IDS.items():
            retained, rows = filter_cohorts(arm, excluded, cohorts, folds, decisions)
            manifest.extend(rows)
            common = [row for row in archived if row["record_id"] not in excluded]
            refitted = []
            for scheme, assignment in folds.items():
                expected = fold_expectations(retained, assignment, frozen["schemes"][scheme]["folds"])
                fit_rows, _, _ = evaluate_scheme(scheme, assignment, retained, features, expected,
                                                predictor=predict_models)
                refitted.extend(fit_rows)
            fit_keys = {(row["scheme"], row["candidate"], row["model"], row["record_id"]) for row in refitted}
            if len(fit_keys) != len(refitted) or fit_keys != {key for key in indexed if key[-1] not in excluded}:
                raise ValueError(f"Refitted predictions disagree with the matched retained set for {arm}.")
            for row in refitted:
                key = row["scheme"], row["candidate"], row["model"], row["record_id"]
                baseline = float(indexed[key]["predicted_ev"])
                if row["fold"] == 4 and not isclose(row["predicted_ev"], baseline, rel_tol=0, abs_tol=1e-12):
                    raise ValueError("Training is identical in fold 4, so its predictions must replay.")
                predictions.append({"arm": arm, **row, "archived_predicted_ev": baseline})
            scores.extend(score_rows(arm, archived, common, refitted))
            sizes[arm] = {
                "held_record_ids": sorted(excluded, key=int),
                "broader_records": len(retained[BROADER]),
                "verified_records": len(retained[VERIFIED]),
                "verified_molecules": len({row["canonical_smiles"] for row in retained[VERIFIED]}),
            }

    pooled = [row for row in scores if row["fold"] == "all"]
    by_fold = [row for row in scores if row["fold"] != "all"]
    summary = {
        "protocol": "source-quality-protocol-011",
        "input_sha256": inputs | {p.name: hash_file(p) for p in (EVIDENCE, EXCLUSIONS)},
        "archived_result_sha256": ARCHIVED_SHA256,
        "software": versions, "fingerprint": FINGERPRINT,
        "ridge_settings": RIDGE_SETTINGS, "forest_settings": FOREST_SETTINGS,
        "arms": sizes,
        "pooled_scores": pooled,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "cohort_manifest.csv", manifest)
    write_table(output / "retained_predictions.csv", predictions)
    write_table(output / "pooled_scores.csv", pooled)
    write_table(output / "fold_scores.csv", by_fold)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_broader_scores(output / "broader_training_sensitivity.png", pooled)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/source-quality-011")
    run(parser.parse_args().output)
