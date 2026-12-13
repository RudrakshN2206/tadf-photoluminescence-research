"""Run the fixed toluene training-policy comparison from protocol 001."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import mean, stdev

import matplotlib
import numpy as np
from rdkit import rdBase
from sklearn import __version__ as sklearn_version
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits

from molecular_similarity import FINGERPRINT, morgan_fingerprints

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RECORDS = ROOT / "results/audit-001/published_records.csv"
MEMBERSHIP = ROOT / "results/cohorts-001/membership.csv"
FOLD_DIR = ROOT / "results/development-splits-001"
FOLDS = FOLD_DIR / "molecule_folds.csv"
SPLIT_SUMMARY = FOLD_DIR / "summary.json"
FROZEN_FOLDS_SHA256 = "09c723d1dd4e3742973a253297f027cda0da7040e9dc36ddeaf80c8deb21ba73"
TOLUENE = "Cc1ccccc1"
VERIFIED = "verified_toluene"
BROADER = "broader_toluene"
COHORTS = (VERIFIED, BROADER)
MODELS = ("weighted_median", "morgan_ridge")
PRIMARY = "similarity_065"
SCHEMES = (PRIMARY, "random_molecule", "similarity_060", "similarity_070")
RIDGE_SETTINGS = {"alpha": 1.0, "solver": "lsqr", "fit_intercept": True}


def read_table(path):
    with path.open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_cohorts(records_path, membership_path):
    records = {}
    membership = {candidate: {} for candidate in COHORTS}
    for item in read_table(membership_path):
        if item["candidate"] in COHORTS and item["partition"] == "train":
            cohort = membership[item["candidate"]]
            record_id = item["record_id"]
            if record_id in cohort:
                raise ValueError(f"Duplicate membership for {record_id}.")
            cohort[record_id] = item
    for row in read_table(records_path):
        record_id = row["upstream_id"]
        if record_id not in membership[BROADER]:
            continue
        if record_id in records or row["source_split"] != "train" or row["solvent_smiles"] != TOLUENE:
            raise ValueError(f"Inconsistent published training record {record_id}.")
        row["energy_ev"] = float(row["energy_ev"])
        if not math.isfinite(row["energy_ev"]) or row["energy_ev"] <= 0:
            raise ValueError(f"Invalid energy for {record_id}.")
        records[record_id] = row
    if set(records) != set(membership[BROADER]):
        raise ValueError("Published rows do not cover broader training membership.")
    if {key for key, row in records.items() if row["author_verified"] == "1"} != set(membership[VERIFIED]):
        raise ValueError("Verified cohort does not match the published author flags.")

    cohorts = {}
    for candidate, selected in membership.items():
        counts = Counter(records[record_id]["canonical_smiles"] for record_id in selected)
        rows = []
        for record_id, member in selected.items():
            row = records[record_id]
            weight = Fraction(1, counts[row["canonical_smiles"]])
            if not math.isclose(float(weight), float(member["measurement_weight"])):
                raise ValueError(f"Frozen cohort weight disagrees for record {record_id}.")
            rows.append(row | {"weight": weight, "measurement_doi": member["measurement_doi"]})
        cohorts[candidate] = rows
    return cohorts


def read_assignments(fold_path, cohorts, fold_count, schemes=SCHEMES):
    broader = {row["canonical_smiles"] for row in cohorts[BROADER]}
    verified = {row["canonical_smiles"] for row in cohorts[VERIFIED]}
    assignments = {scheme: {} for scheme in schemes}
    for row in read_table(fold_path):
        by_molecule = assignments[row["scheme"]]
        smiles = row["canonical_smiles"]
        if smiles in by_molecule or int(smiles in verified) != int(row["has_verified_label"]):
            raise ValueError("Duplicate or inconsistent fold row.")
        by_molecule[smiles] = int(row["held_out_fold"])
    for scheme, by_molecule in assignments.items():
        if set(by_molecule) != broader or set(by_molecule.values()) != set(range(1, fold_count + 1)):
            raise ValueError(f"The {scheme} manifest does not cover the expected molecules and folds.")
    return assignments


def weighted_median(rows):
    half_weight = sum(row["weight"] for row in rows) / 2
    cumulative = Fraction()
    for row in sorted(rows, key=lambda item: item["energy_ev"]):
        cumulative += row["weight"]
        if cumulative >= half_weight:
            return row["energy_ev"]
    raise ValueError("Weighted median requires a nonempty training fold.")


def fit_morgan_ridge(training, features):
    model = Ridge(**RIDGE_SETTINGS)
    model.fit(
        np.stack([features[row["canonical_smiles"]] for row in training]),
        np.array([row["energy_ev"] for row in training]),
        sample_weight=np.array([float(row["weight"]) for row in training]),
    )
    return model


def predict(training, evaluation, features):
    model = fit_morgan_ridge(training, features)
    return {
        "weighted_median": np.full(len(evaluation), weighted_median(training)),
        "morgan_ridge": model.predict(np.stack([features[row["canonical_smiles"]] for row in evaluation])),
    }


def evaluate_scheme(scheme, assignments, cohorts, features, expected_folds,
                    predictor=predict, ridge_model="morgan_ridge", *, training_candidates=None):
    if training_candidates is None:
        training_candidates = cohorts.keys()
    predictions = []
    molecule_rows = []
    fold_returns = []
    for info in expected_folds:
        fold = info["fold"]
        evaluation = [row for row in cohorts[VERIFIED] if assignments[row["canonical_smiles"]] == fold]
        fold_return = {
            "fold": fold, "verified_molecules": len({row["canonical_smiles"] for row in evaluation}),
            "verified_rows": len(evaluation), "cohorts": {},
        }
        if (fold_return["verified_rows"], fold_return["verified_molecules"]) != (
            info["evaluated_verified_rows"], info["evaluated_verified_molecules"]
        ):
            raise ValueError(f"Frozen fold evaluation counts disagree for {scheme}, fold {fold}.")
        for candidate in training_candidates:
            rows = cohorts[candidate]
            training = [row for row in rows if assignments[row["canonical_smiles"]] != fold]
            count_field = "verified_training_rows" if candidate == VERIFIED else "broader_training_rows"
            if len(training) != info[count_field]:
                raise ValueError(f"Frozen {candidate} training count disagrees for {scheme}, fold {fold}.")
            results = predictor(training, evaluation, features)
            fold_result = {"training_rows": len(training), "mae_ev": {}}
            for model, estimates in results.items():
                if not np.isfinite(estimates).all():
                    raise ValueError(f"Non-finite {model} predictions in {scheme}, fold {fold}.")
                per_molecule = defaultdict(list)
                for row, estimate in zip(evaluation, estimates, strict=True):
                    estimate = float(estimate)
                    error = abs(estimate - row["energy_ev"])
                    smiles = row["canonical_smiles"]
                    per_molecule[smiles].append(error)
                    predictions.append({
                        "scheme": scheme, "fold": fold, "candidate": candidate, "model": model,
                        "record_id": row["upstream_id"], "canonical_smiles": smiles,
                        "measurement_doi": row["measurement_doi"], "actual_ev": row["energy_ev"],
                        "predicted_ev": estimate, "absolute_error_ev": error,
                    })
                for smiles, errors in sorted(per_molecule.items()):
                    molecule_rows.append({
                        "scheme": scheme, "fold": fold, "candidate": candidate, "model": model,
                        "canonical_smiles": smiles, "verified_rows": len(errors),
                        "mae_ev": mean(errors),
                    })
                fold_result["mae_ev"][model] = mean(mean(errors) for errors in per_molecule.values())
            fold_return["cohorts"][candidate] = fold_result
        if BROADER in fold_return["cohorts"] and VERIFIED in fold_return["cohorts"]:
            fold_return["ridge_broader_minus_verified_mae_ev"] = (
                fold_return["cohorts"][BROADER]["mae_ev"][ridge_model]
                - fold_return["cohorts"][VERIFIED]["mae_ev"][ridge_model]
            )
        fold_returns.append(fold_return)
    return predictions, molecule_rows, fold_returns


def summarize_scheme(molecule_rows, folds, expected_molecules, models=MODELS):
    pooled = {}
    paired = {}
    for model in models:
        errors = {}
        for candidate in COHORTS:
            rows = [row for row in molecule_rows if row["model"] == model and row["candidate"] == candidate]
            errors[candidate] = {row["canonical_smiles"]: row["mae_ev"] for row in rows}
            if len(errors[candidate]) != len(rows) or len(rows) != expected_molecules:
                raise ValueError("Pooled result must score each verified molecule exactly once.")
            fold_maes = [row["cohorts"][candidate]["mae_ev"][model] for row in folds]
            pooled.setdefault(candidate, {})[model] = {
                "mae_ev": mean(errors[candidate].values()),
                "fold_mae_min_ev": min(fold_maes),
                "fold_mae_max_ev": max(fold_maes),
                "fold_mae_sample_sd_ev": stdev(fold_maes),
            }
        if errors[VERIFIED].keys() != errors[BROADER].keys():
            raise ValueError("Comparison must score identical verified molecules.")
        delta = [errors[BROADER][key] - value for key, value in errors[VERIFIED].items()]
        paired[model] = {
            "broader_minus_verified_mae_ev": mean(delta),
            "broader_lower_error_n": sum(item < 0 for item in delta),
            "broader_higher_error_n": sum(item > 0 for item in delta),
            "equal_error_n": sum(item == 0 for item in delta),
        }
    return {"pooled_molecule_weighted": pooled, "paired": paired, "folds": folds}


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_ridge_differences(path, results):
    labels = {
        PRIMARY: "Similarity 0.65 (primary)",
        "random_molecule": "Random molecules",
        "similarity_060": "Similarity 0.60",
        "similarity_070": "Similarity 0.70",
    }
    fig, ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
    fig.suptitle("Broader training reduced pooled ridge error", fontsize=16, fontweight="bold")
    ax.set_title("All schemes scored the same 118 verified molecules", loc="left", fontsize=10)
    for index, scheme in enumerate(SCHEMES):
        data = results[scheme]
        fold_deltas = [fold["ridge_broader_minus_verified_mae_ev"] for fold in data["folds"]]
        pooled = data["paired"]["morgan_ridge"]["broader_minus_verified_mae_ev"]
        color = "#00767a" if scheme == PRIMARY else "#536b80"
        ax.scatter(fold_deltas, index + np.linspace(-0.12, 0.12, len(fold_deltas)),
                   color=color, alpha=0.58, s=23, zorder=2,
                   label="Individual folds" if index == 0 else None)
        ax.scatter(pooled, index, marker="D", facecolor=color, edgecolor="white", s=76, zorder=3,
                   label="Pooled, molecule-weighted" if index == 0 else None)

    ax.axvline(0, color="#292929", linewidth=1, linestyle="--")
    ax.set_yticks(range(len(SCHEMES)), [labels[key] for key in SCHEMES])
    ax.invert_yaxis()
    ax.set_xlabel("MAE difference (eV), broader minus verified-only training")
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncols=2, frameon=False, fontsize=9)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def read_frozen(records_path, membership_path, folds_path, split_summary_path, *,
                expected_manifest=FROZEN_FOLDS_SHA256, protocol="001"):
    inputs = {path.name: hash_file(path) for path in (records_path, membership_path, folds_path, split_summary_path)}
    frozen = json.loads(split_summary_path.read_text(encoding="utf-8"))
    if inputs[folds_path.name] != expected_manifest or any(
        inputs.get(key) != value for key, value in frozen["input_sha256"].items()
    ):
        raise ValueError(f"Input hashes disagree with protocol {protocol}. Freeze a new protocol before scoring.")
    return inputs, frozen


def run(records_path, membership_path, folds_path, split_summary_path, output):
    inputs, frozen = read_frozen(records_path, membership_path, folds_path, split_summary_path)
    cohorts = read_cohorts(records_path, membership_path)
    folds = read_assignments(folds_path, cohorts, frozen["n_folds"])
    molecules = sorted(folds[PRIMARY])
    features = dict(zip(molecules, (np.asarray(fp, dtype=np.uint8) for fp in morgan_fingerprints(molecules)),
                        strict=True))
    predictions = []
    molecule_errors = []
    results = {}
    # One numerical thread keeps the locked linear solve reproducible on the recorded environment.
    with threadpool_limits(limits=1):
        for scheme in SCHEMES:
            rows, errors, by_fold = evaluate_scheme(
                scheme, folds[scheme], cohorts, features, frozen["schemes"][scheme]["folds"]
            )
            predictions.extend(rows)
            molecule_errors.extend(errors)
            results[scheme] = summarize_scheme(errors, by_fold, frozen["verified_molecules"])
    summary = {
        "protocol": "evaluation-protocol-001",
        "input_sha256": inputs,
        "software": {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "scikit_learn": sklearn_version},
        "fingerprint": FINGERPRINT,
        "ridge_settings": RIDGE_SETTINGS,
        "primary_scheme": PRIMARY,
        "evaluated_verified_rows": len(cohorts[VERIFIED]),
        "evaluated_verified_molecules": frozen["verified_molecules"],
        "results": results,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "record_predictions.csv", predictions)
    write_table(output / "molecule_errors.csv", molecule_errors)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_ridge_differences(output / "ridge_error_differences.png", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=RECORDS)
    parser.add_argument("--membership", type=Path, default=MEMBERSHIP)
    parser.add_argument("--folds", type=Path, default=FOLDS)
    parser.add_argument("--split-summary", type=Path, default=SPLIT_SUMMARY)
    parser.add_argument("--output", type=Path, default=ROOT / "results/training-policy-001")
    args = parser.parse_args()
    run(args.records, args.membership, args.folds, args.split_summary, args.output)
