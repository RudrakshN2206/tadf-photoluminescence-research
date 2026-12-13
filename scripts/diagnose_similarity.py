"""Measure nearest-training similarity for the archived out-of-fold pilot."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import matplotlib
import numpy as np
from rdkit import rdBase
from scipy.stats import spearmanr

from molecular_similarity import FINGERPRINT, similarity_groups, similarity_matrix

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
PREDICTIONS = ROOT / "results/pilot-001/pilot_predictions.csv"
PILOT_SUMMARY = ROOT / "results/pilot-001/pilot_summary.json"
SPLITS = ("random_molecule", "held_out_scaffold")
LABELS = {
    "random_molecule": "Random molecule folds",
    "held_out_scaffold": "Held-out scaffold folds",
}
COLORS = {"random_molecule": "#007b80", "held_out_scaffold": "#ae4e30"}
BINS = (0, 0.35, 0.50, 0.65, 0.80, 1)
THRESHOLDS = (0.50, 0.60, 0.65, 0.70, 0.75, 0.80)


def read_pilot(path, published_metrics):
    with path.open(newline="", encoding="utf-8") as source:
        rows = [row for row in csv.DictReader(source) if row["model"] == "morgan_ridge"]
    by_split = {}
    for split in SPLITS:
        selected = sorted((row for row in rows if row["split"] == split), key=lambda row: row["smiles"])
        molecules = [row["smiles"] for row in selected]
        count = published_metrics["toluene_unique_molecules"]
        if len(molecules) != count or len(set(molecules)) != count:
            raise ValueError(f"Missing or duplicate predictions for {split}.")
        by_split[split] = selected
    if len(rows) != sum(len(value) for value in by_split.values()):
        raise ValueError("Unexpected split in pilot predictions.")
    identities = ("smiles", "scaffold", "actual_ev")
    for left, right in zip(*(by_split[split] for split in SPLITS), strict=True):
        if any(left[key] != right[key] for key in identities):
            raise ValueError("Pilot splits do not cover identical molecules, scaffolds and targets.")
    return by_split


def diagnose(rows, similarities, expected):
    folds = np.array([int(row["fold"]) for row in rows])
    scaffolds = np.array([row["scaffold"] for row in rows])
    actual = np.array([float(row["actual_ev"]) for row in rows])
    predicted = np.array([float(row["predicted_ev"]) for row in rows])
    errors = np.abs(actual - predicted)
    if not (np.isfinite(actual).all() and np.isfinite(predicted).all()):
        raise ValueError("Non-finite pilot values.")
    fold_meta = {row["fold"]: row for row in expected["folds"]}
    if set(folds) != set(fold_meta):
        raise ValueError("Prediction fold IDs do not match the pilot summary.")
    if not np.isclose(errors.mean(), expected["pooled_out_of_fold"]["morgan_ridge"]["mae_ev"]):
        raise ValueError("Prediction MAE does not match the pilot summary.")

    neighbors = np.empty(len(rows), dtype=int)
    nearest = np.empty(len(rows))
    same_scaffold = np.empty(len(rows), dtype=bool)
    fold_stats = []
    for fold, metadata in sorted(fold_meta.items()):
        test = np.flatnonzero(folds == fold)
        train = np.flatnonzero(folds != fold)
        shared = set(scaffolds[test]) & set(scaffolds[train])
        if (len(test), len(train), len(shared)) != (
            metadata["test_molecules"], metadata["train_molecules"], metadata["shared_scaffolds"]
        ):
            raise ValueError(f"Training membership does not reconcile for fold {fold}.")
        # Rows are sorted by SMILES, so the first maximum resolves ties deterministically.
        block = similarities[np.ix_(test, train)]
        neighbors[test] = train[np.argmax(block, axis=1)]
        nearest[test] = similarities[test, neighbors[test]]
        same_scaffold[test] = np.isin(scaffolds[test], scaffolds[train])
        fold_stats.append({
            "fold": fold,
            "test_n": len(test),
            "scaffold_shared_for_n": int(same_scaffold[test].sum()),
            "median_nearest_similarity": float(np.median(nearest[test])),
            "mae_ev": float(errors[test].mean()),
            "spearman_rho": float(spearmanr(nearest[test], errors[test]).statistic),
        })

    by_bin = []
    for lower, upper in zip(BINS[:-1], BINS[1:]):
        mask = (nearest >= lower) & ((nearest <= upper) if upper == 1 else (nearest < upper))
        by_bin.append({
            "lower": lower,
            "upper": upper,
            "n": int(mask.sum()),
            "median_similarity": float(np.median(nearest[mask])) if mask.any() else None,
            "mae_ev": float(errors[mask].mean()) if mask.any() else None,
        })

    observations = [
        row | {
            "nearest_train_smiles": rows[neighbors[index]]["smiles"],
            "nearest_train_scaffold": rows[neighbors[index]]["scaffold"],
            "nearest_tanimoto": nearest[index],
            "any_same_scaffold_in_train": int(same_scaffold[index]),
            "absolute_error_ev": errors[index],
        }
        for index, row in enumerate(rows)
    ]
    return observations, {
        "n": len(rows),
        "nearest_tanimoto_quantiles": {
            key: float(np.quantile(nearest, value))
            for key, value in (("p10", 0.10), ("median", 0.50), ("p90", 0.90))
        },
        "fraction_below_0_50": float(np.mean(nearest < 0.50)),
        "fraction_at_least_0_65": float(np.mean(nearest >= 0.65)),
        "fraction_at_least_0_80": float(np.mean(nearest >= 0.80)),
        "scaffold_shared_for_n": int(same_scaffold.sum()),
        "mae_ev": float(errors.mean()),
        "spearman_rho_similarity_vs_absolute_error": float(spearmanr(nearest, errors).statistic),
        "folds": fold_stats,
        "similarity_bins": by_bin,
    }


def threshold_check(similarities):
    totals = []
    for threshold in THRESHOLDS:
        group_count, labels = similarity_groups(similarities, threshold)
        sizes = Counter(labels)
        totals.append({
            "tanimoto_at_least": threshold,
            "groups": group_count,
            "largest_group_molecules": max(sizes.values()),
            "singleton_groups": sum(value == 1 for value in sizes.values()),
        })
    return totals


def plot_diagnostic(path, observations, summary):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    fig.suptitle("How close were the pilot test molecules to training data?",
                 fontsize=17, fontweight="bold")
    max_error = max(row["absolute_error_ev"] for rows in observations.values() for row in rows)
    for index, split in enumerate(SPLITS, start=1):
        rows = observations[split]
        stats = summary[split]
        similarity = np.array([row["nearest_tanimoto"] for row in rows])
        error = [row["absolute_error_ev"] for row in rows]
        ordered = np.sort(similarity)
        color = COLORS[split]
        axes[0].step(ordered, np.arange(1, len(ordered) + 1) / len(ordered),
                     where="post", label=LABELS[split], color=color, linewidth=2)

        ax = axes[index]
        ax.scatter(similarity, error, s=11, alpha=0.27, color=color, edgecolors="none",
                   label="Individual molecule")
        bins = [row for row in stats["similarity_bins"] if row["n"] >= 10]
        ax.scatter([row["median_similarity"] for row in bins], [row["mae_ev"] for row in bins],
                   s=49, marker="D", color=color, edgecolors="white", linewidths=0.8,
                   zorder=3, label="Bin mean (at least 10)")
        ax.set_title(LABELS[split], loc="left", fontsize=12, fontweight="bold")
        ax.set_ylim(0, max_error * 1.10)
        ax.set_ylabel("Absolute error (eV)")
        ax.text(0.04, 0.95, f"n = {stats['n']}  ·  Spearman ρ = {stats['spearman_rho_similarity_vs_absolute_error']:.2f}",
                transform=ax.transAxes, va="top", fontsize=9, color="#333333")
        ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.88), frameon=False, fontsize=8)

    axes[0].set_title("Nearest-neighbor similarity", loc="left", fontsize=12, fontweight="bold")
    axes[0].set_ylim(0, 1.02)
    axes[0].set_ylabel("Cumulative fraction of test molecules")
    axes[0].legend(loc="upper left", frameon=False, fontsize=8)
    for ax in axes:
        ax.set_xlim(0.15, 1.01)
        ax.set_xlabel("Maximum training Tanimoto similarity")
        ax.grid(axis="y", alpha=0.20)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
    fig.supxlabel("Exploratory out-of-fold pilot · toluene · Morgan radius 2, 2,048-bit fingerprints",
                  fontsize=9, color="#555555")
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def run(predictions, pilot_summary, output):
    pilot = json.loads(pilot_summary.read_text(encoding="utf-8"))
    rows = read_pilot(predictions, pilot)
    similarities = similarity_matrix([row["smiles"] for row in rows[SPLITS[0]]])
    observations = {}
    summaries = {}
    for split in SPLITS:
        observations[split], summaries[split] = diagnose(rows[split], similarities, pilot["metrics"][split])
    random, scaffold = (observations[name] for name in SPLITS)
    paired_delta = np.array([
        row_scaffold["nearest_tanimoto"] - row_random["nearest_tanimoto"]
        for row_random, row_scaffold in zip(random, scaffold, strict=True)
    ])

    result = {
        "input_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (predictions, pilot_summary)},
        "rdkit_version": rdBase.rdkitVersion,
        "fingerprint": FINGERPRINT,
        "splits": summaries,
        "paired_scaffold_minus_random_similarity": {
            "median": float(np.median(paired_delta)),
            "lower_n": int(np.count_nonzero(paired_delta < 0)),
            "equal_n": int(np.count_nonzero(paired_delta == 0)),
            "higher_n": int(np.count_nonzero(paired_delta > 0)),
        },
        "structural_grouping_feasibility_pilot_universe": threshold_check(similarities),
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    with (output / "per_molecule.csv").open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(random[0]))
        writer.writeheader()
        writer.writerows(random + scaffold)
    plot_diagnostic(output / "nearest_training_similarity.png", observations, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=PREDICTIONS)
    parser.add_argument("--pilot-summary", type=Path, default=PILOT_SUMMARY)
    parser.add_argument("--output", type=Path, default=ROOT / "results/similarity-001")
    args = parser.parse_args()
    run(args.predictions, args.pilot_summary, args.output)
