"""Compare a locked challenger model with archived Morgan ridge results."""

from collections import defaultdict
from statistics import mean

import numpy as np

from compare_training_policies import COHORTS, SCHEMES

import matplotlib.pyplot as plt

MORGAN = "morgan_ridge"
REFERENCE = "weighted_median"
SCHEME_LABELS = dict(zip(
    SCHEMES, ("0.65 similarity", "Random molecules", "0.60 similarity", "0.70 similarity"), strict=True
))


def archive_key(row):
    return row["scheme"], row["candidate"], row["model"], row["record_id"]


def match_predictions(predicted, historical, challenger):
    archived = {archive_key(row): row for row in historical}
    if len(archived) != len(historical) or len(predicted) != len(historical):
        raise ValueError("Archived results must contain the same number of unique record/model predictions.")
    for row in predicted:
        archive_model = MORGAN if row["model"] == challenger else REFERENCE
        archived_row = archived.pop((row["scheme"], row["candidate"], archive_model, row["record_id"]))
        if any(str(row[field]) != archived_row[field] for field in (
            "fold", "actual_ev", "canonical_smiles", "measurement_doi",
        )):
            raise ValueError("Matched model comparison requires identical evaluation labels and folds.")
        if row["model"] == REFERENCE and row["predicted_ev"] != float(archived_row["predicted_ev"]):
            raise ValueError("The weighted-median prediction changed between experiments.")
    if archived:
        raise ValueError("Unmatched archived predictions.")


def match_molecules(challenger_rows, morgan_rows, challenger, prefix):
    def key(row):
        return row["scheme"], row["candidate"], int(row["fold"]), row["canonical_smiles"]

    morgan = {key(row): row for row in morgan_rows if row["model"] == MORGAN}
    paired = []
    for row in challenger_rows:
        if row["model"] != challenger:
            continue
        previous = morgan.pop(key(row))
        if row["verified_rows"] != int(previous["verified_rows"]):
            raise ValueError("Molecule comparison requires the same number of verified records.")
        baseline = float(previous["mae_ev"])
        paired.append({
            "scheme": row["scheme"], "fold": row["fold"], "candidate": row["candidate"],
            "canonical_smiles": row["canonical_smiles"], "verified_rows": row["verified_rows"],
            f"{prefix}_mae_ev": row["mae_ev"], "morgan_mae_ev": baseline,
            f"{prefix}_minus_morgan_mae_ev": row["mae_ev"] - baseline,
        })
    if morgan:
        raise ValueError("Unmatched archived molecules.")
    return paired


def report_comparisons(challenger_results, morgan, paired, challenger, prefix, schemes=SCHEMES):
    results = {}
    for scheme in schemes:
        summaries = {}
        for candidate in COHORTS:
            selected = [row for row in paired if row["scheme"] == scheme and row["candidate"] == candidate]
            delta = [row[f"{prefix}_minus_morgan_mae_ev"] for row in selected]
            folds = defaultdict(list)
            for row in selected:
                folds[row["fold"]].append(row)
            summaries[candidate] = {
                prefix: challenger_results[scheme]["pooled_molecule_weighted"][candidate][challenger],
                "morgan": morgan[scheme]["pooled_molecule_weighted"][candidate][MORGAN],
                "median_reference": morgan[scheme]["pooled_molecule_weighted"][candidate][REFERENCE],
                f"{prefix}_minus_morgan_mae_ev": mean(delta),
                f"{prefix}_lower_error_n": sum(value < 0 for value in delta),
                f"{prefix}_higher_error_n": sum(value > 0 for value in delta),
                "equal_error_n": sum(value == 0 for value in delta),
                "folds": [
                    {
                        "fold": fold,
                        "molecules": len(rows),
                        f"{prefix}_mae_ev": mean(row[f"{prefix}_mae_ev"] for row in rows),
                        "morgan_mae_ev": mean(row["morgan_mae_ev"] for row in rows),
                    }
                    for fold, rows in sorted(folds.items())
                ],
            }
        results[scheme] = summaries
    return results

def plot_comparison(path, results, prefix, challenger_label, heading, scheme_labels=SCHEME_LABELS):
    titles = ("Verified-only training", "Broader training")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharex=True, sharey=True, layout="constrained")
    fig.suptitle(heading,
                 fontsize=15, fontweight="bold")
    for ax, candidate, title in zip(axes, COHORTS, titles, strict=True):
        schemes = [results[scheme][candidate] for scheme in scheme_labels]
        y = np.arange(len(schemes))
        morgan = [row["morgan"]["mae_ev"] for row in schemes]
        challenger = [row[prefix]["mae_ev"] for row in schemes]
        reference = [row["median_reference"]["mae_ev"] for row in schemes]
        ax.hlines(y, morgan, challenger, color="#c8d3d6", linewidth=2)
        ax.scatter(morgan, y, s=52, color="#00767a", label="Morgan ridge", zorder=3)
        ax.scatter(challenger, y, s=52, marker="D", color="#ae4e30", label=challenger_label, zorder=3)
        ax.scatter(reference, y, s=55, marker="|", color="#4d5560", label="Weighted median", zorder=3)
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold")
        ax.set_yticks(y, list(scheme_labels.values()))
        ax.set_xlabel("Pooled molecule-weighted MAE (eV)")
        ax.grid(axis="x", alpha=0.22)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].invert_yaxis()
    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="outside lower center", ncols=3, frameon=False)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


