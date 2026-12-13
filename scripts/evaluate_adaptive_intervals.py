"""Compare fixed and similarity-scaled ridge intervals using the same predictions."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean

from compare_training_policies import BROADER, ROOT, hash_file, read_table, write_table
from evaluate_prediction_intervals import NOMINAL, check_coverage, divide_roles
from evaluate_publication_models import MORGAN, SCHEME_LABELS, load_publication_inputs
from molecular_similarity import similarity_matrix

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASELINE = ROOT / "results/prediction-intervals-005"
SCALE_FLOOR = 0.25
FIXED, ADAPTIVE = "fixed", "adaptive"


def scale(similarity):
    return max(SCALE_FLOOR, 1.0 - similarity)


def by_fold(path):
    rows = defaultdict(list)
    for row in read_table(path):
        if row["model"] == MORGAN:
            rows[row["scheme"], int(row["evaluation_fold"])].append(row)
    return rows


def nearest_to_training(roles, similarities, indices):
    training = sorted({indices[row["canonical_smiles"]] for row in roles["training"]})
    held_out = {row["canonical_smiles"] for role in ("calibration", "evaluation") for row in roles[role]}
    return {smiles: float(similarities[indices[smiles], training].max()) for smiles in held_out}


def calibrate(base, archived, roles, nearest, baseline_radius):
    expected = {row["canonical_smiles"] for row in roles["calibration"]}
    if len(archived) != len(expected) or {row["canonical_smiles"] for row in archived} != expected:
        raise ValueError("Archived calibration must contain one score for every calibration molecule.")
    scores = []
    for row in archived:
        smiles = row["canonical_smiles"]
        residual = float(row["max_abs_residual_ev"])
        if int(row["calibration_fold"]) != base["calibration_fold"] or not math.isfinite(residual) or residual < 0:
            raise ValueError("Invalid archived calibration row.")
        similarity = nearest[smiles]
        factor = scale(similarity)
        scores.append(base | {
            "canonical_smiles": smiles,
            "nearest_training_tanimoto": similarity,
            "local_scale": factor,
            "max_abs_residual_ev": residual,
            "scaled_score_ev": residual / factor,
        })
    rank = math.ceil((len(scores) + 1) * NOMINAL)
    if rank > len(scores):
        raise ValueError("Frozen calibration is too small for the nominal level.")
    if sorted(item["max_abs_residual_ev"] for item in scores)[rank - 1] != baseline_radius:
        raise ValueError("Archived calibration scores do not reproduce the fixed cutoff.")
    return scores, rank, sorted(item["scaled_score_ev"] for item in scores)[rank - 1]


def make_comparison(base, archived, roles, nearest, adaptive_cutoff, fixed_radius):
    expected = {row["upstream_id"]: row for row in roles["evaluation"]}
    if len(archived) != len(expected) or {row["record_id"] for row in archived} != expected.keys():
        raise ValueError("Archived intervals must contain exactly the evaluation records.")
    records = []
    for row in archived:
        identity = row["record_id"]
        expected_row = expected[identity]
        smiles = row["canonical_smiles"]
        actual = float(row["measured_ev"])
        center = float(row["predicted_ev"])
        fixed_lower, fixed_upper = float(row["lower_ev"]), float(row["upper_ev"])
        fixed_hit = int(fixed_lower <= actual <= fixed_upper)
        similarity = nearest[smiles]
        if (smiles != expected_row["canonical_smiles"] or actual != expected_row["energy_ev"]
                or row["measurement_doi"] != expected_row["measurement_doi"]
                or similarity != float(row["nearest_training_tanimoto"])
                or int(row["calibration_fold"]) != base["calibration_fold"]
                or fixed_lower != center - fixed_radius or fixed_upper != center + fixed_radius
                or fixed_hit != int(row["covered"])):
            raise ValueError(f"Archived interval disagrees with frozen inputs: {identity}")
        factor = scale(similarity)
        radius = adaptive_cutoff * factor
        adaptive_lower, adaptive_upper = center - radius, center + radius
        records.append(base | {
            "canonical_smiles": smiles, "record_id": identity, "measurement_doi": row["measurement_doi"],
            "measured_ev": actual, "predicted_ev": center, "nearest_training_tanimoto": similarity,
            "local_scale": factor, "fixed_lower_ev": fixed_lower, "fixed_upper_ev": fixed_upper,
            "fixed_width_ev": 2 * fixed_radius, "fixed_covered": fixed_hit,
            "adaptive_lower_ev": adaptive_lower, "adaptive_upper_ev": adaptive_upper,
            "adaptive_width_ev": 2 * radius, "adaptive_covered": int(adaptive_lower <= actual <= adaptive_upper),
        })
    return records


def pair_molecules(base, records):
    grouped = defaultdict(list)
    for row in records:
        grouped[row["canonical_smiles"]].append(row)
    paired = []
    for smiles, rows in sorted(grouped.items()):
        item = base | {
            "canonical_smiles": smiles, "verified_records": len(rows),
            "nearest_training_tanimoto": rows[0]["nearest_training_tanimoto"],
            "local_scale": rows[0]["local_scale"],
        }
        for method in (FIXED, ADAPTIVE):
            covered = sum(row[f"{method}_covered"] for row in rows)
            item[f"{method}_covered_records"] = covered
            item[f"{method}_all_records_covered"] = int(covered == len(rows))
            item[f"{method}_width_ev"] = rows[0][f"{method}_width_ev"]
        paired.append(item)
    return paired


def change_summary(rows):
    if not rows:
        return {"rescued_n": 0, "new_miss_n": 0, "mean_width_change_ev": None}
    return {
        "rescued_n": sum(row["adaptive_all_records_covered"] > row["fixed_all_records_covered"] for row in rows),
        "new_miss_n": sum(row["adaptive_all_records_covered"] < row["fixed_all_records_covered"] for row in rows),
        "mean_width_change_ev": mean(row["adaptive_width_ev"] - row["fixed_width_ev"] for row in rows),
    }


def summarize(paired, baseline, n_molecules):
    rows = [
        row | {
            "model": method,
            "covered_records": row[f"{method}_covered_records"],
            "all_records_covered": row[f"{method}_all_records_covered"],
            "width_ev": row[f"{method}_width_ev"],
        }
        for row in paired for method in (FIXED, ADAPTIVE)
    ]
    result = check_coverage(rows, n_molecules, models=(FIXED, ADAPTIVE))
    for scheme in SCHEME_LABELS:
        if result[scheme][FIXED] != baseline["results"][scheme][MORGAN]:
            raise ValueError(f"The fixed comparison does not reproduce archived coverage: {scheme}")
        selected = [row for row in paired if row["scheme"] == scheme]
        result[scheme]["paired_change"] = change_summary(selected)
        result[scheme]["low_similarity_paired_change"] = change_summary([
            row for row in selected if row["nearest_training_tanimoto"] < 0.45
        ])
    return result


def plot_comparison(path, results):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True, sharex=True, layout="constrained")
    fig.suptitle("Fixed and similarity-adaptive Morgan ridge intervals", fontsize=15, fontweight="bold")
    for ax, (scheme, label) in zip(axes, SCHEME_LABELS.items(), strict=True):
        ax.axhline(90, color="#6a737b", linewidth=1, linestyle="--")
        for method, color, method_label in (
            (FIXED, "#00767a", "Fixed width"), (ADAPTIVE, "#ae4e30", "Similarity-adaptive"),
        ):
            model = results[scheme][method]
            low = model["similarity_bands"][0]
            ax.scatter(model["mean_width_ev"], 100 * model["molecule_coverage"], color=color,
                       marker="o", s=62, label=method_label if ax is axes[0] else None, zorder=3)
            ax.scatter(low["mean_width_ev"], 100 * low["molecule_coverage"], color=color,
                       marker="D", s=53, facecolors="none", linewidths=1.5, zorder=3)
        ax.set_title(label, loc="left", fontsize=12, fontweight="bold")
        ax.set_xlabel("Mean interval width (eV)")
        ax.grid(alpha=0.2)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Verified molecules covered (%)")
    axes[0].set_ylim(60, 102)
    handles, labels = axes[0].get_legend_handles_labels()
    handles.extend([
        Line2D([], [], color="#4c545a", marker="o", linestyle="none"),
        Line2D([], [], color="#4c545a", marker="D", markerfacecolor="none", linestyle="none"),
    ])
    labels.extend(["All molecules", "Similarity below 0.45"])
    fig.legend(handles, labels, loc="outside lower center", ncols=4, frameon=False, fontsize=9)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def run(output):
    inputs, versions, frozen, cohorts, assignments = load_publication_inputs()
    summary_path = BASELINE / "summary.json"
    scores_path = BASELINE / "calibration_scores.csv"
    intervals_path = BASELINE / "record_intervals.csv"
    baseline = json.loads(summary_path.read_text(encoding="utf-8"))
    if (baseline["input_sha256"] != inputs or baseline["software"] != versions
            or baseline["nominal_coverage"] != float(NOMINAL) or baseline["training_policy"] != BROADER):
        raise ValueError("Protocol 005 artifacts disagree with the locked cohort and role setup.")
    base_folds = {
        (row["scheme"], row["evaluation_fold"]): row for row in baseline["folds"] if row["model"] == MORGAN
    }
    calibration_archive = by_fold(scores_path)
    evaluation_archive = by_fold(intervals_path)
    molecules = sorted(assignments["publication_only"])
    indices = {molecule: position for position, molecule in enumerate(molecules)}
    similarities = similarity_matrix(molecules)

    calibration_rows = []
    record_rows = []
    molecule_rows = []
    folds = []
    for scheme, assigned in assignments.items():
        for evaluation_fold in range(1, frozen["n_folds"] + 1):
            calibration_fold = evaluation_fold % frozen["n_folds"] + 1
            base = {"scheme": scheme, "evaluation_fold": evaluation_fold, "calibration_fold": calibration_fold}
            key = (scheme, evaluation_fold)
            roles = divide_roles(cohorts, assigned, evaluation_fold, calibration_fold)
            nearest = nearest_to_training(roles, similarities, indices)
            fixed_radius = base_folds[key]["interval_radius_ev"]
            scores, rank, cutoff = calibrate(base, calibration_archive.pop(key), roles, nearest, fixed_radius)
            records = make_comparison(base, evaluation_archive.pop(key), roles, nearest, cutoff, fixed_radius)
            paired = pair_molecules(base, records)
            calibration_rows.extend(scores)
            record_rows.extend(records)
            molecule_rows.extend(paired)
            folds.append(base | {
                "calibration_molecules": len(scores),
                "calibration_rank": rank,
                "fixed_radius_ev": fixed_radius,
                "adaptive_cutoff_ev": cutoff,
                "evaluation_molecules": len(paired),
                "fixed_molecules_covered": sum(row["fixed_all_records_covered"] for row in paired),
                "adaptive_molecules_covered": sum(row["adaptive_all_records_covered"] for row in paired),
            } | change_summary(paired))
    if calibration_archive or evaluation_archive:
        raise ValueError("Unexpected archived folds.")

    results = summarize(molecule_rows, baseline, frozen["verified_molecules"])
    summary = {
        "protocol": "adaptive-interval-protocol-006",
        "input_sha256": inputs,
        "baseline_sha256": {path.name: hash_file(path) for path in (summary_path, scores_path, intervals_path)},
        "nominal_coverage": float(NOMINAL),
        "scale_formula": "max(0.25, 1 - nearest_training_tanimoto)",
        "scale_floor": SCALE_FLOOR,
        "results": results,
        "folds": folds,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "scaled_calibration.csv", calibration_rows)
    write_table(output / "matched_record_intervals.csv", record_rows)
    write_table(output / "matched_molecule_intervals.csv", molecule_rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_comparison(output / "adaptive_coverage_width.png", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/adaptive-intervals-006")
    run(parser.parse_args().output)
