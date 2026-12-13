"""Trace paired error changes in the first 0.65 similarity experiment."""

import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

import numpy as np
from scipy.stats import spearmanr

from compare_training_policies import (
    BROADER, FOLDS, MEMBERSHIP, PRIMARY, RECORDS, ROOT, SPLIT_SUMMARY, VERIFIED,
    hash_file, read_assignments, read_cohorts, read_frozen, read_table, write_table,
)
from molecular_similarity import similarity_matrix

ARCHIVE = ROOT / "results/training-policy-001"


def run(output):
    inputs, frozen = read_frozen(RECORDS, MEMBERSHIP, FOLDS, SPLIT_SUMMARY)
    prior = json.loads((ARCHIVE / "summary.json").read_text(encoding="utf-8"))
    if prior["input_sha256"] != inputs:
        raise ValueError("Archived prediction inputs disagree with the frozen protocol.")
    cohorts = read_cohorts(RECORDS, MEMBERSHIP)
    assignment = read_assignments(FOLDS, cohorts, frozen["n_folds"])[PRIMARY]
    archived = {candidate: {} for candidate in cohorts}
    prior_errors = ARCHIVE / "molecule_errors.csv"
    for row in read_table(prior_errors):
        if row["scheme"] == PRIMARY and row["model"] == "morgan_ridge":
            key = row["canonical_smiles"]
            if key in archived[row["candidate"]] or int(row["fold"]) != assignment[key]:
                raise ValueError("Duplicate or inconsistent archived error.")
            archived[row["candidate"]][key] = float(row["mae_ev"])

    verified = defaultdict(list)
    for row in cohorts[VERIFIED]:
        verified[row["canonical_smiles"]].append(row)
    if any(set(errors) != set(verified) for errors in archived.values()):
        raise ValueError("Archived errors must cover the same verified molecules as the cohorts.")
    molecules = sorted(assignment)
    similarities = similarity_matrix(molecules)
    index = {value: position for position, value in enumerate(molecules)}
    groups = {row["canonical_smiles"]: row["group_id"] for row in read_table(FOLDS) if row["scheme"] == PRIMARY}

    rows = []
    fold_summary = []
    for fold in range(1, frozen["n_folds"] + 1):
        test = [value for value in molecules if assignment[value] == fold and value in verified]
        training = {
            candidate: sorted({row["canonical_smiles"] for row in records
                               if assignment[row["canonical_smiles"]] != fold})
            for candidate, records in cohorts.items()
        }
        fold_rows = []
        for value in test:
            source_rows = verified[value]
            item = {
                "fold": fold, "group_id": groups[value], "canonical_smiles": value,
                "verified_record_ids": "|".join(row["upstream_id"] for row in source_rows),
                "measurement_dois": "|".join(sorted({row["measurement_doi"] for row in source_rows})),
                "mean_measured_energy_ev": mean(row["energy_ev"] for row in source_rows),
            }
            for candidate, neighbors in training.items():
                candidates = similarities[index[value], [index[other] for other in neighbors]]
                nearest = int(np.argmax(candidates))
                item[f"{candidate}_nearest_smiles"] = neighbors[nearest]
                item[f"{candidate}_nearest_tanimoto"] = float(candidates[nearest])
                item[f"{candidate}_mae_ev"] = archived[candidate][value]
            item["similarity_gain"] = item[f"{BROADER}_nearest_tanimoto"] - item[f"{VERIFIED}_nearest_tanimoto"]
            item["broader_minus_verified_mae_ev"] = item[f"{BROADER}_mae_ev"] - item[f"{VERIFIED}_mae_ev"]
            fold_rows.append(item)
        rows.extend(fold_rows)
        ranked = sorted(fold_rows, key=lambda row: row["broader_minus_verified_mae_ev"])
        deltas = [row["broader_minus_verified_mae_ev"] for row in fold_rows]
        closer = [row for row in fold_rows if row["similarity_gain"] > 0]
        group_deltas = defaultdict(list)
        for row in fold_rows:
            group_deltas[row["group_id"]].append(row["broader_minus_verified_mae_ev"])
        fold_summary.append({
            "fold": fold, "molecules": len(fold_rows),
            "mae_change_ev": mean(deltas), "improved_n": sum(delta < 0 for delta in deltas),
            "closer_neighbor_n": len(closer),
            "median_verified_similarity": median(row[f"{VERIFIED}_nearest_tanimoto"] for row in fold_rows),
            "median_broader_similarity": median(row[f"{BROADER}_nearest_tanimoto"] for row in fold_rows),
            "largest_improvements": [row["verified_record_ids"] for row in ranked[:3]],
            "largest_regressions": [row["verified_record_ids"] for row in ranked[-3:][::-1]],
            "contribution_two_largest_improvements_ev": sum(
                row["broader_minus_verified_mae_ev"] for row in ranked[:2]
            ) / len(fold_rows),
            "group_contributions_ev": [
                {"group_id": group, "verified_molecules": len(changes),
                 "contribution_to_fold_mae_change_ev": sum(changes) / len(fold_rows)}
                for group, changes in sorted(group_deltas.items(), key=lambda item: sum(item[1]))
            ],
        })

    if any(item["similarity_gain"] < 0 for item in rows):
        raise ValueError("Broader training must contain the verified-only training molecules.")
    result = {
        "input_sha256": inputs | {prior_errors.name: hash_file(prior_errors)},
        "molecules": len(rows),
        "similarity_gain_vs_error_change_spearman_rho": float(spearmanr(
            [row["similarity_gain"] for row in rows],
            [row["broader_minus_verified_mae_ev"] for row in rows],
        ).statistic),
        "folds": fold_summary,
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "matched_molecules.csv", rows)
    (output / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/training-gain-diagnostic-001")
    run(parser.parse_args().output)
