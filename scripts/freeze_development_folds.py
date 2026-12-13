"""Freeze molecule-grouped development folds without using PL targets."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from rdkit import rdBase
from sklearn import __version__ as sklearn_version
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from molecular_similarity import FINGERPRINT, similarity_groups, similarity_matrix

ROOT = Path(__file__).resolve().parents[1]
RECORDS = ROOT / "results/audit-001/published_records.csv"
MEMBERSHIP = ROOT / "results/cohorts-001/membership.csv"
COHORTS = ("verified_toluene", "broader_toluene")
N_FOLDS = 5
SEED = 42
PRIMARY_CUTOFF = 0.65
SENSITIVITY_CUTOFFS = (0.60, 0.70)
TOLUENE = "Cc1ccccc1"


def read_development_rows(record_path, membership_path):
    with membership_path.open(encoding="utf-8", newline="") as source:
        members = {cohort: {} for cohort in COHORTS}
        for row in csv.DictReader(source):
            if row["candidate"] in members and row["partition"] == "train":
                selected = members[row["candidate"]]
                record_id = row["record_id"]
                if record_id in selected:
                    raise ValueError(f"Duplicate cohort membership: {record_id}")
                selected[record_id] = row

    verified, broader = (members[cohort] for cohort in COHORTS)
    if not verified or not broader or not verified.keys() <= broader.keys():
        raise ValueError("Verified training membership must be a nonempty subset of broader membership.")
    with record_path.open(encoding="utf-8", newline="") as source:
        records = {}
        for row in csv.DictReader(source):
            if row["upstream_id"] in broader:
                record_id = row["upstream_id"]
                if record_id in records:
                    raise ValueError(f"Duplicate published record {record_id}")
                if row["source_split"] != "train" or row["solvent_smiles"] != TOLUENE:
                    raise ValueError(f"Out-of-scope development record {record_id}")
                if (row["author_verified"] == "1") != (record_id in verified):
                    raise ValueError(f"Inconsistent verification membership: {record_id}")
                records[record_id] = (row["canonical_smiles"], broader[record_id]["measurement_doi"])
    if records.keys() != broader.keys():
        raise ValueError("Some training members lack published records.")

    by_molecule = defaultdict(list)
    for record_id, (smiles, doi) in records.items():
        by_molecule[smiles].append((record_id, doi, record_id in verified))
    return by_molecule


def fold_assignments(splits, size):
    folds = np.full(size, -1, dtype=int)
    for fold, (_, test_indices) in enumerate(splits, start=1):
        if np.any(folds[test_indices] != -1):
            raise ValueError("A molecule was assigned to two evaluation folds.")
        folds[test_indices] = fold
    if np.any(folds < 1):
        raise ValueError("At least one molecule did not receive an evaluation fold.")
    return folds


def assign_grouped_folds(verified, groups):
    splitter = StratifiedGroupKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)
    splits = splitter.split(np.zeros(len(verified)), verified, groups=groups)
    return fold_assignments(splits, len(verified))


def build_folds(similarities, verified, cutoff):
    if cutoff is None:
        splitter = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)
        splits = splitter.split(np.zeros(len(verified)), verified)
        return np.arange(len(verified)), fold_assignments(splits, len(verified))
    _, groups = similarity_groups(similarities, cutoff)
    return groups, assign_grouped_folds(verified, groups)


def describe_folds(similarities, by_molecule, groups, folds, cutoff):
    molecules = sorted(by_molecule)
    counts = Counter(groups.tolist())
    summary = {
        "cutoff": cutoff,
        "groups": len(counts),
        "largest_group_molecules": max(counts.values()),
        "singleton_groups": sum(count == 1 for count in counts.values()),
        "folds": [],
    }
    for left, right in combinations(range(1, N_FOLDS + 1), 2):
        if set(groups[folds == left]) & set(groups[folds == right]):
            raise ValueError(f"A structural group spans folds {left} and {right}.")

    for fold in range(1, N_FOLDS + 1):
        train = np.flatnonzero(folds != fold)
        test = np.flatnonzero(folds == fold)
        broad = [record for index in train for record in by_molecule[molecules[index]]]
        clean = [record for record in broad if record[2]]
        scored = [record for index in test for record in by_molecule[molecules[index]] if record[2]]
        eval_molecules = [index for index in test if any(record[2] for record in by_molecule[molecules[index]])]
        cross_max = float(similarities[np.ix_(test, train)].max())
        if cutoff is not None and cross_max >= cutoff:
            raise ValueError(f"Fold {fold} contains a cross-fold link at the {cutoff} cutoff.")
        if not scored or not clean:
            raise ValueError(f"Fold {fold} lacks verified evaluation or training data.")
        eval_dois = {record[1] for record in scored}
        clean_dois = {record[1] for record in clean}
        broad_dois = {record[1] for record in broad}
        summary["folds"].append({
            "fold": fold,
            "held_out_molecules": len(test),
            "evaluated_verified_molecules": len(eval_molecules),
            "evaluated_verified_rows": len(scored),
            "verified_training_rows": len(clean),
            "broader_training_rows": len(broad),
            "max_cross_fold_tanimoto": cross_max,
            "evaluated_publications": len(eval_dois),
            "evaluated_publications_shared_with_verified_train": len(eval_dois & clean_dois),
            "evaluated_publications_shared_with_broader_train": len(eval_dois & broad_dois),
        })
    return summary


def run(record_path, membership_path, output):
    by_molecule = read_development_rows(record_path, membership_path)
    molecules = sorted(by_molecule)
    verified = np.array([any(record[2] for record in by_molecule[value]) for value in molecules])
    similarities = similarity_matrix(molecules)
    schemes = {
        "random_molecule": None,
        "similarity_065": PRIMARY_CUTOFF,
        "similarity_060": SENSITIVITY_CUTOFFS[0],
        "similarity_070": SENSITIVITY_CUTOFFS[1],
    }
    summaries = {}
    manifest = []
    for name, cutoff in schemes.items():
        groups, folds = build_folds(similarities, verified, cutoff)
        summaries[name] = describe_folds(similarities, by_molecule, groups, folds, cutoff)
        manifest.extend({
            "scheme": name,
            "canonical_smiles": molecule,
            "group_id": int(group) + 1,
            "held_out_fold": int(fold),
            "has_verified_label": int(is_verified),
        } for molecule, group, fold, is_verified in zip(molecules, groups, folds, verified, strict=True))

    summary = {
        "input_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in (record_path, membership_path)
        },
        "software": {
            "rdkit": rdBase.rdkitVersion,
            "numpy": np.__version__,
            "scikit_learn": sklearn_version,
        },
        "development_source_partition": "train",
        "seed": SEED,
        "n_folds": N_FOLDS,
        "fingerprint": FINGERPRINT,
        "molecules": len(molecules),
        "verified_molecules": int(verified.sum()),
        "schemes": summaries,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    with (output / "molecule_folds.csv").open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=RECORDS)
    parser.add_argument("--membership", type=Path, default=MEMBERSHIP)
    parser.add_argument("--output", type=Path, default=ROOT / "results/development-splits-001")
    args = parser.parse_args()
    run(args.records, args.membership, args.output)
