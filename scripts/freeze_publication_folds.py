"""Audit and freeze development folds that hold out whole measurement publications."""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import rdBase
from scipy import __version__ as scipy_version
from sklearn import __version__ as sklearn_version

from audit_tadfpl import write_table
from freeze_development_folds import (
    MEMBERSHIP, N_FOLDS, PRIMARY_CUTOFF, RECORDS, ROOT, SEED, assign_grouped_folds, describe_folds,
    read_development_rows,
)
from molecular_similarity import FINGERPRINT, similarity_groups, similarity_matrix

SCHEMES = {"publication_only": None, "publication_similarity_065": PRIMARY_CUTOFF}


def build_publication_graph(molecules, by_molecule):
    by_doi = defaultdict(list)
    for index, molecule in enumerate(molecules):
        for doi in {record[1] for record in by_molecule[molecule]}:
            by_doi[doi].append(index)

    links = np.eye(len(molecules), dtype=bool)
    for indices in by_doi.values():
        # A star makes the publication one connected component without adding redundant links.
        links[indices[0], indices] = True
        links[indices, indices[0]] = True
    return by_doi, links


def distribution(values):
    return {
        "p10": float(np.quantile(values, 0.1)),
        "median": float(np.median(values)),
        "p90": float(np.quantile(values, 0.9)),
        "max": float(np.max(values)),
    }


def describe_publication_folds(similarities, verified, by_molecule, by_doi, groups, folds, cutoff):
    summary = describe_folds(similarities, by_molecule, groups, folds, cutoff)
    if any(len(set(folds[indices])) != 1 for indices in by_doi.values()):
        raise ValueError("A measurement publication crosses folds.")

    verified_components = Counter(groups[verified].tolist())
    summary["largest_group_verified_molecules"] = max(verified_components.values())
    summary["groups_with_verified_molecules"] = len(verified_components)
    broad_similarity = np.empty(len(folds))
    verified_similarity = np.empty(len(folds))
    for info in summary["folds"]:
        fold = info["fold"]
        test = np.flatnonzero((folds == fold) & verified)
        train = np.flatnonzero(folds != fold)
        train_verified = np.flatnonzero((folds != fold) & verified)
        broad_similarity[test] = similarities[np.ix_(test, train)].max(axis=1)
        verified_similarity[test] = similarities[np.ix_(test, train_verified)].max(axis=1)
        info["median_nearest_to_broader_train"] = float(np.median(broad_similarity[test]))
        info["median_nearest_to_verified_train"] = float(np.median(verified_similarity[test]))
        info["held_out_measurement_publications"] = int(sum(folds[indices[0]] == fold for indices in by_doi.values()))

    summary["verified_evaluation_nearest_to_broader_train"] = distribution(broad_similarity[verified])
    summary["verified_evaluation_nearest_to_verified_train"] = distribution(verified_similarity[verified])
    return summary


def run(record_path, membership_path, output):
    by_molecule = read_development_rows(record_path, membership_path)
    molecules = sorted(by_molecule)
    verified = np.array([any(record[2] for record in by_molecule[value]) for value in molecules])
    by_doi, publication_links = build_publication_graph(molecules, by_molecule)
    similarities = similarity_matrix(molecules)

    summaries = {}
    manifest = []
    for scheme, cutoff in SCHEMES.items():
        links = publication_links if cutoff is None else publication_links | (similarities >= cutoff)
        _, groups = similarity_groups(links, 1.0)
        folds = assign_grouped_folds(verified, groups)
        summaries[scheme] = describe_publication_folds(
            similarities, verified, by_molecule, by_doi, groups, folds, cutoff
        )
        manifest.extend({
            "scheme": scheme,
            "canonical_smiles": molecule,
            "group_id": int(group) + 1,
            "held_out_fold": int(fold),
            "has_verified_label": int(is_verified),
        } for molecule, group, fold, is_verified in zip(molecules, groups, folds, verified, strict=True))

    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "molecule_folds.csv"
    write_table(manifest_path, list(manifest[0]), manifest)
    summary = {
        "input_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in (record_path, membership_path)
        },
        "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        "software": {
            "rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "scikit_learn": sklearn_version,
            "scipy": scipy_version,
        },
        "development_source_partition": "train",
        "fingerprint": FINGERPRINT,
        "seed": SEED,
        "n_folds": N_FOLDS,
        "molecules": len(molecules),
        "verified_molecules": int(verified.sum()),
        "measurement_publications": len(by_doi),
        "schemes": summaries,
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=RECORDS)
    parser.add_argument("--membership", type=Path, default=MEMBERSHIP)
    parser.add_argument("--output", type=Path, default=ROOT / "results/publication-splits-004")
    args = parser.parse_args()
    run(args.records, args.membership, args.output)
