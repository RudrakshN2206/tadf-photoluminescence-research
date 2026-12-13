"""Fit the prespecified descriptor pipeline and compare with locked Morgan results."""

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from sklearn import __version__ as sklearn_version
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from compare_training_policies import (
    FOLDS, MEMBERSHIP, PRIMARY, RECORDS, RIDGE_SETTINGS, ROOT, SCHEMES, SPLIT_SUMMARY,
    evaluate_scheme, hash_file, read_assignments, read_cohorts, read_frozen, read_table,
    summarize_scheme, weighted_median, write_table,
)

from matched_comparison import (
    REFERENCE, match_molecules, match_predictions, plot_comparison, report_comparisons,
)

ARCHIVE = ROOT / "results/training-policy-001"
DESCRIPTOR = "descriptor_ridge"
DESCRIPTOR_NAMES = (
    "molecular_weight", "crippen_logp", "tpsa", "h_bond_acceptors", "h_bond_donors",
    "rotatable_bonds", "rings", "aromatic_rings", "fraction_csp3", "aromatic_heavy_atom_fraction",
    "conjugated_heavy_bond_fraction", "heteroatom_fraction",
)


def descriptor_vector(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid canonical structure: {smiles}")
    heavy = [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1]
    bonds = [bond for bond in mol.GetBonds()
             if bond.GetBeginAtom().GetAtomicNum() > 1 and bond.GetEndAtom().GetAtomicNum() > 1]
    if not heavy or not bonds:
        raise ValueError(f"Cannot compute heavy-atom and bond fractions: {smiles}")
    return np.array([
        Descriptors.MolWt(mol),
        Crippen.MolLogP(mol),
        rdMolDescriptors.CalcTPSA(mol),
        rdMolDescriptors.CalcNumHBA(mol),
        rdMolDescriptors.CalcNumHBD(mol),
        rdMolDescriptors.CalcNumRotatableBonds(mol),
        rdMolDescriptors.CalcNumRings(mol),
        rdMolDescriptors.CalcNumAromaticRings(mol),
        rdMolDescriptors.CalcFractionCSP3(mol),
        sum(atom.GetIsAromatic() for atom in heavy) / len(heavy),
        sum(bond.GetIsConjugated() for bond in bonds) / len(bonds),
        sum(atom.GetAtomicNum() != 6 for atom in heavy) / len(heavy),
    ])


def predict_descriptors(training, evaluation, features):
    model = make_pipeline(StandardScaler(), Ridge(**RIDGE_SETTINGS))
    weights = np.array([float(row["weight"]) for row in training])
    model.fit(
        np.stack([features[row["canonical_smiles"]] for row in training]),
        np.array([row["energy_ev"] for row in training]),
        standardscaler__sample_weight=weights,
        ridge__sample_weight=weights,
    )
    return {
        REFERENCE: np.full(len(evaluation), weighted_median(training)),
        DESCRIPTOR: model.predict(np.stack([features[row["canonical_smiles"]] for row in evaluation])),
    }



def run(output):
    inputs, frozen = read_frozen(RECORDS, MEMBERSHIP, FOLDS, SPLIT_SUMMARY)
    archive_summary = ARCHIVE / "summary.json"
    archive_records = ARCHIVE / "record_predictions.csv"
    archive_molecules = ARCHIVE / "molecule_errors.csv"
    previous = json.loads(archive_summary.read_text(encoding="utf-8"))
    if previous["input_sha256"] != inputs or previous["ridge_settings"] != RIDGE_SETTINGS:
        raise ValueError("Archived predictions disagree with frozen inputs or model settings.")
    cohorts = read_cohorts(RECORDS, MEMBERSHIP)
    folds = read_assignments(FOLDS, cohorts, frozen["n_folds"])
    features = {smiles: descriptor_vector(smiles) for smiles in sorted(folds[PRIMARY])}
    if not np.isfinite(np.stack(list(features.values()))).all():
        raise ValueError("Descriptor features must be finite.")

    predictions = []
    molecule_rows = []
    descriptor_results = {}
    with threadpool_limits(limits=1):
        for scheme in SCHEMES:
            rows, errors, by_fold = evaluate_scheme(
                scheme, folds[scheme], cohorts, features, frozen["schemes"][scheme]["folds"],
                predictor=predict_descriptors, ridge_model=DESCRIPTOR,
            )
            predictions.extend(rows)
            molecule_rows.extend(errors)
            descriptor_results[scheme] = summarize_scheme(
                errors, by_fold, frozen["verified_molecules"], models=(REFERENCE, DESCRIPTOR)
            )

    match_predictions(predictions, read_table(archive_records), DESCRIPTOR)
    matched = match_molecules(molecule_rows, read_table(archive_molecules), DESCRIPTOR, "descriptor")
    summary = {
        "protocol": "representation-protocol-002",
        "input_sha256": inputs,
        "archived_result_sha256": {path.name: hash_file(path) for path in
                                   (archive_summary, archive_records, archive_molecules)},
        "software": {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "scikit_learn": sklearn_version},
        "descriptor_order": DESCRIPTOR_NAMES,
        "preprocessing": "Weighted StandardScaler fit separately within each training fold",
        "ridge_settings": RIDGE_SETTINGS,
        "primary_scheme": PRIMARY,
        "verified_records": previous["evaluated_verified_rows"],
        "verified_molecules": frozen["verified_molecules"],
        "results": report_comparisons(descriptor_results, previous["results"], matched, DESCRIPTOR, "descriptor"),
        "descriptor_training_policy_contrasts": {
            scheme: result["paired"][DESCRIPTOR] for scheme, result in descriptor_results.items()
        },
    }

    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "record_predictions.csv", predictions)
    write_table(output / "matched_molecule_errors.csv", matched)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_comparison(output / "representation_mae.png", summary["results"], "descriptor", "Descriptor ridge",
                    "Morgan fingerprints had lower pooled MAE in every comparison")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/representation-002")
    run(parser.parse_args().output)
