"""Audit TadfPL and compare grouped five-fold baselines on toluene data."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn import __version__ as sklearn_version
from sklearn.dummy import DummyRegressor
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error
from sklearn.model_selection import GroupKFold, KFold


ROOT = Path(__file__).resolve().parents[1]
SOLVENT = "Cc1ccccc1"
SEED = 42
FOLDS = 5


def read_records(path):
    with path.open(newline="", encoding="utf-8-sig") as source:
        rows = list(csv.DictReader(source))
    for row in rows:
        molecule = Chem.MolFromSmiles(row["canonical_smiles"])
        energy = float(row["pl"])
        solvent = row["solvent"].strip()
        if molecule is None or not np.isfinite(energy) or energy <= 0 or not solvent:
            raise ValueError(f"Invalid structure, PL energy or solvent for {row['mol_id']}")
        yield Chem.MolToSmiles(molecule), solvent, energy


def score(actual, predicted):
    return {
        "mae_ev": float(mean_absolute_error(actual, predicted)),
        "rmse_ev": float(root_mean_squared_error(actual, predicted)),
        "r2": float(r2_score(actual, predicted)),
    }


def run(source, output):
    records = list(read_records(source))
    solvent_counts = Counter(solvent for _, solvent, _ in records)
    unique_records = sorted(set(records))
    toluene = defaultdict(list)
    for smiles, solvent, energy in unique_records:
        if solvent == SOLVENT:
            toluene[smiles].append(energy)

    smiles = sorted(toluene)
    molecules = [Chem.MolFromSmiles(value) for value in smiles]
    scaffolds = np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=mol) for mol in molecules])
    if not np.all(scaffolds != ""):
        raise ValueError("Acyclic structures need an explicit scaffold grouping policy.")
    scaffold_counts = Counter(scaffolds.tolist())
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    features = np.stack([generator.GetFingerprintAsNumPy(mol) for mol in molecules])
    actual = np.array([np.mean(toluene[value]) for value in smiles])

    folds = {
        "random_molecule": KFold(n_splits=FOLDS, shuffle=True, random_state=SEED).split(features),
        "held_out_scaffold": GroupKFold(n_splits=FOLDS).split(features, groups=scaffolds),
    }
    models = {"median": DummyRegressor(strategy="median"), "morgan_ridge": Ridge(alpha=1.0, solver="lsqr")}
    predictions = []
    metrics = {}
    for split, indices in folds.items():
        out_of_fold = {name: np.full(len(actual), np.nan) for name in models}
        metrics[split] = {"folds": []}
        for fold, (train, test) in enumerate(indices, start=1):
            overlap = set(scaffolds[train]) & set(scaffolds[test])
            if split == "held_out_scaffold" and overlap:
                raise RuntimeError("Scaffold overlap between train and test.")
            metrics[split]["folds"].append({
                "fold": fold,
                "train_molecules": len(train),
                "test_molecules": len(test),
                "shared_scaffolds": len(overlap),
            })
            for name, model in models.items():
                fitted = model.fit(features[train], actual[train])
                estimated = fitted.predict(features[test])
                out_of_fold[name][test] = estimated
                for idx, prediction in zip(test, estimated):
                    predictions.append((split, fold, name, smiles[idx], scaffolds[idx], actual[idx], prediction))
        metrics[split]["pooled_out_of_fold"] = {
            name: score(actual, estimates) for name, estimates in out_of_fold.items()
        }

    audit = {
        "csv_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "versions": {"rdkit": rdBase.rdkitVersion, "scikit_learn": sklearn_version, "numpy": np.__version__},
        "source_rows": len(records),
        "valid_source_rows": len(records),
        "unique_canonical_molecules": len({smiles for smiles, _, _ in records}),
        "exact_structure_solvent_energy_duplicates": len(records) - len(unique_records),
        "solvent_counts_by_smiles": dict(solvent_counts.most_common()),
        "toluene_source_rows": solvent_counts[SOLVENT],
        "toluene_unique_molecules": len(smiles),
        "toluene_molecules_with_multiple_distinct_measurements": sum(len(values) > 1 for values in toluene.values()),
        "toluene_scaffolds": len(scaffold_counts),
        "largest_toluene_scaffold_group": max(scaffold_counts.values()),
        "toluene_molecule_average_energy_ev": {"min": float(actual.min()), "max": float(actual.max())},
        "metrics": metrics,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / "pilot_summary.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    with (output / "pilot_predictions.csv").open("w", newline="", encoding="utf-8") as destination:
        writer = csv.writer(destination)
        writer.writerow(["split", "fold", "model", "smiles", "scaffold", "actual_ev", "predicted_ev"])
        writer.writerows(predictions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "data" / "raw" / "github-64e0149" / "TadfPL.csv")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "pilot-001")
    args = parser.parse_args()
    run(args.data, args.output)
