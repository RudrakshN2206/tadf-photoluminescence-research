"""Explain selected held-out Morgan ridge cases and audit folded fingerprint bits."""

import argparse
import json
import math
from collections import Counter, defaultdict
from io import BytesIO
from pathlib import Path
from statistics import mean

import numpy as np
from PIL import Image
from rdkit import Chem, DataStructs
from rdkit.Chem import rdDepictor, rdFingerprintGenerator
from rdkit.Chem.Draw import rdMolDraw2D
from threadpoolctl import threadpool_limits

from compare_training_policies import VERIFIED, ROOT, fit_morgan_ridge, hash_file, read_table, write_table
from evaluate_prediction_intervals import divide_roles
from evaluate_publication_models import load_publication_inputs
from molecular_similarity import FINGERPRINT

import matplotlib.pyplot as plt

ARCHIVE = ROOT / "results/adaptive-intervals-006"
SCHEME = "publication_similarity_065"
CATEGORIES = {
    "close": "Close prediction",
    "rescued": "Adaptive interval rescue",
    "new_miss": "New adaptive interval miss",
    "persistent": "Missed by both intervals",
}


def fingerprint_info(smiles, generator):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid molecule {smiles}.")
    folded_info = rdFingerprintGenerator.AdditionalOutput()
    folded_info.AllocateBitInfoMap()
    vector = generator.GetFingerprint(mol, additionalOutput=folded_info)
    sparse_info = rdFingerprintGenerator.AdditionalOutput()
    sparse_info.AllocateBitInfoMap()
    generator.GetSparseCountFingerprint(mol, additionalOutput=sparse_info)
    grouped = defaultdict(list)
    for sparse_id, environments in sparse_info.GetBitInfoMap().items():
        folded_id = sparse_id % FINGERPRINT["bits"]
        grouped[folded_id].extend((sparse_id, int(atom), int(radius)) for atom, radius in environments)
    declared = {
        bit: Counter(environments) for bit, environments in folded_info.GetBitInfoMap().items()
    }
    derived = {bit: Counter((atom, radius) for _, atom, radius in envs) for bit, envs in grouped.items()}
    if declared != derived or set(declared) != set(vector.GetOnBits()):
        raise ValueError("Sparse and folded Morgan environments disagree.")
    return mol, vector, grouped


def load_cases(path, assigned):
    by_smiles = defaultdict(list)
    seen = set()
    for row in read_table(path):
        if row["scheme"] != SCHEME:
            continue
        smile = row["canonical_smiles"]
        if row["record_id"] in seen or int(row["evaluation_fold"]) != assigned[smile]:
            raise ValueError("Duplicate record or inconsistent archived fold.")
        seen.add(row["record_id"])
        by_smiles[smile].append(row)

    candidates = defaultdict(list)
    for smiles, rows in sorted(by_smiles.items()):
        actual = [float(row["measured_ev"]) for row in rows]
        errors = [abs(value - float(row["predicted_ev"])) for value, row in zip(actual, rows, strict=True)]
        fixed = all(row["fixed_covered"] == "1" for row in rows)
        adaptive = all(row["adaptive_covered"] == "1" for row in rows)
        identity = {"canonical_smiles": smiles, "rows": rows, "evaluation_fold": assigned[smiles],
                    "mae_ev": mean(errors), "max_error_ev": max(errors)}
        if fixed and adaptive:
            category, ranking = "close", mean(errors)
        elif adaptive or fixed:
            category, interval = ("rescued", "fixed") if adaptive else ("new_miss", "adaptive")
            ranking = -max(
                max(float(row[f"{interval}_lower_ev"]) - value,
                    value - float(row[f"{interval}_upper_ev"]), 0.0)
                for row, value in zip(rows, actual, strict=True)
            )
        else:
            category, ranking = "persistent", -max(errors)
        candidates[category].append((ranking, smiles, identity))
    missing = set(CATEGORIES) - set(candidates)
    if missing:
        raise ValueError(f"The archived results lack case categories: {sorted(missing)}.")
    chosen = [min(candidates[category], key=lambda item: item[:2])[2] | {"case": category}
              for category in CATEGORIES]
    return by_smiles, chosen, {key: len(candidates[key]) for key in CATEGORIES}


def training_support(molecules, library):
    supports = defaultdict(Counter)
    for value in molecules:
        for bit, envs in library[value][2].items():
            supports[bit].update({sparse_id for sparse_id, _, _ in envs})
    return supports


def contributions(case, model, environments, support):
    rows = []
    for bit, envs in environments.items():
        query_ids = {sparse_id for sparse_id, _, _ in envs}
        observed = set(support.get(bit, ()))
        rows.append({
            "case": case["case"], "evaluation_fold": case["evaluation_fold"],
            "canonical_smiles": case["canonical_smiles"], "bit": bit,
            "contribution_ev": float(model.coef_[bit]), "query_occurrences": len(envs),
            "query_sparse_ids": "|".join(map(str, sorted(query_ids))),
            "query_atom_radii": "|".join(f"{sparse_id}:{atom}:{radius}" for sparse_id, atom, radius in sorted(envs)),
            "training_sparse_ids": "|".join(map(str, sorted(observed))),
            "training_sparse_id_count": len(observed),
            "query_ids_seen_in_training": len(query_ids & observed),
            "folded_bit_ambiguous_in_query_or_training": int(len(query_ids | observed) > 1),
        })
    return sorted(rows, key=lambda row: (-abs(row["contribution_ev"]), row["bit"]))


def explain_case(case, model, library, train, support):
    smiles = case["canonical_smiles"]
    _, fingerprint, environments = library[smiles]
    contributions_out = contributions(case, model, environments, support)
    intercept = float(model.intercept_)
    reconstructed = intercept + math.fsum(row["contribution_ev"] for row in contributions_out)
    rows = case["rows"]
    center = float(rows[0]["predicted_ev"])
    if not math.isclose(reconstructed, center, rel_tol=0, abs_tol=2e-12):
        raise ValueError("Active bit contributions do not reconstruct the archived prediction.")
    nearest_scores = DataStructs.BulkTanimotoSimilarity(fingerprint, [library[value][1] for value in train])
    nearest_index = int(np.argmax(nearest_scores))
    similarity = float(nearest_scores[nearest_index])
    if any(float(row["nearest_training_tanimoto"]) != similarity for row in rows):
        raise ValueError("Recomputed nearest training similarity disagrees with the archive.")
    positive = next(row for row in contributions_out if row["contribution_ev"] > 0)
    negative = next(row for row in contributions_out if row["contribution_ev"] < 0)
    info = {
        "case": case["case"], "label": CATEGORIES[case["case"]], "canonical_smiles": smiles,
        "evaluation_fold": case["evaluation_fold"], "calibration_fold": int(rows[0]["calibration_fold"]),
        "record_ids": [row["record_id"] for row in rows],
        "measurement_dois": sorted({row["measurement_doi"] for row in rows}),
        "measured_ev": [float(row["measured_ev"]) for row in rows],
        "predicted_ev": center, "mae_ev": case["mae_ev"], "max_residual_ev": case["max_error_ev"],
        "fixed_interval_ev": [float(rows[0][key]) for key in ("fixed_lower_ev", "fixed_upper_ev")],
        "adaptive_interval_ev": [float(rows[0][key]) for key in ("adaptive_lower_ev", "adaptive_upper_ev")],
        "fixed_covers_all_measurements": all(row["fixed_covered"] == "1" for row in rows),
        "adaptive_covers_all_measurements": all(row["adaptive_covered"] == "1" for row in rows),
        "nearest_training_smiles": train[nearest_index], "nearest_training_tanimoto": similarity,
        "intercept_ev": intercept,
        "sum_active_contributions_ev": math.fsum(row["contribution_ev"] for row in contributions_out),
        "reconstructed_ev": reconstructed, "active_bits": len(contributions_out),
        "ambiguous_active_bits": sum(row["folded_bit_ambiguous_in_query_or_training"] for row in contributions_out),
        "top_positive": positive, "top_negative": negative,
    }
    return info, contributions_out


def highlight_environment(mol, environments, color):
    drawing_mol = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(drawing_mol)
    atoms, bonds = set(), set()
    for _, center, radius in environments:
        atoms.add(center)
        for bond_id in Chem.FindAtomEnvironmentOfRadiusN(drawing_mol, radius, center):
            bond = drawing_mol.GetBondWithIdx(bond_id)
            bonds.add(bond_id)
            atoms.update((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
    drawer = rdMolDraw2D.MolDraw2DCairo(600, 335)
    drawer.drawOptions().padding = 0.12
    drawer.DrawMolecule(drawing_mol, sorted(atoms), sorted(bonds),
                        {atom: color for atom in atoms}, {bond: color for bond in bonds})
    drawer.FinishDrawing()
    with Image.open(BytesIO(drawer.GetDrawingText())) as image:
        return np.array(image.convert("RGB"))


def plot_cases(path, cases, library):
    fig, axes = plt.subplots(len(cases), 3, figsize=(12, 10.5),
                             gridspec_kw={"width_ratios": [0.95, 1, 1]}, layout="constrained")
    fig.suptitle("Four held-out Morgan ridge predictions", fontsize=18, fontweight="bold")
    for axes_row, case in zip(axes, cases, strict=True):
        info, down, up = axes_row
        info.axis("off")
        info.text(0.01, 0.88, case["label"], fontsize=12, fontweight="bold")
        measured = " / ".join(f"{value:.3f}" for value in case["measured_ev"])
        ids = ", ".join(case["record_ids"])
        info.text(0.01, 0.68, f"Record {ids}   ·   Fold {case['evaluation_fold']}", fontsize=10)
        info.text(0.01, 0.51, f"Measured {measured} eV\nPredicted {case['predicted_ev']:.3f} eV", fontsize=10,
                  va="top", linespacing=1.35)
        fixed = "covered" if case["fixed_covers_all_measurements"] else "missed"
        adaptive = "covered" if case["adaptive_covers_all_measurements"] else "missed"
        info.text(0.01, 0.23, f"Fixed {fixed}   ·   Adaptive {adaptive}", fontsize=9)
        info.text(0.01, 0.09, f"Nearest training similarity {case['nearest_training_tanimoto']:.3f}",
                  fontsize=9, color="#4c545a")
        mol, _, environments = library[case["canonical_smiles"]]
        for ax, term, label, color in (
            (down, case["top_negative"], "Lowers prediction", (0.27, 0.65, 0.73)),
            (up, case["top_positive"], "Raises prediction", (0.95, 0.56, 0.32)),
        ):
            ax.imshow(highlight_environment(mol, environments[term["bit"]], color))
            ax.axis("off")
            flag = "  ·  shared bit" if term["folded_bit_ambiguous_in_query_or_training"] else ""
            ax.set_title(f"{label}  |  Bit {term['bit']}  |  {term['contribution_ev']:+.3f} eV{flag}", fontsize=9)
    fig.supxlabel("The signed value applies to the bit. A shared bit has more than one observed sparse identifier.",
                  fontsize=9, color="#4c545a")
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def run(output):
    inputs, versions, frozen, cohorts, assignments = load_publication_inputs()
    summary_path = ARCHIVE / "summary.json"
    records_path = ARCHIVE / "matched_record_intervals.csv"
    baseline = json.loads(summary_path.read_text(encoding="utf-8"))
    if baseline["input_sha256"] != inputs or baseline["protocol"] != "adaptive-interval-protocol-006":
        raise ValueError("Archived predictions disagree with the locked data.")
    assigned = assignments[SCHEME]
    archived, selected, category_counts = load_cases(records_path, assigned)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=FINGERPRINT["radius"], fpSize=FINGERPRINT["bits"])
    library = {smiles: fingerprint_info(smiles, generator) for smiles in sorted(assigned)}
    features = {value: np.asarray(info[1], dtype=np.uint8) for value, info in library.items()}
    examples = {}
    all_contributions = []
    checked = set()
    max_difference = 0.0
    with threadpool_limits(limits=1):
        for fold in range(1, frozen["n_folds"] + 1):
            roles = divide_roles(cohorts, assigned, fold, fold % frozen["n_folds"] + 1)
            evaluation = roles["evaluation"]
            indexed = {row["record_id"]: row for value in archived.values() for row in value
                       if int(row["evaluation_fold"]) == fold}
            expected_ids = {row["upstream_id"] for row in evaluation}
            if set(indexed) != expected_ids:
                raise ValueError("Archived evaluation rows disagree with the frozen fold.")
            model = fit_morgan_ridge(roles["training"], features)
            estimates = model.predict(np.stack([features[row["canonical_smiles"]] for row in evaluation]))
            for row, estimate in zip(evaluation, estimates, strict=True):
                cached = indexed[row["upstream_id"]]
                if (cached["canonical_smiles"] != row["canonical_smiles"]
                        or float(cached["measured_ev"]) != row["energy_ev"]
                        or cached["measurement_doi"] != row["measurement_doi"]
                        or int(cached["calibration_fold"]) != fold % frozen["n_folds"] + 1):
                    raise ValueError("Archived verified source facts disagree with the frozen cohort.")
                difference = abs(estimate - float(cached["predicted_ev"]))
                if difference > 2e-12:
                    raise ValueError("A reconstructed center disagrees with the archive.")
                max_difference = max(max_difference, float(difference))
            checked.update(expected_ids)
            train = sorted({row["canonical_smiles"] for row in roles["training"]})
            support = training_support(train, library)
            for case in selected:
                if case["evaluation_fold"] == fold:
                    info, contribution_rows = explain_case(case, model, library, train, support)
                    examples[case["case"]] = info
                    all_contributions.extend(contribution_rows)

    if len(archived) != frozen["verified_molecules"] or len(checked) != len(cohorts[VERIFIED]):
        raise ValueError("The reconstruction did not cover the full verified cohort.")
    ordered = [examples[category] for category in CATEGORIES]
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "active_bit_contributions.csv", all_contributions)
    (output / "summary.json").write_text(json.dumps({
        "protocol": "explanation-protocol-007", "input_sha256": inputs, "software": versions,
        "archive_sha256": {path.name: hash_file(path) for path in (summary_path, records_path)},
        "scheme": SCHEME, "verified_evaluation_records_reconstructed": len(checked),
        "max_center_difference_ev": max_difference, "candidate_molecules_by_outcome": category_counts,
        "cases": ordered,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_cases(output / "morgan_case_explanations.png", ordered, library)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/morgan-explanations-007")
    run(parser.parse_args().output)
