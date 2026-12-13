"""Reconcile the publisher's TadfPL release with a pinned GitHub snapshot."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from collections import Counter, defaultdict
from decimal import Decimal
from functools import cache
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
ARCHIVE = RAW / "acs-si" / "ci6c00425_si_002.zip"
GITHUB = RAW / "github-64e0149"
SPLITS = ("train", "val", "test")
TOLUENE = "Cc1ccccc1"
EV_NM_FACTOR = 1239.842


def read_rows(source, delimiter=","):
    return list(csv.DictReader(source, delimiter=delimiter))


@cache
def canonical(smiles):
    molecule = Chem.MolFromSmiles(smiles) if smiles else None
    if molecule is None or not molecule.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    return Chem.MolToSmiles(molecule)


def measurement_key(structure, solvent, energy):
    value = Decimal(energy)
    if not value.is_finite() or value <= 0:
        raise ValueError(f"Invalid PL energy: {energy!r}")
    return canonical(structure), canonical(solvent), value


def master_key(row):
    return measurement_key(row["canonical_smiles"], row["solvent"], row["pl"])


def split_key(row):
    return measurement_key(row["canonical_smiles"], row["solvent_smiles"], row["eV"])


def join_splits(split_rows):
    return [row | {"source_split": split} for split, rows in split_rows.items() for row in rows]


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def row_summary(rows):
    return {
        "rows": len(rows),
        "verified_rows": sum(row["corrected"] == "1" for row in rows),
        "unique_molecules": len({canonical(row["canonical_smiles"]) for row in rows}),
        "unique_dois": len({row["doi"] for row in rows}),
    }


def run(output):
    with ZipFile(ARCHIVE) as archive:
        def read_published(name, delimiter):
            with archive.open(f"tadf-pl-datasets/{name}.csv") as member:
                return read_rows(io.TextIOWrapper(member, encoding="utf-8-sig", newline=""), delimiter)

        master = read_published("TadfPL", ",")
        published = join_splits({split: read_published(split, "|") for split in SPLITS})

    github_master = read_rows((GITHUB / "TadfPL.csv").read_text(encoding="utf-8-sig").splitlines())
    github = join_splits({
        split: read_rows((GITHUB / f"{split}.csv").read_text(encoding="utf-8-sig").splitlines(), "|")
        for split in SPLITS
    })
    master_counts = Counter(map(master_key, master))
    published_counts = Counter(map(split_key, published))
    if master_counts != published_counts or master != github_master:
        raise ValueError("Published split records or GitHub master do not reconcile with the published master.")

    published_by_id = {row["_id"]: row for row in published}
    github_by_id = {row["_id"]: row for row in github}
    if len(published_by_id) != len(published) or len(github_by_id) != len(github):
        raise ValueError("A split release contains duplicate upstream IDs.")

    differences = [
        {"upstream_id": record_id, "change": "github_only", "github_split": row["source_split"],
         "published_split": ""}
        for record_id, row in github_by_id.items() if record_id not in published_by_id
    ]
    differences += [
        {"upstream_id": record_id, "change": "publisher_only", "github_split": "",
         "published_split": row["source_split"]}
        for record_id, row in published_by_id.items() if record_id not in github_by_id
    ]
    for record_id in published_by_id.keys() & github_by_id.keys():
        journal_row = published_by_id[record_id]
        github_row = github_by_id[record_id]
        changed = [field for field in journal_row if journal_row[field] != github_row[field]]
        if changed:
            differences.append({
                "upstream_id": record_id, "change": "changed:" + ",".join(changed),
                "github_split": github_row["source_split"], "published_split": journal_row["source_split"],
            })

    records = []
    conversion_errors = []
    for raw in published:
        structure, solvent, energy = split_key(raw)
        verification = raw["corrected"]
        wavelength = float(raw["standard_value"])
        doi = raw["doi"].strip().lower().removeprefix("https://doi.org/")
        if verification not in {"0", "1"} or not doi.startswith("10.") or "/" not in doi:
            raise ValueError(f"Invalid verification flag or DOI for upstream record {raw['_id']}")
        if not math.isfinite(wavelength) or wavelength <= 0:
            raise ValueError(f"Invalid wavelength for upstream record {raw['_id']}")
        conversion_errors.append(abs(wavelength * float(energy) - EV_NM_FACTOR))
        records.append({
            "upstream_id": raw["_id"], "source_split": raw["source_split"], "doi": doi,
            "author_verified": verification, "solvent_label": raw["solvent"],
            "solvent_smiles": solvent, "canonical_smiles": structure,
            "wavelength_nm": raw["standard_value"], "energy_ev": raw["eV"],
            "structure_solvent_energy_multiplicity": published_counts[(structure, solvent, energy)],
        })
    if max(conversion_errors) > 1e-6:
        raise ValueError("The published nm and eV columns are inconsistent.")

    grouped = defaultdict(list)
    for row in records:
        grouped[(row["canonical_smiles"], row["solvent_smiles"])].append(row)
    repeated_records = []
    exact_repeats = distinct_value_groups = 0
    for group in grouped.values():
        energies = {Decimal(row["energy_ev"]) for row in group}
        exact_repeats += len(group) - len(energies)
        distinct_value_groups += len(energies) > 1
        if len(group) > 1:
            repeated_records.extend(row | {
                "group_rows": len(group), "distinct_energies": len(energies),
                "group_dois": len({row["doi"] for row in group}),
            } for row in group)

    by_split = {split: [row for row in records if row["source_split"] == split] for split in SPLITS}
    overlap = {}
    for left, right in itertools.combinations(SPLITS, 2):
        overlap[f"{left}/{right}"] = {
            field: len({row[field] for row in by_split[left]} & {row[field] for row in by_split[right]})
            for field in ("canonical_smiles", "doi")
        }

    manifest_paths = [ARCHIVE] + [GITHUB / f"{name}.csv" for name in ("TadfPL", *SPLITS)]
    summary = {
        "rdkit_version": rdBase.rdkitVersion,
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in manifest_paths},
        "publisher": row_summary(published),
        "publisher_splits": {split: row_summary([row for row in published if row["source_split"] == split])
                             for split in SPLITS},
        "github": row_summary(github),
        "github_splits": {split: row_summary([row for row in github if row["source_split"] == split])
                          for split in SPLITS},
        "release_difference_counts": dict(sorted(Counter(row["change"] for row in differences).items())),
        "publisher_master_matches_publisher_splits_as_multiset": True,
        "github_master_matches_publisher_master_values_and_order": True,
        "publisher_split_overlap_counts": overlap,
        "published_energy_wavelength_max_abs_product_error_ev_nm": max(conversion_errors),
        "energy_range_ev": [min(float(row["energy_ev"]) for row in records),
                            max(float(row["energy_ev"]) for row in records)],
        "wavelength_range_nm": [min(float(row["wavelength_nm"]) for row in records),
                               max(float(row["wavelength_nm"]) for row in records)],
        "solvent_rows": dict(sorted(Counter(row["solvent_smiles"] for row in records).items())),
        "toluene": {
            "rows": sum(row["solvent_smiles"] == TOLUENE for row in records),
            "verified_rows": sum(row["solvent_smiles"] == TOLUENE and row["author_verified"] == "1"
                                 for row in records),
            "unique_molecules": len({row["canonical_smiles"] for row in records
                                     if row["solvent_smiles"] == TOLUENE}),
            "verified_unique_molecules": len({row["canonical_smiles"] for row in records
                                              if row["solvent_smiles"] == TOLUENE
                                              and row["author_verified"] == "1"}),
        },
        "repeated_structure_solvent_groups": sum(len(group) > 1 for group in grouped.values()),
        "structure_solvent_groups_with_distinct_energies": distinct_value_groups,
        "redundant_exact_measurement_rows": exact_repeats,
    }

    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "published_records.csv", records[0].keys(), records)
    write_table(output / "repeated_measurements.csv",
                [*records[0], "group_rows", "distinct_energies", "group_dois"], repeated_records)
    write_table(output / "split_release_differences.csv",
                ["upstream_id", "change", "github_split", "published_split"],
                sorted(differences, key=lambda row: int(row["upstream_id"])))
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "audit-001")
    run(parser.parse_args().output)
