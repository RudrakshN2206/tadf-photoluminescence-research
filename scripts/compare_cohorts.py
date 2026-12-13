"""Build traceable candidate cohorts without fitting a model."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
RECORDS = ROOT / "results/audit-001/published_records.csv"
DECISIONS = ROOT / "data/curation/repeat_decisions.tsv"
REPEATS = ROOT / "results/audit-001/repeated_measurements.csv"
TOLUENE = "Cc1ccccc1"
PARTITIONS = ("train", "val", "test")


def read_table(path, delimiter=","):
    with path.open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source, delimiter=delimiter))


def group_key(row):
    return row["canonical_smiles"], row["solvent_smiles"]


def read_dispositions(decisions, repeats):
    expected = {}
    for row in repeats:
        expected.setdefault(group_key(row), set()).add(row["upstream_id"])
    groups = {frozenset(ids) for ids in expected.values()}
    dispositions = {}
    measurement_dois = {}
    for review in decisions:
        group = frozenset(review["record_ids"].split(","))
        if group not in groups:
            raise ValueError(f"Unexpected or duplicate repeat group: {sorted(group)}")
        groups.remove(group)
        assigned = {}
        for status in ("hold", "exclude", "collapse"):
            for record_id in filter(None, review[status + "_ids"].split(",")):
                if record_id not in group or record_id in assigned:
                    raise ValueError(f"Invalid or duplicate state for record {record_id}")
                assigned[record_id] = status
        dispositions.update({record_id: assigned.get(record_id, "retain") for record_id in group})
        for correction in filter(None, review["measurement_doi_overrides"].split(",")):
            record_id, doi = correction.split("=", 1)
            if record_id not in group or record_id in assigned or record_id in measurement_dois:
                raise ValueError(f"Invalid measurement DOI override for record {record_id}")
            if not doi.startswith("10.") or "/" not in doi:
                raise ValueError(f"Invalid measurement DOI: {doi}")
            measurement_dois[record_id] = doi
    if groups:
        raise ValueError("Missing decisions for one or more repeat groups.")
    return dispositions, measurement_dois


def stats(rows):
    wavelengths = [float(row["wavelength_nm"]) for row in rows]
    energies = [float(row["energy_ev"]) for row in rows]
    return {
        "rows": len(rows),
        "molecules": len({row["canonical_smiles"] for row in rows}),
        "verified_rows": sum(row["author_verified"] == "1" for row in rows),
        "source_dois": len({row["measurement_doi"] for row in rows}),
        "molecule_solvent_groups": len({group_key(row) for row in rows}),
        "solvent_counts": dict(sorted(Counter(row["solvent_smiles"] for row in rows).items())),
        "wavelength_nm_min_median_max": [min(wavelengths), median(wavelengths), max(wavelengths)],
        "energy_ev_min_median_max": [min(energies), median(energies), max(energies)],
    }


def build_candidates(records):
    candidates = {}
    for name in ("verified_toluene", "broader_toluene", "solvent_aware"):
        partitions = {}
        for split in PARTITIONS:
            rows = [
                row for row in records
                if row["source_split"] == split
                and (name == "solvent_aware" or row["solvent_smiles"] == TOLUENE)
                and (
                    (split == "train" and name in {"broader_toluene", "solvent_aware"})
                    or row["author_verified"] == "1"
                )
            ]
            partitions[split] = rows
        candidates[name] = partitions
    return candidates


def run(output):
    records = read_table(RECORDS)
    decisions = read_table(DECISIONS, delimiter="\t")
    dispositions, measurement_dois = read_dispositions(decisions, read_table(REPEATS))
    eligible = [
        row | {"measurement_doi": measurement_dois.get(row["upstream_id"], row["doi"])}
        for row in records if dispositions.get(row["upstream_id"], "retain") == "retain"
    ]
    candidates = build_candidates(eligible)
    manifest = []
    summaries = {}
    for name, partitions in candidates.items():
        summary = {}
        molecules_by_split = {
            split: {row["canonical_smiles"] for row in rows} for split, rows in partitions.items()
        }
        for left, right in combinations(PARTITIONS, 2):
            if molecules_by_split[left] & molecules_by_split[right]:
                raise ValueError(f"Molecule crosses author {left}/{right} for {name}.")
        training_dois = {row["measurement_doi"] for row in partitions["train"]}
        for split, rows in partitions.items():
            summary[split] = stats(rows)
            group_sizes = Counter(map(group_key, rows))
            if split != "train":
                summary[split]["shared_dois_with_train"] = len(training_dois & {row["measurement_doi"] for row in rows})
            manifest.extend({
                "candidate": name,
                "partition": split,
                "record_id": row["upstream_id"],
                "measurement_doi": row["measurement_doi"],
                "measurement_weight": 1 / group_sizes[group_key(row)],
                "common_toluene_evaluation": int(split != "train" and row["solvent_smiles"] == TOLUENE),
            } for row in rows)
        summaries[name] = summary

    for split in ("val", "test"):
        id_sets = [
            {row["upstream_id"] for row in partitions[split] if row["solvent_smiles"] == TOLUENE}
            for partitions in candidates.values()
        ]
        if any(ids != id_sets[0] for ids in id_sets[1:]):
            raise ValueError(f"Common toluene {split} partitions differ.")

    result = {
        "input_sha256": {
            str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (RECORDS, REPEATS, DECISIONS)
        },
        "reviewed_groups": len(decisions),
        "reviewed_records_by_disposition": dict(sorted(Counter(dispositions.values()).items())),
        "published_rows": len(records),
        "eligible_rows": len(eligible),
        "measurement_doi_overrides": measurement_dois,
        "candidates": summaries,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    with (output / "membership.csv").open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/cohorts-001")
    run(parser.parse_args().output)
