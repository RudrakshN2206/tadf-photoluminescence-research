"""Replay the follow-up wavelength checks and the review of papers in sparse folds."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from screen_compound_roles import (
    FOLDS, RECORDS, ROLES, ROOT, UNRESOLVED, describe, emitter_fold_coverage, hash_file, read_table, write_table,
)

SCREEN = ROOT / "results/compound-role-audit-008/publication_screen.csv"
PRIOR = ROOT / "results/flagged-source-review-009"
EVIDENCE = ROOT / "data/curation/fold_source_review_010.tsv"
WAVELENGTH_STATUSES = ("primary_match", "figure_consistent", "annotation_only", "unresolved", "source_conflict")
SCHEMES = ("publication_only", "publication_similarity_065")
PRIORITY_MINIMUM = 2


def rank_papers(roles, assignments, sparse, titles):
    """Count potential new molecules in the sparsest folds of each saved scheme."""
    known_emitters = {row["canonical_smiles"] for row in roles
                      if row["role"] == "TADF emitter" and row["author_verified"] == "1"}
    unresolved = defaultdict(list)
    for row in roles:
        if row["role"] == UNRESOLVED and row["author_verified"] == "1":
            unresolved[row["measurement_doi"]].append(row)

    ranked = []
    for doi, rows in unresolved.items():
        molecules = {row["canonical_smiles"] for row in rows} - known_emitters
        contributions = {scheme: sum(assignments[scheme][mol] in sparse[scheme] for mol in molecules)
                         for scheme in SCHEMES}
        ranked.append({
            "measurement_doi": doi,
            "title": titles[doi],
            "unresolved_verified_record_ids": "|".join(sorted((row["record_id"] for row in rows), key=int)),
            "unresolved_verified_records": len(rows),
            "candidate_molecules": len(molecules),
            **contributions,
            "priority_score": sum(contributions.values()),
        })
    return sorted(ranked, key=lambda row: (
        -row["priority_score"], -row["unresolved_verified_records"], row["measurement_doi"],
    ))


def run(output):
    previous = read_table(PRIOR / "record_roles.csv")
    previous_checks = read_table(PRIOR / "priority_records.csv")
    pending = {row["record_id"] for row in previous_checks if row["condition_status"] != "primary_match"}
    published = {row["upstream_id"]: row for row in read_table(RECORDS)}
    titles = {row["measurement_doi"]: row["title"] for row in read_table(SCREEN)}
    assignments = defaultdict(dict)
    for row in read_table(FOLDS):
        assignments[row["scheme"]][row["canonical_smiles"]] = int(row["held_out_fold"])
    before = emitter_fold_coverage(previous)
    sparse = {scheme: {fold for fold, count in before[scheme].items() if count == min(before[scheme].values())}
              for scheme in SCHEMES}
    ranked = rank_papers(previous, assignments, sparse, titles)
    selected = [row for row in ranked if row["priority_score"] >= PRIORITY_MINIMUM]
    expansion_ids = {record_id for row in selected for record_id in row["unresolved_verified_record_ids"].split("|")}
    with EVIDENCE.open(encoding="utf-8", newline="") as source:
        entries = list(csv.DictReader(source, delimiter="\t"))
    evidence = {row["record_id"]: row for row in entries}
    if len(evidence) != len(entries) or set(evidence) != pending | expansion_ids or pending & expansion_ids:
        raise ValueError("The evidence must cover both frozen queues exactly once.")

    reviewed = []
    updated = []
    for row in previous:
        identity = row["record_id"]
        entry = evidence.get(identity)
        if entry is None:
            updated.append(row)
            continue
        if (row["measurement_doi"] != entry["measurement_doi"] or row["author_verified"] != "1"
                or entry["role"] not in (*ROLES, UNRESOLVED)
                or entry["wavelength_status"] not in WAVELENGTH_STATUSES or any(not item for item in entry.values())):
            raise ValueError(f"Invalid source review for record {identity}.")
        updated.append(row | {
            "role": entry["role"], "compound": entry["compound"],
            "role_evidence": entry["source_locator"], "measurement_context_evidence": entry["finding"],
        })
        reviewed.append(entry | {
            "review_queue": "wavelength_recheck" if identity in pending else "sparse_fold_publication",
            "wavelength_nm": published[identity]["wavelength_nm"],
            "canonical_smiles": row["canonical_smiles"],
            **{f"{scheme}_fold": assignments[scheme][row["canonical_smiles"]] for scheme in SCHEMES},
        })
    rechecked = [row for row in reviewed if row["record_id"] in pending]
    expanded = [row for row in reviewed if row["record_id"] in expansion_ids]
    primary_match_ids = {row["record_id"] for row in reviewed if row["wavelength_status"] == "primary_match"}
    primary_match_ids.update(row["record_id"] for row in previous_checks if row["condition_status"] == "primary_match")
    primary_emitters = [row for row in updated if row["record_id"] in primary_match_ids and row["role"] == "TADF emitter"]
    inputs = (SCREEN, PRIOR / "record_roles.csv", PRIOR / "priority_records.csv", FOLDS, RECORDS, EVIDENCE)
    summary = {
        "input_sha256": {path.name: hash_file(path) for path in inputs},
        "sparse_folds_before_review": {scheme: sorted(folds) for scheme, folds in sparse.items()},
        "unresolved_publications_ranked": len(ranked),
        "fold_review_priority_minimum": PRIORITY_MINIMUM,
        "fold_review_publications": len(selected),
        "rechecked_records": len(rechecked),
        "rechecked_by_wavelength_status": dict(Counter(row["wavelength_status"] for row in rechecked)),
        "new_records_reviewed": len(expanded),
        "new_records_by_role": dict(Counter(row["role"] for row in expanded)),
        "new_records_by_wavelength_status": dict(Counter(row["wavelength_status"] for row in expanded)),
        "evidence_conflict_record_ids": [row["record_id"] for row in reviewed if row["wavelength_status"] == "source_conflict"],
        "development_by_role": {
            role: describe([row for row in updated if row["role"] == role]) for role in (*ROLES, UNRESOLVED)
        },
        "development_verified_emitter_role_by_fold": emitter_fold_coverage(updated),
        "primary_matched_emitters_reviewed_in_009_and_010": describe(primary_emitters),
        "primary_matched_emitters_reviewed_in_009_and_010_by_fold": emitter_fold_coverage(primary_emitters),
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "publication_queue.csv", ranked)
    write_table(output / "source_checks.csv", reviewed)
    write_table(output / "record_roles.csv", updated)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/fold-source-review-010")
    run(parser.parse_args().output)
