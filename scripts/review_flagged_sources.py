"""Summarize the source review of the frozen priority queue from audit 008."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from screen_compound_roles import (
    FOLDS, RECORDS, ROLES, ROOT, UNRESOLVED, describe, emitter_fold_coverage, hash_file, read_table, write_table,
)

PREVIOUS = ROOT / "results/compound-role-audit-008"
REVIEW = ROOT / "data/curation/flagged_source_review_009.tsv"
CONDITION_STATUSES = ("primary_match", "annotation_only", "unresolved")


def run(output):
    original = read_table(PREVIOUS / "record_roles.csv")
    screen = read_table(PREVIOUS / "publication_screen.csv")
    flagged = {row["measurement_doi"] for row in screen if row["mixed_role_screen"] == "1"}
    priority = {row["record_id"]: row for row in original if row["measurement_doi"] in flagged
                and row["author_verified"] == "1" and row["role"] == UNRESOLVED}
    published = {row["upstream_id"]: row for row in read_table(RECORDS)}
    with REVIEW.open(encoding="utf-8", newline="") as source:
        reviewed = list(csv.DictReader(source, delimiter="\t"))
    by_id = {row["record_id"]: row for row in reviewed}
    if set(by_id) != set(priority) or len(by_id) != len(reviewed):
        raise ValueError("The source review must cover each frozen priority record exactly once.")

    for row in reviewed:
        record_id = row["record_id"]
        if (row["measurement_doi"] != priority[record_id]["measurement_doi"]
                or row["role"] not in (*ROLES, UNRESOLVED)
                or row["condition_status"] not in CONDITION_STATUSES
                or any(not value for value in row.values())):
            raise ValueError(f"Incomplete or inconsistent source review for record {record_id}.")
        row["wavelength_nm"] = published[record_id]["wavelength_nm"]
        row["canonical_smiles"] = priority[record_id]["canonical_smiles"]
    reviewed.sort(key=lambda row: int(row["record_id"]))

    updated = []
    for row in original:
        detail = by_id.get(row["record_id"])
        if detail:
            row = row | {
                "role": detail["role"], "compound": detail["compound"],
                "role_evidence": detail["role_locator"],
                "measurement_context_evidence": detail["condition_evidence"],
            }
        updated.append(row)
    jointly_verified_ids = {row["record_id"] for row in reviewed
                            if row["role"] == "TADF emitter" and row["condition_status"] == "primary_match"}
    jointly_verified = [row for row in updated if row["record_id"] in jointly_verified_ids]
    roles = (*ROLES, UNRESOLVED)
    inputs = (PREVIOUS / "publication_screen.csv", PREVIOUS / "record_roles.csv", REVIEW, RECORDS, FOLDS)
    summary = {
        "protocol": "compound-role-protocol-008",
        "input_sha256": {path.name: hash_file(path) for path in inputs},
        "priority_records_reviewed": len(reviewed),
        "priority_measurement_publications": len({row["measurement_doi"] for row in reviewed}),
        "priority_by_role": dict(Counter(row["role"] for row in reviewed)),
        "priority_by_measurement_status": dict(Counter(row["condition_status"] for row in reviewed)),
        "priority_emitter_role_and_primary_measurement_match": describe(jointly_verified),
        "priority_emitter_role_and_primary_measurement_match_by_fold": emitter_fold_coverage(jointly_verified),
        "development_by_role": {role: describe([row for row in updated if row["role"] == role]) for role in roles},
        "development_verified_emitter_role_by_fold": emitter_fold_coverage(updated),
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "priority_records.csv", reviewed)
    write_table(output / "record_roles.csv", updated)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/flagged-source-review-009")
    run(parser.parse_args().output)
