"""Replay source review 013 and freeze development membership for the source holds."""

import argparse
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from audit_emitter_measurements import CHECKS_009, CHECKS_010, EMITTER, HOLDS, MATCH, ROLES, read_ledger
from evaluate_publication_models import load_publication_inputs
from evaluate_source_quality import filter_cohorts
from screen_compound_roles import (
    RECORDS, ROOT, ROLES as DOCUMENTED_ROLES, UNRESOLVED, describe, emitter_fold_coverage,
    hash_file, read_table, write_table,
)

PRIOR = ROOT / "results/emitter-measurement-012"
SCREEN = ROOT / "results/compound-role-audit-008/publication_screen.csv"
LEDGER = ROOT / "data/curation/emitter_measurement_review_013.tsv"
PROTOCOL = ROOT / "docs/emitter-measurement-protocol-013.md"
COMBINED = "publication_similarity_065"
PAPERS_PER_FOLD = 5
TEMPERATURE = "temperature_flag"
CONFLICT = "source_conflict"
STATUSES = (MATCH, CONFLICT, TEMPERATURE, "figure_consistent", "annotation_only", UNRESOLVED)
TITLE_CUE = re.compile(r"\b(?:TADF|delayed fluorescence)\b", re.IGNORECASE)


def rank_queue(roles, titles, folds, targets, exact, screened, held):
    papers = defaultdict(list)
    exact_molecules = {row["canonical_smiles"] for row in exact}
    for row in roles.values():
        molecule = row["canonical_smiles"]
        fold = folds[molecule]
        if (fold in targets and molecule not in exact_molecules and row["record_id"] not in screened | held
                and row["author_verified"] == "1" and row["role"] in (EMITTER, UNRESOLVED)):
            papers[fold, row["measurement_doi"]].append(row)
    ranked = defaultdict(list)
    for (fold, doi), rows in papers.items():
        ranked[fold].append({
            "combined_fold": fold, "measurement_doi": doi, "title": titles[doi],
            "previous_emitter_evidence": int(any(row["role"] == EMITTER for row in rows)),
            "tadf_title_cue": int(bool(TITLE_CUE.search(titles[doi]))),
            "candidate_molecules": len({row["canonical_smiles"] for row in rows}),
            "candidate_record_ids": "|".join(sorted((row["record_id"] for row in rows), key=int)),
        })
    queue = []
    for fold in targets:
        ordered = sorted(ranked[fold], key=lambda row: (
            -row["previous_emitter_evidence"], -row["tadf_title_cue"],
            -row["candidate_molecules"], row["measurement_doi"],
        ))
        queue.extend(row | {"fold_rank": rank, "selected": int(rank <= PAPERS_PER_FOLD)}
                     for rank, row in enumerate(ordered, start=1))
    return queue


def review_entries(queues, roles, records, folds):
    entries = read_ledger(LEDGER)
    if len(entries) != len(queues) or {row["record_id"] for row in entries} != queues.keys():
        raise ValueError("The source ledger must cover each selected record once.")
    for row in entries:
        identity = row["record_id"]
        prior_role = roles[identity]
        record = records[identity]
        molecule = prior_role["canonical_smiles"]
        if (row["measurement_doi"] != prior_role["measurement_doi"] or prior_role["author_verified"] != "1"
                or record["source_split"] != "train" or record["solvent_smiles"] != "Cc1ccccc1"
                or record["canonical_smiles"] != molecule or row["role"] not in (*DOCUMENTED_ROLES, UNRESOLVED)
                or row["status"] not in STATUSES or not all(row[key] for key in (
                    "source_url", "measurement_locator", "role_locator", "finding", "compound", "workbook_row",
                ))):
            raise ValueError(f"Invalid source evidence for record {identity}.")
        if row["status"] == MATCH:
            if row["primary_medium"] != "toluene" or float(row["primary_peak_nm"]) != float(record["wavelength_nm"]):
                raise ValueError(f"Released wavelength and confirmed match disagree for record {identity}.")
        elif row["status"] != CONFLICT and (row["primary_peak_nm"] or row["primary_medium"]):
            raise ValueError(f"Unsupported exact source value for record {identity}.")
        yield row | {
            "review_queue": queues[identity], "previous_role": prior_role["role"],
            "author_verified": prior_role["author_verified"], "wavelength_nm": record["wavelength_nm"],
            "canonical_smiles": molecule, **{f"{scheme}_fold": assignment[molecule]
                                           for scheme, assignment in folds.items()},
        }


def build_manifest(decisions, cohorts, folds, records):
    for candidate, rows in cohorts.items():
        by_id = {row["upstream_id"]: row for row in rows}
        for identity, decision in decisions.items():
            row = by_id.get(identity)
            if row is None or row["measurement_doi"] != decision["measurement_doi"] or row["author_verified"] != "1":
                raise ValueError(f"Source hold {identity} disagrees with cohort {candidate}.")
    retained, manifest = filter_cohorts("review_013_holds", set(decisions), cohorts, folds, decisions)
    manifest = [row | {"released_wavelength_nm": records[row["record_id"]]["wavelength_nm"],
                       "released_solvent_smiles": records[row["record_id"]]["solvent_smiles"]} for row in manifest]
    return retained, manifest


def run(output):
    cohort_hashes, _, _, cohorts, folds = load_publication_inputs()
    roles = {row["record_id"]: row for row in read_table(ROLES)}
    records = {row["upstream_id"]: row for row in read_table(RECORDS)}
    titles = {row["measurement_doi"]: row["title"] for row in read_table(SCREEN)}
    prior_review = read_table(PRIOR / "measurement_review.csv")
    exact_before = read_table(PRIOR / "exact_match_records.csv")
    screened = {row["record_id"] for row in prior_review + read_table(CHECKS_009) + read_table(CHECKS_010)}
    held_before = {row["record_id"]: row for row in read_ledger(HOLDS)}
    conflicts = [row for row in prior_review if row["status"] == CONFLICT]
    before = emitter_fold_coverage(exact_before)
    targets = sorted(before[COMBINED], key=lambda fold: (before[COMBINED][fold], fold))[:2]
    queue = rank_queue(roles, titles, folds[COMBINED], targets, exact_before,
                       screened, held_before.keys() | {row["record_id"] for row in conflicts})
    selected = {identity: "priority_publication" for row in queue if row["selected"]
                for identity in row["candidate_record_ids"].split("|")}
    temperatures = {row["record_id"]: "temperature_recheck" for row in prior_review if row["status"] == TEMPERATURE}
    reviewed = sorted(review_entries(selected | temperatures, roles, records, folds), key=lambda row: int(row["record_id"]))
    added = [row for row in reviewed if row["status"] == MATCH and row["role"] == EMITTER]
    carried = [row | {"added_in_review_013": 0} for row in exact_before]
    additions = []
    for row in added:
        entry = row | {"evidence_origin": "new_priority_review_013"}
        additions.append({key: entry[key] for key in exact_before[0]} | {"added_in_review_013": 1})
    exact = sorted(carried + additions, key=lambda row: int(row["record_id"]))

    conflicts.extend(row for row in reviewed if row["status"] == CONFLICT)
    decisions = held_before | {
        row["record_id"]: {
            "record_id": row["record_id"], "measurement_doi": row["measurement_doi"],
            "evidence_status": "confirmed_discrepancy", "decision_evidence": row["finding"],
        } for row in conflicts
    }
    if set(decisions) & {row["record_id"] for row in exact}:
        raise ValueError("An exact emitter match appears in the source holds.")
    retained, manifest = build_manifest(decisions, cohorts, folds, records)
    inputs = (ROLES, RECORDS, SCREEN, CHECKS_009, CHECKS_010, HOLDS, LEDGER, PROTOCOL,
              PRIOR / "measurement_review.csv", PRIOR / "exact_match_records.csv")
    summary = {
        "protocol": PROTOCOL.stem,
        "input_sha256": {str(path.relative_to(ROOT)): hash_file(path) for path in inputs},
        "frozen_cohort_input_sha256": cohort_hashes,
        "review_folds": {COMBINED: targets},
        "priority_papers_per_fold": PAPERS_PER_FOLD,
        "priority_papers": sum(row["selected"] for row in queue),
        "reviewed_records_by_queue": dict(sorted(Counter(row["review_queue"] for row in reviewed).items())),
        "reviewed_records_by_status": dict(sorted(Counter(row["status"] for row in reviewed).items())),
        "new_role_counts": dict(sorted(Counter(row["role"] for row in reviewed
                                               if row["previous_role"] == UNRESOLVED).items())),
        "new_exact_record_ids": [row["record_id"] for row in added],
        "baseline_exact": describe(exact_before),
        "baseline_exact_by_fold": before,
        "exact_total": describe(exact),
        "exact_total_by_fold": emitter_fold_coverage(exact),
        "added_hold_record_ids": sorted(decisions.keys() - held_before.keys(), key=int),
        "held_record_ids": sorted(decisions, key=int),
        "retained_cohort_records": {name: len(rows) for name, rows in retained.items()},
    }
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in (
        ("publication_queue", queue), ("measurement_review", reviewed), ("exact_match_records", exact),
        ("source_holds", sorted(decisions.values(), key=lambda row: int(row["record_id"]))),
        ("cohort_manifest", manifest),
    ):
        write_table(output / f"{name}.csv", rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/emitter-measurement-013")
    run(parser.parse_args().output)
