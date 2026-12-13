"""Replay the emitter wavelength audit and count matches in the frozen folds."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from audit_fold_sources import SCHEMES, SCREEN, WAVELENGTH_STATUSES
from screen_compound_roles import (
    FOLDS, RECORDS, ROOT, UNRESOLVED, describe, emitter_fold_coverage, hash_file, read_table, write_table,
)

ROLES = ROOT / "results/fold-source-review-010/record_roles.csv"
CHECKS_009 = ROOT / "results/flagged-source-review-009/priority_records.csv"
CHECKS_010 = ROOT / "results/fold-source-review-010/source_checks.csv"
HOLDS = ROOT / "data/curation/source_quality_exclusions_011.tsv"
EVIDENCE = ROOT / "data/curation/emitter_measurement_review_012.tsv"
REPEAT_EVIDENCE = ROOT / "data/curation/repeat_decisions.tsv"
ROLE_EVIDENCE = ROOT / "data/curation/compound_role_evidence.tsv"
PROTOCOL = ROOT / "docs/emitter-measurement-protocol-012.md"
PRIORITY_MINIMUM = 2
EMITTER = "TADF emitter"
MATCH = "primary_match"
REPEAT_IDS = {"377", "380"}
SUPPLEMENT_IDS = {"357", "358", "850", "851"}


def read_ledger(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def rank_publications(roles, baseline, assignments, empty, held, titles):
    matched = {roles[identity]["canonical_smiles"] for identity in baseline}
    papers = defaultdict(list)
    for identity, row in roles.items():
        if row["role"] == EMITTER and row["author_verified"] == "1" and identity not in baseline and identity not in held:
            papers[row["measurement_doi"]].append(row)

    ranked = []
    for doi, rows in papers.items():
        molecules = {row["canonical_smiles"] for row in rows} - matched
        counts = {scheme: sum(assignments[scheme][molecule] in empty[scheme] for molecule in molecules)
                  for scheme in SCHEMES}
        score = sum(counts.values())
        ranked.append({
            "measurement_doi": doi,
            "title": titles[doi],
            "candidate_record_ids": "|".join(sorted((row["record_id"] for row in rows), key=int)),
            "candidate_records": len(rows),
            "candidate_new_molecules": len(molecules),
            **counts,
            "priority_score": score,
            "selected": int(score >= PRIORITY_MINIMUM),
        })
    return sorted(ranked, key=lambda row: (-row["priority_score"], -row["candidate_records"], row["measurement_doi"]))


def baseline_matches(roles):
    matches = {}
    for source, status, url, locator, finding, origin in (
        (CHECKS_009, "condition_status", "role_source", "condition_locator", "condition_evidence", "review_009"),
        (CHECKS_010, "wavelength_status", "source_url", "source_locator", "finding", "review_010"),
    ):
        for check in read_table(source):
            identity = check["record_id"]
            role = roles[identity]
            if check[status] != MATCH or role["role"] != EMITTER or role["author_verified"] != "1":
                continue
            if identity in matches:
                raise ValueError(f"Duplicate baseline match {identity}.")
            matches[identity] = {
                "record_id": identity, "measurement_doi": check["measurement_doi"],
                "compound": check["compound"], "evidence_origin": origin, "status": MATCH,
                "primary_peak_nm": check["wavelength_nm"], "primary_medium": "toluene", "source_url": check[url],
                "measurement_locator": check[locator], "role_locator": role["role_evidence"],
                "finding": check[finding],
            }
    return matches


def enrich(entry, queue, roles, records, assignments):
    identity = entry["record_id"]
    role = roles[identity]
    record = records[identity]
    if (entry["measurement_doi"] != role["measurement_doi"] or role["author_verified"] != "1"
            or record["source_split"] != "train" or record["solvent_smiles"] != "Cc1ccccc1"
            or role["canonical_smiles"] != record["canonical_smiles"]
            or entry["status"] not in (*WAVELENGTH_STATUSES, "temperature_flag")
            or any(not entry[key] for key in entry if key not in ("primary_peak_nm", "primary_medium"))):
        raise ValueError(f"Invalid measurement evidence for record {identity}.")
    if entry["status"] == MATCH and (entry["primary_medium"] != "toluene" or not entry["primary_peak_nm"]
                                     or float(entry["primary_peak_nm"]) != float(record["wavelength_nm"])):
        raise ValueError(f"Primary measurement differs from the released label for record {identity}.")
    if entry["status"] not in (MATCH, "source_conflict") and (entry["primary_peak_nm"] or entry["primary_medium"]):
        raise ValueError(f"Unsupported exact primary measurement for record {identity}.")
    molecule = role["canonical_smiles"]
    return entry | {
        "review_queue": queue,
        "role": EMITTER,
        "author_verified": role["author_verified"],
        "wavelength_nm": record["wavelength_nm"],
        "canonical_smiles": molecule,
        **{f"{scheme}_fold": assignments[scheme][molecule] for scheme in SCHEMES},
    }


def run(output):
    roles = {row["record_id"]: row for row in read_table(ROLES)}
    records = {row["upstream_id"]: row for row in read_table(RECORDS)}
    titles = {row["measurement_doi"]: row["title"] for row in read_table(SCREEN)}
    held = {row["record_id"] for row in read_ledger(HOLDS)}
    assignments = defaultdict(dict)
    for row in read_table(FOLDS):
        assignments[row["scheme"]][row["canonical_smiles"]] = int(row["held_out_fold"])
    baseline = baseline_matches(roles)
    if baseline.keys() & held:
        raise ValueError("A baseline match appears in the existing source holds.")
    before = emitter_fold_coverage([roles[identity] for identity in baseline])
    empty = {scheme: {fold for fold, count in before[scheme].items() if count == 0} for scheme in SCHEMES}
    ranked = rank_publications(roles, baseline, assignments, empty, held, titles)
    priority = [row for row in ranked if row["selected"]]
    priority_ids = {identity for row in priority for identity in row["candidate_record_ids"].split("|")}
    queues = {identity: "priority_publication" for identity in priority_ids}
    queues.update({identity: "earlier_repeat" for identity in REPEAT_IDS})
    queues.update({identity: "supplementary_paper" for identity in SUPPLEMENT_IDS})
    if (len(queues) != len(priority_ids) + len(REPEAT_IDS) + len(SUPPLEMENT_IDS)
            or queues.keys() & (held | baseline.keys())):
        raise ValueError("The review queues overlap each other, the baseline, or existing holds.")

    entries = read_ledger(EVIDENCE)
    if len(entries) != len(queues) or {row["record_id"] for row in entries} != queues.keys():
        raise ValueError("The evidence ledger must cover all review queues exactly once.")
    reviewed = []
    for entry in sorted(entries, key=lambda row: int(row["record_id"])):
        identity = entry["record_id"]
        role = roles[identity]
        origin = entry["evidence_origin"]
        if identity in SUPPLEMENT_IDS:
            combined = "publication_similarity_065"
            if (role["role"] != UNRESOLVED or assignments[combined][role["canonical_smiles"]] not in empty[combined]
                    or origin != "supplementary_review"):
                raise ValueError(f"Unexpected supplementary candidate {identity}.")
        elif (role["role"] != EMITTER or origin not in ("earlier_project_evidence", "new_priority_review")
                or (identity in REPEAT_IDS and origin != "earlier_project_evidence")):
            raise ValueError(f"Unexpected emitter candidate {identity}.")
        if origin == "earlier_project_evidence" and entry["status"] != MATCH:
            raise ValueError(f"Earlier project evidence requires a primary match for record {identity}.")
        reviewed.append(enrich(entry, queues[identity], roles, records, assignments))

    previous = [enrich(entry, "carried_forward", roles, records, assignments) for entry in baseline.values()]
    added = [row for row in reviewed if row["status"] == MATCH]
    exact = sorted(previous + added, key=lambda row: int(row["record_id"]))
    inputs = (ROLES, RECORDS, SCREEN, CHECKS_009, CHECKS_010, FOLDS, HOLDS, EVIDENCE, REPEAT_EVIDENCE,
              ROLE_EVIDENCE, PROTOCOL)
    summary = {
        "protocol": PROTOCOL.stem,
        "input_sha256": {str(path.relative_to(ROOT)): hash_file(path) for path in inputs},
        "empty_folds_before_review": {scheme: sorted(folds) for scheme, folds in empty.items()},
        "priority_score_minimum": PRIORITY_MINIMUM,
        "ranked_publications": len(ranked),
        "priority_publications": len(priority),
        "reviewed_records_by_queue": dict(sorted(Counter(queues.values()).items())),
        "reviewed_records_by_status": dict(sorted(Counter(row["status"] for row in reviewed).items())),
        "conflicting_record_ids": [row["record_id"] for row in reviewed if row["status"] == "source_conflict"],
        "baseline_exact": describe(previous),
        "baseline_exact_by_fold": before,
        "added_exact_by_origin": {
            origin: describe([row for row in added if row["evidence_origin"] == origin])
            for origin in ("earlier_project_evidence", "new_priority_review", "supplementary_review")
        },
        "exact_total": describe(exact),
        "exact_total_by_fold": emitter_fold_coverage(exact),
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "publication_queue.csv", ranked)
    write_table(output / "measurement_review.csv", reviewed)
    write_table(output / "exact_match_records.csv", exact)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/emitter-measurement-012")
    run(parser.parse_args().output)
