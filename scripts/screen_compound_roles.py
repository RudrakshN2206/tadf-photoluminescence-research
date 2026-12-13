"""Screen publication metadata and summarize confirmed compound roles."""

import argparse
import csv
import html
import json
import re
import time
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from compare_training_policies import BROADER, MEMBERSHIP, RECORDS, ROOT, hash_file, read_table, write_table

METADATA = ROOT / "literature" / "crossref-development-008.json"
EVIDENCE = ROOT / "data/curation/compound_role_evidence.tsv"
FOLDS = ROOT / "results/publication-splits-004/molecule_folds.csv"
KEYWORDS = {
    "host": r"\bhosts?\b|\bco[- ]?hosts?\b",
    "sensitizer": r"\bsensiti[sz](?:er|ers|ation|ed)\b|\bassistant dopants?\b",
    "exciplex": r"\bexciplex(?:es)?\b",
    "hyperfluorescence": r"\bhyper[- ]?fluorescen\w*\b",
    "dopant": r"\bdopants?\b",
    "emitter": r"\bemitters?\b|\bemissive materials?\b",
}
ROLES = ("TADF emitter", "OLED host", "other documented role")
UNRESOLVED = "unresolved"


def development_records():
    published = {row["upstream_id"]: row for row in read_table(RECORDS)}
    selected = []
    for member in read_table(MEMBERSHIP):
        if member["candidate"] == BROADER and member["partition"] == "train":
            record = published[member["record_id"]]
            if record["source_split"] != "train" or record["solvent_smiles"] != "Cc1ccccc1":
                raise ValueError("Out-of-scope publication-screen record.")
            selected.append(record | {"measurement_doi": member["measurement_doi"]})
    return sorted(selected, key=lambda row: int(row["upstream_id"]))


def cue_labels(text):
    return [label for label, pattern in KEYWORDS.items() if re.search(pattern, text, flags=re.I)]


def clean_markup(value):
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", value)).split())


def fetch_crossref_batch(dois):
    query = urlencode({
        "filter": ",".join(f"doi:{doi}" for doi in dois),
        "select": "DOI,title,abstract",
        "rows": len(dois),
    })
    request = Request("https://api.crossref.org/works?" + query,
                      headers={"User-Agent": "TadfPL-Academic-Role-Audit/1.0"})
    for attempt in range(3):
        time.sleep(0.25)
        try:
            with urlopen(request, timeout=12) as response:
                return json.load(response)["message"]["items"], "ok"
        except (OSError, ValueError) as err:
            retry = ""
            status = type(err).__name__
            if isinstance(err, HTTPError):
                status = f"http_{err.code}"
                if err.code == 404:
                    return [], status
                retry = err.headers.get("Retry-After", "")
            if attempt < 2:
                time.sleep(max(2 ** attempt, int(retry) if retry.isdigit() else 0))
    return [], status


def retrieve_snapshot(dois, output, as_of):
    if output.exists():
        raise FileExistsError(f"Use a fresh path for an updated snapshot: {output}")
    metadata = {}
    status_by_doi = {}
    for offset in range(0, len(dois), 20):
        batch = dois[offset:offset + 20]
        items, _ = fetch_crossref_batch(batch)
        for item in items:
            metadata[item["DOI"].lower()] = item
    for doi in sorted(set(dois) - metadata.keys()):
        items, status = fetch_crossref_batch([doi])
        for item in items:
            metadata[item["DOI"].lower()] = item
        status_by_doi[doi] = "not_returned" if status == "ok" else status
    if set(metadata) - set(dois):
        raise ValueError("Crossref returned DOIs outside the requested inventory.")

    results = []
    for doi in dois:
        message = metadata.get(doi)
        if message is None:
            results.append({"doi": doi, "status": status_by_doi[doi]})
            continue
        title = clean_markup((message.get("title") or [""])[0])
        abstract = clean_markup(message.get("abstract", ""))
        results.append({
            "doi": doi, "status": "ok", "title": title,
            "title_cues": cue_labels(title), "abstract_available": bool(abstract),
            "abstract_cues": cue_labels(abstract),
        })
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({"source": "Crossref REST API", "retrieved_on": as_of, "works": results},
                                 indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def read_evidence(path, development):
    by_id = {row["upstream_id"]: row for row in development}
    with path.open(encoding="utf-8", newline="") as source:
        records = list(csv.DictReader(source, delimiter="\t"))
    audited = {}
    for row in records:
        record_id = row["record_id"]
        if record_id not in by_id:
            continue
        record = by_id[record_id]
        if (record_id in audited or row["source_doi"] != record["measurement_doi"]
                or row["source_split"] != "train" or row["role"] not in ROLES
                or any(not row[key] for key in ("compound", "role_evidence", "measurement_context_evidence"))):
            raise ValueError(f"Incomplete or inconsistent role evidence: {record_id}")
        audited[record_id] = row
    return audited


def role_coverage(records, audit, metadata):
    published = defaultdict(list)
    queue = []
    for row in records:
        published[row["measurement_doi"]].append(row)
        identity = row["upstream_id"]
        evidence = audit.get(identity)
        queue.append({
            "record_id": identity, "measurement_doi": row["measurement_doi"],
            "canonical_smiles": row["canonical_smiles"], "author_verified": row["author_verified"],
            "role": evidence["role"] if evidence else UNRESOLVED,
            "compound": evidence["compound"] if evidence else "",
            "role_evidence": evidence["role_evidence"] if evidence else "",
            "measurement_context_evidence": evidence["measurement_context_evidence"] if evidence else "",
        })
    screening = []
    for doi, rows in published.items():
        work = metadata[doi]
        checked = sum(row["upstream_id"] in audit for row in rows)
        title_cues = work.get("title_cues", [])
        abstract_cues = work.get("abstract_cues", [])
        screening.append({
            "measurement_doi": doi, "metadata_status": work["status"], "title": work.get("title", ""),
            "abstract_available": int(work.get("abstract_available", False)),
            "title_cues": "|".join(title_cues), "abstract_cues": "|".join(abstract_cues),
            "mixed_role_screen": int(bool({"host", "sensitizer", "exciplex", "hyperfluorescence"}
                                          & set(title_cues + abstract_cues))),
            "records": len(rows), "verified_records": sum(row["author_verified"] == "1" for row in rows),
            "role_confirmed_records": checked,
            "unresolved_verified_records": sum(row["author_verified"] == "1" and row["upstream_id"] not in audit
                                               for row in rows),
        })
    screening.sort(key=lambda row: (
        -row["mixed_role_screen"], -row["unresolved_verified_records"], -row["records"], row["measurement_doi"],
    ))
    return queue, screening


def describe(records):
    return {"records": len(records), "unique_molecules": len({row["canonical_smiles"] for row in records}),
            "verified_records": sum(row["author_verified"] == "1" for row in records),
            "verified_molecules": len({row["canonical_smiles"] for row in records if row["author_verified"] == "1"})}


def emitter_fold_coverage(records):
    emitters = {row["canonical_smiles"] for row in records
                if row["role"] == "TADF emitter" and row["author_verified"] == "1"}
    result = defaultdict(dict)
    for row in read_table(FOLDS):
        counts = result[row["scheme"]]
        fold = int(row["held_out_fold"])
        counts[fold] = counts.get(fold, 0) + int(row["canonical_smiles"] in emitters)
    for folds in result.values():
        if sum(folds.values()) != len(emitters):
            raise ValueError("Frozen assignments do not cover the verified emitter subset.")
    return {scheme: dict(sorted(counts.items())) for scheme, counts in sorted(result.items())}


def run(args):
    records = development_records()
    dois = sorted({row["measurement_doi"] for row in records})
    if args.refresh_metadata:
        if not args.retrieved_on:
            raise ValueError("Supply the snapshot date in YYYY-MM-DD format.")
        retrieve_snapshot(dois, args.metadata, date.fromisoformat(args.retrieved_on).isoformat())
    snapshot = json.loads(args.metadata.read_text(encoding="utf-8"))
    metadata = {row["doi"]: row for row in snapshot["works"]}
    if set(metadata) != set(dois) or len(metadata) != len(snapshot["works"]):
        raise ValueError("The metadata snapshot does not cover the exact development DOI inventory.")
    audit = read_evidence(EVIDENCE, records)
    cases, screen = role_coverage(records, audit, metadata)
    flagged = [row for row in screen if row["mixed_role_screen"]]
    summary = {
        "protocol": "compound-role-protocol-008",
        "input_sha256": {path.name: hash_file(path) for path in (RECORDS, MEMBERSHIP, EVIDENCE, FOLDS, args.metadata)},
        "development": describe(cases),
        "publication_count": len(dois),
        "metadata_status": dict(Counter(row["metadata_status"] for row in screen)),
        "abstracts_with_metadata_n": sum(row["abstract_available"] for row in screen),
        "flagged_publications_n": len(flagged),
        "flagged_publications_with_unresolved_verified_records": sum(
            row["unresolved_verified_records"] > 0 for row in flagged
        ),
        "unresolved_verified_records_in_flagged_publications": sum(
            row["unresolved_verified_records"] for row in flagged
        ),
        "records_in_flagged_publications": sum(row["records"] for row in flagged),
        "verified_records_in_flagged_publications": sum(row["verified_records"] for row in flagged),
        "role_supported_publications_n": sum(row["role_confirmed_records"] > 0 for row in screen),
        "by_role": {role: describe([row for row in cases if row["role"] == role]) for role in (*ROLES, UNRESOLVED)},
        "verified_emitter_molecules_by_frozen_fold": emitter_fold_coverage(cases),
    }
    args.output.mkdir(parents=True, exist_ok=True)
    write_table(args.output / "publication_screen.csv", screen)
    write_table(args.output / "record_roles.csv", cases)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, default=METADATA)
    parser.add_argument("--output", type=Path, default=ROOT / "results/compound-role-audit-008")
    parser.add_argument("--refresh-metadata", action="store_true")
    parser.add_argument("--retrieved-on")
    run(parser.parse_args())
