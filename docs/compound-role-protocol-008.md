# Compound role audit protocol 008

**Status.** Recorded on 2026-12-06 before expanding the role review. The four labels from Ha et al. were already known. All existing model results and cohort versions are retained as historical evidence.

## Scope

Audit the curated broader toluene **author-training** cohort from protocol 001. Use all eligible records and measurement DOIs, including those lacking the authors' measurement verification flag. Assign roles from compound-level literature evidence. The numerical prediction error and reported wavelength alone carry no information about compound role. The author validation and test partitions are outside this audit.

For an emitter-specific claim, require compound-level primary-source evidence linking the same molecule to TADF emission. A compound can qualify even if the paper also uses it as a host or sensitizer. A compound explicitly assigned a host role with a separate named TADF emitter is recorded as a host for that source. This role describes the evidence in the paper. An unresolved molecule remains unclassified.

## Screening and confirmation

1. Inventory every measurement DOI. Retrieve deposited Crossref titles and any available abstract keywords. Store the title and the matching phrases as screening cues. Use these cues to prioritize papers about hosts, sensitizers, exciplexes and mixed device roles. A paper title or abstract keyword alone does not establish a record's role.
2. Link records to named compounds using the archived author worksheets or an explicit primary-source structure. Confirm the role in a primary paper abstract, named compound discussion, or table. Record a source DOI, locator, compound name and rationale. Mark ambiguous abbreviations, role descriptions and unavailable source evidence as unresolved.
3. For feasibility, count author-verified rows and unique verified molecules with explicit emitter support overall and in each saved development fold. A molecule with at least one verified emitter record is counted once when evaluating coverage. Membership at the measurement level still requires explicit support for the measurement's compound role. Do not declare an emitter-only cohort viable based on title screening. Use the original frozen schemes only to assess counts. A future rerun requires a new cohort manifest, documented eligibility decisions and adequate verified counts in all evaluation folds.

## Reproduce the screening

Run `.venv/bin/python scripts/screen_compound_roles.py` with the saved Crossref snapshot. Use `--refresh-metadata` only to create a new metadata snapshot for comparison.

## Audit note

The first pass reused paper leads from the prior case explanation, including records 574 and 784, alongside the metadata queue and sources with several verified records. This is partial evidence coverage, so the role counts are unsuitable for estimating role prevalence in unresolved rows. Classification depends on source identity and role evidence.

## Priority follow-up

Review the 16 author-verified records that audit 008 flagged and left unresolved. Compare the release to workbook rows and source tables, spectra and footnotes where available. Record evidence for the same compound's photophysical role independently of evidence for the released peak. Experimental TADF evidence from a solid matrix can establish a compound role while the modeling target remains the solution PL peak. Where the same compound appears in two papers, role classification follows the evidence linked to that measurement, and a paper-level peak match must be checked separately for each record.

An independently matched peak requires source support for the compound, numerical value and toluene solution. Where multiple peaks occur, record the other bands and the basis for keeping the reported peak. A missing table or changed workbook value triggers a follow-up. Replay the frozen queue offline with `.venv/bin/python scripts/review_flagged_sources.py`. Use the versioned [source review](../data/curation/flagged_source_review_009.tsv) to track measurement conditions and the [summary](../results/flagged-source-review-009/summary.json) to check coverage.

## Fold coverage follow-up

Reopen the ten measurements without a primary match in review 009. To choose new papers, count unresolved author-verified molecules in the sparsest fold in each scheme using the saved 009 role inventory. An unresolved measurement of a molecule already counted as a verified emitter does not add a new molecule to the score. Sum the counts across schemes, so one molecule can contribute once per scheme. Resolve ties by the number of unresolved verified rows and then DOI. Review all unresolved verified rows from papers that score at least two. The priority score measures where review could help and uses no model residuals.

Record primary plot readings at the precision of the figure, independently of exact text or table matches. If a structure disagrees with its source, document both descriptions before any later cohort decision. `.venv/bin/python scripts/audit_fold_sources.py` reconstructs the ranked queue, joins both source review batches to their archived inputs, and reports role coverage and exact numerical evidence.
