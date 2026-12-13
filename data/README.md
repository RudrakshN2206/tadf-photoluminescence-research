# TadfPL data provenance

## Source snapshots

- `raw/acs-si/ci6c00425_si_002.zip` is the archived [journal dataset supplement](https://doi.org/10.1021/acs.jcim.6c00425.s002). Its bundled Figshare metadata records CC BY-NC 4.0. The audit reads the master CSV and author split files directly from this archive. It keeps the annotated workbook and broad extraction DOI list in the archive for future tracing.
- `raw/github-64e0149/` contains the master CSV and three split CSVs from [commit 64e0149317411e22280daa84b0b4bbd70f883d8c](https://github.com/Dingyun-Huang/tadf-photoluminescence-ml-prediction/tree/64e0149317411e22280daa84b0b4bbd70f883d8c/src/data_processing/tadf_pl/raw). The master was used in the historical pilot. The other CSVs serve as a version comparison. The folder includes the [upstream repository's license notice](raw/github-64e0149/LICENSE).
- `../literature/ci6c00425_si_001.pdf` is the [journal methods supplement](https://doi.org/10.1021/acs.jcim.6c00425.s001). Section S1 and Table S1 describe how the authors cleaned extracted records and assigned ground-truth status.

The journal supplements are credited to Dingyun Huang and Jacqueline M. Cole. Both Figshare metadata records identify [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Keep these source files as received. The generated audit summary includes SHA-256 hashes of every data input. Preserve the paper DOI, data DOI, source filenames and Figshare attribution when using the data.

## Audit output dictionary

| Field | Meaning |
| --- | --- |
| `upstream_id` | The journal split file's `_id` value. This is the record identity used in the audit. |
| `source_split` | Author-supplied train, validation or test assignment from the journal archive. |
| `doi` | DOI of the original source paper, normalized to lowercase. |
| `author_verified` | The author-supplied `corrected` flag. The value 1 denotes the authors' ground-truth designation. The value 0 means the source lacks that designation. |
| `canonical_smiles` / `solvent_smiles` | RDKit-canonicalized structure and solvent. The original solvent label is retained for traceability. |
| `wavelength_nm` / `energy_ev` | Peak solution PL in nm and eV as supplied in the journal files. |
| `structure_solvent_energy_multiplicity` | Number of published records matching the same structure, solvent and exact energy. |

`results/audit-001/published_records.csv` contains provenance for all 643 published rows. This is an audit table. Model eligibility, quality exclusions and repeat-measurement handling will be encoded in a separate dataset build. The audit compares the published master and split files as a multiset, so it does not assign arbitrary master IDs to rows with identical measurement keys.


## Repeat review and cohort construction

`curation/repeat_decisions.tsv` records one review for each of the 17 flagged molecule–solvent groups. Evidence levels distinguish original measurement tables from the upstream annotation workbook. The workbook coordinates refer to worksheet rows including the header. `annotation_partial` means a locator supports only part of a group. The repeat audit preserves every original row.

- **Retain** keeps the observation eligible for the candidate cohorts, subject to each cohort's solvent and author-verification rules.
- **Hold** keeps an unresolved identity, condition or provenance issue out of the current modeling candidates.
- **Exclude** keeps identified non-solution measurements out of the solution candidates.
- **Collapse** omits a redundant published label while its underlying solution measurement is represented by another row in the group.

The candidate manifest joins to `published_records.csv` through `record_id` → `upstream_id`. It records a proposed weight of one divided by the number of retained measurements for each molecule–solvent group within a candidate partition. Distinct reported values stay separate. The `measurement_doi` field gives the DOI that originated the measurement where independently traced. Otherwise it uses the dataset DOI for that record. The original extraction DOI remains in the audit table.

The `common_toluene_evaluation` flag marks the same author-verified toluene validation or test records in all three candidates. The solvent-aware candidate also contains author-verified evaluation records for other solvents, which can support a separate secondary analysis.


## Compound-role screening

[Protocol 008](../docs/compound-role-protocol-008.md) covers the 321 curated broader toluene records in the authors' training partition. The [evidence ledger](curation/compound_role_evidence.tsv) links named compounds to source-paper role evidence and author worksheet locators. Role evidence can be established independently of the wavelength and solvent context. An author-verified measurement designation is preserved as supplied and does not establish an emitter role.

The generated [publication screen](../results/compound-role-audit-008/publication_screen.csv) includes all 182 measurement DOIs. The Crossref metadata snapshot records title and available abstract cues. Those cues prioritize reading. The generated [record roles](../results/compound-role-audit-008/record_roles.csv) use the manual evidence ledger and leave other records unresolved. Preserve both files with the dated snapshot for an offline replay. A fresh metadata query needs a new output path and retrieval date.

[Source review 009](curation/flagged_source_review_009.tsv) records the 16 author-verified records that were unresolved in the mixed-role publication queue from audit 008. It records the assigned role for the measurement citation and separately records the evidence for the released wavelength.

- `primary_match` means a primary paper table or figure supports the released value as a peak in toluene solution.
- `annotation_only` means the workbook context supports the proposed match and the original measurement table or footnote remains unchecked.
- `unresolved` means the available context leaves the peak, medium or record lineage open.

The [generated priority records](../results/flagged-source-review-009/priority_records.csv) include the final released structures and wavelengths beside the evidence. The [updated role inventory](../results/flagged-source-review-009/record_roles.csv) overlays the new evidence on audit 008. This operation leaves the cohort assignments and historical model inputs intact.

[Source review 010](curation/fold_source_review_010.tsv) adds two evidence statuses. `figure_consistent` indicates that a primary plot supports the reported band within the resolution of its wavelength axis. `source_conflict` identifies a discrepant structure, measurement medium, or record lineage that affects eligibility. The evidence notes distinguish a demonstrated mismatch from a conflict raised by the workbook. [Source checks](../results/fold-source-review-010/source_checks.csv) carry the released value and graph, so a reader can trace the discrepancy to the published dataset.

[Exclusions 011](curation/source_quality_exclusions_011.tsv) records the two confirmed discrepancies and one unresolved lineage used in the source-quality sensitivity. Its [generated cohort manifest](../results/source-quality-011/cohort_manifest.csv) lists every original development record in each applicable training policy and sensitivity arm. `included` encodes membership in that arm's training pool, and `eligible_for_evaluation` indicates that a retained verified record can be scored in its saved fold. `measurement_weight` is an exact rational weight, with zero for withheld rows. The fold columns refer to the archived publication assignments.

[Emitter measurement review 012](curation/emitter_measurement_review_012.tsv) records the paper or supplement, the measurement and role locators, and the evidence status. `primary_peak_nm` and `primary_medium` describe the exact value and medium reported in the original source when available. They can document a conflicting measurement, such as the chloroform result for record 358. `temperature_flag` indicates that the available evidence raises a specific temperature concern while the primary numeric entry remains open. The [generated checks](../results/emitter-measurement-012/measurement_review.csv) append the released value and the frozen fold assignments. The [exact-match inventory](../results/emitter-measurement-012/exact_match_records.csv) includes carried-forward matches and identifies evidence recovered from earlier project records.

[Emitter measurement review 013](curation/emitter_measurement_review_013.tsv) checks selected records from combined folds 1 and 4. Each entry links the measurement and role evidence to the workbook row in `3_manual_smiles_added`. Its [cohort manifest](../results/emitter-measurement-013/cohort_manifest.csv) uses the inclusion, eligibility and weighting rules of review 011 and includes the released wavelength and solvent for each record. The [source holds](../results/emitter-measurement-013/source_holds.csv) records the reasons behind the membership decisions.
