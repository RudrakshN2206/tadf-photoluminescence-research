# TADF photoluminescence research project

We are studying whether a model can predict peak solution photoluminescence for TADF molecules that differ structurally from its training set. The project will also test whether explanations and prediction intervals help identify unreliable predictions.

**Current stage** — The [DI-PI hold sensitivity](results/source-quality-014/summary.json) measures the effect of excluding the chloroform peak from the broader toluene benchmark. Morgan ridge retains the lowest pooled MAE among the three fixed models in both frozen schemes. [Emitter measurement review 013](results/emitter-measurement-013/summary.json) supports 19 distinct emitters, with two in the smallest combined fold. The emitter-only fit remains deferred. See the [research log](docs/research-log.md) and [decisions](docs/decisions.md).

| Location | Contents |
| --- | --- |
| `data/raw/` | Source snapshots and [provenance](data/README.md) |
| `scripts/` | Reproducible dataset audit, cohort comparison, pilot and similarity diagnostic |
| `results/audit-001/` | Audit summary, provenance-enriched rows, repeated measurements and release differences |
| `data/curation/` | Source-level repeat decisions with record IDs and reasons |
| `results/cohorts-001/` | Candidate membership, repeat weights and partition summaries |
| `results/pilot-001/` | Archived exploratory model results |
| `results/similarity-001/` | Pilot similarity figure, per-molecule nearest neighbors and statistics |
| `results/development-splits-001/` | Frozen molecule assignments and structural separation checks |
| `results/training-policy-001/` | Matched training-policy predictions, fold metrics and ridge error figure |
| `results/training-gain-diagnostic-001/` | Paired error changes and nearest training molecules in the primary folds |
| `results/representation-002/` | Descriptor predictions, matched Morgan comparisons and figure |
| `results/morgan-models-003/` | Random forest predictions, paired comparisons with ridge and figure |
| `results/publication-splits-004/` | Frozen publication-disjoint assignments and structural separation checks |
| `results/publication-models-004/` | Publication-disjoint baseline predictions, paired model errors, and figure |
| `results/prediction-intervals-005/` | Calibration scores, prediction intervals, empirical coverage and width figure |
| `results/adaptive-intervals-006/` | Paired fixed and adaptive intervals, scaled calibration scores, and figure |
| `results/morgan-explanations-007/` | Case-level ridge decompositions, folded-bit evidence and molecular figure |
| `results/compound-role-audit-008/` | DOI screening queue, compound-role decisions and emitter coverage by fold |
| `results/flagged-source-review-009/` | Priority source review, measurement evidence and updated emitter coverage |
| `results/fold-source-review-010/` | Ranked publication queue, follow-up wavelength checks, and source conflicts |
| `results/source-quality-011/` | Versioned cohort, retained predictions, and matched score comparisons for the source-quality holds |
| `results/emitter-measurement-012/` | Ranked queue, primary measurement checks, exact-match inventory and coverage in frozen folds |
| `results/emitter-measurement-013/` | Sparse-fold follow-up, exact matches, source holds and revised development membership |
| `results/source-quality-014/` | Matched DI-PI hold predictions, fold and pooled score changes, and figure |
| `docs/` | [Midpoint study guide](docs/TADF%20Midpoint%20Study%20Guide.docx), research history and methodological decisions |
| `literature/` | [Evidence register](literature/README.md) and source methods supplement |

## Reproduce the current work

From the project directory, use Python 3.12. The lockfile records the dependencies verified on macOS arm64 with Python 3.12. The audit and pilot have default paths relative to the scripts, so they can also be called from another directory.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-lock.txt
.venv/bin/python scripts/audit_tadfpl.py
.venv/bin/python scripts/compare_cohorts.py
.venv/bin/python scripts/diagnose_similarity.py
.venv/bin/python scripts/freeze_development_folds.py
.venv/bin/python scripts/compare_training_policies.py
.venv/bin/python scripts/explain_training_gains.py
.venv/bin/python scripts/compare_representations.py
.venv/bin/python scripts/compare_morgan_models.py
.venv/bin/python scripts/freeze_publication_folds.py
.venv/bin/python scripts/evaluate_publication_models.py
.venv/bin/python scripts/evaluate_prediction_intervals.py
.venv/bin/python scripts/evaluate_adaptive_intervals.py
.venv/bin/python scripts/explain_morgan_predictions.py
.venv/bin/python scripts/screen_compound_roles.py
.venv/bin/python scripts/review_flagged_sources.py
.venv/bin/python scripts/audit_fold_sources.py
.venv/bin/python scripts/evaluate_source_quality.py
.venv/bin/python scripts/audit_emitter_measurements.py
.venv/bin/python scripts/audit_sparse_emitter_folds.py
.venv/bin/python scripts/evaluate_di_pi_hold.py
```

To reproduce the exploratory pilot, choose an output folder so its archived files stay available for comparison.

```sh
.venv/bin/python scripts/pilot.py --output /tmp/tadf-pilot-recheck
diff -r results/pilot-001 /tmp/tadf-pilot-recheck
```

## Record research as it happens

Record the question, input release, command, result, limitations and next action in the research log. Add methodological choices and alternatives to the decision record. Register sources as they are read and give new experiments their own named output directories. Keep source snapshots untouched and work from generated copies.

The final writing deliverables are a standalone literature review paper and a separate full project report. Draft both after the research is complete, using these records and verified evidence.
