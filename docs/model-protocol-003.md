# Morgan random forest comparison protocol 003

**Status.** Recorded on 2026-12-03 before fitting the forest. Morgan ridge and descriptor scores were already available. This is a follow-up development benchmark using [evaluation protocol 001](evaluation-protocol-001.md).

## Question and evaluation

Does a fixed nonlinear random forest improve over Morgan ridge under structural separation? Use the same radius-2, 2,048-bit binary Morgan features, training cohorts, frozen folds, and matched verified evaluation records. The primary contrast is random forest minus Morgan ridge pooled molecule-weighted MAE in eV at the 0.65 cutoff. Report verified-only and broader training separately. Also run the fixed random control and 0.60 and 0.70 similarity sensitivity schemes. Keep the weighted-median reference.

## Fixed forest settings

Use scikit-learn's `RandomForestRegressor` with the settings below and the remaining parameters at their pinned scikit-learn 1.9.1 defaults.

| Parameter | Value |
| --- | --- |
| Trees | 300 |
| Criterion | Squared error |
| Maximum features considered per split | 0.30 of fingerprint bits |
| Minimum samples per leaf | 2 |
| Maximum depth | Unrestricted |
| Bootstrap | Enabled, with the default draw count |
| Random seed | 42 |
| Parallel jobs | 1 |

Feature subsampling gives the trees room to differ within the 2,048-bit vector. A two-observation minimum leaf limits dependence on single rows. Use each training molecule's recorded total weight of one, divided across its retained measurements. In the pinned forest implementation with bootstrap enabled, these weights determine row sampling probabilities. The ridge reference uses the same weights directly in its fitted objective. Use the same training-fold eligibility and score each verified molecule equally. Run no hyperparameter search, external validation, or evaluation-fold preprocessing.

## Reproduce

```sh
.venv/bin/python scripts/compare_morgan_models.py
```
