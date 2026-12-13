# Molecular representation comparison protocol 002

**Status.** Recorded on 2026-12-03 before fitting descriptor models. This is a follow-up development experiment within [evaluation protocol 001](evaluation-protocol-001.md). Morgan scores from the previous experiment were already known when the descriptor comparison was specified.

## Comparison

Compare a compact RDKit descriptor vector with Morgan fingerprints using ridge regression. Keep the two training policies, author-training development pool, verified evaluation records, four split schemes, molecule weights and the frozen fold manifest from protocol 001. The primary comparison is descriptor ridge minus Morgan ridge MAE on the 0.65 similarity split, reported separately for verified-only and broader training. The random split is the control and the 0.60 and 0.70 groups are sensitivity checks. Keep the weighted median as the no-structure reference.

## Fixed RDKit descriptor set

Use this order and RDKit's default definitions for the named functions.

| Dimension | Descriptor |
| --- | --- |
| Size | Molecular weight (`Descriptors.MolWt`) |
| Lipophilicity | Crippen logP (`Crippen.MolLogP`) |
| Polarity | Topological polar surface area (`CalcTPSA`) |
| Polarity | Hydrogen bond acceptors (`CalcNumHBA`) |
| Polarity | Hydrogen bond donors (`CalcNumHBD`) |
| Flexibility | Rotatable bonds (`CalcNumRotatableBonds`) |
| Rings | Total rings (`CalcNumRings`) |
| Rings | Aromatic rings (`CalcNumAromaticRings`) |
| Hybridization | Fraction of carbon atoms that are sp³ (`CalcFractionCSP3`) |
| Aromaticity | Fraction of heavy atoms marked aromatic |
| Conjugation | Fraction of heavy-atom bonds marked conjugated |
| Composition | Fraction of heavy atoms other than carbon |

Compute the features from the canonical structures. Fit a weighted `StandardScaler` on each training fold with the same molecule weights used for the ridge model. Apply the fitted scaler to that fold's evaluation records. Fail on non-finite features. Keep `Ridge(alpha=1.0, solver="lsqr", fit_intercept=True)` and the eV target fixed. No descriptor selection, hyperparameter fitting, or normalization uses evaluation labels. Standardizing continuous descriptors gives the nominal ridge penalty a different feature scale from the historical binary Morgan model, so the result compares two specified pipelines.

## Fold diagnostic

For the archived Morgan results under the 0.65 split, compute each verified evaluation molecule's nearest training Tanimoto similarity under both training policies. Report paired error changes, per-fold median nearest similarity, measurement source DOI and the largest improvements and regressions. Treat these as descriptive clues about the gain. Training size, chemical coverage and verification mix vary together.

## Reproduce

```sh
.venv/bin/python scripts/explain_training_gains.py
.venv/bin/python scripts/compare_representations.py
```

The first script reads the locked folds and historical scores. The second fits the fixed descriptor pipeline and pairs its predictions with the archived Morgan predictions. Keep protocol 001 and its artifacts as the original training-policy evidence.
