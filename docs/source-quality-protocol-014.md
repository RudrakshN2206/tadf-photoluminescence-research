# DI-PI solvent-hold sensitivity protocol 014

Recorded on 2026-12-06 before fitting the updated cohort. The publication benchmark and source-quality comparison 011 were already available.

## Question

How much does withholding DI-PI record 358 change the broader-cohort development benchmark? Review 012 traces the released 519 nm label to chloroform, and review 013 adds the row to its development cohort holds. Compare the 011 all-three arm with the frozen 013 manifest. This isolates the effect of one extra hold.

## Cohort and model

Use the two frozen publication split schemes from protocol 004 and the authors' training partition. Train on the broader curated toluene pool and score its author-verified evaluation subset. Keep the original training and evaluation folds, per-molecule weighting and model parameters. Fit the same weighted median, Morgan ridge and Morgan random forest. Use broader-trained Morgan ridge for the headline comparison.

The held record is in publication-only fold 2 and combined publication and Morgan 0.65 fold 1. In those folds its training exclusion has no effect. Check that refitted predictions on retained records in those folds agree with the 011 archive to within \(10^{-12}\) eV. The other four folds in each scheme lose this training record.

## Score decomposition

Pool molecule-weighted MAE in eV and report it within each fold. Average absolute error across the observations of a molecule first, then average across molecules. Calculate these three scores for each model and scheme.

1. Score archived 011 all-three predictions on the evaluation set used in 011.
2. Score those predictions again after removing record 358.
3. Refit under the 013 membership and score the same retained evaluation records.

The difference between scores 2 and 1 is the evaluation-membership effect. The difference between scores 3 and 2 is the retraining effect on matched rows. A positive delta means higher MAE. Reference the archived absolute error for record 358 to explain the direction of the evaluation effect. This is a targeted sensitivity for one label in the curated development cohort.

## Replay

```sh
.venv/bin/python scripts/evaluate_di_pi_hold.py
```

The script validates the archived 011 predictions, the 013 cohort membership and the shared frozen split before fitting.
