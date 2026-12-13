# TADF development evaluation protocol 001

**Status.** Frozen on 2026-12-03 before fitting either training cohort. This is a controlled development comparison. The earlier pilot assessed the full toluene subset, so this study and the author evaluation partitions cannot support a claim of prospectively unseen data.

## Research question

Does adding eligible toluene data without the authors' verification designation improve or degrade prediction of verified labels when close fingerprint analogues are held out?

## Data and fixed partitions

- Use the curated `cohorts-001` membership and `audit-001` published measurements. Restrict the experiment to the author **training** partition. It contains 321 broader records for 312 molecules, of which 125 records across 118 molecules are author-verified.
- Both training policies use the same held-out molecule set per fold. Verified-only training uses verified rows from the other four folds. Broader training uses all eligible rows from those folds. Remove all records of held-out molecules from training, including unverified records. Score only the held-out verified records. The author validation and test partitions are reserved from this development comparison.
- Form structural groups on all 312 development molecules using connected components of the radius-2, 2,048-bit Morgan fingerprint graph. An edge joins any pair with Tanimoto similarity of at least 0.65. Assign each component to one of five folds with `StratifiedGroupKFold`, shuffling with seed 42 and stratifying by whether a molecule has a verified measurement. The fold builder uses structure and verification status. It does not use energies, wavelengths or model scores.
- The **primary** split is `similarity_065`. Use `random_molecule` as the random control. Treat `similarity_060` and `similarity_070` as secondary structural sensitivity checks. The threshold was proposed during the pilot diagnostic and evaluated for usable group sizes before fitting. It is an operational definition under this fingerprint.
- Locked manifest: [molecule_folds.csv](../results/development-splits-001/molecule_folds.csv). SHA-256: `09c723d1dd4e3742973a253297f027cda0da7040e9dc36ddeaf80c8deb21ba73`. The [split summary](../results/development-splits-001/summary.json) records input file hashes, versions and fold properties. Any change to inputs, cutoff or assignments requires a new version and rationale before scoring.

## Fixed models and scoring

1. Fit a **training-only weighted median** constant predictor and **Morgan ridge regression** for each training policy in every relevant fold. For ridge, use the same binary fingerprint, `alpha=1.0`, the `lsqr` solver and an intercept. Use fixed settings throughout the first experiment.
2. Each molecule–solvent pair has total weight 1 in its training cohort. Divide that weight equally among its retained rows. Use the weighted median defined as the smallest energy whose cumulative training weight reaches at least half the total. Fit the ridge model on the recorded energies with those same sample weights. The predictions target eV.
3. **Primary measure** is pooled out-of-fold molecule-weighted MAE in eV. For each held-out verified molecule, average absolute errors across its verified measurements, then average those molecule-level errors across all 118 molecules. The primary contrast is broader minus verified-only Morgan ridge MAE under the 0.65 grouping. A negative difference favors broader training. Both methods score identical verified measurements for a given scheme.
4. Report the matched per-molecule errors, pooled scores and fold-level variation with their sample counts. Report the median baseline and the random-split comparison alongside the primary contrast. For group-cutoff sensitivity, rerun the same settings on the frozen 0.60 and 0.70 folds and retain all results. Fit no hyperparameters to these held-out predictions during this experiment.
5. The grouped folds prevent cross-fold pairs at or above their cutoff. The 0.65 folds share up to five measurement DOIs with broader training in a single fold, so evaluation across entirely new publications remains a separate experiment. Close or distant here refers to the specified fingerprint distance.

## Feasibility results

At 0.65, the development molecules form 158 groups. The largest holds 24 molecules. Five test folds contain respectively 30, 22, 22, 22 and 22 verified molecules. The maximum cross-fold Tanimoto similarity is 0.6471. Both sensitivity cutoffs allow all 118 verified molecules to be scored once, with a minimum of 21 verified molecules per fold across those two assignments.

## Reproduce

```sh
.venv/bin/python scripts/freeze_development_folds.py
```

Use `--output` to write a new directory for an independent reproduction. Make model outputs a separate numbered experiment that references this manifest and the two input hashes.
