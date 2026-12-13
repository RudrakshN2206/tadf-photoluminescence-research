# Publication-disjoint evaluation protocol 004

**Status.** Frozen on 2026-12-03 after a structural feasibility check and before fitting models on these folds. This is a sensitivity experiment on the same development data as [protocol 001](evaluation-protocol-001.md). Results from other splits are already known.

## Question

Does the comparison between Morgan ridge and the fixed Morgan random forest change when entire publications are held out? Also test how the models compare when both publications and close fingerprint analogues are held out.

## Fixed split rules

- Use the curated author-training partition and the same verified-only and broader toluene training policies. The assignment pool contains 312 distinct molecules, 118 of which have verified measurements, and 182 measurement DOIs. All records of a molecule stay on the same side of each fold boundary.
- Use `measurement_doi` from the cohort manifest. It links to the paper that reported the measurement when traced. For example, record 380 uses the original 2CzPN measurement DOI rather than the paper from which the dataset extracted the cited value.
- **Primary publication sensitivity scheme — `publication_only`.** Connect molecules that share a measurement DOI. If one molecule links two publications, the combined component is assigned as one group.
- **Combined stress test — `publication_similarity_065`.** Add a link for every pair with Tanimoto similarity of at least 0.65 using radius-2, 2,048-bit binary Morgan fingerprints. Assign whole components of the resulting graph. The threshold is inherited from protocol 001.
- Use five folds with `StratifiedGroupKFold(shuffle=True, random_state=42)`. Stratify on whether a molecule has a verified measurement. Structures, DOI and the verification flag determine assignments. Wavelengths, energies and earlier model predictions play no role.
- Reserve the author validation and test partitions from this experiment. Check DOI separation for every eligible record, including unverified rows, and check the chemical cutoff for every molecule pair in the combined scheme.

## Feasibility and lock

| Scheme | Groups | Largest group | Verified evaluation molecules per fold | Max cross-fold similarity |
| --- | ---: | ---: | --- | ---: |
| Publication only | 174 | 8 | 23, 24, 24, 24, 23 | 0.9024 |
| Publication and similarity | 121 | 33 | 25, 24, 23, 23, 23 | 0.6462 |

Both schemes leave zero shared measurement DOIs across folds. The maximum cross-fold Tanimoto is measured over all eligible molecules. Verified evaluation molecules have median nearest broader-training similarities of 0.556 and 0.510, respectively. Publication grouping alone can place close analogues in different folds. Fold memberships differ across the two schemes, so any difference in model scores describes the resulting evaluation setups.

Frozen manifest [molecule_folds.csv](../results/publication-splits-004/molecule_folds.csv) SHA-256 `54049ccd93f61c836f191bd200f65c20c09bdb1d5ecacfaa6b2728c6e8925b2f`. The [summary](../results/publication-splits-004/summary.json) records the input hashes, sizes, publication overlap checks, and distance distributions. Regenerate the manifest into a new directory for verification. Changes to assignments require a new version before model fitting.

## Fixed follow-up models and scoring

Fit the training-only weighted median, fixed Morgan ridge from protocol 001, and the fixed Morgan random forest from [protocol 003](model-protocol-003.md) on both training policies. For each policy and scheme, measure pooled molecule-weighted MAE in eV on the same 125 verified records for 118 molecules. Report paired forest minus ridge MAE for each policy, along with matched per-molecule errors and fold variation. For each model, also report broader minus verified-only MAE. These are development sensitivity estimates under grouped cross-validation. An independent external set is a separate research question.

## Reproduce the assignments

```sh
.venv/bin/python scripts/freeze_publication_folds.py
```

## Completed run

On 2026-12-05, the fixed models were evaluated on these assignments.

```sh
.venv/bin/python scripts/evaluate_publication_models.py
```

See the [run summary](../results/publication-models-004/summary.json) and the [research log](research-log.md).
