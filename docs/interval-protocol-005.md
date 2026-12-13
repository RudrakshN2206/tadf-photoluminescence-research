# Residual prediction interval protocol 005

**Status.** Recorded on 2026-12-05 before computing intervals. This follow-up uses the frozen [publication folds](publication-protocol-004.md) and fixed point models. Point prediction results from protocol 004 were already available.

## Objective

Measure the empirical coverage and width of a nominal 90% residual-based interval for broader-trained Morgan ridge. Run the same evaluation for the fixed broader-trained Morgan random forest. Report publication-only and combined publication plus 0.65 similarity results separately.

## Three-way partition

For each of the five outer folds, use that fold for evaluation and the next numbered fold for calibration, cycling from fold 5 back to fold 1. Train on eligible broader toluene rows from the other three folds. Assign all records of each molecule to the same role. Use only author-verified measurements in calibration and evaluation. Each role is disjoint by molecule and measurement DOI. The combined scheme also preserves the frozen similarity restriction across roles. The author validation and test partitions are outside this experiment. Use the original split manifest and the same ridge and forest settings from protocols 001 and 003.

## Interval construction

Fit on the training roles and predict the calibration and evaluation records once per model. For each calibration molecule, compute the score as the maximum absolute residual in eV across its verified measurements. If the calibration fold contains `n` molecules, use the score at one-indexed rank `ceil(0.90 × (n + 1))` in ascending order. Compute the endpoints as prediction minus and plus that radius. When the requested rank exceeds the number of scores, the conformal cutoff is unbounded. This frozen split has enough verified molecules in every calibration fold for a finite cutoff.

The procedure follows the split-conformal residual rank rule [Angelopoulos and Bates](https://arxiv.org/abs/2107.07511). A formal nominal coverage guarantee depends on suitable exchangeability of calibration and future scores. Grouped publication and structural evaluation can shift those scores and introduces shared sources within a fold. Treat 90% as the nominal level and measure coverage empirically here. See [Barber et al.](https://arxiv.org/abs/2202.13415).

## Evaluation and reporting

- Primary coverage is the fraction of verified molecules for which the interval covers every verified measurement for that molecule. Give each molecule equal weight. Also report record-level coverage and mean interval width in eV across molecules.
- Report the coverage and width for each fold with counts. Record each molecule's maximum Morgan Tanimoto similarity to its actual training set. Summarize results in the fixed descriptive bands below 0.45, 0.45 to below 0.60, and at least 0.60. Report bin counts alongside rates.
- Keep the calibration scores, ranks, interval endpoints and role assignments so the calculation can be independently checked. Use three training folds here. The point benchmark used four training folds, so the two point scores describe different training budgets.
- This is a fixed-width-per-fold reference. Any similarity-adaptive method, alternative calibration split, or changed nominal level belongs in a separately recorded experiment.

## Reproduce

```sh
.venv/bin/python scripts/evaluate_prediction_intervals.py
```
