# Similarity-adaptive interval protocol 006

**Status.** Recorded on 2026-12-05 before computing adaptive intervals. The protocol 005 fixed-width results, including undercoverage in the low-similarity publication-only band, were already known. This is a follow-up development comparison.

## Fixed method

Reuse the broader-trained Morgan ridge centers, molecule-level calibration residuals, nominal 90% level, and train/calibration/evaluation roles from [protocol 005](interval-protocol-005.md). Compute maximum radius-2, 2,048-bit Morgan Tanimoto similarity (s) to the molecules actually used to fit each fold. Use the same formula for calibration and evaluation.

Set the dimensionless local scale to `g(s) = max(0.25, 1 − s)`. The floor limits shrinkage for near-identical fingerprints. The scale and floor are fixed design choices and are independent of labels. Divide each molecule's calibration maximum absolute residual by its scale. Apply the same finite-sample rank `ceil(0.90 × (n + 1))` to the scaled scores. Use that cutoff times the evaluation molecule's scale as the radius around the archived ridge prediction. This is a distance-scaled residual score inspired by [locally adaptive split conformal prediction](https://arxiv.org/abs/1604.04173). It remains an empirical grouped evaluation as in protocol 005.

## Paired comparison

For each publication holdout, compare molecule coverage, record coverage and mean full interval width on the exact same records. Give particular attention to the previously specified low-similarity band, below 0.45. Also report the other existing similarity bands and how many molecules switch from missed to covered or from covered to missed. Keep the ridge centers identical so any coverage change comes from interval width. Report trade-offs if better low-similarity coverage requires wider mean intervals or gives up coverage elsewhere. Do not tune the scaling floor or function to these evaluation results.

## Reproduce

```sh
.venv/bin/python scripts/evaluate_adaptive_intervals.py
```

The run requires the saved protocol 005 scores and ridge predictions. Keep the input hashes, per-molecule similarities and scales, normalized calibration scores and paired evaluation results with the run.
