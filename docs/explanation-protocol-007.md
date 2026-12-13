# Morgan ridge explanation protocol 007

**Status.** Recorded on 2026-12-05 before examining feature contributions. This is a descriptive follow-up to [protocol 006](adaptive-interval-protocol-006.md). Point errors and interval outcomes were already available.

## Scope and case selection

Use all verified evaluation records from the combined publication plus similarity holdout. Reconstruct the broader-trained Morgan ridge model for each archived evaluation/calibration split. Check the reconstructed center against every archived evaluation prediction before interpreting selected cases.

Select one molecule in each of four disjoint outcome categories using these rules. Break exact ties by canonical SMILES.

| Case | Selection rule |
| --- | --- |
| Close prediction | Lowest mean absolute error among molecules covered by both interval types |
| Rescue | Largest fixed-interval exceedance among molecules covered only by the adaptive interval |
| New miss | Largest adaptive-interval exceedance among molecules covered only by the fixed interval |
| Persistent miss | Largest absolute residual among molecules missed by both intervals |

For a molecule with repeated measurements, coverage requires all verified measurements inside the interval. An exceedance is the distance of a measurement beyond the nearer interval endpoint. Use the maximum exceedance in the category rule.

## Explanation

The input is a binary 2,048-bit radius-2 Morgan fingerprint. For ridge, each active bit contributes its signed coefficient in eV to the intercept-based linear sum. Confirm that the intercept plus all active coefficients reproduces the fitted prediction. Save every active contribution and show the highest positive and most negative active bits for each case.

Use the RDKit [Morgan bit information map](https://www.rdkit.org/docs/GettingStartedInPython.html#explaining-bits-from-fingerprints) for atom-centered environments. Compare the folded position with sparse Morgan identifiers and verify that the atom/radius lists agree. Count the distinct sparse identifiers in the query and in that fold's training molecules for each bit. Flag ambiguous positions when multiple sparse identifiers share a folded position. One observed sparse identifier means one identifier in the checked molecules. Sparse identifiers are themselves hashes. Repeated occurrences within a binary bit share one coefficient. The highlights show associated environments and the ridge weight remains a property of the folded bit.

Report measured and predicted energies, interval outcomes, nearest training similarity, and representative signed contributions. The coefficient signs describe the fitted model. Chemical mechanisms, effects of physical substitutions, and population-level conclusions require separate evidence.

## Reproduce

```sh
.venv/bin/python scripts/explain_morgan_predictions.py
```
