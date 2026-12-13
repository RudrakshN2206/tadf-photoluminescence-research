# Source-quality sensitivity protocol 011

**Status.** Recorded on 2026-12-06 before fitting the sensitivity models. Publication benchmark 004 and the source findings in review 010 were already available.

## Question

How much do the three source conflicts identified in review 010 affect the publication-disjoint development benchmark? Measure the contribution of removing the flagged labels from scoring and the additional contribution of omitting them from training.

## Cohort decisions

The primary sensitivity withholds records 94, 741 and 870. Record 94 has an unresolved source lineage. Records 741 and 870 have confirmed discrepancies affecting the label, the structure, or both. A secondary sensitivity withholds only records 741 and 870 to examine the influence of the provisional decision on record 94. Both variants withhold the specified records from training and evaluation. Source evidence and record IDs come from [review 010](../data/curation/fold_source_review_010.tsv). Use the two existing toluene training policies on the authors' training partition and the two saved publication splits from [protocol 004](publication-protocol-004.md).

Retain the original wavelength, structure and measurement DOI for every included record. For each policy, divide unit molecule weight by the number of remaining observations of that molecule. The versioned manifest records inclusion, weights and saved fold membership for each arm. All three records occupy fold 4 in both schemes. Their removal affects training in folds 1, 2, 3 and 5 and evaluation in fold 4.

## Models and comparisons

Use the locked weighted median, Morgan ridge and Morgan random forest from protocol 004. Preserve fingerprint settings, model parameters and one-thread evaluation. Make no parameter selections from sensitivity results. Calculate molecule-weighted MAE in eV by averaging the absolute error across a molecule's scored observations and then across molecules. Report fold-level and pooled results.

For each sensitivity arm, model, training policy and scheme, calculate three scores.

1. Archived protocol 004 predictions scored on the full verified evaluation set.
2. The same archived predictions scored on the retained verified records, with molecule-weighted scoring recomputed.
3. Refit models scored on the same retained verified records.

The first difference measures the change in evaluation membership. The second is a paired comparison on the retained set and measures the effect of retraining. Compare pooled model ordering across the three scores as a descriptive check. The lead comparison is broader-trained Morgan ridge in both publication schemes. The sensitivity covers the targeted source findings in the curated TadfPL development cohort. The two other author partitions remain reserved.

## Replay

```sh
.venv/bin/python scripts/evaluate_source_quality.py
```

The run verifies the [frozen split](../results/publication-splits-004/molecule_folds.csv), the benchmark settings and [archived protocol 004 predictions](../results/publication-models-004/record_predictions.csv). Its source evidence and analysis are replayable from local inputs.
