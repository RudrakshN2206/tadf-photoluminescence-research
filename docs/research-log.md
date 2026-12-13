# Research log

## 2026-12-03 Historical pilot

The exploratory toluene-only run used the public GitHub master, a training median and fixed Morgan fingerprint ridge under random molecule and scaffold cross-validation. Its outputs are archived in `results/pilot-001/`. Ridge MAE was 0.163 eV for random molecule folds and 0.159 eV for scaffold folds, rounded to three decimal places. The small difference motivates an audit of nearest-training similarity. Preserve this run as exploratory evidence.

## 2026-12-03 Dataset audit 001

**Question.** Which release reproduces the published dataset, and how much information can we recover about individual measurements?

**Method.** Retrieved the journal data and methods supplements from ACS Figshare and the GitHub files from commit `64e0149317411e22280daa84b0b4bbd70f883d8c`. Ran `scripts/audit_tadfpl.py` to compare measurement multisets, record IDs, chemical structures, verification flags, DOIs, units, repeats and split overlap.

**Evidence.**

- The journal master and journal splits contain the same 643 measurement rows. The 485/80/78 train/validation/test rows contain 203/80/78 author-verified records, totaling 361. There are 593 distinct structures and 292 source DOIs after normalization.
- The two master CSVs have the same records in the same order. The pinned GitHub splits add eight records by ID, six in training and two in test. All shared IDs have identical source fields and split assignments.
- The journal split files have zero exact canonical-structure overlap between partitions. They still share publications, including 44 DOIs between train and test.
- The wavelength range is 311–755 nm. The eV values match the reported wavelengths. Toluene accounts for 452 rows and 437 molecules. Its 255 author-verified rows cover 243 molecules.
- Across all solvents, 17 structure–solvent groups contain repeated observations, 13 contain different energies and four rows repeat an existing exact structure–solvent–energy key. The audit keeps all rows and lists the repeats for review.

**Reproduction check.** Set up a local Python 3.12 environment with the recorded dependency lockfile. Reran the audit and the relocated pilot into fresh output directories. All generated files matched the saved outputs byte for byte. Independently checked the input hashes, unique record IDs and verification counts.

**Open source checks.** Start with author IDs 470 and 471. The same DOI is associated with 594 and 625 nm for one toluene structure, both without a verification flag. Confirm compound identity, solution medium and which peaks are being described in [the source paper](https://doi.org/10.1039/D2TC04403J). Also inspect IDs 177, 334 and 493, all author-verified, for an example of disagreement across three papers. The audit identifies these as candidates and does not resolve their provenance independently.

**Next session.** Review the 17 groups against the referenced tables or notes. Record each disposition and its evidence. Summarize counts, coverage, repeat handling and PL distributions for the candidate cohorts in decision D05. Once the cohort definition and exclusions can be regenerated, proceed to the nearest-training-similarity diagnostic using the archived pilot as exploratory evidence.

## Final deliverables to develop after the research

- Standalone review paper that synthesizes published TADF photophysics, property datasets, validation practices, explanations and uncertainty. Preserve the search and screening methods and bibliographic evidence in the literature register.
- Detailed project report with abstract, background, objectives, dataset provenance, methods, evaluation, findings, limitations, progress and remaining work. Use the dated log, decisions, experiment outputs and source links as the evidence trail.
- The first midpoint packet is preserved under `docs/archive/` as an earlier draft. Its original run paths describe the previous layout. Use the root README for current commands.

## 2026-12-03 Repeat review and candidate cohorts 001

**Question.** Which repeated labels represent usable solution PL measurements, and how does author verification change the available training data?

**Method.** Triaged all 17 groups and 35 records against the author annotation workbook in the journal archive. Followed original-paper leads by DOI. Verified Table 1 for NA-TNA, the DMACBP entry in Si et al. Table 1, and traced the two 2CzPN measurements through the reporting paper and its cited original paper. Recorded row-level choices and evidence in [the curation ledger](../data/curation/repeat_decisions.tsv). Other groups rely on author annotations or partial context. No independent verification flag was inferred from those annotations.

**Results.**

- 20 reviewed rows remain eligible, 11 are held for conflicting compound, solvent or source context, three are excluded from solution cohorts and one redundant label is collapsed. Together with the other published rows, 628 records are eligible for candidate construction.
- PXZ-TTPZ's extracted Table 1 footnotes assign 594 nm to toluene and 625 nm to the solid state. Excluded the 625 nm record from solution candidates on that evidence. The 594 nm row remains author-unverified and eligible only under the broader training policy. The original publisher table was not independently accessible.
- For NA-TNA, the original Table 1 gives one 540 nm toluene measurement and separately lists 605 nm in ethyl acetate. Both final dataset labels read 540 nm in toluene. Retained one occurrence for modeling. [Original Table 1](https://pubs.rsc.org/en/content/getauthorversionpdf/C5TC00779H#page=4)
- For 2CzPN, the reporting paper's Table 2 gives its own 476 nm measurement and quotes 484 nm from Wong et al. Wong et al. confirm the 484 nm measurement in toluene. Retained both observations and recorded the measurement DOI for ID 380 separately from the dataset extraction DOI. [Reporting paper](https://doi.org/10.1039/D1TC05696D) · [Original 484 nm measurement](https://doi.org/10.1021/acsami.8b11136)

| Candidate | Training rows | Training molecules | Validation rows | Test rows | Training PL range |
| --- | ---: | ---: | ---: | ---: | --- |
| Author-verified toluene | 125 | 118 | 63 | 58 | 364–677 nm |
| Broader toluene | 321 | 312 | 63 | 58 | 319–755 nm |
| Solvent-aware | 470 | 429 | 80 | 78 | 311–755 nm |

All three candidates have the same 63 validation and 58 test toluene records, all author-verified. The solvent-aware candidate has additional verified non-toluene evaluation rows. Candidate partitions have zero exact molecule overlap. Source publications can still overlap. These are the author's partitions, and the earlier pilot evaluated the full toluene subset in cross-validation. Treat the current comparison as exploratory and agree on a fresh generalization protocol before making final performance claims.

**Reproduce.** Run `.venv/bin/python scripts/compare_cohorts.py` after the dataset audit. The outputs record membership by upstream ID, per-group weights, counts, wavelength ranges, and input hashes.

**Next session.** Use the archived pilot predictions for the nearest-training-similarity diagnostic. Then specify the evaluation rules before fitting the first controlled, paired comparison of the two toluene training cohorts. Keep the solvent-aware candidate as a separate question because it changes both available training records and input features.

## 2026-12-03 Nearest training similarity 001

**Question.** Did the pilot's scaffold split require predictions for molecules farther from training data, and did error increase as similarity fell?

**Method.** Read the 437 archived ridge predictions per split. For each fold, reconstructed training membership as the complement of that fold's held-out molecules. Reconciled fold sizes, overlaps and pooled MAE against the pilot summary. Computed maximum Tanimoto similarity to the fold's training molecules with the same radius-2, 2,048-bit Morgan representation used for pilot fitting. The per-molecule output preserves the nearest compound, its scaffold, the absolute error, and whether any training compound shared the test scaffold. No models were fit.

| Pilot comparison | Random molecule folds | Held-out scaffold folds |
| --- | ---: | ---: |
| Median nearest training similarity | 0.702 | 0.705 |
| Nearest training similarity at least 0.80 | 132 of 437 (30.2%) | 136 of 437 (31.1%) |
| Test molecules with any same scaffold in training | 70 | 0 |
| Spearman correlation of similarity with absolute error | −0.252 | −0.284 |
| MAE for similarity 0.35 to below 0.50 | 0.278 eV (37) | 0.305 eV (35) |
| MAE for similarity at least 0.80 | 0.119 eV (132) | 0.120 eV (136) |

For 267 molecules, maximum nearest-training similarity was exactly the same under both splits. The scaffold split held out the specified cores and retained many close fingerprint analogues, which is consistent with the similar pooled MAEs. Error generally rose at lower similarity, but the effect varied by fold. The four cases below 0.35 in each split are too sparse for a stable bin mean, so the figure shows those points individually and draws bin means only for bins with at least ten cases. Identical bit fingerprints can occur for distinct molecular structures, so Tanimoto of 1 is interpreted as a match of the representation. Results are descriptive for this pilot.

**Structural feasibility.** Without using prediction errors or PL targets, linked pilot molecules with pairwise similarity at or above each trial cutoff, then counted connected components. A 0.50 cutoff puts 314 of 437 molecules in one group. The largest groups at 0.60, 0.65 and 0.70 contain 86, 42 and 21 molecules, respectively. A working threshold of 0.65 has a plausible group size for five folds and would keep directly linked pairs on the same side of each split if whole components are assigned together. Threshold, grouping feasibility and fold balance still need to be checked on the cohort used for evaluation.

**Reproduce.** Run `.venv/bin/python scripts/diagnose_similarity.py`. A fresh output directory matched all three saved files byte for byte. Independently recomputed sampled nearest similarities and checked for every row that the reported neighbor belongs to its training fold. See the [figure](../results/similarity-001/nearest_training_similarity.png), [per-molecule data](../results/similarity-001/per_molecule.csv), and [summary](../results/similarity-001/summary.json).

**Next session.** Write the evaluation protocol before fitting any new model. Compare matched candidate cohorts with a common verified evaluation set and include a similarity-grouped stress test. Use the same groups for both training policies, verify no cross-fold pair meets the selected cutoff and report fold-size and score variation. Keep a publication-disjoint analysis as a separate sensitivity check where the sample is adequate.

## 2026-12-03 Development evaluation protocol 001

**Question.** Does the proposed 0.65 similarity cutoff provide a viable, controlled comparison of verified-only and broader training?

**Method.** Built the graph on 312 eligible unique molecules from the curated broader toluene author-training partition. Used only molecular structure and whether a molecule has a verified label to assign five folds. Audited maximum cross-fold similarity, verified evaluation size, training size and measurement DOI overlap. Froze a random control and two threshold sensitivity schemes in the same manifest.

**Result.** The 0.65 graph yielded 158 components, with 24 molecules in the largest. The five folds held out 59–75 molecules each, of which 22–30 had verified labels. Each of the 118 verified molecules can be evaluated exactly once per training policy and per scheme. The greatest cross-fold similarity for this scheme was 0.6471. Evaluation sources still overlap training sources, so these folds test the specified structural gap and leave publication transfer as a separate question.

**Frozen evidence.** [Protocol and scoring rules](evaluation-protocol-001.md), [fold summary](../results/development-splits-001/summary.json), and [molecule assignments](../results/development-splits-001/molecule_folds.csv). A fresh split build matched the saved outputs byte for byte. An independent check verified all cross-fold pairs, molecule and verification membership, author partition exclusion, and the frozen manifest hash. No new prediction models were fit.

**Next session.** Fit the two fixed baselines and compare the verified-only and broader training policies on matched held-out verified records. Start with the primary 0.65 grouping and random control, then run the frozen cutoff sensitivities with the same settings.

## 2026-12-03 First controlled training-policy comparison

**Question.** Does adding eligible toluene measurements without the authors' verification designation change how well a fixed fingerprint ridge model predicts verified measurements on structurally separated molecules?

**Method.** Followed [evaluation protocol 001](evaluation-protocol-001.md). Checked the frozen input and fold hashes before fitting. For each locked fold and training policy, fit a weighted training median and a fixed Morgan ridge. All scored rows came from the verified portion of the author's training data. Scored 125 verified measurements across 118 molecules with equal molecule weight. The author's validation and test partitions were reserved from this run. The reference training settings stayed fixed on the random control and the two cutoff sensitivity schemes.

| Evaluation scheme | Verified-only median | Broader median | Verified-only ridge | Broader ridge | Broader minus verified ridge |
| --- | ---: | ---: | ---: | ---: | ---: |
| Similarity 0.65 (primary) | 0.3120 | 0.3144 | 0.2344 | 0.2091 | −0.0252 |
| Random molecules | 0.2982 | 0.3006 | 0.1869 | 0.1801 | −0.0069 |
| Similarity 0.60 | 0.3006 | 0.3173 | 0.2180 | 0.2116 | −0.0064 |
| Similarity 0.70 | 0.3157 | 0.3056 | 0.2245 | 0.2062 | −0.0183 |

All figures are pooled molecule-weighted MAE or the paired difference in eV. For the primary scheme, broader ridge reduced the MAE by 0.0252 eV, about 10.8%. It lowered error for 68 of 118 molecules and increased it for 50. The five fold differences were −0.0690, +0.0036, +0.0250, −0.0837 and +0.0138 eV. Strong gains in two folds account for the pooled improvement. The broader cohort also had lower pooled ridge MAE under the other schemes, with a smaller gain in each. The 0.60 scheme has a slightly lower pooled MAE even though a majority of individual molecules show higher errors there.

**Interpretation and limits.** The additional rows helped this ridge model on average under these fixed evaluation schemes. Training policy changes sample count, coverage and verification mix together, so this experiment cannot attribute the gain to one of those factors. The grouped folds still share some source publications with training. The results provide exploratory evidence within this dataset. Independent external validation remains a separate study.

**Reproduce.** Run `.venv/bin/python scripts/compare_training_policies.py`. A clean run reproduced all files byte for byte. The independent check reconstructed the molecule-weighted scores for every run from all 2,000 predictions and confirmed that the runner rejects a mismatched fold manifest. Keep the [summary](../results/training-policy-001/summary.json), [per-record predictions](../results/training-policy-001/record_predictions.csv), [per-molecule errors](../results/training-policy-001/molecule_errors.csv), and [fold figure](../results/training-policy-001/ridge_error_differences.png) together.

**Next session.** Inspect why the primary gain concentrates in two folds, then compare a small prespecified RDKit descriptor set against the fingerprints with the same training cohorts and identical evaluation records. Fit descriptor preprocessing inside each training fold and record its fixed settings before scoring.

## 2026-12-03 Training gains and molecular representation

**Fold diagnostic.** The 0.65 Morgan comparison improved by 0.0690 eV in fold 1 and 0.0837 eV in fold 4. The two largest per-molecule improvements accounted for 0.0270 and 0.0285 eV of those fold changes, respectively. Fold 1 improved on 19 of 30 molecules and fold 4 on 17 of 22. For fold 1, record IDs 33 and 188 had the largest improvements, with errors lower by 0.408 and 0.403 eV. Their maximum training similarities increased by 0.247 and 0.115. For fold 4, IDs 289 and 843 improved by 0.315 and 0.312 eV. ID 843's nearest similarity stayed unchanged. Fold 3's median nearest similarity increased from 0.446 to 0.529 while its pooled error rose. Across the 118 molecules, Spearman correlation between the similarity gain and error change was −0.215. These observations support a modest descriptive association between access to closer examples and reduced error, with other differences between the training cohorts still in play.

**Representation method.** Recorded [protocol 002](representation-protocol-002.md) before fitting descriptors, with archived Morgan results already available. Fit weighted training-fold standardization and fixed ridge on 12 RDKit descriptors, reused the same 125 verified measurements and 118 evaluation molecules, and scored both training policies on all four locked split schemes. Morgan predictions remained from protocol 001. Recomputed weighted-median predictions agreed with the archive for every record.

| Scheme | Verified descriptor | Verified Morgan | Broader descriptor | Broader Morgan |
| --- | ---: | ---: | ---: | ---: |
| Similarity 0.65 (primary) | 0.2970 | 0.2344 | 0.2805 | 0.2091 |
| Random molecules | 0.2812 | 0.1869 | 0.2611 | 0.1801 |
| Similarity 0.60 | 0.2828 | 0.2180 | 0.2682 | 0.2116 |
| Similarity 0.70 | 0.2863 | 0.2245 | 0.2650 | 0.2062 |

All values are pooled molecule-weighted MAE in eV. Under the primary split, Morgan MAE was lower by 0.0626 eV for verified-only training and 0.0714 eV for broader training. Descriptor ridge did better in primary fold 1 under both training policies, while Morgan ridge did better in the other four folds. Broader training lowered pooled descriptor MAE across all four schemes, including a 0.0165 eV decrease under the primary scheme.

**Interpretation.** This supports using Morgan ridge as the stronger reference for the next model comparison on this dataset. The evidence applies to the specified 12 descriptors, scaling and regularization, and the similarity holdout is defined in Morgan fingerprint space. The random control also favors Morgan. These results leave other descriptor designs, nonlinear models, and other definitions of chemical distance open.

**Artifacts.** [Fold gain diagnostic](../results/training-gain-diagnostic-001/summary.json), [matched nearest-neighbor rows](../results/training-gain-diagnostic-001/matched_molecules.csv), [representation metrics](../results/representation-002/summary.json), [matched representation errors](../results/representation-002/matched_molecule_errors.csv), and [comparison figure](../results/representation-002/representation_mae.png). Independent checks reconciled all 2,000 matched predictions, eight descriptor MAEs, the unchanged median, and every fold/group contribution. The diagnostic, comparison and archived baseline reproduced byte for byte.

**Next session.** Prespecify a simple nonlinear Morgan baseline, such as a random forest with fixed settings, and compare it against Morgan ridge on the same cohorts and frozen folds. Then decide whether the benchmark warrants a publication-disjoint sensitivity analysis before moving to uncertainty and explanations.

## 2026-12-03 Nonlinear Morgan model comparison

**Question.** With the binary Morgan representation fixed, does a random forest improve prediction on structurally separated molecules?

**Method.** Recorded [model protocol 003](model-protocol-003.md) before fitting. Fit the fixed 300-tree random forest with two observations per leaf at minimum and 30% feature subsampling. Reused the exact frozen membership, folds and Morgan fingerprint computation. Compared with the archived fixed ridge predictions on 125 verified measurements from 118 molecules in every policy and scheme. Computed molecule-weighted MAE in eV.

| Scheme | Verified-only forest | Verified-only ridge | Broader forest | Broader ridge |
| --- | ---: | ---: | ---: | ---: |
| Similarity 0.65 (primary) | 0.2259 | 0.2344 | 0.2198 | 0.2091 |
| Random molecules | 0.1881 | 0.1869 | 0.1793 | 0.1801 |
| Similarity 0.60 | 0.2144 | 0.2180 | 0.2078 | 0.2116 |
| Similarity 0.70 | 0.2109 | 0.2245 | 0.2172 | 0.2062 |

**Result.** For the primary structural split, the forest lowered verified-only MAE by 0.0085 eV and improved 62 of 118 molecules. Under broader training, forest MAE was 0.0107 eV higher, with ridge ahead in all five primary folds. The random-control MAEs differ by at most 0.0012 eV. At 0.60 the forest led under both policies, while at 0.70 the direction matched the primary split. The fixed forest offers a useful additional baseline. This development comparison does not establish a model advantage across training populations or thresholds. It uses one fixed forest configuration and seed, and the structural folds can share some measurement publications.

**Artifacts.** [Summary](../results/morgan-models-003/summary.json), [paired molecule errors](../results/morgan-models-003/matched_molecule_errors.csv), [record predictions](../results/morgan-models-003/record_predictions.csv), and [figure](../results/morgan-models-003/morgan_model_mae.png). The forest and previous descriptor outputs regenerated byte for byte. Independent checks reconciled all 2,000 matched record predictions, eight forest MAEs, frozen fold assignments and unchanged weighted-median outputs.

**Next session.** Build a publication-group feasibility audit using the measurement DOI. Join molecules through their DOIs and keep all records of each molecule together. Report verified molecule counts and chemical separation in candidate folds. Compare publication-only grouping with combined publication and similarity grouping if the component sizes permit it. Freeze any viable folds before refitting.

## 2026-12-03 Publication-disjoint split feasibility

**Question.** Can we hold out entire measurement publications and still evaluate both training policies on enough verified molecules for each fold?

**Method.** Built a graph over the 312 molecules in author-training toluene data. Molecules sharing any of the 182 measurement DOIs were grouped. The combined scheme also grouped pairs with Morgan Tanimoto similarity at or above 0.65. Used connected components to keep molecules linked through more than one source together and a fixed five-fold stratified group assignment by verification status.

**Result.** Publication-only grouping yielded 174 components, with 8 molecules in the largest. The combined grouping yielded 121 components, with 33 in the largest. Publication-only folds held out 23–24 verified molecules each. Combined folds held out 23–25. Both schemes cover all 118 verified molecules exactly once and have zero measurement DOI overlap. Maximum cross-fold similarity was 0.9024 for publication-only and 0.6462 for combined grouping. The highest publication-only similarity illustrates why source separation and structural separation test different conditions.

**Frozen evidence.** See [protocol 004](publication-protocol-004.md), the [split summary](../results/publication-splits-004/summary.json) and [molecule assignments](../results/publication-splits-004/molecule_folds.csv). The assignment step used structure, DOI and verification status. Both the new and earlier split outputs reproduced byte for byte. An independent check verified every DOI, all cross-fold molecule pairs, verified coverage, author holdout exclusion and the saved manifest hash. Model evaluation on these folds is pending.

**Next session.** Fit fixed Morgan ridge and random forest plus the weighted median on the two frozen publication schemes. Keep the two training policies and matched verified evaluation records. Compare the paired errors and fold variation before deciding which model to study for uncertainty and explanations.

## 2026-12-05 Publication-disjoint model comparison

**Question.** Does the Morgan ridge versus random forest comparison change when the evaluation holds out measurement publications?

**Method.** Applied frozen [protocol 004](publication-protocol-004.md). Refit the fixed ridge, 300-tree forest and weighted median inside each of the publication-only and combined publication–similarity folds under both training policies. Every run scored the same 125 verified measurements across 118 molecules. The comparison uses pooled molecule-weighted MAE in eV. The runner checks the manifest hash and measurement DOI separation before fitting.

| Evaluation | Training policy | Weighted median | Morgan ridge | Morgan forest | Forest minus ridge |
| --- | --- | ---: | ---: | ---: | ---: |
| Publication only | Verified-only | 0.30205 | 0.20771 | 0.20672 | −0.00099 |
| Publication only | Broader | 0.30233 | 0.20314 | 0.20307 | −0.00007 |
| Publication + similarity | Verified-only | 0.30072 | 0.24048 | 0.22283 | −0.01765 |
| Publication + similarity | Broader | 0.30810 | 0.22143 | 0.22244 | +0.00102 |

**Observation.** With publication-only grouping, the pooled differences between ridge and forest were under 0.001 eV, and the lower-error model varied by fold. In the combined verified-only scheme, forest had lower error in three folds and on 65 of 118 molecules. Fold-level forest-minus-ridge MAE ranged from −0.0916 to +0.0360 eV. In the broader combined scheme, ridge led in three folds and forest in two, with a 0.0010 eV pooled gap favoring ridge. Broader training reduced ridge MAE by 0.0191 eV in that scheme. Its impact on forest MAE was about 0.0004 eV.

**Interpretation.** Publication separation preserved the directional ranking of the combined stress test seen under the earlier 0.65 structural split. The broader-condition ridge advantage narrowed substantially. These comparisons support using broader-trained Morgan ridge as a practical reference for interval estimation and preserving the forest as a comparator. They provide development evidence on measurement DOI separation and the chosen Morgan similarity rule. An independent external study remains open.

**Artifacts.** [Run summary](../results/publication-models-004/summary.json), [verified record predictions](../results/publication-models-004/record_predictions.csv), [matched errors](../results/publication-models-004/matched_molecule_errors.csv), and [comparison figure](../results/publication-models-004/publication_model_mae.png). A clean rerun matched all artifacts byte for byte. An independent check reconciled 1,500 predictions, 12 pooled scores, paired errors, shared evaluation IDs and DOI separation for both training policies. The earlier forest and descriptor outputs also reproduced byte for byte.

**Next session.** Record an uncertainty protocol before running it. Keep molecule and publication groups disjoint between training, calibration, and evaluation where required by the outer split. Begin with the broader-trained Morgan ridge and a residual-based interval baseline. Report empirical coverage and interval width on the publication-only and combined schemes.

## 2026-12-05 Fixed-width residual prediction intervals

**Question.** How well do nominal 90% residual intervals cover verified measurements under publication-only and combined publication–similarity holdouts, and how wide are they?

**Method.** Recorded [protocol 005](interval-protocol-005.md) before interval fitting. For each frozen outer fold, the next fold supplied calibration scores and the other three supplied broader toluene training labels. Group roles were separated by molecule and measurement DOI. The calibrated radius is the finite-sample residual order statistic, using the maximum absolute residual across each molecule's verified calibration measurements. Both models scored the same 118 verified molecules and 125 measurements under each scheme.

| Scheme | Model | Molecules covered | Record coverage | Mean width |
| --- | --- | ---: | ---: | ---: |
| Publication only | Morgan ridge | 108/118 (91.5%) | 115/125 (92.0%) | 1.017 eV |
| Publication only | Morgan forest | 107/118 (90.7%) | 114/125 (91.2%) | 1.046 eV |
| Publication + similarity | Morgan ridge | 107/118 (90.7%) | 114/125 (91.2%) | 1.039 eV |
| Publication + similarity | Morgan forest | 102/118 (86.4%) | 109/125 (87.2%) | 1.104 eV |

Molecule coverage requires the interval to contain all measured values for that molecule. Publication-only ridge coverage was 23/32 below 0.45 nearest training similarity, 50/51 from 0.45 to below 0.60, and 35/35 at 0.60 or above. Combined-fold ridge coverage was 32/37, 66/70 and 9/11, respectively. The highest-similarity bins in the combined scheme have only 11 molecules. Fold-level ridge coverage reached a low of 18/24 in publication-only fold 2. Forest reached 17/24 in combined fold 2. Mean full interval widths were around 1 eV, with fold widths varying substantially.

**Interpretation.** Ridge had slightly higher aggregate coverage and narrower intervals in both comparisons. Coverage is empirical on the frozen folds. The split-conformal guarantee depends on suitable exchangeability, and grouped publication or structural holdout can change the score distribution. Pooled coverage can mask undercoverage for structurally distant molecules.

**Artifacts.** [Coverage summary](../results/prediction-intervals-005/summary.json), [calibration scores](../results/prediction-intervals-005/calibration_scores.csv), [record interval endpoints](../results/prediction-intervals-005/record_intervals.csv), [molecule evaluation](../results/prediction-intervals-005/molecule_intervals.csv), and [coverage and width figure](../results/prediction-intervals-005/interval_coverage_width.png). A clean rerun reproduced all artifacts byte for byte. Independent checks verified each calibration rank and radius, all 500 interval endpoints, pooled coverage and width, and DOI separation among the three roles. The previous point-model evaluation also reproduced byte for byte.

**Next session.** Prespecify a distance-adaptive residual score for Morgan ridge, then use the same train, calibration, and evaluation assignments to compare width and empirical coverage against this baseline. Judge any improvement across both publication schemes and report the low-similarity band separately.

## 2026-12-05 Similarity-adaptive ridge intervals

**Question.** Can a predeclared distance scale improve coverage of low-similarity molecules while reducing mean width?

**Method.** Recorded [protocol 006](adaptive-interval-protocol-006.md) before computing adaptive intervals, with the fixed-width results already known. Kept all ridge predictions, training roles, calibration roles, evaluation roles and the nominal 90% level from protocol 005. Computed maximum nearest-training Morgan similarity for calibration and evaluation molecules. Scaled each calibration molecule's maximum residual by dividing by `max(0.25, 1 − similarity)`, then used the same order statistic. Applied each test molecule's local scale to the cutoff to obtain its interval radius. No models were refit and the scale was fixed before evaluation.

| Holdout | Overall coverage fixed → adaptive | Mean width fixed → adaptive | Below 0.45 coverage fixed → adaptive | Below 0.45 width fixed → adaptive |
| --- | ---: | ---: | ---: | ---: |
| Publication only | 108/118 → 111/118 | 1.017 → 0.965 eV | 23/32 → 26/32 | 0.986 → 1.269 eV |
| Publication + similarity | 107/118 → 106/118 | 1.039 → 0.925 eV | 32/37 → 33/37 | 1.071 → 1.123 eV |

**Observation.** Mean width fell by about 5.1% and 11.0%, respectively. Publication-only intervals covered three previously missed molecules and introduced no new misses. The combined test covered one previously missed molecule and introduced two misses in the 0.45–0.60 band. Coverage in the low-similarity band improved modestly under both schemes, with wider intervals for those molecules.

**Interpretation.** Distance scaling redistributed width toward lower-similarity molecules. It improved pooled coverage under publication-only holdout and traded one pooled success for narrower average intervals in the combined test. These are empirical development comparisons on the same 118 molecules. The fixed and adaptive intervals provide two reference points for coverage and width.

**Artifacts.** [Paired summary](../results/adaptive-intervals-006/summary.json), [scaled calibration scores](../results/adaptive-intervals-006/scaled_calibration.csv), [record intervals](../results/adaptive-intervals-006/matched_record_intervals.csv), [molecule-level comparisons](../results/adaptive-intervals-006/matched_molecule_intervals.csv), and [coverage–width figure](../results/adaptive-intervals-006/adaptive_coverage_width.png). A clean rerun matched all outputs byte for byte. An independent check recomputed nearest-training similarities, 236 calibration scores, 250 paired record intervals, pooled coverage and widths. The fixed baseline also regenerated byte for byte.

**Next session.** Use the broader-trained Morgan ridge to explain representative successes and interval misses on the combined holdout. Prespecify examples and trace prediction contributions to active fingerprint bits using the fitted model. Distinguish bits that map cleanly to atom environments from hashed bits with multiple possible environments.

## 2026-12-05 Explanations for four Morgan ridge predictions

**Method.** Recorded [protocol 007](explanation-protocol-007.md) before inspecting bit contributions. Refit the frozen ridge for each three-way split and reproduced all 125 combined-holdout centers. Selected one example from each fixed/adaptive coverage category using the documented error or exceedance rule. Decomposed each selected prediction into the intercept and one signed contribution per active Morgan bit. RDKit atom/radius mappings identify the highlighted environments. Sparse identifiers were grouped by their folded 2,048-bit position and checked against the exact binary vector.

| Selected case | Record | Observed | Predicted | Fixed interval | Adaptive interval |
| --- | --- | ---: | ---: | --- | --- |
| Closest prediction covered by both | 338 | 2.145 eV | 2.144 eV | 1.540–2.748 eV | 1.614–2.674 eV |
| Rescued by adaptive interval | 784 | 2.632 eV | 2.182 eV | 1.846–2.518 eV | 1.711–2.652 eV |
| Largest new adaptive miss | 574 | 2.510 eV | 3.128 eV | 2.400–3.857 eV | 2.589–3.668 eV |
| Largest error missed by both | 284 | 3.406 eV | 2.447 eV | 1.931–2.964 eV | 1.919–2.976 eV |

In the rescued case, the nearest training similarity of 0.354 produced enough extra width to cover the measurement. In the new miss, similarity was 0.556 and the lower adaptive endpoint rose above the observation. The center stays identical between interval methods. For record 284 the largest negative bit coefficient was −0.155 eV, while the largest positive was +0.091 eV. That positive bit, 1039, combines three sparse identifiers observed in training. Such coefficients explain the model's numerical output, with attribution uncertainty when environments share a folded bit.

**Source follow-up.** The author workbook maps the largest miss, record 284, to 4DBF-oBNPhCz. The source paper describes that compound as an OLED host and identifies TtBCz-Trz as the separate TADF emitter. The same paper supplies two other host labels and one emitter label in TadfPL. Record 285 is in the author test partition and only its source role was traced here. The [compound-role evidence register](../data/curation/compound_role_evidence.tsv) records all four links. The original photophysical table was unavailable for independent checking, so the wavelength/condition linkage remains attributed to the dataset annotations. The study keeps the frozen data and model results as versioned evidence. [Ha et al. 2024](https://doi.org/10.1016/j.synthmet.2024.117551)

**Artifacts.** [Case summary](../results/morgan-explanations-007/summary.json), [active-bit contributions](../results/morgan-explanations-007/active_bit_contributions.csv), and [highlighted molecules](../results/morgan-explanations-007/morgan_case_explanations.png). A clean rerun reproduced all outputs byte for byte. An independent check reconciled every selected active bit, additive prediction, strongest coefficient, folded-bit flag, archived coverage outcome and source-role join. The training-policy and fixed-interval baselines also reproduced byte for byte.

**Next session.** Specify whether the primary claim concerns TADF emitters or solution PL of molecules used in TADF systems. Audit known host/emitter roles systematically with source locators. If an emitter-only analysis is viable, version the curated cohort and predeclare a sensitivity rerun. Avoid dropping any record solely because its model error is large.

## 2026-12-06 Compound-role publication screen and first source review

**Question.** Which records in the development cohort have compound-level support as TADF emitters, and is the confirmed subset large enough to evaluate separately?

**Method.** Recorded [protocol 008](compound-role-protocol-008.md) before expanding the review. Screened all 182 measurement DOIs for the 321 curated author-training toluene records using deposited Crossref metadata. All 182 titles and 111 deposited abstracts were available. Crossref abstracts were used to generate keyword cues rather than stored as full text. A source used to characterize a compound was checked against its named identity in the author annotation workbook or a primary source. The targeted pass also reused sources encountered during the case explanation, including records 574 and 784. Treat the counts as evidence coverage, with source text determining each label. The author validation and test partitions were outside the new screen. [Crossref REST API](https://www.crossref.org/documentation/retrieve-metadata/rest-api/)

| Compound-level status | Records | Author-verified records | Distinct verified molecules |
| --- | ---: | ---: | ---: |
| TADF emitter | 33 | 29 | 25 |
| OLED host | 4 | 2 | 2 |
| Other documented role | 1 | 1 | 1 |
| Unresolved | 283 | 93 | 91 |

**Findings.** The row-level audit supported 38 records from 21 measurement publications. Four development records are linked to explicit hosts, including Ha et al.'s host entries, SiCT and 4N-oCBP. Liu et al. document NZ2AC as a fluorescent emitter using a hybrid local and charge-transfer state, which is tracked separately. In contrast, the blue OLED study that uses host materials as molecular building blocks explicitly names DCBTRZ and PPCTRZ as TADF emitters. These distinctions required matching the compound to the source text. [Ha et al.](https://doi.org/10.1016/j.synthmet.2024.117551) · [SiCT study](https://doi.org/10.1016/j.dyepig.2019.04.014) · [4N-oCBP study](https://doi.org/10.1016/j.orgel.2022.106450) · [Liu et al.](https://doi.org/10.1002/adom.201700145) · [DCBTRZ and PPCTRZ study](https://doi.org/10.1039/D2NJ04063H)

**Feasibility.** The 25 verified molecules with explicit emitter support span 9, 4, 6, 2 and 4 molecules in the publication-only folds and 5, 3, 10, 2 and 5 in combined folds. The reviewed subset has limited and uneven evaluation coverage. Keep the existing benchmark scoped to peak solution PL on the curated TadfPL cohort, which includes OLED hosts. The confirmed counts are a lower bound on evidence collected so far, and the unresolved population remains open.

**Follow-up queue.** The metadata screen flagged 32 publications with possible mixed roles. Twelve of those still contain 16 unresolved author-verified records. Prioritize those first, followed by other unresolved verified records. The keyword flags can arise when a paper mentions a host as background or as a structural building block. Keep separate checks for identity and measurement condition. The annotation for record 86 describes an exciplex blend context while the final row carries a single structure and a changed value. Records 503 and 504 have 77 K cues, and record 774 has a doped-film cue in the earlier annotation workbook. The role decisions do not verify the final measurement conditions.

**Artifacts.** [Primary-source evidence](../data/curation/compound_role_evidence.tsv), [publication queue](../results/compound-role-audit-008/publication_screen.csv), [record-level roles](../results/compound-role-audit-008/record_roles.csv), [summary](../results/compound-role-audit-008/summary.json), and [metadata snapshot](../literature/crossref-development-008.json). The offline audit reproduced byte for byte. Independent checks verified all 182 metadata records, 321 cohort joins, 39 ledger worksheet locators including the earlier out-of-scope record, and emitter coverage across both saved schemes.

## 2026-12-06 Priority compound and measurement source review

**Question.** For the 16 flagged author-verified records, can we trace the material role and the published toluene peak to the source?

**Scope and method.** Froze the priority set by replaying the 008 publication flags and unresolved roles. The queue contains 16 records from 12 measurement papers. Compared the paper's compound name or structure and experimental role with the workbook and released structure. Recorded a separate status for evidence of the released peak in toluene solution. Three matching wavelengths come from the detailed photophysics table of the Vigante et al. accepted manuscript. Its abstract provides a narrower wavelength range. [Vigante et al.](https://doi.org/10.1002/chem.201805323)

**Results.** Resolved 15 roles. Eight records link to TADF emitters, four to OLED hosts, and three to other fluorescent materials. Confirmed six wavelengths against primary source measurements, including four TADF emitter records. Four additional wavelength candidates have supportive workbook context and six need the underlying source table or spectrum. The 476 nm label for NQPy-PTZ is the stronger of two toluene bands at 476 and 656 nm. Table 4 documents its TADF in Zeonex and CBP. The 540 nm NA-TNA peak is a solution measurement and the device paper assigns its device triplet harvesting to triplet–triplet annihilation. The same paper tentatively assigns a delayed component in frozen DMSO at 77 K to TADF. [Silva et al.](https://zenodo.org/records/10868735) · [Zheng et al.](https://doi.org/10.1039/C5TC00779H)

**Open cases.** Record 2's 465 nm label remains open. Its earlier context refers to a 402 nm onset, and record 387 uses the same molecular structure with a separate 473 nm measurement citation. The source material or compound role in each paper does not determine the numerical label. Record 86's primary abstract identifies the final structure as the cohost tPDBA. The early workbook row is a 447 nm blend-film entry. The direct evidence for the final 404 nm value remains open. [Record 2 source](https://doi.org/10.1016/j.dyepig.2023.111250) · [Record 387 source](https://doi.org/10.1039/C9TC03808F) · [Record 86 source](https://doi.org/10.1016/j.dyepig.2024.112118)

**Feasibility.** The full development inventory now contains 33 distinct author-verified molecules with explicit emitter-role evidence. They span 9, 7, 6, 3 and 8 molecules in publication-only folds and 6, 6, 13, 3 and 5 in combined folds. The four primary-matched emitter measurements found in this review occupy two folds in each scheme. Measurements for most of the earlier role inventory still need independent checks. An emitter-only fit remains deferred.

**Reproduction.** Run `.venv/bin/python scripts/review_flagged_sources.py` for the [row-level outputs](../results/flagged-source-review-009/priority_records.csv) and [summary](../results/flagged-source-review-009/summary.json) from the [source ledger](../data/curation/flagged_source_review_009.tsv). Both audits reproduced byte for byte in clean output directories. Independent checks reconciled all 16 released wavelengths, workbook locators and both updated fold counts.

**Next session.** Seek original tables for the ten peak checks still pending and continue compound-level review of the 78 author-verified records with unresolved roles. Prioritize papers with several verified measurements that can improve coverage in the sparsest frozen folds.

## 2026-12-06 Wavelength rechecks and source review in sparse folds

**Scope.** Reopened the ten wavelength checks from review 009. Ranked 61 papers with unresolved author-verified records by the number of potentially new molecules in the sparsest saved folds. Both schemes had their smallest count in fold 4. Seven papers contributed at least two possible molecule placements across the two schemes. Reviewed all twelve unresolved verified rows from those papers, with the same role and measurement criteria regardless of their model errors.

**Rechecks.** Two of the ten older records now have primary-figure corroboration. Fig. S1a shows oCzTrz peaking near 465 nm in toluene, and the source treats this compound as a reference host for that study. Fig. S17 shows tPDBA solution fluorescence near 405 nm at 300 K, consistent with the released 404 nm at plot resolution. Each figure is approximate. Four older checks retain workbook support only and four still lack a primary measurement locator for the released peak. [oCzTrz supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720823001754-mmc1.docx) · [tPDBA supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0143720824001839-mmc1.docx)

**New evidence.** Eight of twelve records link to TADF emitters and two link to dual-fluorescence compounds. Two structure identities remain unresolved. Exact primary toluene matches include TTT-DMAC at 468 nm and the longer 422 nm peak of 3,6-DtBuPhCz-AD. TTT-DMAC also appears at 468 nm in the paper's film table. Five other records have primary-figure corroboration for at least one band, including the concentration-dependent spectra of the two PTZ compounds. [TTT-DMAC study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9052375/) · [Mei et al., Table 1](https://pubs.rsc.org/en/content/articlehtml/2022/tc/d2tc03448d) · [PTZ study supplement](https://ars.els-cdn.com/content/image/1-s2.0-S138589472401177X-mmc1.docx)

**Conflicts.** The paper lists 569 nm for DCSBF-BP-PXZ in THF, while record 741 uses toluene and a graph consistent with the DCSBF precursor. Record 870 carries the correct 432 nm value for the intended compound, but its released structure has a smaller connected formula and a disconnected ethane fragment. Record 94 has a copied 555 nm annotation for DCz-DPPZ in a CBP film and a later released structure consistent with DDPhCz-DPPZ in toluene. The latter remains a lineage conflict pending the original table. [DCSBF Table 1](https://www2.scut.edu.cn/_upload/article/files/9e/13/fb432f8e47628a437b2cbedfe406/6b9da253-1f20-4ce4-b2b3-e4581bc30834.pdf#page=5) · [Mei et al., experimental formula](https://pubs.rsc.org/en/content/articlehtml/2022/tc/d2tc03448d) · [DPPZ study](https://doi.org/10.1016/j.dyepig.2022.110634)

**Coverage.** The role inventory now has 41 distinct author-verified emitter molecules. The publication folds have 9, 7, 6, 11 and 8. The combined folds have 6, 6, 13, 11 and 5. Across the explicit numerical measurement checks in reviews 009–010, six distinct emitter molecules have exact primary-source matches. Those occupy only two publication folds and three combined folds. Keep the emitter-only fit deferred while the source review continues.

**Reproduction.** Run `.venv/bin/python scripts/audit_fold_sources.py` to regenerate the [publication queue](../results/fold-source-review-010/publication_queue.csv), [record checks](../results/fold-source-review-010/source_checks.csv), and [summary](../results/fold-source-review-010/summary.json) from the [evidence ledger](../data/curation/fold_source_review_010.tsv). Audits 008–010 reproduced byte for byte. Independent checks reconciled both worklists, all 22 release joins, five formula checks and both fold tallies.

**Next session.** Define a versioned cohort sensitivity for the confirmed structure and medium mismatches and the unresolved record 94 lineage. Specify the eligible records, weights, and unchanged evaluation fold assignments in the protocol before rerunning the broader benchmark. Continue primary measurement checks for emitter candidates in folds 1–3.

## 2026-12-06 Sensitivity to source conflicts

**Question.** How much of the change in the publication benchmark comes from omitting the flagged records from scoring, and how much comes from retraining on the remaining records?

**Design.** Recorded [protocol 011](source-quality-protocol-011.md) and the [molecule hold decisions](../data/curation/source_quality_exclusions_011.tsv) before fitting. The primary arm holds records 94, 741 and 870 and retains 318 broader development records and 122 verified evaluation records from 115 molecules. The confirmed-only arm holds 741 and 870 and scores 123 records from 116 molecules. Record 94 has unresolved lineage. All three held records have a weight of one and belong to fold 4 in both saved schemes. Refitted the fixed median, ridge, and forest with both training policies. For each arm, first rescored archived predictions on the retained evaluation rows and then compared their errors with the refitted models on those same rows.

| Broader-trained Morgan ridge | Archived MAE (eV) | Archived on retained records (eV) | Refit on retained records (eV) |
| --- | ---: | ---: | ---: |
| Publication only, all three held | 0.203136 | 0.199620 | 0.190779 |
| Publication and similarity, all three held | 0.221425 | 0.219466 | 0.212565 |
| Publication only, confirmed pair held | 0.203136 | 0.198945 | 0.190285 |
| Publication and similarity, confirmed pair held | 0.221425 | 0.218437 | 0.210018 |

**Results.** In the primary arm, evaluation exclusion accounts for decreases of 0.003516 and 0.001958 eV in the two schemes. Refitting accounts for additional decreases of 0.008841 and 0.006902 eV on matched evaluation rows. The archived publication-only ridge and forest errors were nearly tied. After the holds, broader-trained ridge has lower pooled MAE than forest on both splits with either arm. In the combined verified-only analysis, forest has the lowest pooled MAE in both arms.

**Fold variation.** The broader ridge retraining effect spans −0.017614 to −0.001687 eV for publication-only folds with changed training, and −0.020725 to +0.009309 eV for the combined folds. The combined fifth fold worsens after retraining. In fold 4 the retraining delta is zero, consistent with its identical training membership. These are targeted development sensitivity estimates. They depend on the source decisions and on the frozen grouping of these molecules.

**Reproduction.** Run `.venv/bin/python scripts/evaluate_source_quality.py`. The [cohort manifest](../results/source-quality-011/cohort_manifest.csv) records weights and fold assignments. The [pooled scores](../results/source-quality-011/pooled_scores.csv), [fold scores](../results/source-quality-011/fold_scores.csv) and [figure](../results/source-quality-011/broader_training_sensitivity.png) capture the effects of evaluation exclusion and refitting. A clean run reproduced every artifact byte for byte. Independent recomputation verified 24 pooled comparisons, 120 fold comparisons, molecule weights, and the reproduction of archived pooled scores.

**Next session.** Carry the source-quality result into the midpoint evidence notes. Continue primary-source measurement checks in the sparsest emitter folds, starting with publications that can support multiple eligible rows. Prepare the research report and standalone review after the experiments and literature work are complete.

## 2026-12-06 Exact toluene measurements for TADF emitters

**Scope.** Review 012 ranked 24 papers with author-verified emitter records by their potential to fill the empty exact-match folds. Eleven papers met the priority cutoff, covering 22 records. Reconciled two historical 2CzPN measurements and checked four records from two accessible papers as a supplementary search. These papers had pairs with unresolved roles in combined folds 1 and 5, both empty at baseline. This is a targeted source audit within the development partition. [Protocol](emitter-measurement-protocol-012.md) · [Ranked queue](../results/emitter-measurement-012/publication_queue.csv)

**Evidence.** There are 18 exact measurements across 17 distinct molecules. Six measurements carry over from reviews 009–010. Five measurements for four molecules were already documented in earlier project records, including the two 2CzPN experiments at 476 and 484 nm. The ranked review added four newly verified measurements and the supplementary checks added three. Three further records have primary plots consistent with their labels within plot resolution. Nine rely on workbook annotations, two carry a temperature flag, one has a source conflict and one remains unresolved. The solution wavelength checks include steady-state PL, and some of the TADF role evidence was established in films. [Exact matches](../results/emitter-measurement-012/exact_match_records.csv) · [Measurement details](../results/emitter-measurement-012/measurement_review.csv)

**Measurement conditions.** For record 358, the DI-PI paper's Fig. 2 and absorption and emission discussion assign 519 nm to chloroform. The same paper describes a band near 440 nm in toluene. The released row assigns 519 nm to toluene. DI-PF record 357 matches the paper's 590 nm toluene measurement. For DCBTRZ and PPCTRZ records 503 and 504, the workbook flags 77 K and the supplement describes 77 K measurements. The original numerical table still needs review. [Sharma and Sengupta](https://doi.org/10.1039/D3QO01542D) · [Wang et al. supplement](https://www.rsc.org/suppdata/d2/nj/d2nj04063h/d2nj04063h1.pdf)

| Frozen scheme | Baseline distinct molecules in folds 1–5 | After review 012 |
| --- | --- | --- |
| Publication only | 0, 0, 0, 3, 3 | 5, 3, 3, 3, 3 |
| Publication and Morgan 0.65 similarity | 0, 3, 1, 2, 0 | 1, 3, 7, 2, 4 |

**Reproduction.** Run `.venv/bin/python scripts/audit_emitter_measurements.py`. A clean run reproduced all four files byte for byte. An independent computation confirmed the queue scores, 28 audited records, exact-match eligibility, repeat counting and both fold totals. Also verified 26 original workbook row locators against their release IDs and wavelengths. [Source ledger](../data/curation/emitter_measurement_review_012.tsv) · [Summary and fingerprints](../results/emitter-measurement-012/summary.json)

**Next session.** Prioritize candidates in combined fold 1, which currently depends on DI-PF alone, and then fold 4. Review the original table for the 77 K flags if available. Record the confirmed DI-PI solvent discrepancy in a new cohort manifest before any sensitivity experiment that uses the updated evidence. The exact-match subset remains too sparse for a separate emitter-only performance claim.

## 2026-12-06 Follow-up in the two sparsest combined folds

**Scope.** Review 013 selected the first five ranked papers each from combined folds 1 and 4, covering twelve records. The ranking favors existing compound-level TADF evidence, an explicit title cue, and the number of distinct candidates. Two earlier temperature flags received a separate recheck. Nine previously unresolved records have compound-level TADF evidence from the papers reviewed. [Protocol](emitter-measurement-protocol-013.md) · [Ranked queue](../results/emitter-measurement-013/publication_queue.csv)

**Exact matches.** Ha et al. Table S2 gives 481 nm for TtBCz-Trz in dilute toluene and also reports its delayed component in that solvent. Liu et al. Table 1 gives 456 nm in toluene for the parent 4TCzBN, alongside different solvent and film values. The inventory now contains 20 records for 19 distinct molecules. Combined fold 1 goes from one to two molecules and fold 4 from two to three. The remaining combined counts are 3, 7 and 4 in folds 2, 3 and 5. [Ha et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0379677924000134-mmc1.docx) · [Liu et al. accepted manuscript](https://www.lookchem.com/FreePDFArticle_19264-74-5_82632146.htm) · [Exact-match inventory](../results/emitter-measurement-013/exact_match_records.csv)

**Open conditions.** The DPTZ-TP plots support two bands with concentration-dependent relative intensity. Nine labels still have workbook support only. The original DCBTRZ and PPCTRZ table remains unavailable, so the 77 K flags are unresolved. Their abstract's 440 and 442 nm values refer to devices. [Tian et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S138589472401177X-mmc1.docx) · [Wang et al. paper](https://pubs.rsc.org/en/content/articlelanding/2023/nj/d2nj04063h) · [Record-level review](../results/emitter-measurement-013/measurement_review.csv)

**Development membership.** The new protocol 013 manifest holds records 94, 358, 741 and 870. Only record 358 changes inclusion relative to the 011 all-three arm. The broader training pool retains 317 records and the verified pool retains 121 records. The hold excludes the chloroform peak from both training and evaluation under this manifest. The manifest preserves the released toluene label and 519 nm value for traceability. [Membership](../results/emitter-measurement-013/cohort_manifest.csv) · [Source decisions](../results/emitter-measurement-013/source_holds.csv)

**Reproduction.** Run `.venv/bin/python scripts/audit_sparse_emitter_folds.py`. All six artifacts reproduced byte for byte. Independent checks confirmed the 14 selected rows and their workbook locators, both fold tallies, the source holds and the normalized weights for retained molecules. [Summary](../results/emitter-measurement-013/summary.json)

**Next session.** Use the frozen 013 membership to measure what adding the DI-PI solvent hold changes on the same broad-cohort publication folds. Report the change from 011 on matched records so the effect of removing this row is visible. Continue to defer an emitter-only fit pending stronger coverage.

## 2026-12-06 Sensitivity to withholding the DI-PI solvent conflict

**Scope.** Start from the 011 all-three arm and add only the DI-PI hold in the 013 manifest. Use the same two frozen publication schemes, broader training policy and three fixed models. The broader training pool drops from 318 to 317 records. The verified evaluation pool drops from 122 to 121 records and from 115 to 114 distinct molecules. Record 358 was in publication-only fold 2 and combined fold 1. We first removed it from scoring with the archived predictions, then refitted and scored the identical retained evaluation rows. [Protocol](source-quality-protocol-014.md) · [Cohort manifest](../results/emitter-measurement-013/cohort_manifest.csv)

| Frozen scheme | Model | 011 MAE (eV) | 011 on retained molecules (eV) | Refit on retained molecules (eV) |
| --- | --- | ---: | ---: | ---: |
| Publication only | Weighted median | 0.301474 | 0.303494 | 0.303579 |
| Publication only | Morgan ridge | 0.190779 | 0.191853 | 0.192384 |
| Publication only | Morgan random forest | 0.199015 | 0.198136 | 0.197395 |
| Publication and similarity | Weighted median | 0.308219 | 0.310882 | 0.311276 |
| Publication and similarity | Morgan ridge | 0.212565 | 0.213849 | 0.213938 |
| Publication and similarity | Morgan random forest | 0.219252 | 0.218664 | 0.217700 |

**Ridge result.** The publication-only ridge MAE increased by 1.60 meV, made up of 1.07 meV from sample removal and 0.53 meV from refitting. The combined ridge MAE increased by 1.37 meV, made up of 1.28 meV from sample removal and 0.09 meV from refitting. DI-PI's archived absolute ridge error was about 0.068 and 0.066 eV against the mislabeled 519 nm value. These errors were below the respective pooled means, so removing that observation increased both pooled averages. [Held-record errors](../results/source-quality-014/held_record_predictions_011.csv) · [Pooled scores](../results/source-quality-014/pooled_scores.csv)

**Fold and model variation.** The ridge retraining step is zero in the two folds where DI-PI was evaluated and never entered the training fit. In the other folds it ranges from +0.08 to +1.43 meV for publication-only and −0.52 to +0.83 meV for the combined scheme. The forest's pooled MAE fell by 1.62 and 1.55 meV. The ordering stayed ridge, forest, weighted median in both schemes. This single-record perturbation is a development sensitivity. [Fold scores](../results/source-quality-014/fold_scores.csv) · [Pooled change figure](../results/source-quality-014/di_pi_hold_effect.png)

**Reproduction.** Run `.venv/bin/python scripts/evaluate_di_pi_hold.py`. All six artifacts reproduced byte for byte. The script validates both membership files and the frozen input hashes, reproduces the archived 011 pooled scores and confirms unchanged predictions in the two held evaluation folds. Independent calculations verified 726 paired predictions, six archived predictions for DI-PI and all 36 score decompositions. [Matched predictions](../results/source-quality-014/retained_predictions.csv) · [Summary](../results/source-quality-014/summary.json)

**Next session.** Recheck the fixed and similarity-adaptive ridge prediction intervals under the four holds using the archived interval protocols and the same frozen roles. This will show whether the midpoint uncertainty figures require an update.
