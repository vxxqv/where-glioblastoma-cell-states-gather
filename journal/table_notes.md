# Table notes

## Table 1

Cohort composition and analytical role. Location counts refer to quality-controlled locations used in each cohort's stated analysis. The Greenwald count is additionally restricted to locations matched to author-provided copy-number annotation.

## Table 2

Spatial association between MES-like state probability and six local programmes. Observed values are bivariate Moran statistics. Null means and standard deviations come from 1,000 permutations within tissue section. Raw absolute-magnitude P values compare the absolute observed statistic with the absolute raw permutation distribution. Adjusted P values use the Benjamini-Hochberg procedure within cohort.

## Table 3

Patient-level performance of the four-state compositional model before and after simplex-preserving graph diffusion. Lower soft cross-entropy, multiclass Brier score, and Jensen-Shannon divergence indicate better probabilistic prediction. The discovery analysis used nested leave-one-patient-out selection. External results used the frozen Sonpatki model and frozen graph settings. Patient-bootstrap intervals and exact sign tests treat patients as the unit of inference. Top-state accuracy is reported as a secondary hard-label summary and did not improve after external transfer.

## Table 4

Coefficients from the final Sonpatki M4 model fitted to 97,265 spatial locations from 28 sections and 13 patients. Continuous predictors were standardized before fitting. Confidence limits are Wald 95% intervals. Coefficients describe conditional association and do not establish causality.

## Table 5

Supported one-standard-deviation counterfactual reductions under the final Sonpatki M4 model. Changes are summarized across 13 patients after fixed-point re-equilibration. Only registered single or paired reductions are shown. All reported scenarios converged and passed the local-stability check. Predictions are model-based and are not treatment-effect estimates.

## Table S1

Patient-level leave-one-patient-out performance for the Sonpatki discovery cohort across the registered model hierarchy.

## Table S2

Patient-level leave-one-patient-out performance for the Greenwald replication cohort across the registered model hierarchy.

## Table S3

Patient-level performance after transferring the frozen Sonpatki M1 and M4 models to the Ren cohort.

## Table S4

Patient-level performance after removing one local programme at a time from the Sonpatki M4 model. Cost columns compare each ablated model with the full M4 model.

## Table S5

Coefficients from Sonpatki M4 models rebuilt with 4, 8, or 12 nearest neighbours. All models passed the registered convergence checks.

## Table S6

Patient-level four-state compositional performance in nested leave-one-patient-out discovery analysis and frozen external transfer. Metrics include soft cross-entropy, multiclass Brier score, Jensen-Shannon divergence, and top-state accuracy.

## Table S7

Nested tuning and benchmark results for recursive graph diffusion and one-step neighbourhood smoothing. Hyperparameters were selected without using the held-out patient. The recursive method improved external cross-entropy in both cohorts but did not show a statistically decisive discovery advantage over the one-step smoother.

## Table S8

Section-preserving geometry-null results for compositional graph diffusion. Coordinates were permuted within tissue sections while predictions and state mixtures were held fixed. The empirical P value compares the observed soft cross-entropy gain with 199 null gains.

## Table S9

Programme-ablation and state-contribution analyses for the compositional model. Hypoxia removal produced the largest loss of held-out performance, followed by the invasive-neuronal programme. The vascular programme did not show a positive incremental contribution under this ablation design.
