# Nested inductive graph diffusion

## Purpose

The method predicts MES-dominant occupancy in a patient whose outcome states are completely hidden during fitting, tuning and spatial propagation. Only local programme scores and spatial coordinates from the held-out patient are available at prediction time.

## Local evidence model

Six prespecified local programme scores form the input vector: hypoxia, glycolysis, tissue remodelling, myeloid context, vascular context and invasive-neuronal context. A penalised logistic model is fitted with patient-balanced weights, so every training patient contributes equal total weight. Predictor centring and scaling are estimated from training patients only.

For location i, the local probability is

q_i = sigmoid(beta_0 + x_i beta).

No observed MES-like probability, MES-dominant label or neighbourhood outcome from the held-out patient enters q.

## Spatial propagation

A section-blocked k-nearest-neighbour graph is constructed from native spatial coordinates. Its row-stochastic operator is W. The propagated probability is obtained from

p(t + 1) = (1 - alpha_i) q + alpha_i W p(t).

Uniform diffusion uses alpha_i = alpha. The uncertainty-gated candidate uses alpha_i = 4 alpha q_i(1 - q_i), which permits more propagation where the local model is uncertain. Because every alpha_i is bounded above by alpha and alpha is strictly below one, the update is a contraction in the infinity norm. It therefore has one fixed point and converges from any starting vector.

## Nested patient validation

The outer loop leaves one complete patient out. Within the remaining patients, a second leave-one-patient-out loop selects k from 4, 8 and 12, alpha from 0.35, 0.65, 0.85 and 0.93, and either uniform or uncertainty-gated propagation. Selection minimises mean patient log loss. The winning setting is refitted on all outer training patients and evaluated once in the untouched outer patient.

The final external setting is selected from leave-one-patient-out predictions in Sonpatki, frozen, and transferred without outcome-based adjustment to Greenwald and Ren.

## Negative controls and uncertainty

The geometry-null test preserves every local probability and outcome pairing while randomising how predictions are assigned to the tissue graph within each section. The full propagation is repeated 199 times. Its empirical P value compares the observed patient-mean log-loss gain with the null gains.

Patient bootstrap intervals resample patients rather than spatial locations. Exact one-sided sign tests record how consistently a metric improves across patients. Discrimination metrics are omitted for patients with only one outcome class.

## Calibration and ablation

Platt calibration is fitted only to inner cross-fitted predictions and applied to the outer patient. Its discovery result is reported as a sensitivity because frozen calibration did not transport across the external prevalence shifts.

Six leave-one-programme-out analyses use the frozen spatial setting. These analyses assess dependence on an individual programme and are not used to redefine the primary feature set.

## Interpretation

The procedure is inductive with respect to held-out outcomes but still uses the held-out tissue geometry. Improved performance therefore supports useful spatial organisation in local-model evidence. It does not identify cell movement, state transmission, causal niche effects or treatment response.
