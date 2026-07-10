# Model specification

The primary four-state model is specified in `docs/compositional_graph_diffusion.md`. The binary MES model below is retained as a focused secondary analysis.

## 1. Observable unit and claim

For location `n` in tissue section `s`, let `Y_n` equal 1 when the continuous
malignant-state scores assign a confident MES-dominant state and 0 otherwise.
The primary estimand is a held-out probability of MES-like occupancy generated
without observing any outcome state from that patient. It is not a temporal
transition rate and not a causal treatment effect.

## 2. Primary inductive model

The local evidence model is

`q_n = sigmoid(alpha + beta' x_n)`

where `x_n` contains six local programme scores. Training weights give every
patient equal total contribution. All scaling parameters and coefficients are
estimated inside the training patients.

For held-out tissue graph `W`, spatial probabilities satisfy

`p^(t+1) = (1-alpha_n) q + alpha_n W p^t`.

Uniform diffusion uses a constant `alpha_n`. The uncertainty-gated candidate
uses `alpha_n = 4 alpha q_n(1-q_n)`. Since every `alpha_n` is bounded by an
`alpha` strictly below one, the update is a contraction in the infinity norm.
The fixed point is unique and convergence does not depend on initialisation.

The outer loop leaves one complete patient out. Inner patient folds select the
neighbourhood size, diffusion strength and propagation rule. The external
setting is selected in Sonpatki, frozen and transferred to Greenwald and Ren.
Observed held-out states are never used in local fitting, graph propagation,
hyperparameter selection or calibration.

## 3. Descriptive model hierarchy

For model `m`:

`logit p_n = alpha + b_patient[n] + delta_dataset[n] + beta_m' x_n + gamma_m' h_n`

where `x_n` contains local, standardized niche proxies and `h_n` contains
section-local graph lags. Patient intercepts are random in training; predictions
for a held-out patient are population-level. M0-M4 are fixed in
`config/model.yml`. Only two interactions are primary: hypoxia x
ECM/mechanotransduction and glycolysis/lactate-associated x myeloid/TAM.

Adjustment terms with no variation in a training fold are non-estimable and
are omitted from that fold. Their omission and the fitted terms are recorded
with the predictions.

Cells/spots from the held-out patient never enter training, preprocessing fits,
feature scaling, interaction selection, or calibration fitting.

M4 uses an observed outcome-derived neighbourhood feature and is therefore a
descriptive conditional model rather than the primary predictive analysis.

## 4. Effective fitted state potential

`U_n = -log(p_n + epsilon)` with `epsilon = 1e-8`.

This is a monotone re-expression of fitted probability. It is not physical free
energy and does not assume thermodynamic equilibrium. Bootstrap uncertainty in
`p_n` is propagated through the transform.

Landscape predictions average equally across 100 deterministic empirical
reference locations per patient. This preserves observed covariate profiles
while preventing patients with more measured locations from dominating.

## 5. Descriptive spatial fixed point

When M4 contains a row-normalized adjacency matrix `W` and a fitted coefficient
`g` for the MES spatial lag, counterfactual re-equilibration uses:

`p^(t+1) = (1-d) p^t + d sigmoid(eta_cf + g W p^t)`

with damping `0 < d <= 1`, synchronous updates, tolerance `1e-6`, and a maximum
of 1000 iterations. Because the maximum derivative of the logistic function is
`1/4`, a sufficient global contraction condition for row-normalized `W` is
`|g| < 4`. Each run also computes the spectral radius of the local Jacobian at
the solution; a scenario is not reported as converged/stable unless residual,
iteration, support, and spectral diagnostics pass.

Damping improves numerical behavior but does not replace the global contraction
check. Multiple initializations are required when the sufficient condition is
violated.

## 6. Counterfactual support and non-additivity

Shifts are specified only in standard-deviation units and are masked when the
counterfactual feature vector lies outside the empirical training support.
For axes A and B, model-predicted non-additivity is:

`I_AB = Delta_AB - Delta_A - Delta_B`

where each Delta is the patient-level change in mean fitted MES probability
relative to the unshifted fitted state. Bootstrap intervals are computed at the
patient level. The word "synergy" is prohibited without independent
experimental evidence.

## 7. Identifiability and safeguards

- Outcome and predictor signature overlap is removed and audited before scoring.
- Cell-type fractions are transformed or modeled with a declared reference;
  raw compositions are not entered blindly.
- All graphs are section-local and boundary-aware when masks exist.
- Spatial permutations remain within section.
- Spatial support uses the raw absolute-magnitude permutation criterion recorded
  as `p_raw_absolute`; it is not centred on the permutation mean.
- Model performance and uncertainty are summarized at patient level.
- Geometry-null assignments preserve local probability and outcome pairs while
  breaking their spatial neighbourhoods within section.
- External calibrators are not retained when they worsen frozen transfer.
