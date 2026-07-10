# Inductive simplex graph diffusion

## Aim

The binary MES analysis asks whether a location is MES-dominant. The compositional analysis keeps the complete NPC, OPC, AC, and MES probability vector and predicts all four components jointly. This is important because glioblastoma states are continuous and mixed rather than mutually exclusive classes.

## Local compositional model

For location i, let y_i be the four-state probability vector and x_i the six non-overlapping transcriptional programme scores. Probabilities are closed to sum to one and transformed to centred log-ratios. A patient-balanced multivariate ridge regression predicts the four centred log-ratios. Softmax maps the fitted values back to the probability simplex.

Every patient contributes equal total training weight. Outcome-signature genes are removed from predictor signatures before scoring, as recorded in `tables/supplementary/signature_overlap_audit.tsv`.

## Spatial update

For a held-out tissue section, q is the local four-state prediction and W is a row-normalized spatial k-nearest-neighbour operator. The update is

`P(t + 1) = (1 - alpha)Q + alpha W P(t)`

with 0 less than or equal to alpha less than 1. Each row remains non-negative and sums to one because it is a convex combination of probability vectors. The mapping is a contraction in the maximum row norm with bound alpha, so it has a unique fixed point and converges from any starting composition.

The graph uses coordinates from the held-out section but never its observed state probabilities. No edge crosses a tissue section.

## Validation

The discovery analysis uses nested leave-one-patient-out validation. The outer fold estimates performance in an unseen patient. The inner folds select k from 4, 8, and 12 and alpha from 0.20, 0.50, 0.80, and 0.95. Hyperparameters for external transfer are selected by leave-one-patient-out analysis of the complete discovery cohort, then frozen.

Performance is assessed with patient-balanced soft cross-entropy, multiclass Brier score, Jensen-Shannon divergence, and dominant-state accuracy. Patient bootstrap intervals and exact sign tests operate on patient-level differences. A 199-repetition section-preserving geometry null breaks the alignment between local predictions and coordinates.

## Results

In 13 nested discovery folds, soft cross-entropy fell from 0.8310 to 0.8114, multiclass Brier score from 0.0801 to 0.0682, and Jensen-Shannon divergence from 0.0351 to 0.0313. All 13 patients improved on each probability metric. Dominant-state accuracy rose from 0.8822 to 0.8967 and improved in 10 of 13 patients.

With k = 8 and alpha = 0.95 frozen from discovery, soft cross-entropy fell from 1.0577 to 1.0239 in Greenwald and from 1.6875 to 1.6074 in Ren. All eight external patients improved in cross-entropy. Jensen-Shannon divergence improved in seven of eight external patients. The geometry-null P value was 0.005.

Recursive diffusion was similar to nested tuned one-step smoothing in discovery. Its cross-entropy advantage was 0.00066 with a patient bootstrap interval spanning zero. It was more accurate by cross-entropy in both external cohorts. This benchmark does not support a claim of universal superiority over one-step smoothing.

## Interpretation boundary

The analysis supports more accurate prediction of continuous state mixtures when tissue geometry is available. It does not establish lineage transitions, cell movement, causal interactions, treatment response, or clinical utility. State probabilities are transcriptomic signature estimates rather than direct measurements of phenotype.
