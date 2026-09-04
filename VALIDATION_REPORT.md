# Validation report

## Data

- Sonpatki: 97,265 retained locations, 28 sections, 13 patients.
- Greenwald: 22,944 retained locations, 13 sections, 5 patients.
- Ren: 6,158 retained locations, 3 sections, 3 patients.
- Feature keys, coordinates, state scores, programme scores, and patient labels passed completeness and uniqueness checks.
- Graphs contain no edges between tissue sections or patients.

## Primary prediction

- The primary compositional model predicts NPC, OPC, AC, and MES probabilities jointly and preserves the probability simplex during spatial diffusion.
- Nested leave-one-patient-out selection used 13 outer folds. The inner folds selected neighborhood size and diffusion strength without access to the outer patient.
- Discovery soft cross-entropy improved from 0.8310 to 0.8114, multiclass Brier score from 0.0801 to 0.0682, and Jensen-Shannon divergence from 0.0351 to 0.0313.
- All 13 discovery patients improved on all three probability metrics. Dominant-state accuracy improved in 10 of 13 patients.
- Frozen transfer improved cross-entropy in all five Greenwald patients and all three Ren patients.
- Jensen-Shannon divergence improved in seven of eight external patients. Multiclass Brier score improved in six of eight.
- The compositional geometry-null test gave P = 0.005 across 199 section-preserving randomizations.
- Recursive diffusion did not decisively outperform nested tuned one-step smoothing in discovery, although it had lower external cross-entropy in both cohorts.

## Binary MES prediction

- Nested leave-one-patient-out selection used 13 outer folds and 156 inner folds.
- No observed state from an outer held-out patient entered training, tuning, or graph diffusion.
- Discovery log loss improved from 0.1984 to 0.1718 and Brier score from 0.0600 to 0.0507.
- Log loss improved in 12 of 13 discovery patients. Brier score improved in all 13.
- Frozen transfer improved log loss in all five Greenwald patients and all three Ren patients.
- The geometry-null test gave P = 0.005 across 199 section-preserving randomizations.
- Calibration improved discovery results but did not transfer reliably, so external claims use uncalibrated probabilities.

## Exploratory spatial-gain analysis

- Seven external patients had variable binary MES labels and were evaluable.
- MES-domain organization correlated with the log-loss benefit from diffusion: ρ = 0.893, permutation P = 0.0118.
- Across neighborhood sizes 4, 8, and 12 and both log loss and Brier gain, ρ ranged from 0.821 to 0.893 and BH-adjusted q was at most 0.0366.
- Leave-one-patient-out influence checks kept ρ between 0.714 and 1.000.
- Continuous MES probability did not reproduce the association. The result is therefore exploratory and specific to binary MES-domain organization.

## Software checks

- Seventeen Python tests passed.
- R parsing, native R tests, repository validation, whitespace checks, and signature checksum checks passed.
- Generated figures were inspected for clipping, overlap, labels, and resolution.
- No raw human data or credentials are tracked.
