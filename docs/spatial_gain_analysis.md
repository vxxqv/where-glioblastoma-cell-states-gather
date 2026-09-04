# Spatial organization and prediction gain

This exploratory analysis asks whether tissue geometry is more useful in patients whose MES-dominant locations form stronger spatial domains.

For each patient, binary MES dominance is centered within tissue section. Spatial organization is the Moran ratio on the coordinate graph. The primary neighborhood contains eight nearest locations, matching the frozen diffusion model. Prediction gain is local-model log loss minus inductive spatial-model log loss.

The primary test uses the external patients only. Spearman correlation is assessed by 9,999 patient-label permutations. A 10,000-repetition patient bootstrap gives an uncertainty interval. Robustness checks use 4, 8, and 12 neighbors, log loss and Brier score, Benjamini-Hochberg adjustment, and leave-one-patient-out influence analysis.

One Ren patient had no variation in binary MES dominance and could not contribute to Moran's statistic. Seven external patients remained. Their correlation was ρ = 0.893 with permutation P = 0.0118. All six scale and metric checks remained positive with adjusted q at most 0.0366.

The association was not significant in discovery or when continuous MES probability defined spatial organization. It should be interpreted as external exploratory evidence that sharply organized MES domains are the setting in which graph diffusion is most useful, not as a universal rule.
