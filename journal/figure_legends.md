# Figure legends

## Figure 1

Spatial state maps across all analysed glioblastoma cohorts. MES-like state probability is shown for every quality-controlled spatial location retained from the Sonpatki discovery cohort, the Greenwald replication cohort, and the Ren replication cohort. The atlas contains 126,367 spatial locations from 44 tissue sections and 21 patients. Darker purple denotes higher MES-like state probability, while lighter yellow denotes lower probability. Coordinates were normalized within each tissue section to compare spatial pattern and do not represent a shared physical scale across platforms or cohorts.

## Figure 2

Spatial programme associations recur across independent glioblastoma cohorts. Filled symbols show the observed bivariate Moran statistic between MES-like state probability and each local programme score. Open circles show the mean statistic from 1,000 permutations that preserved tissue-section membership. Associations were tested separately in the Sonpatki discovery cohort, the Greenwald replication cohort, and the Ren external transfer cohort. Multiplicity was controlled within each cohort using the Benjamini-Hochberg procedure. Seventeen of the 18 cohort-programme associations were supported at an adjusted P value below 0.05. The myeloid-context association in the Ren cohort was not supported.

## Figure 3

Patient-held-out compositional graph diffusion improves prediction of continuous glioblastoma cell-state mixtures. Panel A shows the inductive workflow, in which a patient-balanced centred log-ratio ridge model produces local NPC, OPC, AC, and MES probabilities before a simplex-preserving graph update shares probability mass only within each tissue section. Panel B compares held-out soft cross-entropy before and after diffusion for all 13 Sonpatki patients. Panel C shows the same comparison after frozen transfer to all eight patients in the Greenwald and Ren cohorts. Lines join estimates for the same patient. Panel D compares the observed discovery gain with 199 section-preserving coordinate permutations. Lower cross-entropy is better. Diffusion improved cross-entropy in every discovery and external patient, and the geometry-null empirical P value was 0.005. The recursive method did not significantly outperform a nested tuned one-step smoother in discovery data, so the result supports spatial information sharing rather than universal superiority of recurrence.

## Figure 4

Fitted spatial state landscapes for the Sonpatki discovery cohort. Patient-balanced predictions from the final M4 model are shown across hypoxia and tissue-remodelling scores, and across glycolysis and myeloid-context scores. All displayed axes are standardized. Each patient contributed the same number of empirical reference locations when predictions were averaged. Colour represents fitted MES-like state probability. White regions mark predictor combinations outside empirical support, defined using the registered nearest-neighbour support rule. The landscapes are predictive descriptions of the fitted model and are not physical energy surfaces or causal treatment-response maps.

## Figure 5

Predicted MES-like state changes under supported niche reductions. Diagonal cells show the median patient-level change after reducing one programme score by one standard deviation. Off-diagonal cells show the corresponding change after reducing both indicated programmes by one standard deviation. Results come from fixed-point re-equilibration of the fitted Sonpatki M4 model across 13 patients. All 33 registered scenarios converged, passed the local-stability check, and together retained 94.6% empirical support. Values are percentage-point changes in fitted MES-like state probability. They are model-based associations and must not be interpreted as causal treatment effects.

# Supplementary figure legends

## Figure S1

Quality-control retention in the Sonpatki discovery cohort. Each point represents one tissue section after section-specific robust filtering and shows the fraction of input spatial locations retained. Colours identify patients. The dashed line at 85% is a visual reference, not an exclusion threshold. In total, 97,265 of 100,488 locations were retained across 28 sections and 13 patients. The lowest section-level retention was 84.1% and the median was 99.6%.

## Figure S2

Quality-control distributions in the Greenwald replication cohort. Section-level distributions of detected genes, mitochondrial read percentage, and total counts are shown for 25,488 input Visium locations from 13 sections and five patients. Gold triangles mark the registered lower and upper review bounds. Quality-control filtering retained 23,991 locations. A further 1,047 locations without author-provided copy-number annotation were excluded from CNA-matched modelling, leaving 22,944 locations.

## Figure S3

Quality-control distributions in the Ren external transfer cohort. Violin plots show detected genes, total expression, and mitochondrial percentage for each of the three tissue sections. Triangles mark the section-specific lower and upper limits used for robust filtering. Filtering retained 6,158 of 6,426 spatial locations across three patients.

Spatial organization and prediction gain in external patients. Panel A relates section-centered binary MES-domain organization on the eight-neighbor graph to the reduction in patient-level log loss from inductive graph diffusion. Seven patients with variable binary MES labels were evaluable. The line is a Theil-Sen visual guide. Panel B shows Spearman correlations across 4, 8, and 12-neighbor graphs and for log-loss and Brier-score gains. All six robustness tests had Benjamini-Hochberg adjusted q values of 0.0366 or less. This analysis is exploratory.

## Figure S4

Robustness of the Sonpatki discovery analysis. Panel A shows the patient-level change in held-out log loss after removing each local programme from M4. Points show medians across 13 held-out patients and bars show interquartile ranges. Panel B shows the standardized coefficients for neighbouring MES-like probability and neighbouring myeloid score after rebuilding the final model with 4, 8, or 12 nearest neighbours. All 78 patient-held-out ablation fits and all three neighbourhood-sensitivity models converged. The directions of both neighbourhood coefficients were consistent across the tested neighbourhood sizes.
