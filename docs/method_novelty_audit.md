# Method overlap and novelty audit

Spatial graphs are widely used in spatial transcriptomics, so graph use alone is not a novelty claim. SpaGCN integrates expression, coordinates, and histology for spatial-domain discovery. STAGATE uses a graph-attention autoencoder for spatial embeddings and domains. GraphST uses self-supervised graph contrastive learning for clustering, integration, and deconvolution. SPRITE propagates expression-prediction residuals through gene and cell networks.

The present analysis addresses a different estimand and validation problem. It predicts a complete four-part GBM malignant-state composition from a small fixed programme panel, keeps test-patient state labels unavailable during graph propagation, selects spatial hyperparameters inside nested patient folds, and evaluates a frozen model in two external GBM cohorts. The geometry-null test asks whether the observed gain depends on the correct pairing of predictions and tissue coordinates.

This combination is the defensible methodological contribution. The individual ingredients, including log-ratio regression, k-nearest-neighbour graphs, and diffusion, are established methods.

Relevant method comparisons:

- Hu et al. SpaGCN. Nature Methods 2021. https://doi.org/10.1038/s41592-021-01255-8
- Dong and Zhang et al. STAGATE. Nature Communications 2022. https://doi.org/10.1038/s41467-022-29439-6
- Long et al. GraphST. Nature Communications 2023. https://doi.org/10.1038/s41467-023-36796-3
- SPRITE. Bioinformatics 2024. https://doi.org/10.1093/bioinformatics/btae242
