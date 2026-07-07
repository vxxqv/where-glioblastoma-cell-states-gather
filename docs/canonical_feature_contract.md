# Canonical feature-table contract

The sole cohort-specific boundary is
`data_processed/combined/canonical_features.tsv.gz`. Each row represents one
cell or spot and must contain:

- immutable identifiers: dataset, patient, sample, platform, and feature;
- raw spatial coordinates (`x_coord`, `y_coord`);
- four normalized malignant-state probabilities and `mes_dominant`;
- six predeclared niche proxies and an author-derived CNA malignancy score;
- preserved source annotations using the `source_` prefix.

Identifiers must come from verified source metadata. Coordinates cannot be
inferred from plotting order. Gene signatures must be scored from sparse count
or log-count assays before export. The table is validated by
`read_canonical_features()`; missing fields, duplicate keys, invalid
probabilities, and non-finite scores are fatal errors.

This explicit boundary is intentional: public author objects use different
schemas and releases. A source adapter must be written only after the exact
downloaded object and its metadata have been inspected. Guessing an adapter in
advance would risk patient leakage or incorrect coordinates.
