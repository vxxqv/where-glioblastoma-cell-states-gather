cwlVersion: v1.2
class: CommandLineTool
baseCommand: [python, scripts/21_spatial_gain_mechanism.py]
requirements:
  InitialWorkDirRequirement:
    listing:
      - entry: $(inputs.sonpatki)
        entryname: data_processed/sonpatki_2026/canonical_features.tsv.gz
      - entry: $(inputs.greenwald)
        entryname: data_processed/combined/canonical_features.tsv.gz
      - entry: $(inputs.ren)
        entryname: data_processed/ren_2023/canonical_replication_features.tsv.gz
      - entry: $(inputs.discovery_predictions)
        entryname: models/inductive_graph/sonpatki_nested_predictions.tsv.gz
      - entry: $(inputs.external_predictions)
        entryname: models/inductive_graph/external_predictions.tsv.gz
inputs:
  sonpatki: File
  greenwald: File
  ren: File
  discovery_predictions: File
  external_predictions: File
outputs:
  summary:
    type: File
    outputBinding:
      glob: tables/main/spatial_gain_mechanism.tsv
  patient_data:
    type: File
    outputBinding:
      glob: tables/supplementary/spatial_gain_patient_data.tsv
  robustness:
    type: File
    outputBinding:
      glob: tables/supplementary/spatial_gain_robustness.tsv
