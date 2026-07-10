cwlVersion: v1.2
class: CommandLineTool
baseCommand: [python, scripts/23_compositional_graph_diffusion.py]
requirements:
  InitialWorkDirRequirement:
    listing:
      - entry: $(inputs.sonpatki)
        entryname: data_processed/sonpatki_2026/canonical_features.tsv.gz
      - entry: $(inputs.greenwald)
        entryname: data_processed/combined/canonical_features.tsv.gz
      - entry: $(inputs.ren)
        entryname: data_processed/ren_2023/canonical_replication_features.tsv.gz
inputs:
  sonpatki: File
  greenwald: File
  ren: File
outputs:
  discovery_performance:
    type: File
    outputBinding:
      glob: tables/main/compositional_graph_performance.tsv
  external_transfer:
    type: File
    outputBinding:
      glob: tables/main/compositional_graph_external_transfer.tsv
  patient_inference:
    type: File
    outputBinding:
      glob: tables/main/compositional_graph_patient_inference.tsv
  geometry_null:
    type: File
    outputBinding:
      glob: tables/supplementary/compositional_graph_geometry_null.tsv
