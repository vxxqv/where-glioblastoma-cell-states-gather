cwlVersion: v1.2
class: CommandLineTool
baseCommand: [python, scripts/17_inductive_graph_diffusion.py]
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
      glob: tables/main/inductive_graph_performance.tsv
  patient_inference:
    type: File
    outputBinding:
      glob: tables/main/inductive_graph_patient_inference.tsv
  external_transfer:
    type: File
    outputBinding:
      glob: tables/main/inductive_graph_external_transfer.tsv
  geometry_null:
    type: File
    outputBinding:
      glob: tables/supplementary/inductive_graph_geometry_null.tsv
