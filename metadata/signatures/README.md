# Malignant-state signatures

The malignant-state gene sets come from Table S2 of Neftel et al. (2019),
DOI `10.1016/j.cell.2019.06.024`.

`neftel2019_table_s2.tsv` contains the six modules used in this project: AC,
OPC, NPC1, NPC2, MES1, and MES2. Gene symbols and their order were read
directly from the official supplementary workbook. The source workbook is not
stored in Git because it remains part of the published article supplement.

`source_signature_checksums.tsv` records the workbook filename, SHA256
checksum, file size, DOI, table name, and official source page. These fields
allow the import to be checked without redistributing the workbook.

The final import contains 289 module and gene pairs. AC contains 39 genes. Each
of the other five modules contains 50 genes. No pair is duplicated. Coverage in
the first Greenwald section ranges from 94.0% to 98.0%, above the frozen 60%
minimum.

`niche_curated.tsv` contains the smaller secondary niche signatures. Those
signatures are kept separate from the malignant-state outcome definitions.
`msigdb_hallmark.tsv` freezes the human MSigDB 2026.1.Hs Hallmark hypoxia and
glycolysis sets used for the two primary niche axes.

`string_functional_validation.tsv` records a compact external coherence check for predefined invasive-neuronal and mechano-ECM subsets. It supports interpretation of the gene sets, not their association with state occupancy.
