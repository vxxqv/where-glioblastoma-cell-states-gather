# Required malignant-state signature input

Before a research run, obtain **Table S2 (Glioblastoma meta-module gene
lists)** from Neftel et al. (2019), DOI `10.1016/j.cell.2019.06.024`, through
the article's official PMC/publisher supplementary-material page.

Convert the six module columns to a long, tab-separated file named
`neftel2019_table_s2.tsv` with exactly these columns:

```text
module  gene_symbol  source_doi  source_table
```

Allowed modules are `AC`, `OPC`, `NPC1`, `NPC2`, `MES1`, and `MES2`. Preserve
the source symbols exactly; gene harmonization occurs later and is audited.
Record the downloaded file checksum in `source_signature_checksums.tsv`.

The repository intentionally does not ship a retyped or guessed gene list.
The pipeline stops if the authoritative table is absent, malformed, duplicated,
or has inadequate gene coverage.

