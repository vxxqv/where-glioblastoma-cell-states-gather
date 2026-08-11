# DOI-ready release checklist

- Confirm the author and repository metadata in `DESCRIPTION`, `CITATION.cff`, and `.zenodo.json`.
- Confirm every public file has an accession, retrieval date, license/access note, and SHA-256.
- Run R tests and the dependency-free Python numerical tests.
- Run the complete targets graph from a clean clone.
- Render all five Quarto reports and inspect warnings.
- Confirm no raw human data, credentials, or restricted metadata are tracked.
- Confirm the locked recurrence program hash predates recurrence analysis.
- Freeze `renv.lock` only after the clean run succeeds.
- Commit the exact manuscript figures and plotted-data tables.
- Create GitHub release `v1.0`, then archive that release with Zenodo.
- Record the version DOI in the manuscript data/code availability statement.
