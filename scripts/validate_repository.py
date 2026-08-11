from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
REQUIRED = [
    "README.md", "LICENSE", "CITATION.cff", "DESCRIPTION", "_targets.R",
    "config/project.yml", "config/signatures.yml", "config/model.yml",
    "metadata/data_manifest.tsv", "metadata/sample_manifest.tsv",
    "R/io.R", "R/qc.R", "R/gene_mapping.R", "R/state_scoring.R",
    "R/niche_scoring.R", "R/deconvolution.R", "R/spatial_graph.R",
    "R/spatial_stats.R", "R/models.R", "R/landscape.R",
    "R/counterfactual.R", "R/validation.R", "R/plotting.R", "R/utilities.R",
]
REQUIRED += [f"scripts/{number:02d}_{name}.R" for number, name in enumerate([
    "check_sources", "download_public_data", "build_metadata",
    "process_sc_reference", "process_spatial_cohorts", "score_malignant_states",
    "score_niches", "spatial_statistics", "fit_predictive_models",
    "build_state_landscape", "counterfactuals",
    "external_recurrence_validation", "robustness_and_ablations",
    "make_all_figures", "make_all_tables",
])]


def balanced_r_delimiters(path: Path) -> bool:
    text = path.read_text(encoding="utf-8")
    stack: list[str] = []
    pairs = {")": "(", "]": "[", "}": "{"}
    quote = None
    escaped = False
    comment = False
    for char in text:
        if comment:
            if char == "\n":
                comment = False
            continue
        if quote:
            if escaped:
                escaped = False
            elif char == "\\":
                escaped = True
            elif char == quote:
                quote = None
            continue
        if char == "#":
            comment = True
        elif char in ('"', "'"):
            quote = char
        elif char in "([{":
            stack.append(char)
        elif char in ")]}":
            if not stack or stack.pop() != pairs[char]:
                return False
    return not stack and quote is None


def main() -> int:
    missing = [path for path in REQUIRED if not (ROOT / path).is_file()]
    if missing:
        print("Missing required files:", *missing, sep="\n- ")
        return 1

    targets = (ROOT / "_targets.R").read_text(encoding="utf-8")
    for name in ("lopo_predictions", "final_model_bundle", "counterfactual_results"):
        if not re.search(rf"\btar_target\s*\(\s*{name}\b", targets):
            print(f"Missing target: {name}")
            return 1

    manifest_header = (ROOT / "metadata/data_manifest.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    required_manifest = {"dataset_id", "patient_id", "sample_id", "source_accession", "source_url", "sha256", "status"}
    if not required_manifest.issubset(manifest_header):
        print("Manifest schema is incomplete")
        return 1

    r_files = list((ROOT / "R").glob("*.R")) + list((ROOT / "scripts").glob("*.R")) + [ROOT / "_targets.R"]
    unbalanced = [str(path.relative_to(ROOT)) for path in r_files if not balanced_r_delimiters(path)]
    if unbalanced:
        print("Unbalanced R delimiters:", *unbalanced, sep="\n- ")
        return 1

    print(f"Repository structure valid: {len(REQUIRED)} required files and {len(r_files)} R files checked.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
