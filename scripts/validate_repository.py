from pathlib import Path
import csv
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
TITLE = "Modelling Where Glioblastoma Cell States Gather Across Patients Using Spatial Transcriptomic Data"
AUTHOR = "Vivaan Patni"
AFFILIATION = "Independent Researcher, Dubai, United Arab Emirates"
EMAIL = "contact.vpatni@gmail.com"
REQUIRED = [
    "README.md", "LICENSE", "CITATION.cff", "DESCRIPTION", ".gitattributes", "_targets.R",
    "config/project.yml", "config/signatures.yml", "config/model.yml",
    "metadata/data_manifest.tsv", "metadata/sample_manifest.tsv",
    "metadata/signatures/README.md", "metadata/signatures/neftel2019_table_s2.tsv",
    "metadata/signatures/source_signature_checksums.tsv",
    "R/io.R", "R/qc.R", "R/gene_mapping.R", "R/state_scoring.R",
    "R/niche_scoring.R", "R/deconvolution.R", "R/spatial_graph.R",
    "R/spatial_stats.R", "R/models.R", "R/landscape.R",
    "R/counterfactual.R", "R/validation.R", "R/plotting.R", "R/utilities.R",
]
REQUIRED += [
    "python/inductive_graph_diffusion.py", "python/spatial_gain.py",
    "python/compositional_graph_diffusion.py",
    "scripts/17_inductive_graph_diffusion.py", "scripts/21_spatial_gain_mechanism.py",
    "scripts/23_compositional_graph_diffusion.py", "scripts/24_compositional_benchmarks.py",
    "scripts/25_make_compositional_figure.py", "workflow/compositional_graph_diffusion.cwl",
    "docs/compositional_graph_diffusion.md", "docs/method_novelty_audit.md",
    "tables/main/compositional_graph_performance.tsv",
    "tables/main/compositional_graph_external_transfer.tsv",
    "tables/main/compositional_graph_baseline_comparison.tsv",
    "tables/main/compositional_graph_patient_inference.tsv",
    "tables/main/compositional_graph_external_patient_inference.tsv",
    "figures/main/figure_compositional_graph_diffusion.png",
    "tests_py/test_compositional_graph_diffusion.py",
]
REQUIRED += [f"scripts/{number:02d}_{name}.R" for number, name in enumerate([
    "check_sources", "download_public_data", "build_metadata",
    "process_sc_reference", "process_spatial_cohorts", "score_malignant_states",
    "score_niches", "spatial_statistics", "fit_predictive_models",
    "build_state_landscape", "counterfactuals",
    "external_recurrence_validation", "robustness_and_ablations",
    "make_all_figures", "make_all_tables",
])]
TEXT_SUFFIXES = {".R", ".py", ".md", ".qmd", ".txt", ".yml", ".yaml", ".json", ".cff", ".tsv"}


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


def repository_text_files() -> list[Path]:
    files = []
    for path in ROOT.rglob("*"):
        relative = path.relative_to(ROOT)
        if not path.is_file() or ".git" in relative.parts or "__pycache__" in relative.parts:
            continue
        if relative.parts[:2] == ("renv", "library"):
            continue
        if path.suffix in TEXT_SUFFIXES or path.name in {"DESCRIPTION", "LICENSE"}:
            files.append(path)
    return files


def check_text_cleanliness(files: list[Path]) -> list[str]:
    errors = []
    placeholder_terms = ("RE" + "PLACE", "T" + "BD", "TO" + "DO", "FIX" + "ME")
    placeholder_pattern = re.compile(rf"\b(?:{'|'.join(placeholder_terms)})\b")
    em_dash = chr(8212)
    triple_double = '"' * 3
    triple_single = "'" * 3
    validator = Path(__file__).resolve()
    for path in files:
        text = path.read_text(encoding="utf-8")
        relative = path.relative_to(ROOT)
        if em_dash in text:
            errors.append(f"Em dash found in {relative}")
        if path.resolve() != validator and placeholder_pattern.search(text):
            errors.append(f"Unfinished placeholder found in {relative}")
        if path.suffix in {".R", ".py"}:
            if any(line.lstrip().startswith("#") for line in text.splitlines()):
                errors.append(f"Code comment found in {relative}")
            if path.suffix == ".py" and (triple_double in text or triple_single in text):
                errors.append(f"Python docstring found in {relative}")
    return errors


def check_manifest() -> list[str]:
    path = ROOT / "metadata/data_manifest.tsv"
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows:
        return ["Data manifest is empty"]
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        return ["Data manifest rows do not match the header width"]
    required = {"dataset_id", "patient_id", "sample_id", "source_accession", "source_url", "sha256", "status"}
    if not required.issubset(rows[0]):
        return ["Data manifest schema is incomplete"]
    return []


def check_signatures() -> list[str]:
    errors = []
    path = ROOT / "metadata/signatures/neftel2019_table_s2.tsv"
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected_columns = ["module", "gene_symbol", "source_doi", "source_table"]
    if not rows or list(rows[0]) != expected_columns:
        return ["State signature schema is incorrect"]
    expected_counts = {"AC": 39, "OPC": 50, "NPC1": 50, "NPC2": 50, "MES1": 50, "MES2": 50}
    observed_counts = {module: sum(row["module"] == module for row in rows) for module in expected_counts}
    if observed_counts != expected_counts or len(rows) != 289:
        errors.append("State signature module counts are incorrect")
    pairs = [(row["module"], row["gene_symbol"]) for row in rows]
    if len(set(pairs)) != len(pairs):
        errors.append("State signatures contain duplicate module and gene pairs")
    if any(row["source_doi"] != "10.1016/j.cell.2019.06.024" or row["source_table"] != "Table S2" for row in rows):
        errors.append("State signature provenance is inconsistent")
    checksum_path = ROOT / "metadata/signatures/source_signature_checksums.tsv"
    with checksum_path.open(encoding="utf-8", newline="") as handle:
        checksums = list(csv.DictReader(handle, delimiter="\t"))
    if len(checksums) != 1 or not re.fullmatch(r"[0-9a-f]{64}", checksums[0].get("sha256", "")):
        errors.append("Source signature checksum record is invalid")
    return errors


def check_identity() -> list[str]:
    errors = []
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    description = (ROOT / "DESCRIPTION").read_text(encoding="utf-8")
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    if readme.splitlines()[0] != f"# {TITLE}":
        errors.append("README title is incorrect")
    if f"Title: {TITLE}" not in description or f'title: "{TITLE}"' not in citation:
        errors.append("Project title is inconsistent")
    combined = "\n".join((readme, description, citation, json.dumps(zenodo)))
    for value in ("Vivaan", "Patni", AFFILIATION, EMAIL):
        if value not in combined:
            errors.append(f"Missing author metadata value: {value}")
    if AUTHOR not in readme:
        errors.append("README does not identify the author")
    if zenodo.get("creators", [{}])[0].get("name") != "Patni, Vivaan":
        errors.append("Zenodo creator metadata is incorrect")
    return errors


def main() -> int:
    errors = []
    missing = [path for path in REQUIRED if not (ROOT / path).is_file()]
    errors.extend(f"Missing required file: {path}" for path in missing)

    targets = (ROOT / "_targets.R").read_text(encoding="utf-8")
    for name in ("lopo_predictions", "final_model_bundle", "counterfactual_results"):
        if not re.search(rf"\btar_target\s*\(\s*{name}\b", targets):
            errors.append(f"Missing target: {name}")

    r_files = list((ROOT / "R").glob("*.R")) + list((ROOT / "scripts").glob("*.R")) + [ROOT / "_targets.R"]
    errors.extend(
        f"Unbalanced R delimiters: {path.relative_to(ROOT)}"
        for path in r_files
        if not balanced_r_delimiters(path)
    )
    errors.extend(check_manifest())
    errors.extend(check_signatures())
    errors.extend(check_identity())
    errors.extend(check_text_cleanliness(repository_text_files()))

    if errors:
        print("Repository validation failed:")
        for error in errors:
            print(f"- {error}")
        return 1

    print(f"Repository valid: {len(REQUIRED)} required files, {len(r_files)} R files, and all text checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
