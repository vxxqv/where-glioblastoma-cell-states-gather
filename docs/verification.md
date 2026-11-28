# Verify the project and inspect an example

## Install and check

From the repository root, use Python 3.12. A fresh virtual environment keeps the check independent of other projects.

```bash
python -m venv .venv
# macOS or Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install numpy pandas pillow
python -m unittest discover -s tests_py -v
```

CI runs the Python reference tests. Full cohort preparation has a separate R environment listed in `DESCRIPTION`.

## Example

Start with [How to reproduce the figures](how_to_reproduce_figures.md) and the linked results in the README.

Use the public aggregate outputs or a synthetic example for reports. Do not attach patient-level or restricted data.

For the full workflow and project context, see the [README](../README.md).
