# How to reproduce analysis outputs

After the canonical feature contract is satisfied and `renv::restore()` has
completed:

```r
targets::tar_make(names = fig06_model_performance)
targets::tar_make(names = fig07_landscape_hypoxia_mechano)
targets::tar_make(names = fig09_phase_diagram)
targets::tar_make(names = starts_with("table"))
```

These are the only figures implemented before data inspection because their
definitions are fully predeclared. Figures requiring representative sections,
source-specific annotations, recurrence results, or discovered effect sizes are
deliberately not fabricated. They are added only after checkpoint outputs are
reviewed and frozen.
