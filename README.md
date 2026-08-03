# us-math-graduate-pipeline

Code and data for *A Dynamical Model of the U.S. Mathematics Graduate Degree
Pipeline* (submitted to La Matematica).

## Contents

- `code/mathPipeline.R` — the complete analysis pipeline: model grid (18
  specifications fit by deterministic multistart optimization), uncertainty
  quantification via Hessian-based Monte Carlo bands, rolling-origin one-step
  hindcasts with a GAM benchmark, start-year robustness refits, and all
  figures, including the stock-flow schematic.
- `data/data.csv` — annual U.S. mathematics degree counts (bachelor's,
  master's, doctor's) from the Digest of Education Statistics, 2022 edition,
  Table 325.65 (NCES, U.S. Department of Education). The analysis uses the
  annual series for academic years 1969-70 through 2020-21; three earlier
  reference years in the file are excluded by the script.

## Reproducing the analysis

From the repository root, run `code/mathPipeline.R` in R (e.g., `source()`
from an R session with the repository root as working directory). The script
reads `data/data.csv` and writes all figures and tables to `output/`, which
it expects to exist. Required packages: tidyverse, patchwork, furrr, mgcv,
MASS. All estimation is deterministically seeded, so results are exactly
reproducible; parallel execution uses `detectCores() - 1` workers.

## Archive

Permanently archived on Zenodo: https://doi.org/10.5281/zenodo.21773544
