# U.S. mathematics graduate degree pipeline

Code and data for *A Dynamical Model of the U.S. Mathematics Graduate Degree
Pipeline*, accepted for publication in *La Matematica*.

## Reproducing the paper

Run the scripts in separate R sessions from the repository root. Both
create their output directories. The starting points are seeded. Small
numerical differences between R versions and platforms are possible.

1. Run `source("code/mathPipeline.R")` for the original analysis. It uses
   **12 starts per specification** for the full-sample model comparison.
   It also computes the uncertainty bands, rolling-origin hindcasts with a
   GAM benchmark and start-year checks. The comparison tables and four
   figures go to `output/`. Install tidyverse, patchwork, furrr, mgcv and
   MASS first. The figures use R's Cairo PDF device.
2. Run `source("code/multistartSensitivity.R")` for the additional sensitivity
   check in Section 4. It needs only a standard R installation and the
   input data. It runs independently of the first script and leaves the
   original results intact. For a single worker, set `options(mc.cores = 1L)`
   before running this script.

## Sensitivity to starting points

The second script fits the preferred specification from 300 starts and the
other 17 specifications from 100 starts each. It refines each fit with
additional BFGS iterations and compares the lowest SSE found for each
specification. The coefficients of the reported fit are included solely
to reproduce the comparison with Figure 3. They never seed the wider search.

The script writes three files to `output/sensitivity/`.

| File | Contents |
| --- | --- |
| `model_comparison.csv` | Start counts, SSE, AIC and BIC for all 18 specifications |
| `model1_starts.csv` | SSE before and after refinement and final coefficients for each of 300 starts |
| `model1_curves.csv` | Annual bachelor's-to-master's and master's-to-PhD fractions for the reported and lower-error fits |

Both criteria favor quadratic hazards and quadratic branching fractions
without international forcing. The preferred specification's SSE is about
0.134 in the original analysis and 0.127 in the wider search. The
bachelor's-to-master's curves agree closely. From 2010 to 2020, the
master's-to-PhD fraction falls in the reported fit and rises in the
lower-error fit.

## Data

`data/data.csv` contains U.S. mathematics and statistics degree counts
from the [NCES Digest of Education Statistics, 2022, Table 325.65](https://nces.ed.gov/programs/digest/d22/tables/dt22_325.65.asp).
Both scripts use the annual series from 1969–70 through 2020–21 and exclude
three earlier reference years. The temporary-visa counts used for the
optional international participation term appear in both scripts.

## Archive

[All versions on Zenodo](https://doi.org/10.5281/zenodo.18222400) ·
[Original twelve-start analysis, v1.1](https://doi.org/10.5281/zenodo.21773544)
