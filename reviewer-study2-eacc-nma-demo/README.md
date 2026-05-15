# reviewer-study2-eacc-nma-demo

This folder is a minimal runnable demo for the second simulation study:

- `NMA`
- `EACC-NMA`
- `Fullboot-EACC-NMA`

It uses synthetic external databases and a lightweight scenario with three target profiles.  
It is intended for reviewer-facing method demonstration, not for reproducing the exact paper results.

## Files

```text
data/
  demo_external_db1.csv
  demo_external_db2.csv
  generate_demo_data.R

R/
  utils.R
  core_methods.R

run_demo_study2.R
outputs_demo/
```

## Required packages

```r
install.packages(c("dplyr", "readr", "tibble", "purrr", "MASS"))
```

## Run

From this folder:

```r
source("run_demo_study2.R")
```

or

```powershell
Rscript run_demo_study2.R
```

## Output

The script writes:

- `outputs_demo/study2_all_reps.csv`
- `outputs_demo/study2_summary.csv`
