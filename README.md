# Path integrals with complex weights over patient histories

Code, data and results for the working manuscript "Path integrals with complex weights over patient histories: estimating the distribution of accumulated health under censoring" by Jinseob Kim. It is a working version that has not been peer reviewed.

Each patient history gets the complex weight exp(iuA), where A is an accumulated outcome such as quality-adjusted survival or days on a ventilator. The sum over all histories is the characteristic function of A. If the possible values of A form a known finite lattice, a finite Fourier transform returns the distribution of A exactly. The estimate of a Markov model (Markov path sum) is corrected for dependence on the past by weighting (doubly robust path sum). Theorem 1 writes the difference between the two as covariances, within risk sets, between the weighted phase of the past and the next transition, separated by type of transition.

## Files

| File | Content |
|:---|:---|
| `manuscript_v3.md`, `manuscript_v3.docx` | Manuscript. The Word file has the layout of a journal submission: double-spaced, tables and figures after the references |
| `supplement_v3.md`, `supplement_v3.docx` | Proofs, numerical checks, additional tables |
| `data/` | COVID-19 data of Hazard et al. (2020), CC BY 4.0, with source |
| `global.R` | Data preparation. The two trials come from the R packages survival (`colon`) and mstate (`prothr`), the values at the visits of the cirrhosis trial from JM (`prothro`) |
| `phase_path.cpp`, `phase_path.R` | Estimators: `phase_fit()` gives the Markov and the doubly robust path sum with influence functions and, with `parts = TRUE`, their difference by type of transition (Theorem 1), `markov_check()` the check of the Markov assumption, `group_total()` the total for a group |
| `analysis.R`, `report.R` | All examples. Writes `results/Tables.xlsx`, `results/Figures.pptx`, the PNG files and, in `submission/`, TIFF files of the figures, and updates the tables in the two documents |
| `reference.docx`, `reference_journal.docx`, `word_layout.lua` | Styles and layout of the Word files |
| `simulation.R` | Simulation study. The estimates of every replicate are stored in `results/sim_*.rds`, the average errors over the curve in `results/curve_*.rds` |
| `checks.R` | Comparison of the programs with independent calculations and computing times (Supplement S10) |

## Use

Run the scripts from this folder.

```sh
Rscript analysis.R                    # about 2 minutes with 30 cores; uses the stored simulation results
Rscript checks.R 30                   # number of cores; needs results/estimates.rds
Rscript simulation.R A 500 2000 16    # scenario, patients per arm, replicates, cores
```

A small example with days on a ventilator within 28 days (states: 1 not ventilated, 2 ventilated, 3 dead, 4 discharged):

```r
source("global.R")
source("phase_path.R")
d <- out.long[Trial == "COVID-19", .(id = rleid(id) - 1L, state, entry, exit, to)]
f <- phase_fit(d, m = 28L, r = c(0L, 1L, 0L, 0L), absorbing = c(FALSE, FALSE, TRUE, TRUE), by_state = TRUE, parts = TRUE)
sum(f$a * f$p_dr)        # mean number of days, doubly robust
sum(f$p_dr[f$a > 14])    # proportion with more than 14 days
colSums(f$part[f$a > 14, ])    # difference from the Markov path sum for this proportion, by type of transition
```

The results were produced with R 4.6.1 and the packages data.table, magrittr, jstable, survival, mstate, JM, msm, mvtnorm, geepack, Rcpp, ggplot2, patchwork, scales, flextable, flexlsx, openxlsx2, officer, rvg, ragg and Rmpfr (timereg for `checks.R`). Quarto is needed for the Word files, and a C++ compiler with OpenMP for `phase_path.cpp`.
