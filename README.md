# Estimation of the central pattern for partially observed functional data with phase and amplitude variation

R code accompanying the master's thesis *"Estimation of the central pattern for partially observed functional data with phase and amplitude variation"*
(Olaya González Campos, Universidad Carlos III de Madrid, 2026).

The thesis develops a depth-based estimator of the central template λ for
**partially observed** functional data under the time warping model with phase and
amplitude variation, extending the POIFD (Partially Observed Integrated Functional
Depth) framework. This repository contains the code that reproduces the simulation
study (Chapter 5) and the real-data application (Chapter 6).

> Link to the thesis: [it will be added once available]

## Requirements

* R (>= 4.1)
* CRAN packages: `refund`, `roahd`, `ggplot2`, `patchwork`, `gridExtra`, `reshape2`, `R.utils`
* `fdaPOIFD` (POIFD, partial-observation reconstruction). Install from its official
source; see the package documentation.

```r
install.packages(c("refund", "roahd", "ggplot2", "patchwork", "gridExtra", "reshape2", "R.utils"))
# fdaPOIFD: install from its official source (see package documentation)
```

Parallel execution uses the base `parallel` package. Each script begins with
`source("00_config.R")`; set the working directory to this folder first.

## Files

### Shared core

1. **00_config.R** — design constants and the template
functions (`L1` monotone, `L2` non-monotone). Sourced first by every script.
2. **sim_fun_univ.R** — data-generating model `X_i(t) = A_i * lambda(h_i(t)) + eps_i(t)`
(time-warping model with an amplitude factor).
3. **aux_fun.R** — plotting helpers.
4. **DB_est_univ.R**, **DB_est_functions_univ.R** — depth-based estimator on complete
curves and its auxiliary functions (including the monotonizing operator `monot`).
5. **amplitude_estimators.R** — amplitude-factor estimators (Section 4.5.1) and the
curve reconstructions they rely on.
6. **metrics.R** — evaluation metrics (`supnorm_curve`, `mse_curve`, `ise_curve`) and
data-format helpers (`make_pofd`, `po_to_list`, `scale_to_mean1`).

### Simulation study (Chapter 5)

7. **exp1_consistency.R** — main consistency result for the monotone template.
8. **exp2_monotonization.R** — consistency for a non-monotone template via the
monotonizing operator `T`.
9. **exp3_monotonization_diagnostics.R** — naive fragment monotonization vs. not
monotonizing.
10. **exp4_amplitude_estimation.R** — comparison of the amplitude estimators.
11. **exp5_normalization_order.R** — order of normalization and depth computation.
12. **exp6_reconstruction_comparison.R** — direct POIFD vs. reconstruct-then-rank,
scored on the (theoretical) complete curve `X_k`.
13. **exp6b_reconstruction_fair.R** — fair version of the above: both methods are
scored on a fully *realizable* estimate of λ (no oracle quantity in the
metric).
14. **exp6b_figures.R**, **exp6b_tables.R** — figures for exp6b.
15. **figures_chapter5.R**, **boxplots_replicates.R** — figures of Chapter 5.

### Application (Chapter 6)

16. **aneurisma.R** — application to the AneuRisk65 radius profiles. The raw data are
not redistributed here; see the data note below.

### Model-illustration figures

17. **templates_figure.R**, **illustration_figure.R**, **fig_model_illustration.R** —
figures illustrating the model and the templates.

## Reproducing the results

1. Set the working directory to this folder.
2. Run any experiment script directly (it sources `00_config.R` and the shared core).
Each Monte Carlo script writes per-scenario checkpoints and is resumable: rerun to
continue an interrupted run.
3. For exp6b, the order is: run `exp6b_reconstruction_fair.R` first (it produces the
`.rds` and `.csv` outputs), then `exp6b_figures.R` and `exp6b_tables.R`, which read
those outputs to build the figures and tables.

## Data

The application uses the **AneuRisk65** radius profiles. The dataset is not included
in this repository; obtain it from its original source and place the raw files where
`aneurisma.R` expects them (see the comments at the top of that script).

## License

Released under the MIT License (see `LICENSE`).

## Citation

If you use this code, please cite the thesis:

> Olaya González Campos (2026). *Estimation of the central pattern for partially observed
> functional data with phase and amplitude variation.* Master's thesis, Universidad Carlos III de Madrid.

## Contact

Olaya González Campos — olayagonzalezcampos@gmail.com

Advisor: Ana Arribas Gil
