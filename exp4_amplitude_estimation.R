#===============================================================================
# Experiment 4
#
# Amplitude-factor estimation from partially observed curves. For each scenario
# (sigma_amp x observability) and each Monte Carlo replication, every estimator
# in AMP_ESTIMATORS is evaluated by RMSE against the true amplitudes, on the
# common mean-1 scale (amplitudes are identifiable only up to a constant)
#
# Design:
#   - Template      : L1 (monotone)
#   - sigma_amp     : 5, 15, 25        (amplitude variability; sd of alpha_i)
#   - observability : 0.25, 0.50, 0.75 (average fraction of each curve observed)
#   - pIncomplete   : 1                (every curve has gaps; the demanding
#                                       regime that matches the Chapter 4 result)
# 3 x 3 = 9 scenarios, N_SEEDS reps each, n = 50 curves.
#
# Parallelization: outer loop sequential over scenarios (per-scenario
# checkpoint); inner loop parallel over reps.
#
# Output:
#   - Console: mean-RMSE table (methods x scenarios) and ranking.
#   - exp4_summary_long.csv, exp4_summary_wide.csv, exp4_rankings.csv
#   - exp4_results_raw.rds, checkpoints_exp4/scenario_XX.rds
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(parallel); library(R.utils); library(ggplot2)
source("00_config.R")     # core + metrics.R + amplitude_estimators.R

# --- Design -------------------------------------------------------------------
SIGMA_GRID     <- c(5, 15, 25)
OBS_LEVELS     <- c(0.25, 0.50, 0.75)
N_SEEDS        <- 100
N_EXP          <- N_BASE          # n = 50 curves
METHOD_TIMEOUT <- 60              # seconds per method per rep
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp4"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)

scenarios <- expand.grid(sigma_amp = SIGMA_GRID, obs = OBS_LEVELS,
                         stringsAsFactors = FALSE)
method_nms <- names(AMP_ESTIMATORS)

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d scenarios x %d reps x %d methods.\n\n",
            nrow(scenarios), N_SEEDS, length(method_nms)))

# --- One Monte Carlo replication: returns one RMSE per method -----------------
run_one_job <- function(job){
  set.seed(job$seed)
  out <- setNames(rep(NA_real_, length(AMP_ESTIMATORS)), names(AMP_ESTIMATORS))
  
  sim <- tryCatch(
    sim_data(N_EXP, L = L1, sigma_amp = job$sigma_amp, sigma_warp = SIGMA_WARP_BASE,
             sigma_error = 0, sigma_dist = 0, amean = AMEAN_BASE,
             t = T_GRID, m = M_GRID, out = FALSE, visualization = FALSE),
    error = function(e) NULL)
  if (is.null(sim)) return(out)
  
  po <- tryCatch(make_pofd(sim$simdata, observability = job$obs,
                           ninterval = 2, pIncomplete = 1),
                 error = function(e) NULL)
  if (is.null(po)) return(out)
  
  for (nm in names(AMP_ESTIMATORS)){
    est <- tryCatch(
      R.utils::withTimeout(suppressWarnings(AMP_ESTIMATORS[[nm]](po, T_GRID)),
                           timeout = METHOD_TIMEOUT, onTimeout = "error"),
      error = function(e) rep(NA_real_, N_EXP))
    if (length(est) == N_EXP && all(is.finite(est)))
      out[nm] <- calc_amp_metrics(est, sim$amat)["RMSE"]
  }
  out
}

# --- Cluster setup ------------------------------------------------------------
cl <- makeCluster(N_CORES)
wd <- getwd()
clusterExport(cl, "wd", envir = environment())
clusterEvalQ(cl, {
  setwd(wd)
  library(fdaPOIFD); library(R.utils)
  source("00_config.R")
})
clusterExport(cl, c("N_EXP", "METHOD_TIMEOUT", "run_one_job"), envir = environment())

# --- Main loop: sequential over scenarios, parallel over reps -----------------
results_all <- vector("list", nrow(scenarios))
t_global <- proc.time()

for (s in seq_len(nrow(scenarios))){
  sa <- scenarios$sigma_amp[s]; ob <- scenarios$obs[s]
  chk <- file.path(CHECKPOINT_DIR, sprintf("scenario_%02d.rds", s))
  
  if (file.exists(chk)){
    cat(sprintf("[%d/%d] sigma_amp=%2d | obs=%.2f  -> loaded from checkpoint\n",
                s, nrow(scenarios), sa, ob))
    results_all[[s]] <- readRDS(chk)
    next
  }
  
  cat(sprintf("[%d/%d] sigma_amp=%2d | obs=%.2f  running %d reps...\n",
              s, nrow(scenarios), sa, ob, N_SEEDS))
  t0 <- proc.time()
  
  jobs <- lapply(1:N_SEEDS, function(r)
    list(sigma_amp = sa, obs = ob, seed = SEED_BASE + s * 1000L + r))
  seed_results <- parLapplyLB(cl, jobs, run_one_job)
  
  rmse_mat <- do.call(rbind, seed_results)
  rownames(rmse_mat) <- NULL
  scenario_obj <- list(sigma_amp = sa, obs = ob, rmse = rmse_mat)
  saveRDS(scenario_obj, chk)
  results_all[[s]] <- scenario_obj
  
  elapsed <- (proc.time() - t0)[["elapsed"]]
  n_valid <- colSums(!is.na(rmse_mat))
  cat(sprintf("       done in %.1f s.  N_valid range: [%d, %d] / %d.\n",
              elapsed, min(n_valid), max(n_valid), N_SEEDS))
}

stopCluster(cl)
cat(sprintf("\nTotal time: %.1f min.\n", (proc.time() - t_global)[["elapsed"]] / 60))
saveRDS(results_all, "exp4_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation
#-------------------------------------------------------------------------------
summary_long <- do.call(rbind, lapply(results_all, function(sc){
  mat <- sc$rmse
  data.frame(
    Method    = method_nms,
    sigma_amp = sc$sigma_amp,
    obs       = sc$obs,
    Mean_RMSE = round(colMeans(mat, na.rm = TRUE), 4),
    SD_RMSE   = round(apply(mat, 2, sd, na.rm = TRUE), 4),
    N_valid   = colSums(!is.na(mat)),
    stringsAsFactors = FALSE
  )
}))
rownames(summary_long) <- NULL

# Scenario label 
summary_long$lab <- sprintf("s%d_o%.2f", summary_long$sigma_amp, summary_long$obs)

# methods x scenarios (mean RMSE), ordered by overall average
wide <- reshape(summary_long[, c("Method", "lab", "Mean_RMSE")],
                idvar = "Method", timevar = "lab", direction = "wide")
colnames(wide) <- sub("^Mean_RMSE\\.", "", colnames(wide))
wide$avg <- round(rowMeans(wide[, -1], na.rm = TRUE), 4)
wide <- wide[order(wide$avg), ]

# per scenario rank by mean RMSE (1 = best), then average rank
rank_long <- do.call(rbind, lapply(results_all, function(sc){
  mn <- colMeans(sc$rmse, na.rm = TRUE)
  data.frame(Method = method_nms,
             lab    = sprintf("s%d_o%.2f", sc$sigma_amp, sc$obs),
             Rank   = rank(mn, na.last = "keep"),
             stringsAsFactors = FALSE)
}))
rank_wide <- reshape(rank_long, idvar = "Method", timevar = "lab", direction = "wide")
colnames(rank_wide) <- sub("^Rank\\.", "", colnames(rank_wide))
rank_wide$avg_rank <- round(rowMeans(rank_wide[, -1], na.rm = TRUE), 2)
rank_wide <- rank_wide[order(rank_wide$avg_rank), ]

cat("\n--- Mean RMSE by method and scenario (ordered by overall average) ---\n")
print(wide, row.names = FALSE)
cat("\n--- Ranking by mean RMSE per scenario (1 = best) ---\n")
print(rank_wide, row.names = FALSE)

#-------------------------------------------------------------------------------
# Plots
#-------------------------------------------------------------------------------
method_order <- wide$Method
plot_df <- summary_long
plot_df$Method <- factor(plot_df$Method, levels = method_order)
plot_df$sigma_lab <- factor(sprintf("sigma[amp]==%d", plot_df$sigma_amp),
                            levels = sprintf("sigma[amp]==%d", SIGMA_GRID))

p_lines <- ggplot(plot_df, aes(x = obs, y = Mean_RMSE, color = Method, group = Method)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  facet_wrap(~ sigma_lab, labeller = label_parsed) +
  scale_x_continuous(breaks = OBS_LEVELS) +
  scale_color_viridis_d(option = "cividis", end = 0.95) +
  labs(title = "Amplitude estimation: mean RMSE vs observability",
       subtitle = sprintf("n = %d curves, %d replications per scenario", N_EXP, N_SEEDS),
       x = "Observability", y = "Mean RMSE", color = "Method") +
  theme_minimal(base_size = 10) + theme(legend.position = "right")
print(p_lines)

#-------------------------------------------------------------------------------
# Save
#-------------------------------------------------------------------------------
write.csv(summary_long[, setdiff(names(summary_long), "lab")],
          "exp4_summary_long.csv", row.names = FALSE)
write.csv(wide,      "exp4_summary_wide.csv", row.names = FALSE)
write.csv(rank_wide, "exp4_rankings.csv",     row.names = FALSE)
cat("\nSaved: exp4_summary_long.csv, exp4_summary_wide.csv, exp4_rankings.csv,",
    "exp4_results_raw.rds, checkpoints_exp4/.\n")
