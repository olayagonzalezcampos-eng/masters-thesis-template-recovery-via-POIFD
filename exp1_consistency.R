#===============================================================================
# Experiment 1 
#
# Empirical validation of Theorem (main consistency): for the classical time
# warping model X_i = lambda o H_i (no amplitude), the complete trajectory X_k of
# the empirically deepest partially observed curve satisfies
#       || X_k - lambda ||_inf  -> 0   a.s.   as n -> infinity,
# Sup-norm is the theorem's metric; ISE is reported as a secondary (L2) summary
#
# Two oracle estimators are tracked, decomposing the error:
#   Complete  : rank complete curves by MBD; estimator = deepest complete curve.
#               (Lemma: consistency in the fully observed warping model)
#   PO_oracle : rank partially observed curves by POIFD; estimator = the complete
#               trajectory X_k of the selected curve. This is the Theorem's
#               estimator. Unobservable in practice, but it is exactly the object
#               the theorem is about.
#
# Design: classical model, lambda = L1 (strictly increasing);
#         sigma_amp = 0, amean = 1 so X_i = lambda(h_i) with max 1 (no
#         normalization needed); n in {25,50,100,200,400}; obs in {0.25,0.50,0.75};
#         pIncomplete = 1; MBD depth. N_SEEDS reps, paired across obs by seed.
#
# Output: console tables (sup-norm and ISE); exp1_summary.csv; exp1_results_raw.rds;
#         checkpoints_exp1/n_XXX.rds; convergence plots.
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(roahd); library(parallel); library(ggplot2)
source("00_config.R")     # core + metrics.R + estimators

# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_LEVELS       <- N_GRID            # c(25, 50, 100, 200, 400)
OBS_LEVELS     <- OBS_GRID          # c(0.25, 0.50, 0.75)
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp1"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)
LAMBDA <- L1(T_GRID)

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d sample sizes x %d obs levels x %d reps.\n\n",
            length(N_LEVELS), length(OBS_LEVELS), N_SEEDS))

# --- One replication for a given n: simulate once, evaluate all obs levels -----
# Returns a data.frame with one row per observability level (paired on the same
# sample). Complete-oracle is obs-independent and repeated across rows.
run_one_rep <- function(n, seed){
  set.seed(seed)
  sim <- tryCatch(
    sim_data(n, L = L1, sigma_amp = 0, sigma_warp = SIGMA_WARP_BASE,
             sigma_error = 0, sigma_dist = 0, amean = 1,
             t = T_GRID, m = M_GRID, out = FALSE, visualization = FALSE),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  Xc <- sim$simdata
  
  # Complete-data oracle (obs-independent)
  kc <- tryCatch(which.max(roahd::MBD(roahd::fData(T_GRID, Xc))),
                 error = function(e) NA_integer_)
  if (is.na(kc)) return(NULL)
  comp_sup <- supnorm_curve(Xc[kc, ], LAMBDA)
  comp_ise <- ise_curve(Xc[kc, ], LAMBDA, T_GRID)
  
  do.call(rbind, lapply(OBS_LEVELS, function(obs){
    po <- tryCatch(make_pofd(sim$simdata, observability = obs,
                             ninterval = 2, pIncomplete = 1),
                   error = function(e) NULL)
    if (is.null(po)) return(NULL)
    
    k <- tryCatch(which.max(POIFD(po_to_list(po, T_GRID), type = "MBD", t = T_GRID)),
                  error = function(e) NA_integer_)
    if (is.na(k)) return(NULL)
    
    data.frame(
      n = n, obs = obs, seed = seed,
      Complete_sup  = comp_sup,                 Complete_ise  = comp_ise,
      PO_oracle_sup = supnorm_curve(Xc[k, ], LAMBDA),
      PO_oracle_ise = ise_curve(Xc[k, ], LAMBDA, T_GRID),
      stringsAsFactors = FALSE)
  }))
}

# --- Cluster setup ------------------------------------------------------------
cl <- makeCluster(N_CORES)
wd <- getwd()
clusterExport(cl, "wd", envir = environment())
clusterEvalQ(cl, {
  setwd(wd)
  library(fdaPOIFD); library(roahd)
  source("00_config.R")
})
clusterExport(cl, c("LAMBDA", "OBS_LEVELS", "run_one_rep"), envir = environment())

# --- Main loop: sequential over n (checkpoint), parallel over reps ------------
all_rows <- list()
t_global <- proc.time()

for (n in N_LEVELS){
  chk <- file.path(CHECKPOINT_DIR, sprintf("n_%03d.rds", n))
  if (file.exists(chk)){
    cat(sprintf("n = %3d  -> loaded from checkpoint\n", n))
    all_rows <- c(all_rows, list(readRDS(chk))); next
  }
  
  cat(sprintf("n = %3d  running %d reps...\n", n, N_SEEDS))
  t0 <- proc.time()
  clusterExport(cl, "n", envir = environment())
  reps <- parLapplyLB(cl, 1:N_SEEDS, function(r) run_one_rep(n, SEED_BASE + n * 100L + r))
  df_n <- do.call(rbind, Filter(Negate(is.null), reps))
  
  saveRDS(df_n, chk)
  all_rows <- c(all_rows, list(df_n))
  cat(sprintf("        done in %.1f s.  %d rows.\n",
              (proc.time() - t0)[["elapsed"]], nrow(df_n)))
}

stopCluster(cl)
cat(sprintf("\nTotal time: %.1f min.\n", (proc.time() - t_global)[["elapsed"]] / 60))

rep_df <- do.call(rbind, all_rows); rownames(rep_df) <- NULL
saveRDS(rep_df, "exp1_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation: mean sup-norm and mean ISE per (n, obs)
#-------------------------------------------------------------------------------
agg <- do.call(rbind, lapply(split(rep_df, list(rep_df$n, rep_df$obs), drop = TRUE),
                             function(s) data.frame(
                               n = s$n[1], obs = s$obs[1],
                               Complete_sup  = mean(s$Complete_sup,  na.rm = TRUE),
                               PO_oracle_sup = mean(s$PO_oracle_sup, na.rm = TRUE),
                               Complete_ise  = mean(s$Complete_ise,  na.rm = TRUE),
                               PO_oracle_ise = mean(s$PO_oracle_ise, na.rm = TRUE),
                               stringsAsFactors = FALSE)))
agg <- agg[order(agg$obs, agg$n), ]; rownames(agg) <- NULL

cat("\n--- Mean sup-norm ||X_k - lambda||_inf by n and observability ---\n")
for (ob in OBS_LEVELS){
  cat(sprintf("  obs = %.2f\n", ob))
  sub <- agg[agg$obs == ob, ]
  cat(sprintf("    %5s | %10s %10s\n", "n", "Complete", "PO-oracle"))
  for (i in seq_len(nrow(sub)))
    cat(sprintf("    %5d | %10.5f %10.5f\n",
                sub$n[i], sub$Complete_sup[i], sub$PO_oracle_sup[i]))
}

#-------------------------------------------------------------------------------
# Convergence plots (log-log: slope reveals the rate)
#-------------------------------------------------------------------------------
plot_df <- reshape(agg[, c("n", "obs", "Complete_sup", "PO_oracle_sup")],
                   varying = c("Complete_sup", "PO_oracle_sup"),
                   v.names = "sup", timevar = "Estimator",
                   times = c("Complete", "PO_oracle"),
                   direction = "long")
plot_df$Estimator <- factor(plot_df$Estimator,
                            levels = c("Complete", "PO_oracle"))
plot_df$obs_lab <- factor(sprintf("obs == %.2f", plot_df$obs))

p <- ggplot(plot_df, aes(x = n, y = sup, color = Estimator, group = Estimator)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_x_log10(breaks = N_LEVELS) + scale_y_log10() +
  labs(title = expression("Consistency: mean " * "||" * X[k] - lambda * "||"[infinity] * " vs n"),
       subtitle = sprintf("Classical warping model, lambda = L1, %d reps/scenario", N_SEEDS),
       x = "n (log scale)", y = "Mean sup-norm (log scale)") +
  scale_color_manual(values = c(Complete = ggcolors[1],
                                PO_oracle = ggcolors[3])) +
  theme_minimal(base_size = 10) + theme(legend.position = "right")
print(p)

#-------------------------------------------------------------------------------
# Save
#-------------------------------------------------------------------------------
write.csv(agg, "exp1_summary.csv", row.names = FALSE)
cat("\nSaved: exp1_summary.csv, exp1_results_raw.rds, checkpoints_exp1/.\n")
