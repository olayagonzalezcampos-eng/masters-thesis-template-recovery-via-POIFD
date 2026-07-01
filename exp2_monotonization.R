#===============================================================================
# Experiment 2
#
# Empirical validation of Corollary (consistency for non-monotone templates):
# for the classical time warping model X_i = lambda o H_i with a non-monotone
# template lambda = L2, the monotonizing operator T reduces the problem to a
# strictly increasing template T(lambda). Ranking the transformed fragments
#       T(Y_i) := ( T(X_i)|_{O_i}, O_i )    (monotonize the complete curve,
#                                            then restrict to O_i)
# and returning the original complete trajectory X_k of the deepest one yields
#       || X_k - lambda ||_inf -> 0   a.s.   as n -> infinity,
# at fixed observability. This is exactly the estimator of the corollary 
# Sup-norm is the theorem's metric; ISE is a secondary (L2) summary.
#
# T is realized by monot() (cumulative absolute increment), a valid monotonizing
# operator satisfying the warping-preservation property T(x o h) = T(x) o h
#
# Two oracle estimators, decomposing the error (same candidate object X_k):
#   Complete  : rank monot(complete curves) by MBD; return deepest complete X_k.
#               Fully observed benchmark in the monotonized model.
#   Oracle_T  : rank monot(X_i)|_{O_i} by POIFD; return complete X_k. This is the
#               corollary's estimator (unobservable in practice: it monotonizes
#               the complete X_i before restricting).
#
# Design: classical time warping model, lambda = L2 (non-monotone); 
#         sigma_amp = 0, amean = 1, so X_i = lambda(h_i) with max 1 
#         (no normalization needed); n in N_GRID; obs in OBS_GRID; pIncomplete = 1; 
#         MBD depth. N_SEEDS reps, paired across obs by seed.
#
# Output: console tables (sup-norm and ISE); exp2_summary.csv; exp2_results_raw.rds;
#         checkpoints_exp2/n_XXX.rds; convergence plot.
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(roahd); library(parallel); library(ggplot2)
source("00_config.R")     # core + metrics + estimators

# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_LEVELS       <- N_GRID            # c(25, 50, 100, 200, 400)
OBS_LEVELS     <- OBS_GRID          # c(0.25, 0.50, 0.75)
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp2"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)
LAMBDA <- L2(T_GRID)

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d sample sizes x %d obs levels x %d reps.\n\n",
            length(N_LEVELS), length(OBS_LEVELS), N_SEEDS))

# --- One replication for a given n: simulate once, evaluate all obs levels -----
run_one_rep <- function(n, seed){
  set.seed(seed)
  sim <- tryCatch(
    sim_data(n, L = L2, sigma_amp = 0, sigma_warp = SIGMA_WARP_BASE,
             sigma_error = 0, sigma_dist = 0, amean = 1,
             t = T_GRID, m = M_GRID, out = FALSE, visualization = FALSE),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  Xc <- sim$simdata
  
  # T(X_i) on the complete curves (no gaps -> monot equals T exactly)
  Xc_mono <- t(apply(Xc, 1, monot))          # n x m
  TcM     <- t(Xc_mono)                       # m x n
  
  # Complete-data oracle in the monotonized space
  kc <- tryCatch(which.max(roahd::MBD(roahd::fData(T_GRID, Xc_mono))),
                 error = function(e) NA_integer_)
  if (is.na(kc)) return(NULL)
  comp_sup <- supnorm_curve(Xc[kc, ], LAMBDA)
  comp_ise <- ise_curve(Xc[kc, ], LAMBDA, T_GRID)
  
  do.call(rbind, lapply(OBS_LEVELS, function(obs){
    po <- tryCatch(make_pofd(sim$simdata, observability = obs,
                             ninterval = 2, pIncomplete = 1),
                   error = function(e) NULL)
    if (is.null(po)) return(NULL)
    
    # Oracle-T: monotonize-then-restrict -> rank by POIFD -> select k
    Tc_po <- TcM; Tc_po[is.na(po)] <- NA       # T(X_i)|_{O_i}, same mask as fragments
    k <- tryCatch(which.max(POIFD(po_to_list(Tc_po, T_GRID), type = "MBD", t = T_GRID)),
                  error = function(e) NA_integer_)
    if (is.na(k)) return(NULL)
    
    data.frame(
      n = n, obs = obs, seed = seed,
      Complete_sup  = comp_sup,                  Complete_ise  = comp_ise,
      Oracle_T_sup  = supnorm_curve(Xc[k, ], LAMBDA),
      Oracle_T_ise  = ise_curve(Xc[k, ], LAMBDA, T_GRID),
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
saveRDS(rep_df, "exp2_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation: mean sup-norm and mean ISE per (n, obs)
#-------------------------------------------------------------------------------
agg <- do.call(rbind, lapply(split(rep_df, list(rep_df$n, rep_df$obs), drop = TRUE),
                             function(s) data.frame(
                               n = s$n[1], obs = s$obs[1],
                               Complete_sup  = mean(s$Complete_sup,  na.rm = TRUE),
                               Oracle_T_sup  = mean(s$Oracle_T_sup,  na.rm = TRUE),
                               Complete_ise  = mean(s$Complete_ise,  na.rm = TRUE),
                               Oracle_T_ise  = mean(s$Oracle_T_ise,  na.rm = TRUE),
                               stringsAsFactors = FALSE)))
agg <- agg[order(agg$obs, agg$n), ]; rownames(agg) <- NULL

cat("\n--- Mean sup-norm ||X_k - lambda||_inf (non-monotone L2) by n and obs ---\n")
for (ob in OBS_LEVELS){
  cat(sprintf("  obs = %.2f\n", ob))
  sub <- agg[agg$obs == ob, ]
  cat(sprintf("    %5s | %10s %10s\n", "n", "Complete", "Oracle-T"))
  for (i in seq_len(nrow(sub)))
    cat(sprintf("    %5d | %10.5f %10.5f\n",
                sub$n[i], sub$Complete_sup[i], sub$Oracle_T_sup[i]))
}

#-------------------------------------------------------------------------------
# Convergence plot (log-log)
#-------------------------------------------------------------------------------
plot_df <- reshape(agg[, c("n", "obs", "Complete_sup", "Oracle_T_sup")],
                   varying = c("Complete_sup", "Oracle_T_sup"),
                   v.names = "sup", timevar = "Estimator",
                   times = c("Complete", "Oracle_T"),
                   direction = "long")
plot_df$Estimator <- factor(plot_df$Estimator,
                            levels = c("Complete", "Oracle_T"))
plot_df$obs_lab <- factor(sprintf("obs == %.2f", plot_df$obs))

p <- ggplot(plot_df, aes(x = n, y = sup, color = Estimator, group = Estimator)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_x_log10(breaks = N_LEVELS) + scale_y_log10() +
  scale_color_manual(values = c(Complete = ggcolors[1],
                                Oracle_T = ggcolors[3])) +
  labs(title = expression("Consistency (non-monotone " * lambda * " = L2) via monotonization T"),
       subtitle = sprintf("Mean ||X_k - lambda||_inf vs n; %d reps/scenario", N_SEEDS),
       x = "n (log scale)", y = "Mean sup-norm (log scale)") +
  theme_minimal(base_size = 10) + theme(legend.position = "right")
print(p)

#-------------------------------------------------------------------------------
# Save
#-------------------------------------------------------------------------------
write.csv(agg, "exp2_summary.csv", row.names = FALSE)
cat("\nSaved: exp2_summary.csv, exp2_results_raw.rds, checkpoints_exp2/.\n")
