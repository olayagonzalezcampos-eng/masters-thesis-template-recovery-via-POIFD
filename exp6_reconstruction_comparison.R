#===============================================================================
# Experiment 6 (Objective 6: utility vs reconstruction)
#
# Does estimating lambda via POIFD applied directly to partially observed curves
# beat the reconstruct-then-ordinary-depth pipeline? 
# 
# Three complementary views:
#   Spearman : agreement of each method's PO depth vector with the full-data depth
#              ranking. Measures ranking fidelity (the mechanism). Higher = better.
#   Sup-norm : ||X_k - lambda||_inf of the complete curve X_k chosen by each method
#   FPCA_fail: fraction of reps where fpca.sc fails / returns non-finite values.
#              Measures applicability.
#
# Methods: POIFD-direct (proposed) vs FPCA reconstruction (refund::fpca.sc, a fast
# PACE-type representative of reconstruction) followed by MBD.
#
#   pIncomplete = 0.75 : 25% of curves fully observed 
#   pIncomplete = 1.00 : no curve fully observed
#
# Design: classical model, lambda = L1, no amplitude (sigma_amp=0, amean=1); n=100;
#         regime x observability x contamination = 2 x 3 x 2 = 12 scenarios;
#         N_SEEDS reps. Univariate depth = MBD.
#
# Output: console table; exp6_summary.csv; exp6_results_raw.rds;
#         checkpoints_exp6/scenario_XX.rds.
#===============================================================================

rm(list = ls())
library(refund); library(roahd); library(fdaPOIFD); library(parallel)
source("00_config.R")     # core + metrics + estimators

# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_EXP          <- 100             # n = 100 curves 
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp6"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)
LAMBDA <- L1(T_GRID)

scenarios <- expand.grid(pinc = c(0.75, 1.00),
                         obs  = c(0.10, 0.25, 0.50),
                         out  = c(0.00, 0.10),
                         stringsAsFactors = FALSE)
scenarios <- scenarios[order(scenarios$pinc, scenarios$out, scenarios$obs), ]
rownames(scenarios) <- NULL

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d scenarios x %d reps.\n\n", nrow(scenarios), N_SEEDS))

# --- One Monte Carlo replication ----------------------------------------------
run_one_rep <- function(obs, out_prop, pinc, seed){
  set.seed(seed)
  L_out <- if (out_prop > 0) make_outlier_fun(L1, T_GRID) else NULL
  
  sim <- tryCatch(
    sim_data(N_EXP, L = L1, sigma_amp = 0, sigma_warp = SIGMA_WARP_BASE,
             sigma_error = 0, sigma_dist = 0, amean = 1, t = T_GRID, m = M_GRID,
             out = (out_prop > 0), L_out1 = L_out, out_prop = out_prop,
             visualization = FALSE),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  Xc <- sim$simdata
  
  gold <- tryCatch(POIFD(t(Xc), type = "MBD"), error = function(e) NULL)
  if (is.null(gold)) return(NULL)
  
  po <- tryCatch(make_pofd(sim$simdata, observability = obs,
                           ninterval = 2, pIncomplete = pinc),
                 error = function(e) NULL)
  if (is.null(po)) return(NULL)
  
  # POIFD-direct
  d_po <- tryCatch(POIFD(po, type = "MBD"), error = function(e) NULL)
  
  # FPCA reconstruction (fpca.sc) then MBD; detect failure
  Y_G  <- tryCatch(suppressWarnings(fpca.sc(Y = t(po))$Yhat), error = function(e) NULL)
  fpca_failed <- is.null(Y_G) || any(!is.finite(Y_G))
  d_fp <- if (fpca_failed) NULL
  else tryCatch(roahd::MBD(roahd::fData(T_GRID, Y_G)), error = function(e) NULL)
  if (is.null(d_fp)) fpca_failed <- TRUE
  
  sup <- function(d) if (is.null(d) || all(is.na(d))) NA_real_
  else supnorm_curve(Xc[which.max(d), ], LAMBDA)
  spr <- function(d) if (is.null(d) || all(is.na(d))) NA_real_
  else suppressWarnings(cor(d, gold, method = "spearman"))
  
  data.frame(
    obs = obs, out = out_prop, pinc = pinc, seed = seed,
    Spear_POIFD = spr(d_po), Spear_FPCA = spr(d_fp),
    Sup_POIFD   = sup(d_po), Sup_FPCA   = sup(d_fp),
    Sup_Gold    = supnorm_curve(Xc[which.max(gold), ], LAMBDA),
    FPCA_fail   = as.numeric(fpca_failed),
    stringsAsFactors = FALSE)
}

# --- Cluster setup ------------------------------------------------------------
cl <- makeCluster(N_CORES)
wd <- getwd()
clusterExport(cl, "wd", envir = environment())
clusterEvalQ(cl, {
  setwd(wd)
  library(refund); library(roahd); library(fdaPOIFD)
  source("00_config.R")
})
clusterExport(cl, c("LAMBDA", "N_EXP", "run_one_rep"), envir = environment())

# --- Main loop: sequential over scenarios (checkpoint), parallel over reps ----
all_rows <- list()
t_global <- proc.time()

for (s in seq_len(nrow(scenarios))){
  ob <- scenarios$obs[s]; op <- scenarios$out[s]; pc <- scenarios$pinc[s]
  chk <- file.path(CHECKPOINT_DIR, sprintf("scenario_%02d.rds", s))
  
  if (file.exists(chk)){
    cat(sprintf("[%2d/%d] pInc=%.2f obs=%.2f out=%2.0f%%  -> checkpoint\n",
                s, nrow(scenarios), pc, ob, op * 100))
    all_rows <- c(all_rows, list(readRDS(chk))); next
  }
  
  cat(sprintf("[%2d/%d] pInc=%.2f obs=%.2f out=%2.0f%%  running %d reps...\n",
              s, nrow(scenarios), pc, ob, op * 100, N_SEEDS))
  t0 <- proc.time()
  clusterExport(cl, c("ob", "op", "pc"), envir = environment())
  seeds_s <- SEED_BASE + s * 1000L + (1:N_SEEDS)        
  reps <- parLapplyLB(cl, seeds_s, function(sd)
    run_one_rep(obs = ob, out_prop = op, pinc = pc, seed = sd))
  df_s <- do.call(rbind, Filter(Negate(is.null), reps))
  
  saveRDS(df_s, chk)
  all_rows <- c(all_rows, list(df_s))
  cat(sprintf("        done in %.1f s.  %d valid reps, FPCA fail = %.0f%%.\n",
              (proc.time() - t0)[["elapsed"]], nrow(df_s),
              mean(df_s$FPCA_fail, na.rm = TRUE) * 100))
}

stopCluster(cl)
cat(sprintf("\nTotal time: %.1f min.\n", (proc.time() - t_global)[["elapsed"]] / 60))

rep_df <- do.call(rbind, all_rows); rownames(rep_df) <- NULL
saveRDS(rep_df, "exp6_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation
#-------------------------------------------------------------------------------
agg <- do.call(rbind, lapply(split(rep_df, list(rep_df$pinc, rep_df$out, rep_df$obs), drop = TRUE),
                             function(s) data.frame(
                               pinc = s$pinc[1], out = s$out[1], obs = s$obs[1],
                               Spear_POIFD = mean(s$Spear_POIFD, na.rm = TRUE),
                               Spear_FPCA  = mean(s$Spear_FPCA,  na.rm = TRUE),
                               Sup_POIFD_m = mean(s$Sup_POIFD, na.rm = TRUE), Sup_POIFD_s = sd(s$Sup_POIFD, na.rm = TRUE),
                               Sup_FPCA_m  = mean(s$Sup_FPCA,  na.rm = TRUE), Sup_FPCA_s  = sd(s$Sup_FPCA,  na.rm = TRUE),
                               Sup_Gold    = mean(s$Sup_Gold, na.rm = TRUE),
                               FPCA_fail_pct = mean(s$FPCA_fail, na.rm = TRUE) * 100,
                               stringsAsFactors = FALSE)))
agg <- agg[order(agg$pinc, agg$out, agg$obs), ]; rownames(agg) <- NULL

#-------------------------------------------------------------------------------
# Print: grouped by regime
#-------------------------------------------------------------------------------
for (pc in sort(unique(agg$pinc))){
  cat(sprintf("\n  pIncomplete = %.2f  %s\n", pc,
              if (pc == 1) "(NO curve fully observed)" else "(25% fully observed)"))
  cat(sprintf("  %s\n", strrep("-", 92)))
  cat(sprintf("  %4s %4s | %7s %7s | %15s %15s | %7s | %6s\n",
              "out", "obs", "Sp.POI", "Sp.FPC", "Sup.POIFD(m+/-sd)", "Sup.FPCA(m+/-sd)",
              "Sup.Gld", "FPfail"))
  sub <- agg[agg$pinc == pc, ]
  for (i in seq_len(nrow(sub)))
    cat(sprintf("  %3.0f%% %.2f | %7.3f %7.3f | %6.4f +/- %.4f %6.4f +/- %.4f | %7.4f | %5.0f%%\n",
                sub$out[i]*100, sub$obs[i], sub$Spear_POIFD[i], sub$Spear_FPCA[i],
                sub$Sup_POIFD_m[i], sub$Sup_POIFD_s[i], sub$Sup_FPCA_m[i], sub$Sup_FPCA_s[i],
                sub$Sup_Gold[i], sub$FPCA_fail_pct[i]))
}

write.csv(agg, "exp6_summary.csv", row.names = FALSE)
cat("\nSaved: exp6_summary.csv, exp6_results_raw.rds, checkpoints_exp6/.\n")
