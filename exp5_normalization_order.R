#===============================================================================
# Experiment 5: Ordering of normalization relative to depth, under partial observation. 
#
# Two strategies and an oracle:
#
#   NormFirst_hat  : estimate A_i (mean-trend, the most accurate estimator) for all n fragments,
#                    divide each, then compute depth and pick k. (normalize first)
#   SelectThenNorm : compute depth on raw fragments, pick k, normalize only the
#                    chosen curve.  (avoids propagating A_i noise across the sample)
#   NormFirst_true (oracle) : normalize all fragments by the true amplitudes, then
#                    pick k.
#
# Design: lambda = L1 (monotone); sigma_amp in {5,15,25}; obs in {0.25,0.50,0.75};
#         n=50; amean=100; pIncomplete=1; MBD depth; N_SEEDS reps.
#
# Output: console tables; exp5_summary.csv; exp5_results_raw.rds; checkpoints_exp5/.
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(roahd); library(parallel)
source("00_config.R")

# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_EXP          <- N_BASE                   # n = 50
TEMPLATES      <- "L1"                     # monotone
SAMP_GRID      <- c(5, 15, 25)
OBS_LEVELS     <- OBS_GRID                 # c(0.25, 0.50, 0.75)
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp5"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)

scenarios <- expand.grid(tmpl = TEMPLATES, samp = SAMP_GRID, obs = OBS_LEVELS,
                         stringsAsFactors = FALSE)
scenarios <- scenarios[order(scenarios$tmpl, scenarios$obs, scenarios$samp), ]
rownames(scenarios) <- NULL

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d scenarios x %d reps.\n\n", nrow(scenarios), N_SEEDS))

# --- One replication ----------------------------------------------------------
run_one_rep <- function(Lname, samp, obs, seed){
  set.seed(seed)
  Lf <- get(Lname)
  s <- tryCatch(
    sim_data(N_EXP, L = Lf, sigma_amp = samp, sigma_warp = SIGMA_WARP_BASE,
             sigma_error = 0, sigma_dist = 0, amean = 100, t = T_GRID, m = M_GRID,
             out = FALSE, visualization = FALSE),
    error = function(e) NULL)
  if (is.null(s)) return(NULL)
  Xc <- s$simdata; lam <- Lf(T_GRID)
  po <- tryCatch(make_pofd(s$simdata, observability = obs, ninterval = 2, pIncomplete = 1),
                 error = function(e) NULL)
  if (is.null(po)) return(NULL)
  
  a_hat  <- amp_mean_trend(po, T_GRID)
  a_true <- s$amat
  pick <- function(mat){
    d <- tryCatch(POIFD(po_to_list(mat, T_GRID), type = "MBD", t = T_GRID), error = function(e) NULL)
    if (is.null(d) || all(is.na(d))) NA_integer_ else which.max(d)
  }
  est <- function(k) if (is.na(k)) NA_real_ else supnorm_curve(Xc[k, ] / max(Xc[k, ]), lam)
  
  data.frame(
    tmpl = Lname, samp = samp, obs = obs, seed = seed,
    NormFirst_hat  = est(pick(sweep(po, 2, a_hat,  "/"))),
    SelectThenNorm = est(pick(po)),
    NormFirst_true = est(pick(sweep(po, 2, a_true, "/"))),
    stringsAsFactors = FALSE)
}

# --- Cluster setup ------------------------------------------------------------
cl <- makeCluster(N_CORES)
wd <- getwd()
clusterExport(cl, "wd", envir = environment())
clusterEvalQ(cl, { setwd(wd); library(fdaPOIFD); library(roahd); source("00_config.R") })
clusterExport(cl, c("N_EXP", "run_one_rep"), envir = environment())

# --- Main loop ----------------------------------------------------------------
all_rows <- list()
t_global <- proc.time()

for (s in seq_len(nrow(scenarios))){
  tm <- scenarios$tmpl[s]; sa <- scenarios$samp[s]; ob <- scenarios$obs[s]
  lab <- sprintf("%s_samp%02d_obs%.2f", tm, sa, ob)
  chk <- file.path(CHECKPOINT_DIR, sprintf("scenario_%02d.rds", s))
  
  if (file.exists(chk)){
    cat(sprintf("[%2d/%d] %s  -> checkpoint\n", s, nrow(scenarios), lab))
    all_rows <- c(all_rows, list(readRDS(chk))); next
  }
  
  cat(sprintf("[%2d/%d] %s  running %d reps...\n", s, nrow(scenarios), lab, N_SEEDS))
  t0 <- proc.time()
  seeds_s <- SEED_BASE + s * 1000L + (1:N_SEEDS)
  clusterExport(cl, c("tm", "sa", "ob"), envir = environment())
  reps <- parLapplyLB(cl, seeds_s, function(sd)
    run_one_rep(Lname = tm, samp = sa, obs = ob, seed = sd))
  df_s <- do.call(rbind, Filter(Negate(is.null), reps))
  
  saveRDS(df_s, chk)
  all_rows <- c(all_rows, list(df_s))
  cat(sprintf("        done in %.1f s.  %d valid reps.\n",
              (proc.time() - t0)[["elapsed"]], nrow(df_s)))
}

stopCluster(cl)
cat(sprintf("\nTotal time: %.1f min.\n", (proc.time() - t_global)[["elapsed"]] / 60))

rep_df <- do.call(rbind, all_rows); rownames(rep_df) <- NULL
saveRDS(rep_df, "exp5_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation: mean (sd) of each strategy per (tmpl, samp, obs)
#-------------------------------------------------------------------------------
agg <- do.call(rbind, lapply(split(rep_df, list(rep_df$tmpl, rep_df$samp, rep_df$obs), drop = TRUE),
                             function(d) data.frame(
                               tmpl = d$tmpl[1], samp = d$samp[1], obs = d$obs[1],
                               NF_hat_m  = mean(d$NormFirst_hat,  na.rm = TRUE), NF_hat_s  = sd(d$NormFirst_hat,  na.rm = TRUE),
                               STN_m     = mean(d$SelectThenNorm, na.rm = TRUE), STN_s     = sd(d$SelectThenNorm, na.rm = TRUE),
                               NF_true_m = mean(d$NormFirst_true, na.rm = TRUE), NF_true_s = sd(d$NormFirst_true, na.rm = TRUE),
                               stringsAsFactors = FALSE)))
agg <- agg[order(agg$tmpl, agg$obs, agg$samp), ]; rownames(agg) <- NULL

#-------------------------------------------------------------------------------
# Print, grouped by observability
#-------------------------------------------------------------------------------
for (tm in TEMPLATES){
  cat(sprintf("\n  Template %s\n  %s\n", tm, strrep("-", 80)))
  for (ob in OBS_LEVELS){
    cat(sprintf("  obs = %.2f\n", ob))
    sub <- agg[agg$tmpl == tm & agg$obs == ob, ]
    cat(sprintf("    %5s | %16s %16s | %16s\n",
                "s_amp", "NormFirst_hat", "SelectThenNorm", "NormFirst_true"))
    for (i in seq_len(nrow(sub)))
      cat(sprintf("    %5d | %7.5f +/- %.4f %7.5f +/- %.4f | %7.5f +/- %.4f\n",
                  sub$samp[i], sub$NF_hat_m[i], sub$NF_hat_s[i],
                  sub$STN_m[i], sub$STN_s[i], sub$NF_true_m[i], sub$NF_true_s[i]))
  }
}

write.csv(agg, "exp5_summary.csv", row.names = FALSE)
cat("\nSaved: exp5_summary.csv, exp5_results_raw.rds, checkpoints_exp5/.\n")
