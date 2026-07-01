#===============================================================================
# Comparison of POIFD vs FPCA+depth using only the realizable estimates
#
#   Proposed method:
#     1. normalize every fragment by mean-trend interpolation
#     2. for a non-monotone template, monotonize the normalized fragments with
#        the naive operator T~ 
#     3. rank the processed fragments by POIFD and select k (index of the deepest)
#     4. lambda_hat = envelope reconstruction of the selected normalized,
#        non-monotonized fragment Y_k / A_hat_k
#
#   Competitor (reconstruct-then-rank):
#     1. reconstruct every fragment to a complete curve via FPCA (refund::fpca.sc,
#        a PACE-type reconstruction independent of depths
#     2. normalize each reconstruction by its supremum (which estimates A_i on
#        a complete curve) 
#     3. rank the normalized reconstructions by MBD and select k' (index of the deepest)
#     4. lambda_hat = that selected normalized reconstruction
#
# Two metrics: supremum norm and mean squared error.
# A complete-data benchmark (MBD on the n normalized complete curves) and the
# theoretical POIFD sup-norm (complete X_k / max, for the k selected by POIFD)
# are reported as references 
#
# Design:
#   templates  : L1 (monotone, MONOTONIZE = FALSE) and L2 (non-monotone,
#                MONOTONIZE = TRUE); NORMALIZE = TRUE for both.
#   sigma_warp : 0.5, 0.75, 1.0, 1.25, 1.5.  NOTE: sim_data switches the warping
#                generator at sigma_warp = 1 (closed form for <= 1, the slower
#                Dupuy-Loubes-Maza warps_DLM for > 1), so 1.25 and 1.5 use a
#                different, heavier mechanism and are not a smooth continuation.
#   amplitude  : amean = 100, sigma_amp = 25 (CV = 0.25 considerable, so mean-
#                trend normalization is the right choice)
#   obs        : 0.25, 0.50.   pIncomplete : 0.75, 1.00.   outliers : 0%, 10%.
#   n = 100 ; MBD depth ; N_SEEDS reps.
#
# Output: console tables; exp6b_summary.csv; exp6b_results_raw.rds;
#         checkpoints_exp6b/scenario_XX.rds.
#
# It is checkpointed per scenario and fully resumable: rerun to continue. 
#===============================================================================

rm(list = ls())
library(refund); library(roahd); library(fdaPOIFD); library(parallel)
source("00_config.R")    


# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_EXP          <- 100                       # n = 100 curves 
AMEAN          <- 100                       # mean amplitude
SIGMA_AMP      <- 25                        # considerable amplitude (CV = 0.25)
DEPTH          <- "MBD"
TEMPLATES      <- c("L1", "L2")
SIGMA_WARP_GRID<- c(0.5, 0.75, 1.0, 1.25, 1.5)
OBS_LEVELS     <- c(0.25, 0.50)
PINC_LEVELS    <- c(0.75, 1.00)
OUT_LEVELS     <- c(0.00, 0.10)
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp6b"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)

# normalize is on for both templates (amplitude is considerable)
# monotonize is on only for the non-monotone template
METHOD_CFG <- list(
  L1 = list(normalize = TRUE, monotonize = FALSE),
  L2 = list(normalize = TRUE, monotonize = TRUE)
)

scenarios <- expand.grid(tmpl = TEMPLATES, sw = SIGMA_WARP_GRID, obs = OBS_LEVELS,
                         pinc = PINC_LEVELS, out = OUT_LEVELS,
                         stringsAsFactors = FALSE)
scenarios <- scenarios[order(scenarios$tmpl, scenarios$pinc, scenarios$out,
                             scenarios$obs, scenarios$sw), ]
rownames(scenarios) <- NULL

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d scenarios x %d reps.\n\n", nrow(scenarios), N_SEEDS))

# --- Naive fragment monotonization ---
monot_fragment <- function(col){
  obs <- which(!is.na(col))
  if (length(obs) >= 1) col[obs] <- monot(col[obs])
  col
}

# Rescale a complete curve so that its maximum is 1 
to_max1 <- function(v){ mx <- max(v, na.rm = TRUE); if (is.finite(mx) && mx != 0) v / mx else v }

# Envelope-reconstruct only the selected curve k.
# recon_envelope reconstructs every incomplete curve, which dominates the runtime.
# here k is moved to column 1 and reconstructed alone via id_recons = 1 (the one
# index the package does not break), with the rest of the sample as donors. The
# reconstruction of a curve is invariant to the column order of the donors, so the
# result equals recon_envelope(curves, x)[, k]. 
recon_one <- function(curves, x, k){
  curves <- as.matrix(curves)
  if (!anyNA(curves[, k])) return(as.numeric(curves[, k]))
  ord <- c(k, setdiff(seq_len(ncol(curves)), k))      
  cr  <- curves[, ord, drop = FALSE]
  rownames(cr) <- as.character(x)
  colnames(cr) <- paste0("curve_", seq_len(ncol(cr)))
  rec <- tryCatch(as.matrix(fdaPOIFD::depthbasedreconstructionPOFD(cr, id_recons = 1)),
                  error = function(e) NULL)
  if (is.null(rec) || ncol(rec) < 1)                    
    return(as.numeric(recon_envelope(curves, x)[, k]))  
  as.numeric(rec[, 1])    # may be NaN where the whole sample is unobserved (cov = 0)
}

# --- One Monte Carlo replication ----------------------------------------------
run_one_rep <- function(Lname, sw, obs, pinc, out_prop, seed){
  set.seed(seed)
  Lf  <- get(Lname)
  lam <- Lf(T_GRID)
  cfg <- METHOD_CFG[[Lname]]
  L_out <- if (out_prop > 0) make_outlier_fun(Lf, T_GRID) else NULL
  
  sim <- tryCatch(
    sim_data(N_EXP, L = Lf, sigma_amp = SIGMA_AMP, sigma_warp = sw,
             sigma_error = 0, sigma_dist = 0, amean = AMEAN, t = T_GRID, m = M_GRID,
             out = (out_prop > 0), L_out1 = L_out, out_prop = out_prop,
             visualization = FALSE),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  Xc <- sim$simdata                                   
  
  po <- tryCatch(make_pofd(Xc, observability = obs, ninterval = 2,
                           pIncomplete = pinc),
                 error = function(e) NULL)             
  if (is.null(po)) return(NULL)
  cn <- colnames(po)
  
  # Where the whole sample is unobserved (cov = 0) lambda is not identifiable, 
  # so every metric below is evaluated on the data-supported domain (time points  
  # observed by at least one curve) for all methods. 
  support <- rowSums(!is.na(po)) > 0
  
  #--- Proposed method: normalize -> (monotonize for ranking) -> POIFD -> deepest curve
  a_hat  <- if (cfg$normalize) amp_mean_trend(po, T_GRID) else rep(1, ncol(po))
  src    <- if (cfg$normalize) sweep(po, 2, a_hat, "/") else po   # normalized fragments
  rank_in <- src
  if (cfg$monotonize) rank_in <- apply(src, 2, monot_fragment)
  colnames(rank_in) <- cn
  
  k <- tryCatch({
    d <- POIFD(rank_in, type = DEPTH)                 
    d <- d[cn]                                        
    unname(which.max(d))
  }, error = function(e) NA_integer_)
  
  if (is.na(k)) { sup_po <- mse_po <- sup_po_theo <- NA_real_ }
  else {
    ehat <- tryCatch(recon_one(src, T_GRID, k), error = function(e) NA_real_)
    if (length(ehat) == 1L && is.na(ehat)) { sup_po <- mse_po <- NA_real_ }
    else {
      ehat   <- to_max1(ehat)
      sup_po <- supnorm_curve(ehat[support], lam[support])
      mse_po <- mse_curve(ehat[support], lam[support])
    }
    sup_po_theo <- supnorm_curve(to_max1(Xc[k, ])[support], lam[support])
  }
  
  #--- Competitor: FPCA reconstruct -> normalize -> MBD -> deepest curve
  Y_G <- tryCatch(suppressWarnings(fpca.sc(Y = t(po))$Yhat), error = function(e) NULL)
  fpca_failed <- is.null(Y_G) || any(!is.finite(Y_G))
  if (fpca_failed) { sup_fp <- mse_fp <- NA_real_ }
  else {
    Y_norm <- Y_G / apply(Y_G, 1, max)                
    kfp <- tryCatch(which.max(roahd::MBD(roahd::fData(T_GRID, Y_norm))),
                    error = function(e) NA_integer_)
    if (is.na(kfp)) { sup_fp <- mse_fp <- NA_real_; fpca_failed <- TRUE }
    else {
      efp    <- to_max1(as.numeric(Y_norm[kfp, ]))
      sup_fp <- supnorm_curve(efp[support], lam[support])
      mse_fp <- mse_curve(efp[support], lam[support])
    }
  }
  
  #--- Complete-data benchmark: MBD on the n normalized complete curves
  Xc_norm <- Xc / apply(Xc, 1, max)                   
  kc <- tryCatch(which.max(roahd::MBD(roahd::fData(T_GRID, Xc_norm))),
                 error = function(e) NA_integer_)
  if (is.na(kc)) { sup_b <- mse_b <- NA_real_ }
  else {
    eb    <- as.numeric(Xc_norm[kc, ])                
    sup_b <- supnorm_curve(eb[support], lam[support])
    mse_b <- mse_curve(eb[support], lam[support])
  }
  
  data.frame(
    tmpl = Lname, sw = sw, obs = obs, pinc = pinc, out = out_prop, seed = seed,
    Sup_POIFD = sup_po, MSE_POIFD = mse_po,
    Sup_FPCA  = sup_fp, MSE_FPCA  = mse_fp,
    Sup_bench = sup_b,  MSE_bench = mse_b,
    Sup_POIFD_theo = sup_po_theo,
    FPCA_fail = as.numeric(fpca_failed),
    supp_frac = mean(support),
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
clusterExport(cl, c("N_EXP", "AMEAN", "SIGMA_AMP", "DEPTH", "METHOD_CFG",
                    "monot_fragment", "to_max1", "recon_one", "run_one_rep"),
              envir = environment())

# --- Main loop: sequential over scenarios (checkpoint), parallel over reps -----
all_rows <- list()
t_global <- proc.time()

for (s in seq_len(nrow(scenarios))){
  tm <- scenarios$tmpl[s]; sw <- scenarios$sw[s]; ob <- scenarios$obs[s]
  pc <- scenarios$pinc[s]; op <- scenarios$out[s]
  lab <- sprintf("%s sw=%.2f obs=%.2f pInc=%.2f out=%2.0f%%",
                 tm, sw, ob, pc, op * 100)
  chk <- file.path(CHECKPOINT_DIR, sprintf("scenario_%02d.rds", s))
  
  if (file.exists(chk)){
    cat(sprintf("[%2d/%d] %s  -> checkpoint\n", s, nrow(scenarios), lab))
    all_rows <- c(all_rows, list(readRDS(chk))); next
  }
  
  cat(sprintf("[%2d/%d] %s  running %d reps...\n", s, nrow(scenarios), lab, N_SEEDS))
  t0 <- proc.time()
  seeds_s <- SEED_BASE + s * 1000L + (1:N_SEEDS)       # resolved on the master
  clusterExport(cl, c("tm", "sw", "ob", "pc", "op"), envir = environment())
  reps <- parLapplyLB(cl, seeds_s, function(sd)
    run_one_rep(Lname = tm, sw = sw, obs = ob, pinc = pc, out_prop = op, seed = sd))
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
saveRDS(rep_df, "exp6b_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation: mean (sd) of each metric per scenario. FPCA averages over its
# non-failed replicates only
#-------------------------------------------------------------------------------
key <- list(rep_df$tmpl, rep_df$pinc, rep_df$out, rep_df$obs, rep_df$sw)
agg <- do.call(rbind, lapply(split(rep_df, key, drop = TRUE), function(d) data.frame(
  tmpl = d$tmpl[1], pinc = d$pinc[1], out = d$out[1], obs = d$obs[1], sw = d$sw[1],
  Sup_POIFD_m = mean(d$Sup_POIFD, na.rm = TRUE), Sup_POIFD_s = sd(d$Sup_POIFD, na.rm = TRUE),
  Sup_FPCA_m  = mean(d$Sup_FPCA,  na.rm = TRUE), Sup_FPCA_s  = sd(d$Sup_FPCA,  na.rm = TRUE),
  Sup_bench_m = mean(d$Sup_bench, na.rm = TRUE),
  MSE_POIFD_m = mean(d$MSE_POIFD, na.rm = TRUE), MSE_POIFD_s = sd(d$MSE_POIFD, na.rm = TRUE),
  MSE_FPCA_m  = mean(d$MSE_FPCA,  na.rm = TRUE), MSE_FPCA_s  = sd(d$MSE_FPCA,  na.rm = TRUE),
  MSE_bench_m = mean(d$MSE_bench, na.rm = TRUE),
  Sup_POIFD_theo_m = mean(d$Sup_POIFD_theo, na.rm = TRUE),
  FPCA_fail_pct = mean(d$FPCA_fail, na.rm = TRUE) * 100,
  supp_frac_m = mean(d$supp_frac, na.rm = TRUE),
  stringsAsFactors = FALSE)))
agg <- agg[order(agg$tmpl, agg$pinc, agg$out, agg$obs, agg$sw), ]
rownames(agg) <- NULL

#-------------------------------------------------------------------------------
# Print: one sup-norm block and one MSE block per (template, pIncomplete).
#-------------------------------------------------------------------------------
for (tm in TEMPLATES) for (pc in PINC_LEVELS){
  sub <- agg[agg$tmpl == tm & agg$pinc == pc, ]
  if (nrow(sub) == 0) next
  cat(sprintf("\n  Template %s   pIncomplete = %.2f %s\n", tm, pc,
              if (pc == 1) "(no curve fully observed)" else "(25% fully observed)"))
  cat(sprintf("  %s\n", strrep("-", 96)))
  
  cat("  Sup-norm  ||lambda_hat - lambda||_inf (lower = better)\n")
  cat(sprintf("  %4s %4s %5s | %15s %15s | %7s | %7s | %6s | %5s\n",
              "out", "obs", "swarp", "POIFD(m+/-sd)", "FPCA(m+/-sd)",
              "bench", "theoPOI", "FPfail", "supp"))
  for (i in seq_len(nrow(sub)))
    cat(sprintf("  %3.0f%% %.2f %5.2f | %6.4f +/- %.4f %6.4f +/- %.4f | %7.4f | %7.4f | %5.0f%% | %5.2f\n",
                sub$out[i]*100, sub$obs[i], sub$sw[i],
                sub$Sup_POIFD_m[i], sub$Sup_POIFD_s[i],
                sub$Sup_FPCA_m[i],  sub$Sup_FPCA_s[i],
                sub$Sup_bench_m[i], sub$Sup_POIFD_theo_m[i], sub$FPCA_fail_pct[i],
                sub$supp_frac_m[i]))
  
  cat("  MSE  mean_t (lambda_hat - lambda)^2 (lower = better)\n")
  cat(sprintf("  %4s %4s %5s | %15s %15s | %7s\n",
              "out", "obs", "swarp", "POIFD(m+/-sd)", "FPCA(m+/-sd)", "bench"))
  for (i in seq_len(nrow(sub)))
    cat(sprintf("  %3.0f%% %.2f %5.2f | %6.4f +/- %.4f %6.4f +/- %.4f | %7.4f\n",
                sub$out[i]*100, sub$obs[i], sub$sw[i],
                sub$MSE_POIFD_m[i], sub$MSE_POIFD_s[i],
                sub$MSE_FPCA_m[i],  sub$MSE_FPCA_s[i], sub$MSE_bench_m[i]))
}

write.csv(agg, "exp6b_summary.csv", row.names = FALSE)
cat("\nSaved: exp6b_summary.csv, exp6b_results_raw.rds, checkpoints_exp6b/.\n")