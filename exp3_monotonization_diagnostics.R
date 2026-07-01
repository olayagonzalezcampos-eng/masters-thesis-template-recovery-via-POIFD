#===============================================================================
# Experiment 3
#
# Objective 3: does monotonizing the observed fragments before computing depths
# yield a better estimate of a non-monotone lambda (= L2) than not monotonizing?
#
# Three rankings, and all depths are MBD-based POIFD.
#   No_T     : rank raw  X_i|_{O_i}     (do not monotonize)
#   T_prac   : rank  T~(X_i|_{O_i}) = monot(observed values)   (monotonize the fragments: the naive, computable approximation)
#   Oracle_T : rank  T(X_i)|_{O_i} = monot(complete)[O_i] (the Corollary's target; unobservable)
#
# Diagnostics:
#   CommGap : mean_i || T~(X_i|_{O_i}) - T(X_i)|_{O_i} ||_inf, the naive-
#             approximation error 
#   Spearman(., Oracle_T) and argmax agreement for No_T and T_prac: how well each
#             reconstruction-free ranking reproduces the oracle ranking.
#   Straddle : POIFD-weighted measure of the set of t where the support of P_{H,t}
#              contains a local extremum of lambda (region where monotonization actually matters)
#
# Design: classical time warping model, lambda = L2, no amplitude (sigma_amp=0, amean=1);
#         sigma_warp in {0.2,0.4,0.6,0.8,1.0}; obs in OBS_GRID; n = N_BASE (50);
#         pIncomplete=1; MBD depth; N_SEEDS reps.
#
# Output: console table; exp3_summary.csv; exp3_results_raw.rds; checkpoints_exp3/.
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(roahd); library(parallel); library(ggplot2)
source("00_config.R")     # core + metrics 

# --- Design -------------------------------------------------------------------
N_SEEDS        <- 100
N_EXP          <- N_BASE                  # n = 50
SW_GRID        <- c(0.2, 0.4, 0.6, 0.8, 1.0)
OBS_LEVELS     <- OBS_GRID                # c(0.25, 0.50, 0.75)
N_CORES        <- max(1, detectCores() - 1)
CHECKPOINT_DIR <- "checkpoints_exp3"
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)

# --- Template-dependent constants ---------------------------------------------
LAMBDA   <- L2(T_GRID)
dLAM     <- diff(LAMBDA)
EXT_LOCS <- T_GRID[which(dLAM[-1] * dLAM[-length(dLAM)] < 0) + 1]   # local extrema of L2

scenarios <- expand.grid(sw = SW_GRID, obs = OBS_LEVELS, stringsAsFactors = FALSE)
scenarios <- scenarios[order(scenarios$obs, scenarios$sw), ]; rownames(scenarios) <- NULL

cat(sprintf("Detected %d cores; using %d workers.\n", detectCores(), N_CORES))
cat(sprintf("%d scenarios x %d reps.  L2 extrema at t = %s\n\n",
            nrow(scenarios), N_SEEDS, paste(round(EXT_LOCS, 3), collapse = ", ")))

# --- POIFD-weighted straddle-set measure. H is m x n (rows = time, cols = curves)
straddle_measure <- function(H, qn){
  lo  <- apply(H, 1, quantile, probs = 0.05, na.rm = TRUE)
  hi  <- apply(H, 1, quantile, probs = 0.95, na.rm = TRUE)
  inS <- mapply(function(l, h) any(EXT_LOCS >= l & EXT_LOCS <= h), lo, hi)
  sum(qn * inS) / sum(qn)
}

# --- One replication ----------------------------------------------------------
run_one_rep <- function(sw, obs, seed){
  set.seed(seed)
  s <- tryCatch(
    sim_data(N_EXP, L = L2, sigma_amp = 0, sigma_warp = sw, sigma_error = 0,
             sigma_dist = 0, amean = 1, t = T_GRID, m = M_GRID,
             out = FALSE, visualization = FALSE),
    error = function(e) NULL)
  if (is.null(s)) return(NULL)
  Xc <- s$simdata; H <- t(s$hmat)
  po <- tryCatch(make_pofd(s$simdata, observability = obs, ninterval = 2, pIncomplete = 1),
                 error = function(e) NULL)
  if (is.null(po)) return(NULL)
  qn <- rowMeans(!is.na(po))
  
  # Build the two monotonized fragment matrices on the SAME mask as po
  prac <- po; orc <- po
  for (i in 1:N_EXP){
    oi <- which(!is.na(po[, i]))
    prac[oi, i] <- monot(po[oi, i])        # T~(X_i|_{O_i}): monotonize the fragment
    orc[oi, i]  <- monot(Xc[i, ])[oi]      # T(X_i)|_{O_i}: monotonize complete, restrict
  }
  
  d_raw  <- tryCatch(POIFD(po_to_list(po,   T_GRID), type = "MBD", t = T_GRID), error = function(e) NULL)
  d_prac <- tryCatch(POIFD(po_to_list(prac, T_GRID), type = "MBD", t = T_GRID), error = function(e) NULL)
  d_orc  <- tryCatch(POIFD(po_to_list(orc,  T_GRID), type = "MBD", t = T_GRID), error = function(e) NULL)
  if (is.null(d_raw) || is.null(d_prac) || is.null(d_orc)) return(NULL)
  
  # Naive-approximation gap: || T~(X_i|O) - T(X_i)|O ||_inf, averaged over curves
  gap <- mean(sapply(1:N_EXP, function(i){
    oi <- which(!is.na(po[, i])); max(abs(prac[oi, i] - orc[oi, i]))
  }), na.rm = TRUE)
  
  sup <- function(d) supnorm_curve(Xc[which.max(d), ], LAMBDA)
  data.frame(
    sw = sw, obs = obs, seed = seed,
    Sup_NoT    = sup(d_raw),
    Sup_Tprac  = sup(d_prac),
    Sup_Oracle = sup(d_orc),
    Spear_prac_orc = suppressWarnings(cor(d_prac, d_orc, method = "spearman")),
    Spear_raw_orc  = suppressWarnings(cor(d_raw,  d_orc, method = "spearman")),
    SameMax_prac   = as.numeric(which.max(d_prac) == which.max(d_orc)),
    SameMax_raw    = as.numeric(which.max(d_raw)  == which.max(d_orc)),
    CommGap        = gap,
    Straddle       = straddle_measure(H, qn),
    stringsAsFactors = FALSE)
}

# --- Cluster setup ------------------------------------------------------------
cl <- makeCluster(N_CORES)
wd <- getwd()
clusterExport(cl, "wd", envir = environment())
clusterEvalQ(cl, { setwd(wd); library(fdaPOIFD); library(roahd); source("00_config.R") })
clusterExport(cl, c("N_EXP", "LAMBDA", "EXT_LOCS", "straddle_measure", "run_one_rep"),
              envir = environment())

# --- Main loop ----------------------------------------------------------------
all_sc <- list(); t_global <- proc.time()

for (s in seq_len(nrow(scenarios))){
  sw <- scenarios$sw[s]; ob <- scenarios$obs[s]
  lab <- sprintf("sw%.1f_obs%.2f", sw, ob)
  chk <- file.path(CHECKPOINT_DIR, sprintf("scenario_%02d.rds", s))
  
  if (file.exists(chk)){
    cat(sprintf("[%2d/%d] %s  -> checkpoint\n", s, nrow(scenarios), lab))
    all_sc <- c(all_sc, list(readRDS(chk))); next
  }
  
  cat(sprintf("[%2d/%d] %s  running %d reps...\n", s, nrow(scenarios), lab, N_SEEDS))
  t0 <- proc.time()
  seeds_s <- SEED_BASE + s * 1000L + (1:N_SEEDS)
  clusterExport(cl, c("sw", "ob"), envir = environment())
  res <- parLapplyLB(cl, seeds_s, function(sd) run_one_rep(sw = sw, obs = ob, seed = sd))
  sc_s <- do.call(rbind, Filter(Negate(is.null), res))
  
  saveRDS(sc_s, chk)
  all_sc <- c(all_sc, list(sc_s))
  cat(sprintf("        done in %.1f s.  %d valid reps.\n",
              (proc.time() - t0)[["elapsed"]], nrow(sc_s)))
}

stopCluster(cl)
cat(sprintf("\nTotal time: %.1f min.\n", (proc.time() - t_global)[["elapsed"]] / 60))

rep_df <- do.call(rbind, all_sc); rownames(rep_df) <- NULL
saveRDS(rep_df, "exp3_results_raw.rds")

#-------------------------------------------------------------------------------
# Aggregation per (sw, obs)
#-------------------------------------------------------------------------------
agg <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(k){
  sw <- scenarios$sw[k]; ob <- scenarios$obs[k]
  sub <- rep_df[rep_df$sw == sw & rep_df$obs == ob, ]
  data.frame(
    sw = sw, obs = ob,
    Straddle   = mean(sub$Straddle,       na.rm = TRUE),
    CommGap    = mean(sub$CommGap,        na.rm = TRUE),
    Sup_NoT    = mean(sub$Sup_NoT,        na.rm = TRUE),
    Sup_Tprac  = mean(sub$Sup_Tprac,      na.rm = TRUE),
    Sup_Oracle = mean(sub$Sup_Oracle,     na.rm = TRUE),
    Spear_prac = mean(sub$Spear_prac_orc, na.rm = TRUE),
    Spear_raw  = mean(sub$Spear_raw_orc,  na.rm = TRUE),
    SameMax_pr = mean(sub$SameMax_prac,   na.rm = TRUE),
    SameMax_rw = mean(sub$SameMax_raw,    na.rm = TRUE),
    stringsAsFactors = FALSE)
}))
agg <- agg[order(agg$obs, agg$sw), ]; rownames(agg) <- NULL

#-------------------------------------------------------------------------------
# Print, grouped by observability
#-------------------------------------------------------------------------------
for (ob in OBS_LEVELS){
  cat(sprintf("\n  observability = %.2f\n  %s\n", ob, strrep("-", 78)))
  sub <- agg[agg$obs == ob, ]
  cat(sprintf("  %5s | %8s %8s | %8s %8s %8s | %7s %7s\n",
              "sigwp", "Straddle", "CommGap", "Sup.NoT", "Sup.Tpr", "Sup.Orc",
              "Sp.pr", "Sp.raw"))
  for (i in seq_len(nrow(sub)))
    cat(sprintf("  %5.1f | %8.4f %8.4f | %8.5f %8.5f %8.5f | %7.4f %7.4f\n",
                sub$sw[i], sub$Straddle[i], sub$CommGap[i],
                sub$Sup_NoT[i], sub$Sup_Tprac[i], sub$Sup_Oracle[i],
                sub$Spear_prac[i], sub$Spear_raw[i]))
}

#-------------------------------------------------------------------------------
# Diagnostic plot: Sup vs phase, by observability (Tprac vs NoT vs Oracle)
#-------------------------------------------------------------------------------
plot_df <- reshape(agg[, c("sw", "obs", "Sup_NoT", "Sup_Tprac", "Sup_Oracle")],
                   varying = c("Sup_NoT", "Sup_Tprac", "Sup_Oracle"),
                   v.names = "sup", timevar = "Ranking",
                   times = c("No_T", "T_prac", "Oracle_T"), direction = "long")
plot_df$Ranking <- factor(plot_df$Ranking, levels = c("Oracle_T", "T_prac", "No_T"))
plot_df$obs_lab <- factor(sprintf("obs == %.2f", plot_df$obs))

p <- ggplot(plot_df, aes(x = sw, y = sup, color = Ranking, group = Ranking)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_color_manual(values = c(Oracle_T = ggcolors[3],
                                T_prac   = ggcolors[2],
                                No_T     = ggcolors[4])) +
  labs(title = expression("Monotonizing the fragment vs not (non-monotone " * lambda * " = L2)"),
       subtitle = sprintf("Mean ||X_k - lambda||_inf vs phase; n = %d, %d reps/scenario",
                          N_EXP, N_SEEDS),
       x = expression(sigma[warp]), y = "Mean sup-norm") +
  theme_minimal(base_size = 10) + theme(legend.position = "right")
print(p)

write.csv(agg, "exp3_summary.csv", row.names = FALSE)
cat("\nSaved: exp3_summary.csv, exp3_results_raw.rds, checkpoints_exp3/.\n")

