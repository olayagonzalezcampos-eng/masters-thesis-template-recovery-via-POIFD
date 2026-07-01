#===============================================================================
# Full 80-row tables (sup-norm and MSE) for exp6b
# Reads exp6b_summary.csv
#===============================================================================

rm(list = ls())
agg <- read.csv("exp6b_summary.csv", stringsAsFactors = FALSE)
agg <- agg[order(agg$tmpl, agg$pinc, agg$out, agg$obs, agg$sw), ]

tmpl_tex <- function(x) ifelse(x == "L1", "$L_1$", "$L_2$")
pm       <- function(m, s) sprintf("$%.4f \\pm %.4f$", m, s)

# --- Sup-norm longtable -------------------------------------------------------
sup_cap <- paste(
  "Realizable template recovery, full results ($n = 100$, $100$ replicates,",
  "MBD depth). Mean $\\pm$ standard deviation over replicates of the",
  "supremum-norm error $\\|\\widehat{\\lambda} - \\lambda\\|_\\infty$ for POIFD on",
  "fragments and for FPCA reconstruction; \\emph{bench} is the complete-data",
  "benchmark and \\emph{theo} the theoretical sup-norm",
  "$\\|X_k - \\lambda\\|_\\infty$ of the complete curve POIFD selects;",
  "\\emph{FPfail} is the FPCA failure rate and \\emph{supp} the mean",
  "data-supported fraction. FPCA averages exclude failed replicates.")

sup_head <- paste("$\\lambda$ & $p_{\\mathrm{inc}}$ & out & obs &",
                  "$\\sigma_{\\mathrm{warp}}$ & POIFD & FPCA & bench & theo &",
                  "FPfail & supp \\\\")

sup_rows <- sprintf(
  "%s & $%.2f$ & $%d\\%%$ & $%.2f$ & $%.2f$ & %s & %s & $%.4f$ & $%.4f$ & $%.0f\\%%$ & $%.2f$ \\\\",
  tmpl_tex(agg$tmpl), agg$pinc, round(agg$out * 100), agg$obs, agg$sw,
  pm(agg$Sup_POIFD_m, agg$Sup_POIFD_s), pm(agg$Sup_FPCA_m, agg$Sup_FPCA_s),
  agg$Sup_bench_m, agg$Sup_POIFD_theo_m, agg$FPCA_fail_pct, agg$supp_frac_m)

sup_tex <- c(
  "\\begin{longtable}{ccccccccccc}",
  sprintf("\\caption{%s}\\label{tab:exp6b_sup_full}\\\\", sup_cap),
  "\\toprule", sup_head, "\\midrule \\endfirsthead",
  sprintf("\\multicolumn{11}{c}{\\tablename\\ \\thetable{} (continued)}\\\\"),
  "\\toprule", sup_head, "\\midrule \\endhead",
  "\\midrule \\endfoot", "\\bottomrule \\endlastfoot",
  sup_rows,
  "\\end{longtable}")
writeLines(sup_tex, "tab_exp6b_sup_full.tex")

# --- MSE longtable ------------------------------------------------------------
mse_cap <- paste(
  "Realizable template recovery, full results, mean squared error",
  "($n = 100$, $100$ replicates, MBD depth). Mean $\\pm$ standard deviation over",
  "replicates of the pointwise mean squared error of POIFD on fragments and of",
  "FPCA reconstruction; \\emph{bench} is the complete-data benchmark. FPCA",
  "averages exclude failed replicates. The error is averaged over the",
  "data-supported domain of each replicate.")

mse_head <- paste("$\\lambda$ & $p_{\\mathrm{inc}}$ & out & obs &",
                  "$\\sigma_{\\mathrm{warp}}$ & POIFD & FPCA & bench \\\\")

mse_rows <- sprintf(
  "%s & $%.2f$ & $%d\\%%$ & $%.2f$ & $%.2f$ & %s & %s & $%.4f$ \\\\",
  tmpl_tex(agg$tmpl), agg$pinc, round(agg$out * 100), agg$obs, agg$sw,
  pm(agg$MSE_POIFD_m, agg$MSE_POIFD_s), pm(agg$MSE_FPCA_m, agg$MSE_FPCA_s),
  agg$MSE_bench_m)

mse_tex <- c(
  "\\begin{longtable}{cccccccc}",
  sprintf("\\caption{%s}\\label{tab:exp6b_mse_full}\\\\", mse_cap),
  "\\toprule", mse_head, "\\midrule \\endfirsthead",
  sprintf("\\multicolumn{8}{c}{\\tablename\\ \\thetable{} (continued)}\\\\"),
  "\\toprule", mse_head, "\\midrule \\endhead",
  "\\midrule \\endfoot", "\\bottomrule \\endlastfoot",
  mse_rows,
  "\\end{longtable}")
writeLines(mse_tex, "tab_exp6b_mse_full.tex")

cat("\nSaved: tab_exp6b_sup_full.tex, tab_exp6b_mse_full.tex\n")