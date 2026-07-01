#===============================================================================
# Per-replicate boxplots (full Monte Carlo distribution)
# Run after exp4 and exp6.
#
#   Figure                             Objective
#   boxplots_exp4_amplitude_rmse.pdf   objective 4
#   boxplots_exp6_recon_spearman.pdf   objective 6
#   boxplots_exp6_recon_supnorm.pdf    objective 6
#===============================================================================

rm(list = ls())
library(ggplot2); library(gridExtra)
source("00_config.R")

cb_blue <- "#0072B2"; cb_green <- "#009E73"; cb_vermillion <- "#D55E00"

out_label  <- function(o) ifelse(o > 0, sprintf("%.0f%% outliers", o * 100), "no outliers")
pinc_label <- function(p) ifelse(p >= 1, "no complete curves",
                                 sprintf("%.0f%% complete curves", (1 - p) * 100))

#-------------------------------------------------------------------------------
# Objective 4 (exp4) — amplitude-estimator accuracy. 13 methods on the y-axis,
# ordered by average rank (best on top)
#-------------------------------------------------------------------------------
e4 <- readRDS("exp4_results_raw.rds")
e4_long <- do.call(rbind, lapply(e4, function(sc){
  mat <- sc$rmse                                   # reps x 13, colnames = methods
  data.frame(sigma_amp = sc$sigma_amp, obs = sc$obs,
             method = rep(colnames(mat), each = nrow(mat)),
             rmse = as.vector(mat), stringsAsFactors = FALSE)
}))

# Display names
disp <- c(MeanTrend = "Mean-trend", MedianTrend = "Median-trend",
          Spline_Recon = "Spline reconstruction", Adaptive_Mult = "Adaptive mult.",
          Envelope = "Envelope-based", Integral_Mult = "Integral-scaled",
          Naive_Max = "Naive normalization", Quantile_095 = "Quantile ratio",
          Iterative_Integral = "Iterative integral", Iterative_Median = "Iterative median",
          Integral_Ratios = "Integral ratio", Pairwise_Ratios = "Pairwise ratio",
          LogLS_Consensus = "Log-LS consensus")

# Order rows by average rank. ties broken by overall mean RMSE.
sc_mean <- aggregate(rmse ~ method + sigma_amp + obs, e4_long, mean)
sc_mean$rk <- ave(sc_mean$rmse, sc_mean$sigma_amp, sc_mean$obs,
                  FUN = function(z) rank(z, ties.method = "average"))
avg_rank  <- tapply(sc_mean$rk,   sc_mean$method, mean)
mean_rmse <- tapply(e4_long$rmse, e4_long$method, mean, na.rm = TRUE)
ord <- names(avg_rank)[order(avg_rank, mean_rmse[names(avg_rank)])]

e4_long$method    <- factor(e4_long$method, levels = ord)
e4_long$sigma_lab <- factor(sprintf("sigma[amp]==%d", e4_long$sigma_amp),
                            levels = sprintf("sigma[amp]==%d", sort(unique(e4_long$sigma_amp))))
e4_long$obs_lab   <- factor(sprintf("observability == %.2f", e4_long$obs))

p_e4 <- ggplot(e4_long, aes(x = method, y = rmse)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.35, fill = cb_blue, alpha = 0.75) +
  facet_grid(sigma_lab ~ obs_lab,
             labeller = labeller(sigma_lab = label_parsed, obs_lab = label_parsed)) +
  coord_flip() +
  scale_x_discrete(limits = rev(ord), labels = disp) +
  labs(title = "Objective 4: accuracy of amplitude (normalization) estimators",
       subtitle = "RMSE on the common mean-1 scale (lower is better); methods ordered by average rank",
       x = NULL, y = "RMSE  (mean-1 scale)") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 11),
        axis.text.y  = element_text(size = 12),
        axis.text.x  = element_text(size = 11),
        strip.text   = element_text(size = 13),
        panel.spacing = unit(0.7, "lines"))
ggsave("boxplots_exp4_amplitude_rmse.pdf", p_e4, width = 10, height = 9.5, device = cairo_pdf)

#-------------------------------------------------------------------------------
# Objective 6 (exp6) — direct POIFD vs reconstruct-then-depth.
#-------------------------------------------------------------------------------
e6 <- readRDS("exp6_results_raw.rds")
mk_facets <- function(d){
  d$obs_f    <- factor(d$obs)
  d$out_lab  <- factor(out_label(d$out),   levels = out_label(sort(unique(d$out))))
  d$pinc_lab <- factor(pinc_label(d$pinc), levels = pinc_label(sort(unique(d$pinc))))
  d
}

# (a) ranking fidelity: Spearman with the complete-data depth ranking
e6_sp <- mk_facets(rbind(
  data.frame(pinc = e6$pinc, obs = e6$obs, out = e6$out, method = "POIFD (direct)",          spearman = e6$Spear_POIFD),
  data.frame(pinc = e6$pinc, obs = e6$obs, out = e6$out, method = "FPCA reconstruction + MBD", spearman = e6$Spear_FPCA)))
e6_sp$method <- factor(e6_sp$method, levels = c("POIFD (direct)", "FPCA reconstruction + MBD"))

p_sp <- ggplot(e6_sp, aes(x = obs_f, y = spearman, fill = method)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3, position = position_dodge(0.8)) +
  facet_grid(pinc_lab ~ out_lab) +
  scale_fill_manual(values = c("POIFD (direct)" = cb_blue,
                               "FPCA reconstruction + MBD" = cb_vermillion)) +
  labs(title = "Objective 6: direct POIFD vs reconstruct-then-depth (ranking fidelity)",
       subtitle = "Spearman correlation with the complete-data ranking (higher is better)",
       x = "observability", y = "Spearman", fill = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")

fpca_n <- aggregate(spearman ~ obs_f + pinc_lab + out_lab,
                    data = subset(e6_sp, method == "FPCA reconstruction + MBD"),
                    FUN = function(z) sum(is.finite(z)))
names(fpca_n)[ncol(fpca_n)] <- "n_ok"
p_sp <- p_sp +
  geom_text(data = fpca_n, aes(x = obs_f, y = -Inf, label = paste0("FPCA ok: ", n_ok)),
            inherit.aes = FALSE, vjust = -0.6, size = 2, colour = "grey40")
ggsave("boxplots_exp6_recon_spearman.pdf", p_sp, width = 9, height = 6.5, device = cairo_pdf)

# (b) recovery of lambda: sup-norm of the selected curve
e6_su <- mk_facets(rbind(
  data.frame(pinc = e6$pinc, obs = e6$obs, out = e6$out, method = "POIFD (direct)",           sup = e6$Sup_POIFD),
  data.frame(pinc = e6$pinc, obs = e6$obs, out = e6$out, method = "FPCA reconstruction + MBD",  sup = e6$Sup_FPCA),
  data.frame(pinc = e6$pinc, obs = e6$obs, out = e6$out, method = "complete data (benchmark)",  sup = e6$Sup_Gold)))
e6_su$method <- factor(e6_su$method,
                       levels = c("POIFD (direct)", "FPCA reconstruction + MBD", "complete data (benchmark)"))

p_su <- ggplot(e6_su, aes(x = obs_f, y = sup, fill = method)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, position = position_dodge(0.8)) +
  facet_grid(pinc_lab ~ out_lab) +
  scale_fill_manual(values = c("POIFD (direct)" = cb_blue,
                               "FPCA reconstruction + MBD" = cb_vermillion,
                               "complete data (benchmark)" = "grey65")) +
  labs(title = "Objective 6: direct POIFD vs reconstruct-then-depth (recovery of the template)",
       subtitle = expression(paste("sup-norm error  ", "||", X[k] - lambda, "||"[infinity],
                                   "  of the selected curve (lower is better)")),
       x = "observability", y = expression(paste("||", X[k] - lambda, "||"[infinity])), fill = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
fpca_n_su <- aggregate(sup ~ obs_f + pinc_lab + out_lab,
                       data = subset(e6_su, method == "FPCA reconstruction + MBD"),
                       FUN = function(z) sum(is.finite(z)))
names(fpca_n_su)[ncol(fpca_n_su)] <- "n_ok"
p_su <- p_su +
  geom_text(data = fpca_n_su, aes(x = obs_f, y = -Inf, label = paste0("FPCA ok: ", n_ok)),
            inherit.aes = FALSE, vjust = -0.6, size = 2, colour = "grey40")
ggsave("boxplots_exp6_recon_supnorm.pdf", p_su, width = 9, height = 6.5, device = cairo_pdf)

cat("Saved: boxplots_exp4_amplitude_rmse.pdf, boxplots_exp6_recon_spearman.pdf,",
    "boxplots_exp6_recon_supnorm.pdf\n")