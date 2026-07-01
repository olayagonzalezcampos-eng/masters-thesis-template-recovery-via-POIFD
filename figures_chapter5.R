#===============================================================================
# Chapter 5 figures from the saved *_results_raw.rds.
# Run after exp1, exp2, exp3, exp5
#
#   Figure                                Objective
#   fig_exp1_consistency.pdf              objective 1
#   fig_exp2_consistency_nonmonotone.pdf  objective 2
#   fig_exp3_monotonize_fragment.pdf      objective 3
#   fig_exp3_approx_gap.pdf               objective 3
#   fig_exp5_step_order.pdf               objective 5
#   fig_exp5_step_order_means.pdf         objective 5
#===============================================================================

rm(list = ls())
library(ggplot2)
source("00_config.R")     

# --- Colourblind-safe palette------------------------------------
cb_blue <- "#0072B2"; cb_green <- "#009E73"; cb_vermillion <- "#D55E00"
cb_grey <- "grey55"
obs_ramp <- c("#9ECAE1", "#4292C6", "#08519C")   

theme_ch5 <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"))

ylab_sup_log <- expression(paste("mean  ", "||", X[k] - lambda, "||"[infinity], "   (log scale)"))
ylab_sup     <- expression(paste("mean  ", "||", X[k] - lambda, "||"[infinity]))
xlab_n       <- "sample size  n   (log scale)"
xlab_sw      <- expression(paste("phase variability   ", sigma[warp]))
xlab_sa      <- expression(paste("amplitude variability   ", sigma[amp]))

est_labs <- c("complete curves (benchmark)",
              "deepest fragment (true curve)")
est_cols <- setNames(c(cb_green, cb_blue), est_labs)
est_shp  <- setNames(c(16, 17), est_labs)

#-------------------------------------------------------------------------------
# Objective 1 (exp1) — main consistency, monotone L1
#-------------------------------------------------------------------------------
e1 <- readRDS("exp1_results_raw.rds")
e1_agg <- aggregate(cbind(Complete_sup, PO_oracle_sup) ~ n + obs,
                    data = e1, FUN = mean, na.rm = TRUE)
e1_long <- reshape(e1_agg, varying = c("Complete_sup", "PO_oracle_sup"),
                   v.names = "sup", timevar = "estimator", times = est_labs,
                   direction = "long")
e1_long$estimator <- factor(e1_long$estimator, levels = est_labs)
e1_long$obs_lab <- factor(sprintf("observability == %.2f", e1_long$obs))

p_e1 <- ggplot(e1_long, aes(n, sup, color = estimator, shape = estimator)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.3) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_x_log10(breaks = N_GRID) + scale_y_log10() +
  scale_color_manual(values = est_cols) + scale_shape_manual(values = est_shp) +
  labs(title = "Objective 1: consistency under partial observation",
       subtitle = expression(paste("classical warping model, ", lambda, " = ", L[1], " (monotone)")),
       x = xlab_n, y = ylab_sup_log, color = NULL, shape = NULL) +
  theme_ch5

e1_slope <- do.call(rbind, lapply(split(e1_agg, e1_agg$obs), function(d){
  b_comp <- coef(lm(log10(Complete_sup)  ~ log10(n), data = d))[["log10(n)"]]
  b_po   <- coef(lm(log10(PO_oracle_sup) ~ log10(n), data = d))[["log10(n)"]]
  data.frame(obs    = d$obs[1],
             lab    = c(sprintf("benchmark slope %.2f", b_comp),
                        sprintf("oracle slope %.2f",    b_po)),
             colour = c(cb_green, cb_blue),
             vjust  = c(1.6, 3.0))
}))
e1_slope$obs_lab <- factor(sprintf("observability == %.2f", e1_slope$obs))
p_e1 <- p_e1 +
  geom_text(data = e1_slope, aes(x = Inf, y = Inf, label = lab),
            inherit.aes = FALSE, hjust = 1.1, vjust = e1_slope$vjust,
            colour = e1_slope$colour, size = 3)
ggsave("fig_exp1_consistency.pdf", p_e1, width = 9, height = 4.3, device = cairo_pdf)

#-------------------------------------------------------------------------------
# Objective 2 (exp2) — consistency for non-monotone L2 via monotonization T.
#-------------------------------------------------------------------------------
e2 <- readRDS("exp2_results_raw.rds")
e2_agg <- aggregate(cbind(Complete_sup, Oracle_T_sup) ~ n + obs,
                    data = e2, FUN = mean, na.rm = TRUE)
e2_long <- reshape(e2_agg, varying = c("Complete_sup", "Oracle_T_sup"),
                   v.names = "sup", timevar = "estimator", times = est_labs,
                   direction = "long")
e2_long$estimator <- factor(e2_long$estimator, levels = est_labs)
e2_long$obs_lab <- factor(sprintf("observability == %.2f", e2_long$obs))

p_e2 <- ggplot(e2_long, aes(n, sup, color = estimator, shape = estimator)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.3) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_x_log10(breaks = N_GRID) + scale_y_log10() +
  scale_color_manual(values = est_cols) + scale_shape_manual(values = est_shp) +
  labs(title = "Objective 2: consistency for a non-monotone template via monotonization",
       subtitle = expression(paste(lambda, " = ", L[2], " (non-monotone); ranking after applying ", T)),
       x = xlab_n, y = ylab_sup_log, color = NULL, shape = NULL) +
  theme_ch5
e2_slope <- do.call(rbind, lapply(split(e2_agg, e2_agg$obs), function(d){
  b_comp <- coef(lm(log10(Complete_sup) ~ log10(n), data = d))[["log10(n)"]]
  b_ora  <- coef(lm(log10(Oracle_T_sup) ~ log10(n), data = d))[["log10(n)"]]
  data.frame(obs    = d$obs[1],
             lab    = c(sprintf("benchmark slope %.2f", b_comp),
                        sprintf("oracle slope %.2f",    b_ora)),
             colour = c(cb_green, cb_blue),
             vjust  = c(1.6, 3.0))
}))
e2_slope$obs_lab <- factor(sprintf("observability == %.2f", e2_slope$obs))
p_e2 <- p_e2 +
  geom_text(data = e2_slope, aes(x = Inf, y = Inf, label = lab),
            inherit.aes = FALSE, hjust = 1.1, vjust = e2_slope$vjust,
            colour = e2_slope$colour, size = 3)
ggsave("fig_exp2_consistency_nonmonotone.pdf", p_e2, width = 9, height = 4.3, device = cairo_pdf)

#-------------------------------------------------------------------------------
# Objective 3 (exp3) — monotonizing the fragment via naive approach vs not. 
#-------------------------------------------------------------------------------
e3 <- readRDS("exp3_results_raw.rds")
e3_agg <- aggregate(cbind(Sup_NoT, Sup_Tprac, Sup_Oracle, CommGap) ~ sw + obs,
                    data = e3, FUN = mean, na.rm = TRUE)

e3_keys <- c("full", "frag", "none")
e3_labs <- c(expression(paste("monotonize the full curve  (", T, ")")),
             expression(paste("monotonize the fragment  (", tilde(T), ")")),
             expression("no monotonization"))
e3_cols <- c(full = cb_blue, frag = cb_vermillion, none = cb_grey)
e3_shp  <- c(full = 16, frag = 17, none = 15)

e3_long <- reshape(e3_agg[, c("sw", "obs", "Sup_Oracle", "Sup_Tprac", "Sup_NoT")],
                   varying = c("Sup_Oracle", "Sup_Tprac", "Sup_NoT"),
                   v.names = "sup", timevar = "ranking",
                   times = c("full", "frag", "none"), direction = "long")
e3_long$ranking <- factor(e3_long$ranking, levels = e3_keys)
e3_long$obs_lab <- factor(sprintf("observability == %.2f", e3_long$obs))

p_e3 <- ggplot(e3_long, aes(sw, sup, color = ranking, shape = ranking)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_color_manual(values = e3_cols, breaks = e3_keys, labels = e3_labs) +
  scale_shape_manual(values = e3_shp,  breaks = e3_keys, labels = e3_labs) +
  labs(title = "Objective 3: monotonizing the fragment vs not monotonizing",
       subtitle = expression(paste(lambda, " = ", L[2], " (non-monotone), n = 50")),
       x = xlab_sw, y = ylab_sup, color = NULL, shape = NULL) +
  theme_ch5
ggsave("fig_exp3_monotonize_fragment.pdf", p_e3, width = 9, height = 4.3, device = cairo_pdf)

e3_agg$obs_f <- sprintf("%.2f", e3_agg$obs)
p_e3gap <- ggplot(e3_agg, aes(sw, CommGap, color = obs_f, group = obs_f)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
  scale_color_manual(values = setNames(obs_ramp, sprintf("%.2f", OBS_GRID)),
                     name = "observability") +
  labs(title = "Objective 3: why fragment monotonization is imperfect",
       subtitle = "approximation gap between fragment- and full-curve monotonization",
       x = xlab_sw, y = "mean sup-norm gap") +
  theme_ch5
ggsave("fig_exp3_approx_gap.pdf", p_e3gap, width = 6.5, height = 4.3, device = cairo_pdf)

#-------------------------------------------------------------------------------
# Objective 5 (exp5) — order of the steps (monotone L1)
#-------------------------------------------------------------------------------
e5 <- readRDS("exp5_results_raw.rds")
e5 <- e5[e5$tmpl == "L1", ]
ord_labs <- c("normalize all, then depth (est. amplitudes)",
              "depth, then normalize the winner",
              "normalize all, then depth (true amplitudes)")
e5_long <- reshape(e5[, c("samp", "obs", "NormFirst_hat", "SelectThenNorm", "NormFirst_true")],
                   varying = c("NormFirst_hat", "SelectThenNorm", "NormFirst_true"),
                   v.names = "sup", timevar = "strategy", times = ord_labs,
                   direction = "long")
e5_long$strategy <- factor(e5_long$strategy, levels = ord_labs)
e5_long$obs_lab <- factor(sprintf("observability == %.2f", e5_long$obs))

p_e5 <- ggplot(e5_long, aes(factor(samp), sup, fill = strategy)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, position = position_dodge(0.8)) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_fill_manual(values = setNames(c(cb_blue, cb_green, "grey65"), ord_labs)) +
  labs(title = "Objective 5: order of normalization and depth",
       subtitle = expression(paste(lambda, " = ", L[1], "; the crossover is driven by amplitude variability")),
       x = xlab_sa,
       y = expression(paste("||", X[k]/max(X[k]) - lambda, "||"[infinity])), fill = NULL) +
  theme_ch5 + theme(legend.text = element_text(size = 9))
ggsave("fig_exp5_step_order.pdf", p_e5, width = 9, height = 4.6, device = cairo_pdf)

agg_m  <- aggregate(sup ~ samp + obs + strategy, e5_long,
                    function(z) mean(z, na.rm = TRUE))
agg_se <- aggregate(sup ~ samp + obs + strategy, e5_long,
                    function(z) sd(z, na.rm = TRUE) / sqrt(sum(is.finite(z))))
e5_stat <- merge(agg_m, agg_se, by = c("samp", "obs", "strategy"),
                 suffixes = c("_m", "_se"))
names(e5_stat)[names(e5_stat) == "sup_m"]  <- "m"
names(e5_stat)[names(e5_stat) == "sup_se"] <- "se"
e5_stat$strategy <- factor(e5_stat$strategy, levels = ord_labs)
e5_stat$obs_lab  <- factor(sprintf("observability == %.2f", e5_stat$obs))

pos <- position_dodge(width = 2)
p_e5m <- ggplot(e5_stat, aes(samp, m, color = strategy, group = strategy)) +
  geom_errorbar(aes(ymin = m - se, ymax = m + se),
                width = 1.5, linewidth = 0.4, position = pos) +
  geom_line(linewidth = 0.7, position = pos) +
  geom_point(size = 2, position = pos) +
  facet_wrap(~ obs_lab, labeller = label_parsed) +
  scale_x_continuous(breaks = sort(unique(e5_stat$samp))) +
  scale_color_manual(values = setNames(c(cb_blue, cb_green, "grey55"), ord_labs)) +
  labs(title = "Objective 5: order of normalization and depth (means)",
       subtitle = expression(paste(lambda, " = ", L[1],
                                   "; mean error over 100 replicates, bars are one Monte Carlo SE")),
       x = xlab_sa,
       y = expression(paste("mean  ||", X[k]/max(X[k]) - lambda, "||"[infinity])),
       color = NULL) +
  theme_ch5 + theme(legend.text = element_text(size = 9))
ggsave("fig_exp5_step_order_means.pdf", p_e5m, width = 9, height = 4.6, device = cairo_pdf)
cat("\nSaved: fig_exp1_consistency.pdf, fig_exp2_consistency_nonmonotone.pdf,",
    "fig_exp3_monotonize_fragment.pdf, fig_exp3_approx_gap.pdf,",
    "fig_exp5_step_order.pdf, fig_exp5_step_order_means.pdf\n")