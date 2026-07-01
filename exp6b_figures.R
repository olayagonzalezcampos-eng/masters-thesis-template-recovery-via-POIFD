#===============================================================================
# Figures for the realizable comparison
# Reads exp6b_results_raw.rds
#===============================================================================

rm(list = ls())
library(ggplot2)

cb_blue <- "#0072B2"; cb_green <- "#009E73"; cb_vermillion <- "#D55E00"
cb_grey <- "grey55"

theme_ch5 <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        plot.title  = element_text(face = "bold"),
        strip.text  = element_text(face = "bold"))

xlab_sw  <- expression(paste("phase variation   ", sigma[warp]))
ylab_sup <- expression(paste("mean  ", "||", hat(lambda) - lambda, "||"[infinity]))

e6 <- readRDS("exp6b_results_raw.rds")

# Means per scenario. na.action = na.pass + na.rm keeps every replicate for
# POIFD/theo/bench while averaging FPCA over its non-failed replicates only
agg <- aggregate(cbind(Sup_POIFD, Sup_FPCA, Sup_POIFD_theo, Sup_bench) ~
                   tmpl + pinc + out + obs + sw,
                 data = e6, FUN = function(z) mean(z, na.rm = TRUE),
                 na.action = na.pass)

mkeys <- c("POIFD", "FPCA", "THEO", "BENCH")
mlabs <- c(POIFD = "POIFD on fragments (reconstructed)",
           FPCA  = "FPCA reconstruction + MBD",
           THEO  = "POIFD selection, complete curve",
           BENCH = "complete-data benchmark")
mcol  <- c(POIFD = cb_blue, FPCA = cb_vermillion, THEO = cb_green, BENCH = cb_grey)
mshp  <- c(POIFD = 16, FPCA = 17, THEO = 5, BENCH = 3)
mlty  <- c(POIFD = "solid", FPCA = "solid", THEO = "longdash", BENCH = "dotted")

agg_long <- reshape(agg,
                    varying = c("Sup_POIFD", "Sup_FPCA", "Sup_POIFD_theo", "Sup_bench"),
                    v.names = "sup", timevar = "method", times = mkeys, direction = "long")
agg_long$method <- factor(agg_long$method, levels = mkeys)

agg_long$obs_lab  <- sprintf("observability == %.2f", agg_long$obs)
agg_long$pinc_lab <- sprintf("p[inc] == %.2f", agg_long$pinc)
agg_long$out_lab  <- sprintf("outliers == %d*'%%'", round(agg_long$out * 100))

make_lines <- function(tm, n){
  d <- agg_long[agg_long$tmpl == tm, ]
  ggplot(d, aes(sw, sup, colour = method, shape = method, linetype = method)) +
    geom_vline(xintercept = 1, colour = "grey70", linewidth = 0.35,
               linetype = "dashed") +
    geom_line(linewidth = 0.6) + geom_point(size = 1.9) +
    facet_grid(pinc_lab + out_lab ~ obs_lab, labeller = label_parsed) +
    scale_colour_manual(  values = mcol, breaks = mkeys, labels = mlabs) +
    scale_shape_manual(   values = mshp, breaks = mkeys, labels = mlabs) +
    scale_linetype_manual(values = mlty, breaks = mkeys, labels = mlabs) +
    labs(title = "Realizable template recovery",
         subtitle = bquote(paste(lambda, " = ", L[.(n)],
                                 ";  dashed line at ", sigma[warp],
                                 " = 1 marks the DLM generator switch")),
         x = xlab_sw, y = ylab_sup,
         colour = NULL, shape = NULL, linetype = NULL) +
    guides(colour = guide_legend(nrow = 2)) +
    theme_ch5
}

ggsave("fig_exp6b_supnorm_lines_L1.pdf", make_lines("L1", 1),
       width = 8, height = 9, device = cairo_pdf)
ggsave("fig_exp6b_supnorm_lines_L2.pdf", make_lines("L2", 2),
       width = 8, height = 9, device = cairo_pdf)

# --- Boxplots: dispersion in the unstable regime (L2, observability 0.25) ------
box <- e6[e6$tmpl == "L2" & e6$obs == 0.25,
          c("pinc", "out", "sw", "Sup_POIFD", "Sup_FPCA")]
box_long <- reshape(box, varying = c("Sup_POIFD", "Sup_FPCA"), v.names = "sup",
                    timevar = "method", times = c("POIFD", "FPCA"),
                    direction = "long")
box_long$method <- factor(box_long$method, levels = c("POIFD", "FPCA"),
                          labels = c("POIFD on fragments (reconstructed)",
                                     "FPCA reconstruction + MBD"))
box_long$pinc_lab <- sprintf("p[inc] == %.2f", box_long$pinc)
box_long$out_lab  <- sprintf("outliers == %d*'%%'", round(box_long$out * 100))

p_box <- ggplot(box_long, aes(factor(sw), sup, fill = method)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3,
               position = position_dodge(0.8)) +
  facet_grid(pinc_lab ~ out_lab, labeller = label_parsed) +
  scale_fill_manual(values = setNames(c(cb_blue, cb_vermillion),
                                      levels(box_long$method))) +
  labs(title = "Dispersion in the unstable regime",
       subtitle = expression(paste(lambda, " = ", L[2],
                                   ", observability 0.25;  per-replicate  ",
                                   "||", hat(lambda) - lambda, "||"[infinity])),
       x = xlab_sw,
       y = expression(paste("||", hat(lambda) - lambda, "||"[infinity])),
       fill = NULL) +
  theme_ch5
ggsave("fig_exp6b_box_unstable.pdf", p_box, width = 8.5, height = 5.2,
       device = cairo_pdf)

cat("\nSaved: fig_exp6b_supnorm_lines_L1.pdf, fig_exp6b_supnorm_lines_L2.pdf,",
    "fig_exp6b_box_unstable.pdf\n")