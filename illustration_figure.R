#===============================================================================
# Illustrative figure for Chapter 5 (one replicate)
# Output: illustration_L1.pdf 
#===============================================================================

rm(list = ls())
library(fdaPOIFD); library(roahd); library(ggplot2); library(gridExtra)
source("00_config.R")

set.seed(SEED_BASE)
HL <- ggcolors[3]   

# --- One realization ----------------------------------------------------------
n   <- N_BASE
sim <- sim_data(n, L = L1, sigma_amp = 15, sigma_warp = SIGMA_WARP_BASE,
                sigma_error = 0, sigma_dist = 0, amean = 100,
                t = T_GRID, m = M_GRID, out = FALSE, visualization = FALSE)
Xc  <- sim$simdata; H <- sim$hmat
lam <- L1(T_GRID)
po  <- make_pofd(Xc, observability = 0.5)

# --- q_n(t): proportion of curves observed at each point (POIFD weight) ------
qn     <- rowMeans(!is.na(po))          # po is m x n
df_qn  <- data.frame(t = T_GRID, qn = qn)

# --- Estimation: POIFD on raw fragments, deepest curve k ----------------------
k        <- which.max(POIFD(po, type = "MBD"))
est_orac <- Xc[k, ] / max(Xc[k, ])
rec_k    <- recon_envelope(po, T_GRID)[, k]
est_prac <- rec_k / max(rec_k, na.rm = TRUE)

hl  <- function(v) geom_line(data = data.frame(t = T_GRID, value = v),
                             aes(x = t, y = value), color = HL, linewidth = 0.9)
sub <- labs(subtitle = expression("blue: selected curve " * X[k]))

p1 <- plot_ggplot(T_GRID, Xc, typ = "L", col = FALSE,
                  title = expression("(a) Complete curves " * X[i]),
                  yl = bquote(X[i]~(t))) +
  hl(Xc[k, ]) +
  labs(subtitle = expression("blue: selected curve " * X[k]))

p2 <- plot_ggplot(T_GRID, H, typ = "h", col = FALSE,
                  title = expression("(b) Warping functions " * H[i]),
                  yl = bquote(H[i]~(t))) +
  hl(H[k, ]) +
  labs(subtitle = expression("blue: warping " * H[k] * " (near identity)"))

p3 <- plot_ggplot(T_GRID, t(po), typ = "L", col = FALSE,
                  title = expression("(c) Partially observed " * Y[i]),
                  yl = bquote(Y[i]~(t))) +
  hl(po[, k]) +
  labs(subtitle = expression("blue: observed fragment " * Y[k]))
p_qn <- ggplot(df_qn, aes(t, qn)) +
  geom_area(fill = "grey80", alpha = 0.7) +
  geom_line(linewidth = 0.45, colour = "grey30") +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                     labels = c("0", "0.5", "1"),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "t", y = expression(q[n](t))) +
  theme_minimal(base_size = 10) +
  theme(axis.ticks = element_blank(),
        plot.title = element_blank())


# (d) lambda (band) + oracle + practical, all three in the legend
df_all <- rbind(data.frame(t = T_GRID, value = lam,      grp = "lambda"),
                data.frame(t = T_GRID, value = est_orac, grp = "oracle"),
                data.frame(t = T_GRID, value = est_prac, grp = "practical"))
df_all$grp <- factor(df_all$grp, levels = c("lambda", "oracle", "practical"))

p4 <- ggplot() +
  geom_line(data = subset(df_all, grp == "lambda"),
            aes(t, value), color = "black", linewidth = 1.6, alpha = 0.30) +   # lambda reference band
  geom_line(data = subset(df_all, grp != "lambda"),
            aes(t, value, color = grp, linetype = grp), linewidth = 0.8) +
 
  geom_line(data = subset(df_all, grp == "lambda"),
            aes(t, value, color = grp, linetype = grp), linewidth = 0.5, alpha = 0) +
  scale_color_manual(values = c(lambda = "black", oracle = ggcolors[3], practical = ggcolors[4]),
                     labels = c(expression(lambda),
                                expression("oracle " * X[k]),
                                expression(Y[k] * " reconstructed")),
                     drop = FALSE) +
  scale_linetype_manual(values = c(lambda = "solid", oracle = "longdash", practical = "dotted"),
                        labels = c(expression(lambda),
                                   expression("oracle " * X[k]),
                                   expression(Y[k] * " reconstructed")),
                        drop = FALSE) +
  guides(color = guide_legend(override.aes = list(
    linewidth = c(1.6, 0.8, 0.8), alpha = c(0.30, 1, 1)))) +
  labs(title = expression("(d) Template " * lambda * " + estimates"), x = "t", y = "value") +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 9), axis.ticks = element_blank(),
        plot.title = element_text(size = 12))

# (c) + q_n stacked: fragments panel with observation proportion below
col_c <- arrangeGrob(p3, p_qn, ncol = 1, heights = c(3.2, 0.9))

g <- arrangeGrob(p1, p2, col_c, p4, ncol = 2)
ggsave("illustration_L1.pdf", g, width = 9.5, height = 7.8, device = cairo_pdf)
cat(sprintf("Selected k = %d.  sup-norm: oracle = %.4f, practical = %.4f\n",
            k, max(abs(est_orac - lam)), max(abs(est_prac - lam), na.rm = TRUE)))
cat("Saved: illustration_L1.pdf\n")