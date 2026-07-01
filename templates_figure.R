# plot of the two templates L1 and L2

library(ggplot2); library(gridExtra)
source("00_config.R")

p_L1 <- plot_ggplot_target(T_GRID, L1, main = expression(L[1]~"  (monotone)"),
                           yl = expression(lambda(t)), col = ggcolors[3],
                           lt = "solid", tsz = 12)
p_L2 <- plot_ggplot_target(T_GRID, L2, main = expression(L[2]~"  (non-monotone)"),
                           yl = expression(lambda(t)), col = ggcolors[3],
                           lt = "solid", tsz = 12)

g <- arrangeGrob(p_L1, p_L2, ncol = 2)
ggsave("templates_L1_L2.pdf", g, width = 8, height = 3.2, device = cairo_pdf)
