#===============================================================================
# Conceptual figure of the time warping model (2x2)
# Output: model_illustration.pdf  
#===============================================================================

rm(list = ls())
library(ggplot2); library(gridExtra)
source("00_config.R")     

set.seed(SEED_BASE)

# small sample
N_FIG          <- 15      
AMEAN_FIG      <- 1       
SIGMA_WARP_FIG <- 1       # warping spread 
SIGMA_AMP_D    <- 0.2     # amplitude spread
COL            <- ggcolors[1]   

# X_i = lambda(h_i)
sim <- sim_data(N_FIG, L = L1, sigma_amp = 0, sigma_warp = SIGMA_WARP_FIG,
                sigma_error = 0, sigma_dist = 0, amean = AMEAN_FIG,
                t = T_GRID, m = M_GRID, out = FALSE, visualization = FALSE)
Xc <- sim$simdata; H <- sim$hmat

# same warped shapes scaled by random amplitudes A_i 
amp <- rnorm(N_FIG, mean = AMEAN_FIG, sd = SIGMA_AMP_D)
Xa  <- sweep(Xc, 1, amp, "*")        

one_col <- scale_color_manual(values = rep(COL, N_FIG))   

#  Panels
p_lambda <- plot_ggplot_target(T_GRID, L1,
                               main = expression("(a) template " * lambda),
                               yl = expression(lambda(t)),
                               col = ggcolors[3], lt = "solid", tsz = 12)

p_warp <- plot_ggplot(T_GRID, H, typ = "h", col = TRUE,
                      title = expression("(b) warping functions " * H[i]),
                      yl = expression(h[i](t))) + one_col

p_phase <- plot_ggplot(T_GRID, Xc, typ = "L", Lfun = L1, col = TRUE,
                       title = expression("(c) " * X[i] == lambda(H[i])),
                       yl = expression(X[i](t))) + one_col

p_amp <- plot_ggplot(T_GRID, Xa, typ = "L", Lfun = L1, col = TRUE,
                     title = expression("(d) " * X[i] == A[i] ~ lambda(H[i])),
                     yl = expression(X[i](t))) + one_col

g <- arrangeGrob(p_lambda, p_warp, p_phase, p_amp, ncol = 2)
ggsave("model_illustration.pdf", g, width = 7, height = 6.2, device = cairo_pdf)
cat("Saved: model_illustration.pdf\n")