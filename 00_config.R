#===============================================================================
# Loads the shared core and defines every design constant and template function
# used across all experiment scripts
#
#   Data-generating model: X_i(t) = alpha_i * lambda(h_i(t)) + eps_i(t),
#   with h_i a random monotone warping of [0,1] and alpha_i > 0 the amplitude.
#   Every template lambda is normalized so that max_t lambda(t) = 1.
#===============================================================================

source("aux_fun.R")        # plotting helpers 
source("sim_fun_univ.R")   # sim_data(): data-generating model
source("DB_est_univ.R")    # DB_est(): depth-based estimator on complete data

if (file.exists("amplitude_estimators.R")) source("amplitude_estimators.R")
if (file.exists("metrics.R"))              source("metrics.R")

# --- Time grid and baseline sample size ---------------------------------------
M_GRID <- 101                              # number of grid points
T_GRID <- seq(0, 1, length.out = M_GRID)   # uniform grid on [0,1]
N_BASE <- 50                               # baseline sample size

# --- Template functions (lambda) -------------------
# L1: monotone non-decreasing template
L1 <- function(t){
  s <- sin(4 * pi * t) + 4 * pi * t
  s / max(s)
}

# L2: non-monotone template
L2 <- function(t){
  s <- 20 - 5 * cos(4 * pi * t) + 3 * sin(pi * t^2) + 15 * t^2
  s / max(s)
}

# L_mono: strictly increasing template (smoother monotone alternative to L1)
L_mono <- function(t){
  s <- 20 - 5 * cos(pi * t) + 3 * sin(pi * t / 2) + 15 * t^2
  s / max(s)
}

# --- Shape Outliers ----------------------------------------------------
# Returns a function whose shape (Gaussian bump + linear drift) differs clearly
# from L_base but whose range is rescaled to match it (as in Carroll & Muller, 2023).
make_outlier_fun <- function(L_base, t_grid = T_GRID){
  r <- range(L_base(t_grid))
  function(s){
    out <- exp(-25 * (s - 0.5)^2) + s
    out / max(out) * diff(r) + r[1]
  }
}

# --- Design grids (used by the Monte Carlo experiments) -----------------------
SIGMA_AMP_GRID <- c(5, 10, 15, 20, 25)        # amplitude variability (sd of alpha_i)
OBS_GRID       <- c(0.25, 0.50, 0.75)         # observability (avg. fraction observed)
OUT_GRID       <- c(0.00, 0.10)               # outlier contamination proportion
N_GRID         <- c(25, 50, 100, 200, 400)    # sample sizes for the consistency study

# --- Fixed model parameters (baseline) ----------------------------------------
AMEAN_BASE      <- 100   # mean amplitude
SIGMA_WARP_BASE <- 1     # warping variability (standard deviation)
SIGMA_ERR_BASE  <- 0     # observation noise
SIGMA_DIST_BASE <- 0     # extra distortion

# --- Reproducibility ----------------------------------------------------------
SEED_BASE <- 42       