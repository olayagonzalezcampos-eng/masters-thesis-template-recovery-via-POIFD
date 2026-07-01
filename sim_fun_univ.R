### Data-generating model for the simulation study
###
### Implements X_i(t) = alpha_i * lambda(h_i(t)) + eps_i(t) under the time
### warping model with an amplitude scaling factor. Warping
### functions follow Dupuy, Loubes & Maza (2011) and the construction follows
### Carroll & Muller (2023). Original code:
### https://academic.oup.com/biometrics/article/79/4/3345/7585581

source("aux_fun.R")   # plotting helpers 

# Random warping functions (Dupuy, Loubes & Maza, 2009) 
warps_DLM <- function(t, n, eps = 0.005, N = 25){
  p <- length(t)
  h <- matrix(rep(t, n), nrow = n, ncol = p, byrow = TRUE)   # start at identity
  for (i in 1:N){
    u  <- runif(1) * (1 - 20 * eps) + 10 * eps
    v  <- runif(n) * 2 * eps + (u - eps)
    pu <- floor(u * (p - 1)) + 1
    for (j in 1:n){
      w <- v[j] * t[1:pu] / u
      w <- append(w, ((1 - v[j]) / (1 - u)) * t[(pu + 1):p] + (v[j] - u) / (1 - u))
      h[j, ] <- approx(t, w, h[j, ], method = "linear", rule = 2)$y
    }
  }
  h
}

# One warped curve (individual warping + optional extra distortion) 

makecurve <- function(i, sigma_dist, hmat, t, fun){
  if (sigma_dist == 0){
    dist <- t
  } else {
    d    <- rnorm(1, 0, sigma_dist^2)
    dinv <- (exp(t * d) - 1) / (exp(d) - 1)
    dist <- approx(dinv, t, t)$y
  }
  hd <- approx(t, hmat[i, ], xout = dist)$y
  fun(hd)
}

# Main simulator ---------------------------------------------------------------
# Returns: simdata (n x m), hmat (n x m warping), amat (length-n amplitudes),
#          outs (indices of outlying curves, integer(0) if none).
sim_data <- function(n, L, sigma_amp, sigma_warp, sigma_error = 0, sigma_dist = 0,
                     amean, t, m, out = FALSE, L_out1 = NULL, out_prop = 0.05,
                     visualization = FALSE){
  
  # Individual warping functions
  if (sigma_warp <= 1){
    hinvmat <- matrix(0, n, m)
    hmat    <- matrix(0, n, m)
    z <- rnorm(n, 0, sigma_warp)
    for (i in 1:n){
      if (sigma_warp == 0){
        hinvmat[i, ] <- t
      } else {
        hinvmat[i, ] <- (exp(t * z[i]) - 1) / (exp(z[i]) - 1)
      }
      hmat[i, ] <- approx(hinvmat[i, ], t, t)$y
    }
  } else {
    hmat <- warps_DLM(t, n, eps = sigma_warp * 1e-3, N = 2500)
    hinvmat <- matrix(0, n, m)
    for (i in 1:n) hinvmat[i, ] <- approx(hmat[i, ], t, t, rule = 2)$y
    hmat <- hinvmat                       # so that E[h^{-1}] = identity
  }
  
  # Random amplitudes with standard deviation sigma_amp.
  amat <- rnorm(n, mean = amean, sd = sigma_amp)
  
  # Outlier bookkeeping
  n_out <- round(out_prop * n)
  fL <- function(i) if (out && i > n - n_out) L_out1 else L
  outs <- if (out) (n - n_out + 1):n else integer(0)
  
  # Generate curves
  simdata <- matrix(0, n, m)
  for (i in 1:n){
    simdata[i, ] <- amat[i] * makecurve(i, sigma_dist, hmat, t, fun = fL(i)) +
      rnorm(m, mean = 0, sd = sigma_error)
  }
  
  if (visualization){
    p1 <- plot_ggplot_target(t, L, main = "Target function",
                             yl = expression(lambda~(t)), lt = "solid")
    p2 <- plot_ggplot(t, hmat, typ = "h", title = "Individual warping functions",
                      sim = FALSE, col = FALSE)
    p3 <- plot_ggplot(t, simdata, typ = "L", title = "Observed curves",
                      yl = bquote(X[i]~(t)))
    gridExtra::grid.arrange(p1, p2, p3, ncol = 3)
  }
  
  list(simdata = simdata, hmat = hmat, amat = amat, outs = outs)
}