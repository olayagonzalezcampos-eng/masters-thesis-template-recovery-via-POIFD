#===============================================================================
# Shared evaluation metrics and data-format helpers
#===============================================================================

# Rescale a vector so that its mean is 1
scale_to_mean1 <- function(x) x / mean(x, na.rm = TRUE)

# Amplitude-estimation metrics: estimated vs true amplitude vectors (length n).
# Returns RMSE, MAE and the Pearson correlation of the relative-amplitude pattern
calc_amp_metrics <- function(est, real){
  est_s  <- scale_to_mean1(est)
  real_s <- scale_to_mean1(real)
  rmse <- sqrt(mean((est_s - real_s)^2, na.rm = TRUE))
  mae  <- mean(abs(est_s - real_s), na.rm = TRUE)
  cor_ <- tryCatch(cor(est_s, real_s, use = "complete.obs"),
                   error = function(e) NA_real_)
  c(RMSE = rmse, MAE = mae, COR = cor_)
}

# Central-pattern error: estimated lambda vs true lambda
mse_curve <- function(est, true) mean((true - est)^2, na.rm = TRUE)

# Integrated Squared Error. Assumes a complete estimate
# (no NAs). Use mse_curve when the estimate may contain gaps.
ise_curve <- function(est, true, t){
  d  <- (est - true)^2
  dt <- diff(t)
  sum((d[-length(d)] + d[-1]) / 2 * dt)
}

# Convert an m x n partially observed matrix (NAs for unobserved points) into
# the list format required by fdaPOIFD::POIFD.
po_to_list <- function(po_mat, t_grid){
  nc  <- ncol(po_mat)
  lst <- vector("list", nc)
  for (i in seq_len(nc)){
    idx        <- which(!is.na(po_mat[, i]))
    lst[[i]]$x <- t_grid[idx]
    lst[[i]]$y <- po_mat[idx, i]
  }
  lst
}

# Wrapper around fdaPOIFD::intervalPOFD that guarantees column names
make_pofd <- function(curves_nxm, observability, ninterval = 2, pIncomplete = 1){
  # curves_nxm: n x m matrix (curves x time), as produced by sim_data()$simdata
  data_mat <- t(curves_nxm)                       # m x n, the layout intervalPOFD expects
  colnames(data_mat) <- paste0("curve_", seq_len(ncol(data_mat)))
  po <- fdaPOIFD::intervalPOFD(data_mat, observability = observability,
                               ninterval = ninterval, pIncomplete = pIncomplete)
  po$pofd                                          # m x n, NAs at unobserved points
}

# Supremum-norm error between an estimated curve and the true one
supnorm_curve <- function(est, true) max(abs(est - true), na.rm = TRUE)