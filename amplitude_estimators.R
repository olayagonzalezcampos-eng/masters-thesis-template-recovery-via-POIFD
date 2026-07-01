#===============================================================================
# Comparison of amplitude estimators
# Each estimator has the signature function(curves, x) -> 
# numeric vector of length ncol(curves)
# where 'curves' is an m x n matrix (rows = time, cols = curves; NAs = missing)
# and 'x' is the time grid. All amplitudes are returned on an arbitrary common
# scale; comparisons are made after scale_to_mean1() 
#===============================================================================

# 1. Naive: maximum of the observed fragment 
amp_naive <- function(curves, x) apply(curves, 2, max, na.rm = TRUE)

# 2. Envelope: depth-based reconstruction (Elias et al., 2023).
amp_envelope <- function(curves, x){
  n_loc <- ncol(curves)
  if (is.null(colnames(curves))) colnames(curves) <- paste0("curve_", seq_len(n_loc))
  rownames(curves) <- NULL
  
  amp_est <- apply(curves, 2, max, na.rm = TRUE)   # default: observed maximum
  id_inc  <- which(apply(curves, 2, anyNA))         # incomplete curves
  
  if (length(id_inc) > 0){
    rec <- tryCatch(
      fdaPOIFD::depthbasedreconstructionPOFD(curves, id_recons = id_inc),
      error = function(e) NULL
    )
    if (!is.null(rec)){
      rec <- as.matrix(rec)
      if (ncol(rec) != length(id_inc))
        stop("amp_envelope: reconstruction returned ", ncol(rec),
             " columns but ", length(id_inc), " incomplete curves were requested.")
      rec_max <- suppressWarnings(apply(rec, 2, max, na.rm = TRUE))
      ok      <- is.finite(rec_max)                 
      amp_est[id_inc[ok]] <- rec_max[ok]            
    }
  }
  amp_est
}

# --- Mean/median-trend reconstructions -------------------
# Mean/median trend + interpolation of residuals, observed values kept exactly
recon_mean_trend <- function(curves, x){
  trend      <- rowMeans(curves, na.rm = TRUE)
  res        <- curves - trend
  res_filled <- apply(res, 2, function(y) approx(x[!is.na(y)], y[!is.na(y)], xout = x, rule = 2)$y)
  interp     <- res_filled + trend
  interp[!is.na(curves)] <- curves[!is.na(curves)]
  interp
}

recon_median_trend <- function(curves, x){
  trend      <- apply(curves, 1, median, na.rm = TRUE)
  res        <- curves - trend
  res_filled <- apply(res, 2, function(y) approx(x[!is.na(y)], y[!is.na(y)], xout = x, rule = 2)$y)
  interp     <- res_filled + trend
  interp[!is.na(curves)] <- curves[!is.na(curves)]
  interp
}

# --- Envelope reconstruction (Elias, Jimenez & Shang, 2023), full-domain -------
# Wrapper over fdaPOIFD::depthbasedreconstructionPOFD returning an m x n matrix
# aligned with the input columns: complete curves are returned unchanged and
# incomplete curves are imputed by the depth-based (envelope) reconstruction.
# Per-curve id_recons is broken in the package for index > 1, so all incomplete
# curves are reconstructed in a single call and mapped back by id_inc order.
# Errors propagate so the caller's tryCatch can fall back, matching the
# convention of recon_mean_trend().
recon_envelope <- function(curves, x){
  curves <- as.matrix(curves)
  rownames(curves) <- as.character(x)               
  if (is.null(colnames(curves))) colnames(curves) <- paste0("curve_", seq_len(ncol(curves)))
  out    <- curves
  id_inc <- which(apply(curves, 2, anyNA))           # incomplete curves
  if (length(id_inc) == 0L) return(out)
  rec <- as.matrix(fdaPOIFD::depthbasedreconstructionPOFD(curves, id_recons = id_inc))
  if (ncol(rec) != length(id_inc))
    stop("recon_envelope: package returned ", ncol(rec),
         " columns but ", length(id_inc), " incomplete curves were requested.")
  out[, id_inc] <- rec
  out
}

# 3. Mean-trend: full-curve maximum of the mean-trend reconstruction.
amp_mean_trend   <- function(curves, x) apply(recon_mean_trend(curves, x),   2, max, na.rm = TRUE)

# 4. Median-trend: robust variant.
amp_median_trend <- function(curves, x) apply(recon_median_trend(curves, x), 2, max, na.rm = TRUE)

# 5. Pairwise ratios (pointwise)
amp_pairwise_ratios <- function(curves, x){
  n_loc     <- ncol(curves)
  ratio_mat <- matrix(NA, n_loc, n_loc)
  for (i in 1:n_loc) for (j in 1:n_loc){
    obs <- which(!is.na(curves[, i]) & !is.na(curves[, j]))
    if (length(obs) >= 2) ratio_mat[i, j] <- median(curves[obs, i] / curves[obs, j], na.rm = TRUE)
  }
  ref     <- which.max(colSums(!is.na(curves)))
  rel_amp <- apply(ratio_mat / ratio_mat[, ref], 2, median, na.rm = TRUE)
  amp_rel <- 1 / rel_amp
  amp_rel * max(curves, na.rm = TRUE) / max(amp_rel, na.rm = TRUE)
}

# 6. Integral ratios: same idea, ratio of integrals (sums) 
amp_integral_ratios <- function(curves, x){
  n_loc     <- ncol(curves)
  ratio_mat <- matrix(NA, n_loc, n_loc)
  for (i in 1:n_loc) for (j in 1:n_loc){
    obs <- which(!is.na(curves[, i]) & !is.na(curves[, j]))
    if (length(obs) >= 2){
      sj <- sum(curves[obs, j])
      if (sj > 0) ratio_mat[i, j] <- sum(curves[obs, i]) / sj
    }
  }
  ref     <- which.max(colSums(!is.na(curves)))
  rel_amp <- apply(ratio_mat / ratio_mat[, ref], 2, median, na.rm = TRUE)
  amp_rel <- 1 / rel_amp
  amp_rel * max(curves, na.rm = TRUE) / max(amp_rel, na.rm = TRUE)
}

# 7. Spline reconstruction: smoothed median trend + spline interpolation of
#    residuals, then full-curve maximum.
amp_spline_recon <- function(curves, x){
  n_loc     <- ncol(curves)
  raw_trend <- apply(curves, 1, median, na.rm = TRUE)
  valid_idx <- !is.na(raw_trend)
  if (sum(valid_idx) < 4) return(rep(NA_real_, n_loc))
  trend_s    <- predict(smooth.spline(x[valid_idx], raw_trend[valid_idx], df = 15), x)$y
  res        <- curves - trend_s
  res_filled <- apply(res, 2, function(y){
    oi <- !is.na(y)
    if (sum(oi) < 4) return(approx(x[oi], y[oi], xout = x, rule = 2)$y)
    predict(smooth.spline(x[oi], y[oi]), x)$y
  })
  interp <- res_filled + trend_s
  interp[!is.na(curves)] <- curves[!is.na(curves)]
  apply(interp, 2, max, na.rm = TRUE)
}

# 8. Iterative median-trend alignment.
amp_iterative_median <- function(curves, x, iter = 5){
  m_loc <- nrow(curves); n_loc <- ncol(curves)
  curr_amp <- apply(curves, 2, max, na.rm = TRUE); template <- NULL
  for (i in 1:iter){
    norm_temp <- curves / matrix(rep(curr_amp, each = m_loc), ncol = n_loc)
    template  <- apply(norm_temp, 1, median, na.rm = TRUE)
    safe_t    <- ifelse(abs(template) < 1e-6, NA, template)
    curr_amp  <- apply(curves / safe_t, 2, median, na.rm = TRUE)
  }
  curr_amp * max(curves, na.rm = TRUE) / max(template, na.rm = TRUE)
}

# 9. Integral-scaled multiplicative reconstruction.
amp_integral_mult <- function(curves, x){
  m_loc <- nrow(curves); n_loc <- ncol(curves)
  trend  <- apply(curves, 1, median, na.rm = TRUE)
  nf     <- sapply(1:n_loc, function(i){ obs <- !is.na(curves[, i]); sum(curves[obs, i]) / sum(trend[obs]) })
  recons <- matrix(rep(trend, n_loc), ncol = n_loc) * matrix(rep(nf, each = m_loc), ncol = n_loc)
  recons[!is.na(curves)] <- curves[!is.na(curves)]
  apply(recons, 2, max, na.rm = TRUE)
}

# 10. Iterative integral alignment.
amp_iterative_integral <- function(curves, x, iter = 3){
  n_loc <- ncol(curves); m_loc <- nrow(curves)
  ratio_mat <- matrix(NA, n_loc, n_loc)
  for (i in 1:n_loc) for (j in 1:n_loc){
    obs <- which(!is.na(curves[, i]) & !is.na(curves[, j]))
    if (length(obs) >= 2) ratio_mat[i, j] <- sum(curves[obs, i]) / sum(curves[obs, j])
  }
  ref      <- which.max(colSums(!is.na(curves)))
  rel_amp  <- apply(ratio_mat / ratio_mat[, ref], 2, median, na.rm = TRUE)
  curr_amp <- 1 / rel_amp; template <- NULL
  for (k in 1:iter){
    norm_temp <- curves / matrix(rep(curr_amp, each = m_loc), ncol = n_loc)
    template  <- apply(norm_temp, 1, median, na.rm = TRUE)
    curr_amp  <- sapply(1:n_loc, function(i){ obs <- !is.na(curves[, i]); sum(curves[obs, i]) / sum(template[obs]) })
  }
  curr_amp * max(curves, na.rm = TRUE) / max(template, na.rm = TRUE)
}

# 11. Global pairwise consensus via log-least-squares.
amp_logls_consensus <- function(curves, x){
  n_loc <- ncol(curves); log_ratio_mat <- matrix(NA, n_loc, n_loc)
  for (i in 1:(n_loc - 1)) for (j in (i + 1):n_loc){
    obs <- which(!is.na(curves[, i]) & !is.na(curves[, j]))
    if (length(obs) >= 5){
      log_ratio_mat[i, j] <-  median(log(curves[obs, i] / curves[obs, j]), na.rm = TRUE)
      log_ratio_mat[j, i] <- -log_ratio_mat[i, j]
    }
  }
  log_amp <- rowMeans(log_ratio_mat, na.rm = TRUE)
  log_amp[is.na(log_amp)] <- mean(log_amp, na.rm = TRUE)
  amp_est <- exp(log_amp)
  amp_est * max(curves, na.rm = TRUE) / max(amp_est)
}

# 12. Adaptive multiplicative template 
amp_adaptive_mult <- function(curves, x){
  n_loc <- ncol(curves); m_loc <- length(x)
  raw  <- apply(curves, 1, median, na.rm = TRUE)
  vi   <- !is.na(raw)
  tmpl <- predict(smooth.spline(x[vi], raw[vi], df = 10), x)$y
  af   <- sapply(1:n_loc, function(i){ obs <- !is.na(curves[, i]); mean(curves[obs, i]) / mean(tmpl[obs]) })
  recons <- matrix(rep(tmpl, n_loc), ncol = n_loc) * matrix(rep(af, each = m_loc), ncol = n_loc)
  recons[!is.na(curves)] <- curves[!is.na(curves)]
  apply(recons, 2, max, na.rm = TRUE)
}

# 13. Quantile (0.95): relative amplitudes from per-curve high quantiles.
amp_quantile <- function(curves, x, prob = 0.95){
  q_i       <- apply(curves, 2, quantile, probs = prob, na.rm = TRUE)
  ratio_mat <- outer(q_i, q_i, "/")          # [i, j] = q_i / q_j ~ alpha_i / alpha_j
  ref       <- which.max(colSums(!is.na(curves)))
  rel_amp   <- apply(ratio_mat / ratio_mat[, ref], 2, median, na.rm = TRUE)
  amp_rel   <- 1 / rel_amp
  amp_rel * max(curves, na.rm = TRUE) / max(amp_rel, na.rm = TRUE)
}

#-------------------------------------------------------------------------------
# Single list
#-------------------------------------------------------------------------------
AMP_ESTIMATORS <- list(
  Naive_Max          = amp_naive,
  Envelope           = amp_envelope,
  MeanTrend          = amp_mean_trend,
  MedianTrend        = amp_median_trend,
  Pairwise_Ratios    = amp_pairwise_ratios,
  Integral_Ratios    = amp_integral_ratios,
  Spline_Recon       = amp_spline_recon,
  Iterative_Median   = amp_iterative_median,
  Integral_Mult      = amp_integral_mult,
  Iterative_Integral = amp_iterative_integral,
  LogLS_Consensus    = amp_logls_consensus,
  Adaptive_Mult      = amp_adaptive_mult,
  Quantile_095       = amp_quantile
)

# computationally expensive estimators 
AMP_SLOW <- c("Envelope")