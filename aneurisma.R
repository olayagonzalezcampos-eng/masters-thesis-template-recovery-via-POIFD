#===============================================================================
# Application to real data (AneuRisk65 radius profiles)
#
# Estimates the central pattern lambda (the typical ICA radius profile of one
# clinical group) with the depth-based estimator of Chapter 4, on naturally
# partially observed functional data: each subject's radius profile is recorded
# only on a central sub-interval of the curvilinear abscissa, missing at the
# extremes. 
#
#   For running the script:
#   You need the raw (unregistered) AneuRisk65 radius profiles, which preserve
#   each subject's native abscissa range and the phase variability that
#   the method exploits. Source: https://statistics.mox.polimi.it/aneurisk/
#   Do not use fdahotelling::aneurisk: that version is aligned (registered) and
#   resampled onto a common 512-point grid
#
# We report the observation pattern (q_n), the selected
# deepest subject, and lambda_hat (its reconstructed complete radius profile),
# and we plot both
#
# Pipeline (Theorem 4.1 + Corollary 4.2 + Section 4.5), applied to the PO curves:
#   1. amplitude estimate A_hat_i by mean-trend interpolation  (Sec. 4.5.1, the
#      most accurate estimator in Experiment 4)
#   2. normalize fragments by A_hat_i (reduce SIM to time warping)
#   3. (naive monotonization T~ is available but not used here: at this
#      observability it is not beneficial (Sec. 4.5.2 / exp_fragment)
#   4. POIFD on the processed fragments -> deepest index k
#   5. reconstruct the selected normalized Y_k and that reconstruction is lambda_hat
#==============================================================================

rm(list = ls())
library(fdaPOIFD)
library(ggplot2)
library(patchwork)

source("amplitude_estimators.R")  # amp_mean_trend(), recon_envelope()

# --- Design -------------------------------------------------------------
M_GRID                 <- 200              # number of points of the common abscissa grid
MONOTONIZE             <- FALSE          # not monotonize 
NORMALIZE_BEFORE_DEPTH <- TRUE           # normalize
AMP_FUN                <- amp_mean_trend # mean-trend interpolation 
DEPTH                  <- "MBD"

# Inline naive monotonizing functions for the diagnostics block
monot <- function(x){
  m <- length(x); x.mon <- x
  if (m > 1) for (k in 2:m) x.mon[k] <- x.mon[k - 1] + abs(x[k] - x[k - 1])
  x.mon
}
monot_fragment <- function(col){
  obs <- which(!is.na(col))
  if (length(obs) >= 1) col[obs] <- monot(col[obs])
  col
}


# DATA LOADING (AneuRisk65 raw radius profiles)
#------------------------------------------------------------------------------
ANEURISK_DIR <- "AneuRisk65_ReadMe"     # folder with Patients.txt and Rawdata_FKS_*.txt
FILE_PATTERN <- "Rawdata_FKS_%d.txt"    # change to "Rawdata-FKS-%d.txt" if hyphenated

TARGET_TYPES <- c("L", "N")

patients <- read.table(file.path(ANEURISK_DIR, "Patients.txt"),
                       header = TRUE, stringsAsFactors = FALSE)

subjects <- list()
for (p in patients$Patient){
  fp <- file.path(ANEURISK_DIR, sprintf(FILE_PATTERN, p))
  if (!file.exists(fp)){ warning("Missing file: ", fp); next }
  d <- read.table(fp, header = TRUE, stringsAsFactors = FALSE)
  o <- order(d$Curv_Abscissa)
  subjects[[length(subjects) + 1L]] <- list(
    abscissa = d$Curv_Abscissa[o],
    radius   = d$MISR[o],                                  
    group    = patients$type[patients$Patient == p]
  )
}
cat(sprintf("Loaded %d subjects. Group sizes: %s\n", length(subjects),
            paste(names(table(sapply(subjects, `[[`, "group"))),
                  table(sapply(subjects, `[[`, "group")), sep = "=", collapse = ", ")))

# --- Assembler: build the partially observed m x n matrix ---------------------

assemble_radius_matrix <- function(subjects, target_types, m_grid){
  sel <- Filter(function(s) s$group %in% target_types, subjects)
  if (length(sel) == 0) stop("No subjects in group(s): ", paste(target_types, collapse = ", "))
  
  rng  <- range(unlist(lapply(sel, function(s) range(s$abscissa))))   # full domain
  grid <- seq(rng[1], rng[2], length.out = m_grid)
  
  mat <- matrix(NA_real_, nrow = m_grid, ncol = length(sel))
  for (j in seq_along(sel)){
    a  <- sel[[j]]$abscissa; r <- sel[[j]]$radius
    ok <- is.finite(a) & is.finite(r); a <- a[ok]; r <- r[ok]
    ins <- grid >= min(a) & grid <= max(a)                # observed range only
    mat[ins, j] <- approx(a, r, xout = grid[ins], ties = "ordered")$y
  }
  rownames(mat) <- as.character(grid)
  colnames(mat) <- paste0("subj_", seq_along(sel))
  list(mat = mat, grid = grid)
}

asm <- assemble_radius_matrix(subjects, TARGET_TYPES, M_GRID)
po  <- asm$mat          # m x n, rows = abscissa, cols = subjects, NA = unobserved
t   <- asm$grid
n   <- ncol(po); m <- nrow(po)
GROUP_LABEL <- paste(TARGET_TYPES, collapse = "+")

# --- Diagnostic: abscissa convention and fragment structure -------------------
sel <- Filter(function(s) s$group %in% TARGET_TYPES, subjects)
rgs <- do.call(rbind, lapply(sel, function(s) range(s$abscissa)))
cat(sprintf("Abscissa global range: [%.3g, %.3g]\n", t[1], t[m]))

cat("Per-subject abscissa ranges (first 5):\n"); print(head(round(rgs, 3), 5))

# --- Sanity checks on the partial-observation structure -----------------------
qn       <- rowMeans(!is.na(po))                # observability at each grid point
obs_frac <- colMeans(!is.na(po))                # observed fraction per subject

cat(sprintf("Group '%s': n = %d subjects on m = %d grid points.\n", GROUP_LABEL, n, m))

cat(sprintf("Observed fraction per subject: mean %.3f (range %.3f-%.3f).\n",
            mean(obs_frac), min(obs_frac), max(obs_frac)))

cat(sprintf("Common-domain fraction (q_n == 1): %.3f\n", mean(qn >= 1 - 1e-9)))

if (all(qn >= 1 - 1e-9))
  stop("Every grid point is observed by all subjects: the fragment structure is ",
       "absent. You are likely using the ALIGNED/common-grid version - get the raw data.")


# ESTIMATION OF LAMBDA
#---------------------------------------------------------------
process_fragments <- function(data_mn, t, monotonize, normalize_first, amp_fun){
  proc <- data_mn
  if (normalize_first){
    amp  <- amp_fun(proc, t)                    # amplitude estimates (length n)
    proc <- sweep(proc, 2, amp, "/")
  }
  if (monotonize) proc <- apply(proc, 2, monot_fragment)
  rownames(proc) <- as.character(t)
  colnames(proc) <- colnames(data_mn)
  proc
}

# Select the deepest fragment 
select_k <- function(data_mn, t, monotonize, normalize_first, amp_fun){
  proc     <- process_fragments(data_mn, t, monotonize, normalize_first, amp_fun)
  d_sorted <- POIFD(proc, type = DEPTH)         
  d        <- d_sorted[colnames(data_mn)]       
  list(k = unname(which.max(d)), depth = d)
}

estimate_lambda <- function(data_mn, raw_mn, t, monotonize, normalize_first, amp_fun){
  if (is.null(colnames(data_mn))) colnames(data_mn) <- paste0("subj_", seq_len(ncol(data_mn)))
  sk <- select_k(data_mn, t, monotonize, normalize_first, amp_fun)
  k  <- sk$k
  
  # The consistency result holds in the time warping model, i.e. for the
  # normalized curves X_i* = X_i / A_i (||lambda||_inf = 1). The estimate of lambda
  # is therefore the complete normalized curve of the selected subject, not the
  # raw one: reporting raw X_k would estimate A_k * lambda, not lambda. Thus, we
  # first select the deepest curve (in the normalized sample), we reconstruct the selected 
  # normalized curve
  
  src_mn <- raw_mn
  amp    <- rep(1, ncol(raw_mn))          
  if (normalize_first){
    amp    <- amp_fun(raw_mn, t)
    src_mn <- sweep(raw_mn, 2, amp, "/")
  }
  
  if (anyNA(src_mn[, k])){
    # Per-curve id_recons is broken in the package for index > 1, so
    # recon_envelope reconstructs all incomplete curves in one call, take column k
    rec_full   <- recon_envelope(src_mn, t)
    lambda_hat <- as.numeric(rec_full[, k])
    if (!all(is.finite(lambda_hat)))
      stop("Envelope reconstruction returned non-finite values for the selected curve ",
           colnames(raw_mn)[k], ".")
  } else {
    lambda_hat <- as.numeric(src_mn[, k])
  }
  list(k = k, depth = sk$depth, lambda_hat = lambda_hat, amp = amp)
}

est <- estimate_lambda(po, po, t, MONOTONIZE, NORMALIZE_BEFORE_DEPTH, AMP_FUN)
Ak             <- est$amp[est$k]              
lambda_hat_raw <- Ak * est$lambda_hat         

cat(sprintf("\nDeepest subject (estimate of lambda): %s  (observed fraction %.3f)\n",
            colnames(po)[est$k], obs_frac[est$k]))


cat(sprintf("Observed abscissa range of the selected subject: [%.3f, %.3f]\n",
            range(t[!is.na(po[, est$k])])[1], range(t[!is.na(po[, est$k])])[2]))

cat("Summary of lambda_hat (normalized, ||lambda||_inf = 1):\n")
print(summary(est$lambda_hat))
cat(sprintf("A_hat_k (caliber of the representative subject) = %.3f\n", Ak))
cat("Summary of A_hat_k * lambda_hat (raw radius units):\n")
print(summary(lambda_hat_raw))
cat(sprintf("NAs in lambda_hat: %d\n", sum(is.na(est$lambda_hat))))



# DECISION DIAGNOSTICS  (descriptive)
#---------------------------------------------------------------
# Information on 2 practical choices:
#
#  (i) Normalization order: normalize-first is preferable only
#      when amplitude variation is appreciable. otherwise computing depth on raw
#      fragments avoids injecting estimation error. We quantify amplitude
#      dispersion (mean-trend estimates rescaled to mean 1, CV = SD).
#
#  (ii) Monotonization: naive fragment monotonization helps
#      only at high observability.

amp_hat <- AMP_FUN(po, t)
amp_m1  <- amp_hat / mean(amp_hat)
cat("\n--- (i) Amplitude dispersion (mean-trend, rescaled to mean 1) ---\n")
cat(sprintf("CV (= SD) = %.3f; range %.3f-%.3f.\n", sd(amp_m1), min(amp_m1), max(amp_m1)))
cat("    Reference (Experiment 5): normalize-first dominates select-then-normalize\n")
cat("    when sigma_amp/mean >= ~0.15 at every observability level.\n")

cat("\n--- (ii) Observability regime (relevant for monotonization) ---\n")
cat(sprintf("Per-subject observed fraction: mean %.3f, median %.3f, min %.3f.\n",
            mean(obs_frac), median(obs_frac), min(obs_frac)))

cfgs <- expand.grid(monotonize = c(FALSE, TRUE), normalize_first = c(FALSE, TRUE))
cmp  <- do.call(rbind, lapply(seq_len(nrow(cfgs)), function(r){
  sk <- select_k(po, t, cfgs$monotonize[r], cfgs$normalize_first[r], AMP_FUN)
  data.frame(monotonize      = cfgs$monotonize[r],
             normalize_first = cfgs$normalize_first[r],
             selected        = colnames(po)[sk$k],
             obs_frac        = round(unname(obs_frac[sk$k]), 3))
}))
cat("\n--- Selected deepest subject across configurations ---\n")
print(cmp, row.names = FALSE)
cat(sprintf("Configurations selecting the same subject as the main estimate (%s): %d / 4\n",
            colnames(po)[est$k], sum(cmp$selected == colnames(po)[est$k])))

# 6 deepest curves
sk_main <- select_k(po, t, MONOTONIZE, NORMALIZE_BEFORE_DEPTH, AMP_FUN)
ord     <- order(sk_main$depth, decreasing = TRUE)
cat("\n--- Depth ranking under the adopted configuration (top 6) ---\n")
print(head(data.frame(subject  = colnames(po)[ord],
                      depth    = round(sk_main$depth[ord], 4),
                      obs_frac = round(unname(obs_frac[ord]), 3)), 6),
      row.names = FALSE)

# PLOTS
#--------------------------------------------

okabe_ito <- c("#009E73", "#E69F00", "#0072B2", "#CC79A7")

theme_app <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

df_frag <- do.call(rbind, lapply(seq_len(n), function(j)
  data.frame(t = t, value = po[, j], id = colnames(po)[j])))

# raw fragments via the package plot 
pdf("aneurisk_fragments.pdf", width = 7, height = 4)
print(plotPOFD(po))
dev.off()

# central estimate over the fragment cloud
g_lh <- ggplot(df_frag, aes(t, value, group = id)) +
  geom_line(color = "grey75", linewidth = 0.4, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = lambda_hat_raw),
            aes(t, value), inherit.aes = FALSE,
            color = okabe_ito[3], linewidth = 1.1) +
  labs(x = "curvilinear abscissa", y = "radius",
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*
                        "): partially observed radius profiles and "*hat(A)[k]*hat(lambda))) +
  theme_app
ggsave("aneurisk_lambda_hat.pdf", g_lh, width = 7, height = 4, device = cairo_pdf)

# lambda_hat: observed vs reconstructed part of the deepest subject
obs_k <- !is.na(po[, est$k])
g_recon <- ggplot() +
  geom_line(data = df_frag, aes(t, value, group = id),
            color = "grey85", linewidth = 0.3, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = lambda_hat_raw),
            aes(t, value, color = "reconstructed"), linewidth = 1.1) +
  geom_line(data = data.frame(t = t, value = ifelse(obs_k, po[, est$k], NA)),
            aes(t, value, color = "observed"), linewidth = 1.1, na.rm = TRUE) +
  scale_color_manual(values = c(observed = okabe_ito[3], reconstructed = okabe_ito[2]),
                     name = NULL) +
  labs(x = "curvilinear abscissa", y = "radius",
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*"): "*hat(A)[k]*hat(lambda)*
                        ", observed vs reconstructed")) +
  theme_app
ggsave("aneurisk_lambda_obs_recon.pdf", g_recon, width = 7, height = 4.2,
       device = cairo_pdf)
cat(sprintf("lambda_hat observed on %.1f%% of the domain, reconstructed on %.1f%%.\n",
            100 * mean(obs_k), 100 * mean(!obs_k)))

# lambda_hat 
po_norm_all  <- sweep(po, 2, est$amp, "/")       
df_frag_norm <- do.call(rbind, lapply(seq_len(n), function(j)
  data.frame(t = t, value = po_norm_all[, j], id = colnames(po)[j])))
g_lambda_norm <- ggplot() +
  geom_line(data = df_frag_norm, aes(t, value, group = id),
            color = "grey85", linewidth = 0.3, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = est$lambda_hat),
            aes(t, value, color = "reconstructed"), linewidth = 1.1) +
  geom_line(data = data.frame(t = t, value = ifelse(obs_k, po_norm_all[, est$k], NA)),
            aes(t, value, color = "observed"), linewidth = 1.1, na.rm = TRUE) +
  scale_color_manual(values = c(observed = okabe_ito[3], reconstructed = okabe_ito[2]),
                     name = NULL) +
  labs(x = "curvilinear abscissa", y = "normalized radius",
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*"): "*hat(lambda)*
                        " (normalized), observed vs reconstructed")) +
  theme_app
ggsave("aneurisk_lambda_normalized.pdf", g_lambda_norm, width = 7, height = 4.2,
       device = cairo_pdf)

# raw scale and normalized scale
p_raw <- ggplot() +
  geom_line(data = df_frag, aes(t, value, group = id),
            color = "grey85", linewidth = 0.3, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = lambda_hat_raw),
            aes(t, value), color = okabe_ito[3], linewidth = 1.1) +
  labs(x = "curvilinear abscissa", y = "radius",
       title = expression(hat(A)[k] * hat(lambda) * "  (radius scale)")) +
  theme_app + theme(plot.title = element_text(size = 11))
p_norm <- ggplot() +
  geom_line(data = df_frag_norm, aes(t, value, group = id),
            color = "grey85", linewidth = 0.3, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = est$lambda_hat),
            aes(t, value), color = okabe_ito[3], linewidth = 1.1) +
  labs(x = "curvilinear abscissa", y = "normalized radius",
       title = expression(hat(lambda) * "  (normalized scale)")) +
  theme_app + theme(plot.title = element_text(size = 11))

g_combined <- (p_raw | p_norm)
ggsave("aneurisk_lambda_combined.pdf", g_combined, width = 9.5, height = 4.4,
       device = cairo_pdf)

# lambda_hat vs cross-sectional summaries 
cs_mean   <- rowMeans(po, na.rm = TRUE)
cs_median <- apply(po, 1, median, na.rm = TRUE)
df_cmp <- rbind(
  data.frame(t = t, value = cs_mean,        est = "mean"),
  data.frame(t = t, value = cs_median,      est = "median"),
   data.frame(t = t, value = lambda_hat_raw,  est = "lambda_hat"))
df_cmp$est <- factor(df_cmp$est, levels = c("mean", "median", "lambda_hat"))
csa_cols <- c(lambda_hat = okabe_ito[3], mean = okabe_ito[2], median = okabe_ito[1])
csa_labs <- c(expression(hat(A)[k]*hat(lambda)),
              expression("cross-sectional mean"),
              expression("cross-sectional median"))
g_cmp <- ggplot() +
  geom_line(data = df_frag, aes(t, value, group = id),
            color = "grey85", linewidth = 0.3, na.rm = TRUE) +
  geom_line(data = subset(df_cmp, est == "mean"),
    aes(t, value, color = est),
    linewidth = 0.7,
    linetype = "dashed") +
  geom_line(data = subset(df_cmp, est == "median"),
    aes(t, value, color = est),
    linewidth = 0.7,
    alpha = 0.65) +
  geom_line(data = subset(df_cmp, est == "lambda_hat"),
    aes(t, value, color = est),
    linewidth = 1.2,
    alpha = 0.65) +
  scale_color_manual(values = csa_cols,
    breaks = c("lambda_hat", "mean", "median"),
    labels = csa_labs,
    name = NULL) +
  labs(x = "curvilinear abscissa",
    y = "radius",
    title = bquote("AneuRisk65 (" * .(GROUP_LABEL) * "): " *
                     hat(A)[k] * hat(lambda) *
                     " vs cross-sectional summaries")) +
  theme_app

ggsave("aneurisk_lambda_vs_csa.pdf", g_cmp, width = 7, height = 4.2,
       device = cairo_pdf)

cat("\nSaved: aneurisk_fragments.pdf (aux), aneurisk_lambda_hat.pdf (aux),",
    "aneurisk_lambda_obs_recon.pdf, aneurisk_lambda_vs_csa.pdf\n")

# Descriptive summary table for the chapter 
summary_tab <- data.frame(
  quantity = c("subjects (group)", "grid points", "mean obs. fraction",
               "median obs. fraction", "min obs. fraction", "common-domain fraction",
               "amplitude CV (mean-trend)", "selected subject", "selected obs. fraction",
               "lambda_hat reconstructed fraction", "selected-subject MBD depth"),
  value = c(sprintf("%d (%s)", n, GROUP_LABEL), m,
            round(mean(obs_frac), 3), round(median(obs_frac), 3), round(min(obs_frac), 3),
            round(mean(qn >= 1 - 1e-9), 3), round(sd(amp_m1), 3),
            colnames(po)[est$k], round(unname(obs_frac[est$k]), 3),
            round(mean(is.na(po[, est$k])), 3), round(max(est$depth), 4)))
print(summary_tab, row.names = FALSE)
write.csv(summary_tab, "aneurisk_summary.csv", row.names = FALSE)


# Effect of amplitude normalization 
amp_hat_all <- AMP_FUN(po, t)
po_norm     <- sweep(po, 2, amp_hat_all, "/")
df_norm <- rbind(
  data.frame(t = rep(t, n), value = as.vector(po),
             id = rep(colnames(po), each = m), step = "raw~fragments"),
  data.frame(t = rep(t, n), value = as.vector(po_norm),
             id = rep(colnames(po), each = m), step = "normalized~by~hat(A)[i]"))
df_norm$step <- factor(df_norm$step,
                       levels = c("raw~fragments", "normalized~by~hat(A)[i]"))
g_norm <- ggplot(df_norm, aes(t, value, group = id)) +
  geom_line(color = "grey55", linewidth = 0.3, na.rm = TRUE) +
  facet_wrap(~ step, scales = "free_y", labeller = label_parsed) +
  labs(x = "curvilinear abscissa", y = "radius",
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*
                        "): amplitude normalization (Sec. 4.5.1)")) +
  theme_app
ggsave("aneurisk_normalization.pdf", g_norm, width = 8, height = 3.6,
       device = cairo_pdf)

# Fragments shaded by POIFD depth; deepest fragment in black 
dep    <- est$depth                                 
df_dep <- data.frame(t = rep(t, n), value = as.vector(po),
                     id = rep(colnames(po), each = m),
                     depth = rep(unname(dep[colnames(po)]), each = m))
g_dep <- ggplot() +
  geom_line(data = df_dep, aes(t, value, group = id, color = depth),
            linewidth = 0.4, na.rm = TRUE) +
  geom_line(data = data.frame(t = t, value = po[, est$k]),
            aes(t, value), color = "black", linewidth = 1.1, na.rm = TRUE) +
  scale_color_viridis_c(option = "viridis", name = "POIFD depth") +
  labs(x = "curvilinear abscissa", y = "radius",
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*
                        "): fragments by depth; deepest in black")) +
  theme_app
ggsave("aneurisk_depth_colored.pdf", g_dep, width = 7, height = 4.2,
       device = cairo_pdf)

# Pointwise observability profile q_n(t) 
df_qn <- data.frame(t = t, qn = qn)
g_qn <- ggplot(df_qn, aes(t, qn)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey70") +
  geom_line(color = okabe_ito[1], linewidth = 0.9, na.rm = TRUE) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "curvilinear abscissa",
       y = expression(observability ~ q[n](t)),
       title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*
                        "): pointwise observability "*q[n](t))) +
  theme_app
ggsave("aneurisk_observability.pdf", g_qn, width = 7, height = 3.6,
       device = cairo_pdf)

cat("\nSaved: aneurisk_normalization.pdf (optional), aneurisk_depth_colored.pdf,",
    "aneurisk_observability.pdf\n")

# lambda_hat (obs vs recon) with the observability below
p_top <- g_recon +
  labs(title = bquote("AneuRisk65 ("*.(GROUP_LABEL)*"): "*hat(A)[k]*hat(lambda)*
                        " and observability"),
       x = NULL) +
  theme(legend.position = "top",
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_bot <- ggplot(df_qn, aes(t, qn)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey70") +
  geom_line(color = "grey25", linewidth = 0.9, na.rm = TRUE) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "curvilinear abscissa", y = expression(q[n](t))) +
  theme_app + theme(legend.position = "none")

g_stack <- p_top / p_bot + plot_layout(heights = c(3, 1))
ggsave("aneurisk_lambda_obs_recon_qn.pdf", g_stack,
       width = 7, height = 5.4, device = cairo_pdf)

