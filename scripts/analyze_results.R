#!/usr/bin/env Rscript
# ==============================================================================
# NormsABM Full Production Statistical Analysis (n_sim = 100, results/full/)
#
# Six analytical modules:
#   1. Run-level metric extraction across all 4,092,000 trajectories
#      (normalised spillover, four polarisation metrics, equilibrium regimes,
#       and welfare/coordination metrics), canonically oriented by preference
#      amenability (g_res_pref <= g_amen_pref).
#   2. Descriptive analyses of spillover, polarisation, regimes, and welfare.
#   3. Parameter-specific contributions to social tipping, spillover, and
#      polarisation (exact factorial ANOVA, ranger permutation importance,
#      and permutation SHAP + marginal effect profiles).
#   4. Stage 1 environment characterization adapting 261116_Results.pdf
#      (Slides 5-17) to the SQ-equilibrium model: run-level and 660-environment
#      typology, rpart decision trees, impurity importance, exact 5-feature
#      coalition SHAP, lower-triangle heatmaps, and Stage-1 structural levers.
#   5. Stage 2 optimal intervention selection adapting 261116_Results.pdf
#      (Slides 18-34) across targetSuccess = 0 and 1 and phi in {0.2, 0.5, 0.7}.
#   6. Minimal tipping threshold (phi*) frontier, 2-manager vs. employee
#      cost-benefit comparison, and reverse-perspective target risk & regret.
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(viridis)
  library(rpart)
  library(rpart.plot)
  library(ranger)
})

set.seed(20261201L)
t_script_start <- proc.time()[["elapsed"]]

# Resolve repository root whether run from workspace root or scripts/.
resolve_repo_root <- function() {
  if (file.exists("Project.toml") && dir.exists("results")) {
    return(normalizePath(".", winslash = "/", mustWork = TRUE))
  }
  if (file.exists("../Project.toml") && dir.exists("../results")) {
    return(normalizePath("..", winslash = "/", mustWork = TRUE))
  }
  stop("Run this script from the repository root or scripts/ directory.")
}

repo_root <- resolve_repo_root()
full_dir <- file.path(repo_root, "results", "full")
runs_dir <- file.path(full_dir, "runs_by_pair")
data_xi_path <- file.path(repo_root, "data", "realised_xi_by_pair.csv")
tables_dir <- file.path(repo_root, "results", "analysis_tables")
fig_dir <- file.path(repo_root, "figures", "analysis")
by_phi_dir <- file.path(fig_dir, "by_phi")
st1_hm_dir <- file.path(by_phi_dir, "stage1_heatmaps")
st1_tr_dir <- file.path(by_phi_dir, "stage1_trees")
st2_hm_dir <- file.path(by_phi_dir, "stage2_heatmaps")
st2_tr_dir <- file.path(by_phi_dir, "stage2_trees")

for (d_path in c(tables_dir, fig_dir, st1_hm_dir, st1_tr_dir, st2_hm_dir, st2_tr_dir)) {
  dir.create(d_path, recursive = TRUE, showWarnings = FALSE)
}

# ------------------------------------------------------------------------------
# Plotting & Export Utilities
# ------------------------------------------------------------------------------
theme_pub <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.35),
      axis.line = element_line(color = "#374151", linewidth = 0.45),
      axis.ticks = element_line(color = "#374151", linewidth = 0.35),
      axis.title = element_text(color = "#111827"),
      axis.text = element_text(color = "#374151"),
      plot.title = element_text(color = "#111827", face = "bold", size = base_size * 1.08),
      plot.subtitle = element_text(color = "#4B5563", size = base_size * 0.88),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text = element_text(color = "#111827", face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size * 0.9),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_fig_pair <- function(plot_obj, stem, width, height, dpi = 300, out_dir = fig_dir) {
  path_stem <- file.path(out_dir, stem)
  ggsave(paste0(path_stem, ".pdf"), plot = plot_obj, width = width, height = height, units = "in", device = "pdf")
  ggsave(paste0(path_stem, ".png"), plot = plot_obj, width = width, height = height, units = "in", dpi = dpi)
}

blend_with_white <- function(hex_vec, alpha_vec) {
  rgb_mat <- col2rgb(hex_vec)
  r <- round(rgb_mat[1, ] * alpha_vec + 255.0 * (1.0 - alpha_vec))
  g <- round(rgb_mat[2, ] * alpha_vec + 255.0 * (1.0 - alpha_vec))
  b <- round(rgb_mat[3, ] * alpha_vec + 255.0 * (1.0 - alpha_vec))
  rgb(r, g, b, maxColorValue = 255)
}

save_rpart_pair <- function(tree_obj, stem, main_title, sub_title = "",
                            box_palette = "auto", class_hex_map = NULL,
                            class_lab_map = NULL, extra = 104,
                            width = 10.5, height = 6.8, cex = NULL, tweak = 1.0,
                            out_dir = fig_dir) {
  path_stem <- file.path(out_dir, stem)

  use_explicit_cols <- !is.null(class_hex_map) && identical(tree_obj$method, "class")
  node_cols <- NULL
  ylevels <- NULL
  if (use_explicit_cols) {
    ylevels <- attr(tree_obj, "ylevels")
    k_cls <- length(ylevels)
    pred_idx <- tree_obj$frame$yval
    pred_cls <- ylevels[pred_idx]
    yval2 <- tree_obj$frame$yval2
    p_maj <- vapply(seq_len(nrow(tree_obj$frame)), function(i) {
      as.numeric(yval2[i, k_cls + 1L + pred_idx[i]])
    }, numeric(1))
    # Tint each semantic hue cleanly from light pastel (mixed) to rich pastel (pure) so black text stays crisp.
    alpha_vec <- pmin(pmax(0.18 + 0.44 * p_maj, 0.22), 0.62)
    node_cols <- blend_with_white(unname(class_hex_map[pred_cls]), alpha_vec)
  }

  draw_fn <- function() {
    par(mar = c(1.5, 1.0, 3.8, 1.0))
    plot_args <- list(
      x = tree_obj,
      type = 2,
      extra = extra,
      fallen.leaves = TRUE,
      roundint = FALSE,
      shadow.col = "gray92",
      branch.lty = 1,
      branch.col = "#4B5563",
      main = main_title
    )
    if (use_explicit_cols) {
      plot_args$box.col <- node_cols
      plot_args$legend.x <- NA
    } else {
      plot_args$box.palette <- box_palette
    }
    if (is.null(cex)) {
      plot_args$tweak <- tweak
    } else {
      plot_args$cex <- cex
    }
    do.call(rpart.plot, plot_args)

    if (use_explicit_cols) {
      leg_labs <- if (!is.null(class_lab_map)) {
        ifelse(ylevels %in% names(class_lab_map), unname(class_lab_map[ylevels]), ylevels)
      } else {
        ylevels
      }
      leg_cols <- blend_with_white(unname(class_hex_map[ylevels]), rep(0.54, length(ylevels)))
      legend(
        "topleft",
        legend = paste0(seq_along(ylevels), ". ", leg_labs),
        fill = leg_cols,
        border = "#374151",
        bty = "n",
        cex = 0.84,
        title = "Class order (box probs.)",
        title.adj = 0
      )
    }
    if (nzchar(sub_title)) {
      mtext(sub_title, side = 3, line = 0.2, cex = 0.82, col = "#4B5563")
    }
  }
  pdf(paste0(path_stem, ".pdf"), width = width, height = height)
  draw_fn()
  dev.off()

  png(paste0(path_stem, ".png"), width = width, height = height, units = "in", res = 300)
  draw_fn()
  dev.off()
}

# Color palettes (Okabe-Ito & consistent colorblind-safe categorical schemes; M is purple across all target figures)
target_cols <- c(
  E_Amenable  = "#0072B2",
  E_Random    = "#009E73",
  E_Resistant = "#D55E00",
  M           = "#7C3AED"
)
target_labels <- c(
  E_Amenable  = "Employees: Amenable",
  E_Random    = "Employees: Random",
  E_Resistant = "Employees: Resistant",
  M           = "Managers (M)"
)

stage2_cols <- c(
  E_Amenable    = "#0072B2",
  E_Random      = "#009E73",
  E_Resistant   = "#D55E00",
  M             = "#7C3AED",
  Tie_Multi_Tip = "#EAB308",
  No_Spillover  = "#D1D5DB"
)
stage2_labels <- c(
  E_Amenable    = "Amenable (E)",
  E_Random      = "Random (E)",
  E_Resistant   = "Resistant (E)",
  M             = "Managers (M)",
  Tie_Multi_Tip = "Tie (Multiple Tip)",
  No_Spillover  = "No Spillover (<2pp)"
)

regime_lisa_cols <- c(
  Full_Alt     = "#009E73",
  Partial      = "#E69F00",
  Polarization = "#7C3AED",
  SQ           = "#D55E00"
)
regime_lisa_labels <- c(
  Full_Alt     = "Full Alt (>=80% both)",
  Partial      = "Partial / Intermediate",
  Polarization = "Polarization (<=20% / >=80%)",
  SQ           = "SQ Persistence (<=20% both)"
)

regime_spill_cols <- c(
  Full_Tipping        = "#009E73",
  Partial_Spillover   = "#56B4E9",
  Polarization        = "#7C3AED",
  No_Spillover_LockIn = "#D55E00"
)
regime_spill_labels <- c(
  Full_Tipping        = "Full Tipping (>=80% both)",
  Partial_Spillover   = "Partial Spillover (>5pp)",
  Polarization        = "Polarization (>=60pp gap)",
  No_Spillover_LockIn = "No-Spillover Lock-In (<=5pp)"
)

env_scenario_cols <- c(
  Broadly_Tippable   = "#009E73",
  Target_Selective   = "#E69F00",
  Polarization_Prone = "#7C3AED",
  SQ_Locked          = "#D55E00"
)
env_scenario_labels <- c(
  Broadly_Tippable   = "Broadly Tippable (>=3 targets)",
  Target_Selective   = "Target-Selective (1-2 targets)",
  Polarization_Prone = "Polarization-Prone (no full tip)",
  SQ_Locked          = "SQ-Locked (no tip / no pol.)"
)

TS_LAB_LEVELS <- c("Soft Intervention (targetSuccess = 0)", "Hard Intervention (targetSuccess = 1)")
TS_SHORT_LEVELS <- c("Soft (targetSuccess = 0)", "Hard (targetSuccess = 1)")
ts_long_factor <- function(ts) factor(ifelse(ts == 0L, TS_LAB_LEVELS[1], TS_LAB_LEVELS[2]), levels = TS_LAB_LEVELS)
ts_short_factor <- function(ts) factor(ifelse(ts == 0L, TS_SHORT_LEVELS[1], TS_SHORT_LEVELS[2]), levels = TS_SHORT_LEVELS)

# Preference amenability codes matching 261116_Results.pdf (-2 = EL resistant .. +2 = ER amenable)
AMEN_MAP <- c(EL = -2L, ML = -1L, SYM = 0L, MR = 1L, ER = 2L)
AMEN_LAB_LEVELS <- c("EL (-2)", "ML (-1)", "SYM (0)", "MR (+1)", "ER (+2)")
amen_to_label <- function(code) {
  factor(AMEN_LAB_LEVELS[match(code, c(-2L, -1L, 0L, 1L, 2L))], levels = AMEN_LAB_LEVELS)
}

# ------------------------------------------------------------------------------
# Authoritative Normalised Polarisation (F_ST / F_ST_max) & Spillover Metrics
# (Reconciled from legacy generate_df_forall_exe.R for SQ-equilibrium baselines)
# ------------------------------------------------------------------------------
compute_fst_vec <- function(p1, p2) {
  p_bar <- 0.5 * (p1 + p2)
  out <- rep(0.0, length(p_bar))
  active <- (p_bar > 1e-8) & (p_bar < 1.0 - 1e-8)
  if (any(active)) {
    # For two equal-sized groups, mean((p_vec - p_bar)^2) = 0.25 * (p1 - p2)^2
    var_between <- 0.25 * (p1[active] - p2[active])^2
    val <- var_between / (p_bar[active] * (1.0 - p_bar[active]))
    out[active] <- pmin(pmax(val, 0.0), 1.0)
  }
  out
}

compute_fst_max_vec <- function(p_bar) {
  p1_m <- fifelse(p_bar <= 0.5, 0.0, 1.0)
  p2_m <- fifelse(p_bar <= 0.5, 2.0 * p_bar, 2.0 * p_bar - 1.0)
  out <- compute_fst_vec(p1_m, p2_m)
  out[p_bar <= 1e-8 | p_bar >= 1.0 - 1e-8] <- 0.0
  out
}

compute_fst_rel_vec <- function(fst, fst_max) {
  fifelse(fst_max <= 1e-8, 0.0, pmin(pmax(fst / fst_max, 0.0), 1.0))
}

cfst_norm_metric_vec <- function(f_pre, f_post) {
  diff <- f_post - f_pre
  out <- rep(0.0, length(diff))
  inc <- (diff > 1e-8) & (f_pre < 1.0 - 1e-8)
  dec <- (diff < -1e-8) & (f_pre > 1e-8)
  if (any(inc)) out[inc] <- pmin(pmax(diff[inc] / (1.0 - f_pre[inc]), -1.0), 1.0)
  if (any(dec)) out[dec] <- pmin(pmax(diff[dec] / f_pre[dec], -1.0), 1.0)
  out
}

spillover_metric_vec <- function(p, phi_eff) {
  diff <- p - phi_eff
  out <- rep(0.0, length(diff))
  active <- abs(diff) > 1e-8
  if (any(active)) {
    in_open <- active & (phi_eff > 1e-8) & (phi_eff < 1.0 - 1e-8)
    denom <- rep(1.0, length(diff))
    denom[in_open] <- fifelse(p[in_open] > phi_eff[in_open], 1.0 - phi_eff[in_open], phi_eff[in_open])
    out[active] <- pmin(pmax(diff[active] / denom[active], -1.0), 1.0)
  }
  out
}

# ------------------------------------------------------------------------------
# Exact On-Manifold Conditional Coalition Shapley Helper (Zero Extrapolation)
# ------------------------------------------------------------------------------
# Computes exact Shapley values over all 2^p feature subsets using the exact
# empirical conditional expectation v(S) = E[f(X) | X_S = x_S] on the observed
# factorial design X_df.
#   - On strictly orthogonal complete Cartesian grids (e.g., 4-factor Stage 1
#     or 7-factor employee cells), this equals exact full-background
#     interventional SHAP identically with zero background sampling noise.
#   - On constrained grids (e.g., g_res_pref <= g_amen_pref or deduplicated M),
#     every coalition stays 100% on-manifold (zero impossible min > max rows).
exact_coalition_shap_cond <- function(pred_vec, X_df, feat_names) {
  p <- length(feat_names)
  n <- nrow(X_df)
  stopifnot(length(pred_vec) == n, p >= 1L, p <= 10L)

  # Build clean exact string/integer keys so floating-point values group reliably.
  dt_work <- data.table(.row_id = seq_len(n), .pred = as.numeric(pred_vec))
  key_cols <- paste0("k_", seq_len(p))
  for (j in seq_len(p)) {
    v <- X_df[[feat_names[j]]]
    if (is.numeric(v) && !is.integer(v)) {
      dt_work[, (key_cols[j]) := sprintf("%.6f", v)]
    } else {
      dt_work[, (key_cols[j]) := as.character(v)]
    }
  }
  stopifnot(nrow(unique(dt_work, by = key_cols)) == n)

  w_by_k <- vapply(0:(p - 1L), function(k) {
    factorial(k) * factorial(p - k - 1L) / factorial(p)
  }, numeric(1))

  n_masks <- bitwShiftL(1L, p)
  v_mat <- matrix(0.0, nrow = n, ncol = n_masks)
  v_mat[, 1L] <- mean(pred_vec)
  v_mat[, n_masks] <- pred_vec

  if (n_masks > 2L) {
    for (mask in 1L:(n_masks - 2L)) {
      sel <- which(vapply(seq_len(p), function(j) bitwAnd(mask, bitwShiftL(1L, j - 1L)) != 0L, logical(1)))
      cols_s <- key_cols[sel]
      dt_work[, .v_tmp := mean(.pred), by = cols_s]
      v_mat[, mask + 1L] <- dt_work$.v_tmp
    }
  }

  shap_mat <- matrix(0.0, nrow = n, ncol = p)
  colnames(shap_mat) <- feat_names
  for (j in seq_len(p)) {
    bit_j <- bitwShiftL(1L, j - 1L)
    for (mask in 0L:(n_masks - 1L)) {
      if (bitwAnd(mask, bit_j) == 0L) {
        k <- sum(as.integer(intToBits(mask))[1:p])
        shap_mat[, j] <- shap_mat[, j] + w_by_k[k + 1L] * (v_mat[, bitwOr(mask, bit_j) + 1L] - v_mat[, mask + 1L])
      }
    }
  }

  eff_err <- max(abs(rowSums(shap_mat) - (pred_vec - mean(pred_vec))))
  stopifnot(eff_err < 1e-10)

  list(
    shap = shap_mat,
    mean_abs_shap = colMeans(abs(shap_mat)),
    efficiency_max_err = eff_err
  )
}

# Legacy interventional helpers retained for reference (unused in production plots)
exact_coalition_shap_5f <- function(rf_model, X_explain, X_bg, feat_names,
                                    pred_extract_fn, num_threads = 4L) {
  p <- length(feat_names)
  stopifnot(p == 5L)
  n_exp <- nrow(X_explain)
  n_bg <- nrow(X_bg)

  # Precompute Shapley weights w(k, p) = k! (p - k - 1)! / p!
  w_by_k <- vapply(0:(p - 1L), function(k) {
    factorial(k) * factorial(p - k - 1L) / factorial(p)
  }, numeric(1))

  n_masks <- bitwShiftL(1L, p)
  v_mat <- matrix(0.0, nrow = n_exp, ncol = n_masks)

  # mask = 0 (empty set): baseline expectation over X_bg
  pred_bg <- pred_extract_fn(predict(rf_model, data = X_bg, num.threads = num_threads))
  v_mat[, 1L] <- mean(pred_bg)

  # mask = 2^p - 1 (full set): direct model predictions on X_explain
  pred_exp <- pred_extract_fn(predict(rf_model, data = X_explain, num.threads = num_threads))
  v_mat[, n_masks] <- pred_exp

  # Pre-expanded background and explain indices for vectorized coalition evaluation
  idx_exp <- rep(seq_len(n_exp), each = n_bg)
  idx_bg <- rep(seq_len(n_bg), times = n_exp)
  X_exp_rep <- X_explain[idx_exp, feat_names, drop = FALSE]
  X_bg_rep <- X_bg[idx_bg, feat_names, drop = FALSE]

  for (mask in 1L:(n_masks - 2L)) {
    hyb <- X_bg_rep
    for (j in seq_len(p)) {
      if (bitwAnd(mask, bitwShiftL(1L, j - 1L)) != 0L) {
        hyb[[j]] <- X_exp_rep[[j]]
      }
    }
    pr <- pred_extract_fn(predict(rf_model, data = hyb, num.threads = num_threads))
    v_mat[, mask + 1L] <- colMeans(matrix(pr, nrow = n_bg, ncol = n_exp))
  }

  shap_mat <- matrix(0.0, nrow = n_exp, ncol = p)
  colnames(shap_mat) <- feat_names

  for (j in seq_len(p)) {
    bit_j <- bitwShiftL(1L, j - 1L)
    for (mask in 0L:(n_masks - 1L)) {
      if (bitwAnd(mask, bit_j) == 0L) {
        k <- sum(as.integer(intToBits(mask))[1:p])
        shap_mat[, j] <- shap_mat[, j] + w_by_k[k + 1L] * (v_mat[, bitwOr(mask, bit_j) + 1L] - v_mat[, mask + 1L])
      }
    }
  }

  # Exact Shapley efficiency assertion: sum_j phi_j(x) == f(x) - E[f(X_bg)]
  eff_err <- max(abs(rowSums(shap_mat) - (pred_exp - mean(pred_bg))))
  stopifnot(eff_err < 1e-10)

  list(
    shap = shap_mat,
    mean_abs_shap = colMeans(abs(shap_mat)),
    efficiency_max_err = eff_err
  )
}

mc_perm_shap <- function(rf_model, X_explain, X_bg, feat_names,
                         pred_extract_fn, n_perm = 40L, seed = 42L, num_threads = 4L) {
  set.seed(seed)
  p <- length(feat_names)
  n_exp <- nrow(X_explain)
  n_bg <- nrow(X_bg)

  shap_accum <- matrix(0.0, nrow = n_exp, ncol = p)
  colnames(shap_accum) <- feat_names
  pred_exp <- pred_extract_fn(predict(rf_model, data = X_explain[, feat_names, drop = FALSE], num.threads = num_threads))
  bg_mean_accum <- numeric(n_exp)

  for (m in seq_len(n_perm)) {
    perm <- sample.int(p)
    bg_rows <- X_bg[sample.int(n_bg, n_exp, replace = TRUE), feat_names, drop = FALSE]
    cur <- bg_rows
    prev_pred <- pred_extract_fn(predict(rf_model, data = cur, num.threads = num_threads))
    bg_mean_accum <- bg_mean_accum + prev_pred

    for (j in perm) {
      cur[[j]] <- X_explain[[j]]
      next_pred <- pred_extract_fn(predict(rf_model, data = cur, num.threads = num_threads))
      shap_accum[, j] <- shap_accum[, j] + (next_pred - prev_pred)
      prev_pred <- next_pred
    }
  }

  shap_mat <- shap_accum / n_perm
  bg_est <- bg_mean_accum / n_perm
  eff_err <- max(abs(rowSums(shap_mat) - (pred_exp - bg_est)))
  stopifnot(eff_err < 1e-10)

  list(
    shap = shap_mat,
    mean_abs_shap = colMeans(abs(shap_mat)),
    efficiency_max_err = eff_err
  )
}

# Helper to prune rpart cleanly with 1-SE or minimum-xerror fallback so tree is informative.
prune_tree_clean <- function(tree_obj) {
  cpt <- tree_obj$cptable
  min_idx <- which.min(cpt[, "xerror"])
  xerr_1se <- cpt[min_idx, "xerror"] + cpt[min_idx, "xstd"]
  idx_1se <- which(cpt[, "xerror"] <= xerr_1se)[1]
  # If 1-SE prunes to a trivial root-only tree while min-xerror has meaningful splits, use min-xerror.
  chosen_idx <- if (cpt[idx_1se, "nsplit"] == 0L && cpt[min_idx, "nsplit"] > 0L) min_idx else idx_1se
  cp_val <- cpt[chosen_idx, "CP"]
  prune(tree_obj, cp = cp_val + 1e-9)
}

extract_rpart_importance <- function(tree_obj, feature_labels = NULL) {
  vi <- tree_obj$variable.importance
  if (is.null(vi) || length(vi) == 0L) {
    return(tibble(parameter = character(), importance = numeric(), share_pct = numeric()))
  }
  df <- tibble(
    parameter = names(vi),
    importance = as.numeric(vi),
    share_pct = 100.0 * as.numeric(vi) / sum(as.numeric(vi))
  ) %>%
    arrange(desc(importance))
  if (!is.null(feature_labels)) {
    df <- df %>% mutate(label = ifelse(parameter %in% names(feature_labels), feature_labels[parameter], parameter))
  }
  df
}

# ==============================================================================
# MODULE 1: Run-Level Extraction & Core Normalised Metrics (4,092,000 runs)
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 1: Loading results/full/ (n_sim = 100) & Computing Run-Level Metrics\n")
cat("=========================================================================\n")

grid_dt <- as.data.table(read_feather(file.path(full_dir, "parameter_grid.arrow")))
stopifnot(nrow(grid_dt) == 40920L, all(grid_dt$n_sim == 100L))

# Load realised group mean thresholds from data/realised_xi_by_pair.csv.
xi_dt <- fread(data_xi_path)
xi_group_means <- xi_dt[agent_role == "E", .(x_bar = mean(x_i)), by = .(pair_id, group)]
xi_wide <- dcast(xi_group_means, pair_id ~ group, value.var = "x_bar")
setnames(xi_wide, c("1", "2"), c("x_bar_g1", "x_bar_g2"))
grid_dt <- merge(grid_dt, xi_wide, by = "pair_id", all.x = TRUE, sort = FALSE)

# Orient every pair canonically by preference amenability: g_res_pref <= g_amen_pref.
grid_dt[, `:=`(
  amen_g1 = unname(AMEN_MAP[pair_g1]),
  amen_g2 = unname(AMEN_MAP[pair_g2])
)]
grid_dt[, flip_groups := amen_g1 > amen_g2]
grid_dt[, `:=`(
  g_res_shape  = fifelse(flip_groups, pair_g2, pair_g1),
  g_amen_shape = fifelse(flip_groups, pair_g1, pair_g2),
  g_res_pref   = fifelse(flip_groups, amen_g2, amen_g1),
  g_amen_pref  = fifelse(flip_groups, amen_g1, amen_g2),
  x_bar_res    = fifelse(flip_groups, x_bar_g2, x_bar_g1),
  x_bar_amen   = fifelse(flip_groups, x_bar_g1, x_bar_g2)
)]
grid_dt[, `:=`(
  pair_pref_label = paste0(g_res_shape, "-", g_amen_shape),
  org_mean_amen   = (g_res_pref + g_amen_pref) / 2.0,
  org_pref_gap    = g_amen_pref - g_res_pref,
  pref_gap_x      = x_bar_res - x_bar_amen,
  w_combo         = sprintf("E%.1f_M%.1f", wE_inE, wM_M),
  env_id          = .GRP
), by = .(pair_id, probOut, wE_inE, wM_M)]
stopifnot(uniqueN(grid_dt$env_id) == 660L, all(grid_dt$g_res_pref <= grid_dt$g_amen_pref))

# Stream t in {1, 100} across all 15 runs_by_pair/*.arrow files (~5 s).
pair_files <- sort(list.files(runs_dir, pattern = "[.]arrow$", full.names = TRUE))
stopifnot(length(pair_files) == 15L)

t_load_start <- proc.time()[["elapsed"]]
runs_list <- lapply(pair_files, function(pf) {
  ds <- open_dataset(pf, format = "feather")
  sub <- ds %>%
    filter(t %in% c(1L, 100L)) %>%
    select(
      cell_id, sim, t,
      freq_choice_alt_group1, freq_choice_alt_group2,
      manager_choice_group1, manager_choice_group2,
      freq_coord_sq_total, freq_coord_alt_total
    ) %>%
    collect()
  as.data.table(sub)
})
runs_raw <- rbindlist(runs_list)
rm(runs_list)
invisible(gc(verbose = FALSE))

r1 <- runs_raw[t == 1L, .(
  cell_id, sim,
  a1_t1 = freq_choice_alt_group1 / 50.0,
  a2_t1 = freq_choice_alt_group2 / 50.0,
  m1_t1 = as.integer(manager_choice_group1),
  m2_t1 = as.integer(manager_choice_group2)
)]
r100 <- runs_raw[t == 100L, .(
  cell_id, sim,
  a1_t100 = freq_choice_alt_group1 / 50.0,
  a2_t100 = freq_choice_alt_group2 / 50.0,
  m1_t100 = as.integer(manager_choice_group1),
  m2_t100 = as.integer(manager_choice_group2),
  coord_sq_t100 = freq_coord_sq_total / 50.0,
  coord_alt_t100 = freq_coord_alt_total / 50.0
)]
rm(runs_raw)
invisible(gc(verbose = FALSE))

runs <- merge(r1, r100, by = c("cell_id", "sim"))
rm(r1, r100)
stopifnot(nrow(runs) == 4092000L)

# Attach essential pair orientation & parameter keys to runs.
grid_keys <- grid_dt[, .(
  cell_id, env_id, pair_id, pair_label, pair_pref_label, flip_groups,
  g_res_pref, g_amen_pref, org_mean_amen, org_pref_gap, pref_gap_x,
  probOut, wE_inE, wM_M, w_combo, phi, interventionTarget, targetSuccess, n_targeted_intended
)]
runs <- merge(runs, grid_keys, by = "cell_id", sort = FALSE)

# Orient group choices into (resistant group, amenable group).
runs[, `:=`(
  a_res_t1    = fifelse(flip_groups, a2_t1, a1_t1),
  a_amen_t1   = fifelse(flip_groups, a1_t1, a2_t1),
  a_res_t100  = fifelse(flip_groups, a2_t100, a1_t100),
  a_amen_t100 = fifelse(flip_groups, a1_t100, a2_t100),
  m_res_t100  = fifelse(flip_groups, m2_t100, m1_t100),
  m_amen_t100 = fifelse(flip_groups, m1_t100, m2_t100)
)]
runs[, c("a1_t1", "a2_t1", "a1_t100", "a2_t100", "m1_t100", "m2_t100", "flip_groups") := NULL]

# Compute exact run-level normalised spillover & polarisation metrics.
runs[, `:=`(
  s1   = 0.5 * (a_res_t1 + a_amen_t1),
  s100 = 0.5 * (a_res_t100 + a_amen_t100)
)]
stopifnot(
  all(runs$a_res_t100 >= runs$a_res_t1 - 1e-12),
  all(runs$a_amen_t100 >= runs$a_amen_t1 - 1e-12),
  all(runs$s100 >= runs$s1 - 1e-12)
)

runs[, `:=`(
  raw_spillover   = s100 - s1,
  norm_spillover  = fifelse(s1 < 1.0 - 1e-12, (s100 - s1) / (1.0 - s1), NA_real_),
  norm_spill_res  = fifelse(a_res_t1 < 1.0 - 1e-12, (a_res_t100 - a_res_t1) / (1.0 - a_res_t1), NA_real_),
  norm_spill_amen = fifelse(a_amen_t1 < 1.0 - 1e-12, (a_amen_t100 - a_amen_t1) / (1.0 - a_amen_t1), NA_real_),
  spill_per_targ  = ((s100 - s1) * 100.0) / n_targeted_intended,

  pol_t1          = abs(a_amen_t1 - a_res_t1),
  pol_t100        = abs(a_amen_t100 - a_res_t100),
  pol_signed_t100 = a_amen_t100 - a_res_t100,
  pol_max_att     = 1.0 - pmin(a_res_t1, a_amen_t1),
  pol_max_adopt   = pmin(2.0 * s100, 2.0 * (1.0 - s100)),

  full_tip_80     = as.integer(a_res_t100 >= 0.80 & a_amen_t100 >= 0.80),
  full_tip_90     = as.integer(a_res_t100 >= 0.90 & a_amen_t100 >= 0.90),
  sq_persist_20   = as.integer(a_res_t100 <= 0.20 & a_amen_t100 <= 0.20),
  pol_80_20       = as.integer((a_res_t100 <= 0.20 & a_amen_t100 >= 0.80) | (a_res_t100 >= 0.80 & a_amen_t100 <= 0.20)),
  mgr_both_alt    = as.integer(m_res_t100 == 1L & m_amen_t100 == 1L),
  coord_total_t100 = coord_sq_t100 + coord_alt_t100
)]

runs[, `:=`(
  pol_norm_att   = fifelse(pol_max_att > 1e-12, pol_t100 / pol_max_att, NA_real_),
  pol_norm_adopt = fifelse(pol_max_adopt > 1e-12, pol_t100 / pol_max_adopt, NA_real_),
  pol_excess_pref = pol_t100 - pref_gap_x
)]

# Signed social-learning polarisation change normalised to [-1, +1].
runs[, pol_diff := pol_t100 - pol_t1]
runs[, pol_change_norm := fifelse(
  pol_max_att <= 1e-12,
  NA_real_,
  fifelse(
    pol_diff > 1e-12,
    fifelse((pol_max_att - pol_t1) > 1e-12, pol_diff / (pol_max_att - pol_t1), NA_real_),
    fifelse(
      pol_diff < -1e-12,
      fifelse(pol_t1 > 1e-12, pol_diff / pol_t1, NA_real_),
      0.0
    )
  )
)]

# Authoritative F_ST / F_ST_max normalised polarisation & legacy spillover verification
runs[, `:=`(
  fst_t1           = compute_fst_vec(a_res_t1, a_amen_t1),
  fst_max_t1       = compute_fst_max_vec(s1),
  fst_t100         = compute_fst_vec(a_res_t100, a_amen_t100),
  fst_max_t100     = compute_fst_max_vec(s100),
  spillover_legacy = spillover_metric_vec(s100, s1)
)]
runs[, `:=`(
  fst_rel_t1   = compute_fst_rel_vec(fst_t1, fst_max_t1),
  fst_rel_t100 = compute_fst_rel_vec(fst_t100, fst_max_t100)
)]
runs[, `:=`(
  cfst_norm_t0_t100 = cfst_norm_metric_vec(rep(0.0, .N), fst_rel_t100),
  cfst_norm_t1_t100 = cfst_norm_metric_vec(fst_rel_t1, fst_rel_t100)
)]

# Strict mathematical range & identity checks across all 4,092,000 runs.
stopifnot(
  all(runs$norm_spillover[!is.na(runs$norm_spillover)] >= -1e-12),
  all(runs$norm_spillover[!is.na(runs$norm_spillover)] <= 1.0 + 1e-12),
  all(runs$pol_norm_att[!is.na(runs$pol_norm_att)] >= -1e-12),
  all(runs$pol_norm_att[!is.na(runs$pol_norm_att)] <= 1.0 + 1e-12),
  all(runs$pol_change_norm[!is.na(runs$pol_change_norm)] >= -1.0 - 1e-12),
  all(runs$pol_change_norm[!is.na(runs$pol_change_norm)] <= 1.0 + 1e-12),
  all(runs$pol_norm_adopt[!is.na(runs$pol_norm_adopt)] >= -1e-12),
  all(runs$pol_norm_adopt[!is.na(runs$pol_norm_adopt)] <= 1.0 + 1e-12),
  !anyNA(runs$fst_t1), !anyNA(runs$fst_t100), !anyNA(runs$fst_rel_t1), !anyNA(runs$fst_rel_t100),
  !anyNA(runs$cfst_norm_t1_t100), !anyNA(runs$spillover_legacy),
  all(runs$fst_t1 >= -1e-12 & runs$fst_t1 <= 1.0 + 1e-12),
  all(runs$fst_t100 >= -1e-12 & runs$fst_t100 <= 1.0 + 1e-12),
  all(runs$fst_rel_t1 >= -1e-12 & runs$fst_rel_t1 <= 1.0 + 1e-12),
  all(runs$fst_rel_t100 >= -1e-12 & runs$fst_rel_t100 <= 1.0 + 1e-12),
  all(runs$cfst_norm_t1_t100 >= -1.0 - 1e-12 & runs$cfst_norm_t1_t100 <= 1.0 + 1e-12),
  max(abs(runs$cfst_norm_t0_t100 - runs$fst_rel_t100)) < 1e-12,
  max(abs(runs$spillover_legacy[runs$s1 < 1.0 - 1e-8] - runs$norm_spillover[runs$s1 < 1.0 - 1e-8])) < 1e-12,
  all(runs$spillover_legacy[runs$s1 >= 1.0 - 1e-8] == 0.0),
  all(is.na(runs$norm_spillover[runs$s1 >= 1.0 - 1e-8]))
)

# Classify every run under both Lisa's 80/20 scheme and the Spillover-Adjusted scheme.
runs[, regime_lisa := fifelse(
  full_tip_80 == 1L, "Full_Alt",
  fifelse(sq_persist_20 == 1L, "SQ",
  fifelse(pol_80_20 == 1L, "Polarization", "Partial"))
)]

runs[, regime_spill := fifelse(
  full_tip_80 == 1L, "Full_Tipping",
  fifelse(pol_t100 >= 0.60 & (a_res_t100 >= 0.80 | a_amen_t100 >= 0.80), "Polarization",
  fifelse(raw_spillover > 0.05, "Partial_Spillover", "No_Spillover_LockIn"))
)]

# Aggregate exact run-level metrics to the 40,920 parameter cells.
cell_dt <- runs[, .(
  s1_mean                = mean(s1),
  alt_total_t100         = mean(s100),
  alt_total_t100_sd      = sd(s100),
  alt_res_t100           = mean(a_res_t100),
  alt_amen_t100          = mean(a_amen_t100),
  raw_spillover_mean     = mean(raw_spillover),
  norm_spillover_mean    = mean(norm_spillover, na.rm = TRUE),
  norm_spillover_sd      = sd(norm_spillover, na.rm = TRUE),
  spillover_legacy_mean  = mean(spillover_legacy),
  norm_spill_res_mean    = mean(norm_spill_res, na.rm = TRUE),
  norm_spill_amen_mean   = mean(norm_spill_amen, na.rm = TRUE),
  spill_per_targ_mean    = mean(spill_per_targ),

  fst_t1_mean            = mean(fst_t1),
  fst_t100_mean          = mean(fst_t100),
  fst_rel_t1_mean        = mean(fst_rel_t1),
  fst_rel_t100_mean      = mean(fst_rel_t100),
  cfst_norm_t1_t100_mean = mean(cfst_norm_t1_t100),

  pol_t1_mean            = mean(pol_t1),
  pol_t100_mean          = mean(pol_t100),
  pol_signed_t100_mean   = mean(pol_signed_t100),
  pol_norm_att_mean      = mean(pol_norm_att, na.rm = TRUE),
  pol_change_norm_mean   = mean(pol_change_norm, na.rm = TRUE),
  pol_norm_adopt_mean    = mean(pol_norm_adopt, na.rm = TRUE),
  pol_excess_pref_mean   = mean(pol_excess_pref),

  p_full_alt             = mean(regime_lisa == "Full_Alt"),
  p_full_alt_90          = mean(full_tip_90),
  p_sq                   = mean(regime_lisa == "SQ"),
  p_pol                  = mean(regime_lisa == "Polarization"),
  p_partial              = mean(regime_lisa == "Partial"),

  p_sp_full              = mean(regime_spill == "Full_Tipping"),
  p_sp_pol               = mean(regime_spill == "Polarization"),
  p_sp_partial           = mean(regime_spill == "Partial_Spillover"),
  p_sp_lockin            = mean(regime_spill == "No_Spillover_LockIn"),

  p_mgr_both_alt         = mean(mgr_both_alt),
  coord_sq_t100          = mean(coord_sq_t100),
  coord_alt_t100         = mean(coord_alt_t100),
  coord_total_t100       = mean(coord_total_t100)
), by = cell_id]

# Convert NaN from all-NA groups (phi = 1.0 & targetSuccess = 1) to clean NA_real_.
for (col_nm in c("norm_spillover_mean", "norm_spillover_sd", "norm_spill_res_mean",
                 "norm_spill_amen_mean", "pol_norm_att_mean", "pol_change_norm_mean",
                 "pol_norm_adopt_mean")) {
  set(cell_dt, which(is.nan(cell_dt[[col_nm]])), col_nm, NA_real_)
}

# Attach Gini and payoff shifts from summary_trajectories.arrow (t = 0 and t = 100).
sum_ds <- open_dataset(file.path(full_dir, "summary_trajectories.arrow"), format = "feather")
sum_sub <- as.data.table(
  sum_ds %>%
    filter(t %in% c(0L, 100L)) %>%
    select(
      cell_id, t,
      gini_coefficient_group1, gini_coefficient_group2,
      avg_payoff_sq_group1, avg_payoff_sq_group2,
      avg_payoff_alt_group1, avg_payoff_alt_group2
    ) %>%
    collect()
)
s0 <- sum_sub[t == 0L, .(
  cell_id,
  gini_mean_t0 = 0.5 * (gini_coefficient_group1 + gini_coefficient_group2)
)]
s100_w <- sum_sub[t == 100L, .(
  cell_id,
  gini_mean_t100 = 0.5 * (gini_coefficient_group1 + gini_coefficient_group2)
)]
welfare_dt <- merge(s0, s100_w, by = "cell_id")
welfare_dt[, gini_delta := gini_mean_t100 - gini_mean_t0]

cell_dt <- merge(grid_dt, cell_dt, by = "cell_id", sort = FALSE)
cell_dt <- merge(cell_dt, welfare_dt, by = "cell_id", sort = FALSE)
setorder(cell_dt, cell_id)
stopifnot(nrow(cell_dt) == 40920L)

# Save full cell-level metrics for reuse.
write_feather(cell_dt, file.path(tables_dir, "cell_level_metrics.arrow"), compression = "zstd")
fwrite(cell_dt, file.path(tables_dir, "cell_level_metrics.csv"))

cat(sprintf(
  "Module 1 complete in %.1f s: 4,092,000 runs processed -> 40,920 cells saved (all metric bounds verified).\n\n",
  proc.time()[["elapsed"]] - t_load_start
))

# ==============================================================================
# MODULE 2: Descriptive Analyses (Spillover, Polarisation, Regimes, Welfare)
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 2: Descriptive Analyses & Publication Figures\n")
cat("=========================================================================\n")

# Summary tables
desc_target_phi <- cell_dt[, .(
  n_cells                = .N,
  mean_s1                = mean(s1_mean),
  mean_alt_t100          = mean(alt_total_t100),
  mean_raw_spillover     = mean(raw_spillover_mean),
  mean_norm_spillover    = mean(norm_spillover_mean, na.rm = TRUE),
  mean_spillover_legacy  = mean(spillover_legacy_mean),
  mean_spill_per_targ    = mean(spill_per_targ_mean),
  mean_fst_t1            = mean(fst_t1_mean),
  mean_fst_t100          = mean(fst_t100_mean),
  mean_fst_rel_t1        = mean(fst_rel_t1_mean),
  mean_fst_rel_t100      = mean(fst_rel_t100_mean),
  mean_cfst_norm_t1_t100 = mean(cfst_norm_t1_t100_mean),
  mean_pol_t100          = mean(pol_t100_mean),
  mean_pol_norm_att      = mean(pol_norm_att_mean, na.rm = TRUE),
  mean_pol_change_norm   = mean(pol_change_norm_mean, na.rm = TRUE),
  mean_pol_norm_adopt    = mean(pol_norm_adopt_mean, na.rm = TRUE),
  share_full_alt         = mean(p_full_alt),
  share_sq               = mean(p_sq),
  share_pol              = mean(p_pol),
  share_partial          = mean(p_partial),
  share_sp_lockin        = mean(p_sp_lockin),
  mean_coord_total       = mean(coord_total_t100),
  mean_gini_delta        = mean(gini_delta)
), by = .(targetSuccess, interventionTarget, phi)][order(targetSuccess, interventionTarget, phi)]

desc_by_pair <- cell_dt[, .(
  n_cells                = .N,
  mean_alt_t100          = mean(alt_total_t100),
  mean_norm_spillover    = mean(norm_spillover_mean, na.rm = TRUE),
  mean_fst_t100          = mean(fst_t100_mean),
  mean_fst_rel_t100      = mean(fst_rel_t100_mean),
  mean_cfst_norm_t1_t100 = mean(cfst_norm_t1_t100_mean),
  mean_pol_t100          = mean(pol_t100_mean),
  mean_pol_norm_att      = mean(pol_norm_att_mean, na.rm = TRUE),
  mean_pol_change_norm   = mean(pol_change_norm_mean, na.rm = TRUE),
  mean_pol_excess_pref   = mean(pol_excess_pref_mean),
  share_full_alt         = mean(p_full_alt),
  share_pol              = mean(p_pol),
  share_sq               = mean(p_sq)
), by = .(targetSuccess, pair_pref_label, g_res_pref, g_amen_pref, org_mean_amen, org_pref_gap, pref_gap_x)][
  order(targetSuccess, org_pref_gap, org_mean_amen)
]

desc_by_org <- cell_dt[, .(
  mean_alt_t100          = mean(alt_total_t100),
  mean_norm_spillover    = mean(norm_spillover_mean, na.rm = TRUE),
  mean_fst_rel_t100      = mean(fst_rel_t100_mean),
  mean_cfst_norm_t1_t100 = mean(cfst_norm_t1_t100_mean),
  mean_pol_norm_att      = mean(pol_norm_att_mean, na.rm = TRUE),
  share_full_alt         = mean(p_full_alt),
  share_pol              = mean(p_pol),
  share_sq               = mean(p_sq)
), by = .(targetSuccess, probOut, wE_inE, wM_M)][order(targetSuccess, probOut, wE_inE, wM_M)]

fwrite(desc_target_phi, file.path(tables_dir, "desc_by_target_and_phi.csv"))
fwrite(desc_by_pair, file.path(tables_dir, "desc_by_pair_and_pref_gap.csv"))
fwrite(desc_by_org, file.path(tables_dir, "desc_by_org_params.csv"))

# Figure 01a: Normalised Spillover and Final Alt Adoption vs phi (Soft vs Hard)
fig01a_emp <- desc_target_phi[interventionTarget != "M"]
fig01a_mgr <- desc_target_phi[interventionTarget == "M"]
fig01a_emp[, ts_lab := ts_long_factor(targetSuccess)]
fig01a_mgr[, ts_lab := ts_long_factor(targetSuccess)]

p01a_top <- ggplot() +
  geom_hline(data = fig01a_mgr, aes(yintercept = 100 * mean_norm_spillover, color = interventionTarget),
             linetype = "42", linewidth = 0.85) +
  geom_line(data = fig01a_emp[!is.na(mean_norm_spillover)],
            aes(x = phi, y = 100 * mean_norm_spillover, color = interventionTarget), linewidth = 0.95) +
  geom_point(data = fig01a_emp[!is.na(mean_norm_spillover)],
             aes(x = phi, y = 100 * mean_norm_spillover, color = interventionTarget), size = 2.2) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_x_continuous(breaks = seq(0.1, 1.0, by = 0.1)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "A. Normalised Spillover (% of Untargeted Employees Adopting Alt by t = 100)",
    subtitle = "Share of untargeted employees converting via social learning; undefined at phi = 1.0 under Hard (all employees directly converted)",
    x = NULL,
    y = "Normalised spillover (%)"
  ) +
  theme_pub(base_size = 10)

p01a_bot <- ggplot() +
  geom_hline(data = fig01a_mgr, aes(yintercept = 100 * mean_alt_t100, color = interventionTarget),
             linetype = "42", linewidth = 0.85) +
  geom_line(data = fig01a_emp, aes(x = phi, y = 100 * mean_alt_t100, color = interventionTarget), linewidth = 0.95) +
  geom_point(data = fig01a_emp, aes(x = phi, y = 100 * mean_alt_t100, color = interventionTarget), size = 2.2) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_x_continuous(breaks = seq(0.1, 1.0, by = 0.1)) +
  scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "B. Total Final Employee Adoption of Alt at t = 100 (%)",
    subtitle = "Dashed purple line shows targeting only the 2 formal managers (M, 0% direct employee targeting at t = 1)",
    x = expression("Targeted employee share " * phi),
    y = "Final Alt adoption (%)"
  ) +
  theme_pub(base_size = 10)

fig01a <- (p01a_top / p01a_bot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"))
save_fig_pair(fig01a, "01a_spillover_by_target_and_phi", width = 10.4, height = 7.8)

# Figure 01b: Relative F_ST Polarisation (F_ST / F_ST_max) & Social-Learning Change
pol_gap_df <- cell_dt[, .(
  raw_pol       = mean(pol_t100_mean),
  fst_rel_100   = mean(fst_rel_t100_mean),
  cfst_t1_t100  = mean(cfst_norm_t1_t100_mean),
  norm_att_pol  = mean(pol_norm_att_mean, na.rm = TRUE)
), by = .(targetSuccess, interventionTarget, org_pref_gap)]
pol_gap_df[, `:=`(
  ts_lab  = ts_short_factor(targetSuccess),
  gap_lab = factor(
    sprintf("Gap %d\n(dx=%.2f)", org_pref_gap, org_pref_gap * 0.15),
    levels = sprintf("Gap %d\n(dx=%.2f)", 0:4, (0:4) * 0.15)
  )
)]

p01b_left <- ggplot(pol_gap_df, aes(x = gap_lab, y = fst_rel_100, color = interventionTarget, group = interventionTarget)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_y_continuous(limits = c(0, 1.0), labels = percent_format(accuracy = 1)) +
  labs(
    title = expression(bold("A. Final Relative " * F[ST] * " Polarisation (" * F[ST] / F[ST*","*max] * " at t = 100) by Preference Gap")),
    subtitle = "Relative segregation against t = 0 all-SQ baseline, averaged across all 660 environments and phi",
    x = "Between-group preference gap (steps and mean threshold gap dx)",
    y = expression("Relative " * F[ST] * " polarisation")
  ) +
  theme_pub(base_size = 9.5) +
  theme(legend.position = "none")

pol_pout_df <- cell_dt[org_pref_gap >= 2L, .(
  fst_rel_100  = mean(fst_rel_t100_mean),
  cfst_t1_t100 = mean(cfst_norm_t1_t100_mean)
), by = .(targetSuccess, interventionTarget, probOut)]
pol_pout_df[, ts_lab := ts_short_factor(targetSuccess)]

p01b_right <- ggplot(pol_pout_df, aes(x = probOut, y = cfst_t1_t100, color = interventionTarget)) +
  geom_hline(yintercept = 0, linetype = "42", color = "#374151", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.0) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(limits = c(-1.0, 1.0)) +
  labs(
    title = expression(bold("B. Normalised Change in Relative " * F[ST] * " Polarisation (t = 1 to t = 100, Gap >= 2)")),
    subtitle = "Positive: social learning amplifies polarisation above t = 1 targeting; negative: social learning heals targeting polarisation",
    x = "Outgroup interaction probability (probOut)",
    y = expression("Normalised " * Delta * F[ST*","*rel] * " [-1, +1]")
  ) +
  theme_pub(base_size = 9.5) +
  theme(legend.key.width = unit(1.4, "cm"))

fig01b <- p01b_left / p01b_right
save_fig_pair(fig01b, "01b_polarisation_by_group_composition", width = 10.6, height = 8.4)

# Figure 01c: Outcome Regime Shares (Lisa's 80/20 vs Spillover-Adjusted)
reg_sub <- cell_dt[(interventionTarget == "M") | (phi %in% c(0.2, 0.5, 0.8))]
reg_sub[, cond_lab := fifelse(
  interventionTarget == "M", "M\n(2 mgrs)",
  sprintf("%s\n(phi=%.1f)", sub("^E_", "", interventionTarget), phi)
)]
cond_order <- c(
  "M\n(2 mgrs)",
  "Amenable\n(phi=0.2)", "Random\n(phi=0.2)", "Resistant\n(phi=0.2)",
  "Amenable\n(phi=0.5)", "Random\n(phi=0.5)", "Resistant\n(phi=0.5)",
  "Amenable\n(phi=0.8)", "Random\n(phi=0.8)", "Resistant\n(phi=0.8)"
)

reg_lisa_long <- melt(
  reg_sub[, .(
    Full_Alt = mean(p_full_alt), Partial = mean(p_partial),
    Polarization = mean(p_pol), SQ = mean(p_sq)
  ), by = .(targetSuccess, cond_lab)],
  id.vars = c("targetSuccess", "cond_lab"),
  variable.name = "regime", value.name = "share"
)
reg_lisa_long[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  cond_lab = factor(cond_lab, levels = cond_order),
  regime = factor(regime, levels = c("Full_Alt", "Partial", "Polarization", "SQ"))
)]

reg_spill_long <- melt(
  reg_sub[, .(
    Full_Tipping = mean(p_sp_full), Partial_Spillover = mean(p_sp_partial),
    Polarization = mean(p_sp_pol), No_Spillover_LockIn = mean(p_sp_lockin)
  ), by = .(targetSuccess, cond_lab)],
  id.vars = c("targetSuccess", "cond_lab"),
  variable.name = "regime", value.name = "share"
)
reg_spill_long[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  cond_lab = factor(cond_lab, levels = cond_order),
  regime = factor(regime, levels = c("Full_Tipping", "Partial_Spillover", "Polarization", "No_Spillover_LockIn"))
)]

p01c_top <- ggplot(reg_lisa_long, aes(x = cond_lab, y = share, fill = regime)) +
  geom_col(width = 0.72) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = regime_lisa_cols, labels = regime_lisa_labels, name = "Final-State Category (80/20)") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "A. Run-Level Post-Intervention Equilibrium Categories (80% / 20% Thresholds)",
    x = NULL, y = "Share of runs"
  ) +
  theme_pub(base_size = 9.2) +
  theme(axis.text.x = element_text(size = 7.8))

p01c_bot <- ggplot(reg_spill_long, aes(x = cond_lab, y = share, fill = regime)) +
  geom_col(width = 0.72) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = regime_spill_cols, labels = regime_spill_labels, name = "Spillover-Adjusted Regime") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "B. Spillover-Adjusted Regimes (Separating Direct-Compliance Lock-In from Social Spillover)",
    x = "Intervention target and employee coverage", y = "Share of runs"
  ) +
  theme_pub(base_size = 9.2) +
  theme(axis.text.x = element_text(size = 7.8))

fig01c <- p01c_top / p01c_bot
save_fig_pair(fig01c, "01c_outcome_regimes_overview", width = 12.0, height = 8.4)

# Figure 01d: Coordination efficiency & Gini inequality change by dominant outcome regime
cell_dt[, modal_regime_spill := c("Full_Tipping", "Partial_Spillover", "Polarization", "No_Spillover_LockIn")[
  max.col(cbind(p_sp_full, p_sp_partial, p_sp_pol, p_sp_lockin), ties.method = "first")
]]
welf_sum <- cell_dt[, .(
  n_cells     = .N,
  coord_sq    = mean(coord_sq_t100),
  coord_alt   = mean(coord_alt_t100),
  miscoord    = mean(1.0 - coord_total_t100),
  gini_t0     = mean(gini_mean_t0),
  gini_t100   = mean(gini_mean_t100),
  gini_delta  = mean(gini_delta)
), by = .(targetSuccess, modal_regime_spill)]
fwrite(welf_sum, file.path(tables_dir, "welfare_coordination_by_regime.csv"))

coord_long <- melt(
  welf_sum[, .(targetSuccess, modal_regime_spill, coord_alt, coord_sq, miscoord)],
  id.vars = c("targetSuccess", "modal_regime_spill"),
  variable.name = "coord_type", value.name = "share"
)
coord_long[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  modal_regime_spill = factor(modal_regime_spill, levels = names(regime_spill_labels), labels = unname(regime_spill_labels)),
  coord_type = factor(coord_type, levels = c("coord_alt", "coord_sq", "miscoord"),
                      labels = c("Coordinated Alt", "Coordinated SQ", "Miscoordination"))
)]

p01d_left <- ggplot(coord_long, aes(x = modal_regime_spill, y = share, fill = coord_type)) +
  geom_col(width = 0.68) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = c("Coordinated Alt" = "#009E73", "Coordinated SQ" = "#60A5FA", "Miscoordination" = "#EF4444"),
                    name = "Pairing Outcome at t = 100") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "A. Coordination vs. Miscoordination by Regime", x = NULL, y = "Share of employee pairings") +
  theme_pub(base_size = 9.2) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

welf_plot_dt <- copy(welf_sum)
welf_plot_dt[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  modal_regime_spill = factor(modal_regime_spill, levels = names(regime_spill_labels), labels = unname(regime_spill_labels))
)]
p01d_right <- ggplot(welf_plot_dt, aes(x = modal_regime_spill, y = gini_delta, fill = modal_regime_spill)) +
  geom_hline(yintercept = 0, linetype = "42", color = "#374151") +
  geom_col(width = 0.62, show.legend = FALSE) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = setNames(unname(regime_spill_cols), unname(regime_spill_labels))) +
  labs(title = "B. Mean Change in Within-Group Payoff Gini (t = 100 minus t = 0)", x = NULL, y = "Delta Gini") +
  theme_pub(base_size = 9.2) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

fig01d <- p01d_left / p01d_right
save_fig_pair(fig01d, "01d_coordination_and_gini_summary", width = 10.6, height = 7.6)

cat("Module 2 complete: descriptive CSVs and figures 01a-01d saved.\n\n")

# ==============================================================================
# MODULE 3: Parameter-Specific Contributions (ANOVA, Random Forests & SHAP)
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 3: Parameter Contributions (ANOVA Variance Decomposition & SHAP)\n")
cat("=========================================================================\n")

# 3A. Exact balanced factorial ANOVA on employee targets (39,600 cells) & manager target (1,320 cells)
emp_cells <- cell_dt[interventionTarget != "M"]
emp_cells[, `:=`(
  pair_f   = factor(pair_pref_label),
  prob_f   = factor(probOut),
  wE_f     = factor(wE_inE),
  wM_f     = factor(wM_M),
  phi_f    = factor(phi),
  target_f = factor(interventionTarget),
  ts_f     = factor(targetSuccess)
)]

run_anova_decomp <- function(dt_sub, outcome_col, formula_str, subset_name) {
  d <- dt_sub[!is.na(get(outcome_col))]
  fit <- aov(as.formula(paste(outcome_col, "~", formula_str)), data = d)
  an <- summary(fit)[[1]]
  ss_tot <- sum(an[, "Sum Sq"])
  tibble(
    subset = subset_name,
    outcome = outcome_col,
    term = trimws(rownames(an)),
    df = an[, "Df"],
    sum_sq = an[, "Sum Sq"],
    var_share_pct = 100.0 * an[, "Sum Sq"] / ss_tot
  ) %>%
    arrange(desc(var_share_pct))
}

emp_formula <- "pair_f + prob_f + wE_f + wM_f + phi_f + target_f + ts_f + pair_f:phi_f + pair_f:target_f + pair_f:ts_f + pair_f:prob_f + target_f:ts_f + target_f:phi_f + ts_f:phi_f + prob_f:target_f + wE_f:target_f"
emp_formula_within <- "pair_f + prob_f + wE_f + wM_f + phi_f + target_f + pair_f:phi_f + pair_f:target_f + pair_f:prob_f + target_f:phi_f + prob_f:target_f + wE_f:target_f"
mgr_formula <- "pair_f + prob_f + wE_f + wM_f + ts_f + pair_f:prob_f + pair_f:wE_f + pair_f:ts_f + prob_f:wE_f + wE_f:wM_f"

mgr_cells <- cell_dt[interventionTarget == "M"]
mgr_cells[, `:=`(
  pair_f = factor(pair_pref_label),
  prob_f = factor(probOut),
  wE_f   = factor(wE_inE),
  wM_f   = factor(wM_M),
  ts_f   = factor(targetSuccess)
)]

anova_tbl <- bind_rows(
  run_anova_decomp(emp_cells, "p_full_alt", emp_formula, "Employees_Pooled"),
  run_anova_decomp(emp_cells, "norm_spillover_mean", emp_formula, "Employees_Pooled"),
  run_anova_decomp(emp_cells, "fst_rel_t100_mean", emp_formula, "Employees_Pooled"),
  run_anova_decomp(emp_cells, "pol_norm_att_mean", emp_formula, "Employees_Pooled"),
  run_anova_decomp(emp_cells[targetSuccess == 0L], "p_full_alt", emp_formula_within, "Employees_TS0"),
  run_anova_decomp(emp_cells[targetSuccess == 1L], "p_full_alt", emp_formula_within, "Employees_TS1"),
  run_anova_decomp(emp_cells[targetSuccess == 0L], "norm_spillover_mean", emp_formula_within, "Employees_TS0"),
  run_anova_decomp(emp_cells[targetSuccess == 1L], "norm_spillover_mean", emp_formula_within, "Employees_TS1"),
  run_anova_decomp(emp_cells[targetSuccess == 0L], "fst_rel_t100_mean", emp_formula_within, "Employees_TS0"),
  run_anova_decomp(emp_cells[targetSuccess == 1L], "fst_rel_t100_mean", emp_formula_within, "Employees_TS1"),
  run_anova_decomp(mgr_cells, "p_full_alt", mgr_formula, "Managers_Pooled"),
  run_anova_decomp(mgr_cells, "fst_rel_t100_mean", mgr_formula, "Managers_Pooled"),
  run_anova_decomp(mgr_cells, "pol_norm_att_mean", mgr_formula, "Managers_Pooled")
)
fwrite(anova_tbl, file.path(tables_dir, "parameter_importance_anova.csv"))

# 3B. Global ranger forests + Exact On-Manifold Coalition SHAP
#     (1) 7 orthogonal experimental factors with 15-level pair_pref_label (matching ANOVA Panel B 1-to-1)
#     (2) 8-feature on-manifold conditional decomposition splitting pair into (g_res_pref min, g_amen_pref max)
global_feats_7f <- c("pair_pref_label", "probOut", "wE_inE", "wM_M", "phi", "interventionTarget", "targetSuccess")
global_feats_8f <- c("g_res_pref", "g_amen_pref", "probOut", "wE_inE", "wM_M", "phi", "interventionTarget", "targetSuccess")

global_feat_labels <- c(
  pair_pref_label    = "Group pref. pair (15 pairs)",
  g_res_pref         = "More resistant group (min)",
  g_amen_pref        = "More amenable group (max)",
  probOut            = "Outgroup prob. (probOut)",
  wE_inE             = "Employee peer weight (wE_inE)",
  wM_M               = "Manager peer weight (wM_M)",
  phi                = "Intervention size (phi)",
  interventionTarget = "Intervention target",
  targetSuccess      = "Hard vs. soft (targetSuccess)"
)

rf_df <- as.data.frame(cell_dt[, c("pair_pref_label", "g_res_pref", "g_amen_pref",
                                   "probOut", "wE_inE", "wM_M", "phi",
                                   "interventionTarget", "targetSuccess"), with = FALSE])
rf_df$pair_pref_label <- factor(rf_df$pair_pref_label)
rf_df$interventionTarget <- factor(rf_df$interventionTarget, levels = c("E_Amenable", "E_Random", "E_Resistant", "M"))

run_global_rf_shap <- function(outcome_vec, outcome_name, feats_use, subset_idx = NULL, subset_name = "Pooled_7f_Pair") {
  valid <- !is.na(outcome_vec)
  if (!is.null(subset_idx)) valid <- valid & subset_idx
  d_mod <- rf_df[valid, feats_use, drop = FALSE]
  if ("interventionTarget" %in% feats_use) {
    d_mod$interventionTarget <- droplevels(d_mod$interventionTarget)
  }
  d_mod$y <- outcome_vec[valid]

  rf_fit <- ranger(
    y ~ .,
    data = d_mod,
    num.trees = 250L,
    mtry = min(4L, length(feats_use)),
    min.node.size = 5L,
    respect.unordered.factors = "order",
    importance = "permutation",
    num.threads = 4L,
    seed = 2026L
  )

  preds_all <- predict(rf_fit, data = d_mod[, feats_use, drop = FALSE], num.threads = 4L)$predictions
  sh <- exact_coalition_shap_cond(
    pred_vec = preds_all,
    X_df = d_mod[, feats_use, drop = FALSE],
    feat_names = feats_use
  )

  tibble(
    subset = subset_name,
    outcome = outcome_name,
    parameter = feats_use,
    label = unname(global_feat_labels[feats_use]),
    rf_r2 = rf_fit$r.squared,
    perm_importance = as.numeric(rf_fit$variable.importance[feats_use]),
    mean_abs_shap = as.numeric(sh$mean_abs_shap[feats_use]),
    shap_share_pct = 100.0 * as.numeric(sh$mean_abs_shap[feats_use]) / sum(sh$mean_abs_shap),
    shap_eff_err = sh$efficiency_max_err
  ) %>%
    arrange(desc(mean_abs_shap))
}

within_feats_7f <- setdiff(global_feats_7f, "targetSuccess")
is_emp <- cell_dt$interventionTarget != "M"

shap_global_tbl <- bind_rows(
  # Primary 7-factor orthogonal-encoding global SHAP across all 40,920 cells (exact 2^7 = 128 on-manifold coalitions)
  run_global_rf_shap(cell_dt$p_full_alt, "Full_Alt_Tipping", global_feats_7f, NULL, "Pooled_7f_Pair"),
  run_global_rf_shap(cell_dt$norm_spillover_mean, "Normalised_Spillover", global_feats_7f, NULL, "Pooled_7f_Pair"),
  run_global_rf_shap(cell_dt$fst_rel_t100_mean, "Relative_FST_Polarisation", global_feats_7f, NULL, "Pooled_7f_Pair"),
  run_global_rf_shap(cell_dt$pol_norm_att_mean, "Normalised_Polarisation_Att", global_feats_7f, NULL, "Pooled_7f_Pair"),
  # Strictly Cartesian orthogonal 7-factor SHAP on the exact 39,600 employee cells matching Panel B ANOVA
  run_global_rf_shap(cell_dt$p_full_alt, "Full_Alt_Tipping", global_feats_7f, is_emp, "Employees_7f_StrictOrth"),
  run_global_rf_shap(cell_dt$norm_spillover_mean, "Normalised_Spillover", global_feats_7f, is_emp, "Employees_7f_StrictOrth"),
  run_global_rf_shap(cell_dt$fst_rel_t100_mean, "Relative_FST_Polarisation", global_feats_7f, is_emp, "Employees_7f_StrictOrth"),
  # Within compliance regimes (6 orthogonal factors)
  run_global_rf_shap(cell_dt$p_full_alt, "Full_Alt_Tipping", within_feats_7f, cell_dt$targetSuccess == 0L, "Soft_TS0_6f_Pair"),
  run_global_rf_shap(cell_dt$p_full_alt, "Full_Alt_Tipping", within_feats_7f, cell_dt$targetSuccess == 1L, "Hard_TS1_6f_Pair"),
  run_global_rf_shap(cell_dt$norm_spillover_mean, "Normalised_Spillover", within_feats_7f, cell_dt$targetSuccess == 0L, "Soft_TS0_6f_Pair"),
  run_global_rf_shap(cell_dt$norm_spillover_mean, "Normalised_Spillover", within_feats_7f, cell_dt$targetSuccess == 1L, "Hard_TS1_6f_Pair"),
  run_global_rf_shap(cell_dt$fst_rel_t100_mean, "Relative_FST_Polarisation", within_feats_7f, cell_dt$targetSuccess == 0L, "Soft_TS0_6f_Pair"),
  run_global_rf_shap(cell_dt$fst_rel_t100_mean, "Relative_FST_Polarisation", within_feats_7f, cell_dt$targetSuccess == 1L, "Hard_TS1_6f_Pair"),
  # On-manifold conditional 8-feature decomposition separating min (resistant) vs. max (amenable) group (2^8 = 256)
  run_global_rf_shap(cell_dt$p_full_alt, "Full_Alt_Tipping", global_feats_8f, NULL, "Pooled_8f_OnManifold"),
  run_global_rf_shap(cell_dt$norm_spillover_mean, "Normalised_Spillover", global_feats_8f, NULL, "Pooled_8f_OnManifold"),
  run_global_rf_shap(cell_dt$fst_rel_t100_mean, "Relative_FST_Polarisation", global_feats_8f, NULL, "Pooled_8f_OnManifold")
)
fwrite(shap_global_tbl, file.path(tables_dir, "parameter_importance_shap.csv"))

# Figure 02a: Apples-to-apples 7-factor Exact Coalition SHAP (Panel A) & Balanced Factorial ANOVA (Panel B)
shap_pooled_plot <- shap_global_tbl %>%
  filter(subset == "Pooled_7f_Pair", outcome %in% c("Full_Alt_Tipping", "Normalised_Spillover", "Relative_FST_Polarisation")) %>%
  mutate(
    outcome_lab = factor(
      outcome,
      levels = c("Full_Alt_Tipping", "Normalised_Spillover", "Relative_FST_Polarisation"),
      labels = c("Social Tipping P(Full Alt)", "Normalised Spillover", "Relative F_ST Polarisation")
    )
  )
param_order <- shap_pooled_plot %>%
  filter(outcome == "Full_Alt_Tipping") %>%
  arrange(mean_abs_shap) %>%
  pull(label)
shap_pooled_plot <- shap_pooled_plot %>% mutate(label = factor(label, levels = param_order))

p02a_left <- ggplot(shap_pooled_plot, aes(x = label, y = mean_abs_shap, fill = outcome_lab)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  scale_fill_manual(
    values = c("Social Tipping P(Full Alt)" = "#009E73", "Normalised Spillover" = "#0072B2", "Relative F_ST Polarisation" = "#7C3AED"),
    name = "Outcome"
  ) +
  labs(
    title = "A. Global Parameter Contributions (Exact 7-Factor Random Forest Mean |SHAP|)",
    subtitle = sprintf(
      "Exact on-manifold Shapley values across all 2^7 = 128 coalitions on 40,920 cells (R^2: Tipping %.3f, Spillover %.3f, Relative F_ST %.3f)",
      unique(shap_pooled_plot$rf_r2[shap_pooled_plot$outcome == "Full_Alt_Tipping"]),
      unique(shap_pooled_plot$rf_r2[shap_pooled_plot$outcome == "Normalised_Spillover"]),
      unique(shap_pooled_plot$rf_r2[shap_pooled_plot$outcome == "Relative_FST_Polarisation"])
    ),
    x = NULL,
    y = "Mean |SHAP| (average absolute effect on outcome [0, 1])"
  ) +
  theme_pub(base_size = 9.8)

anova_emp_main <- anova_tbl %>%
  filter(subset == "Employees_Pooled",
         outcome %in% c("p_full_alt", "norm_spillover_mean", "fst_rel_t100_mean"),
         term %in% c("pair_f", "phi_f", "ts_f", "target_f", "prob_f", "wE_f", "wM_f")) %>%
  mutate(
    term_lab = recode(
      term,
      pair_f   = "Group pref. pair (15 pairs)",
      phi_f    = "Intervention size (phi)",
      ts_f     = "Hard vs. soft (targetSuccess)",
      target_f = "Intervention target",
      prob_f   = "Outgroup prob. (probOut)",
      wE_f     = "Employee peer weight (wE_inE)",
      wM_f     = "Manager peer weight (wM_M)"
    ),
    outcome_lab = factor(
      outcome,
      levels = c("p_full_alt", "norm_spillover_mean", "fst_rel_t100_mean"),
      labels = c("Social Tipping P(Full Alt)", "Normalised Spillover", "Relative F_ST Polarisation")
    )
  )
anova_order <- anova_emp_main %>% filter(outcome == "p_full_alt") %>% arrange(var_share_pct) %>% pull(term_lab)
anova_emp_main <- anova_emp_main %>% mutate(term_lab = factor(term_lab, levels = anova_order))

p02a_right <- ggplot(anova_emp_main, aes(x = term_lab, y = var_share_pct, fill = outcome_lab)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  scale_fill_manual(
    values = c("Social Tipping P(Full Alt)" = "#009E73", "Normalised Spillover" = "#0072B2", "Relative F_ST Polarisation" = "#7C3AED"),
    name = "Outcome"
  ) +
  labs(
    title = "B. Exact Factorial ANOVA Main-Effect Variance Shares (Employees)",
    subtitle = "Orthogonal SS_term / SS_total across 39,600 employee-intervention cells (2-way interactions in CSV)",
    x = NULL,
    y = "Variance explained (% of total SS)"
  ) +
  theme_pub(base_size = 9.8)

fig02a <- (p02a_left / p02a_right) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_fig_pair(fig02a, "02a_parameter_contributions_global", width = 10.6, height = 8.4)

# Figure 02b: Marginal effects across all key continuous/categorical parameters (clean non-overlapping legends)
make_marg_dt <- function(col_nm, label_nm) {
  d <- cell_dt[, .(
    Tipping      = mean(p_full_alt),
    Spillover    = mean(norm_spillover_mean, na.rm = TRUE),
    Polarisation = mean(fst_rel_t100_mean)
  ), by = c("targetSuccess", col_nm)]
  setnames(d, col_nm, "xval")
  d[, param := label_nm]
  d
}

marg_pout <- make_marg_dt("probOut", "Outgroup interaction (probOut)")
marg_mean <- make_marg_dt("org_mean_amen", "Mean org. amenability (-2=EL..+2=ER)")
marg_gap  <- make_marg_dt("org_pref_gap", "Between-group pref. gap (0..4)")
marg_wE   <- cell_dt[, .(
  Tipping = mean(p_full_alt),
  Spillover = mean(norm_spillover_mean, na.rm = TRUE)
), by = .(targetSuccess, interventionTarget, wE_inE)]
marg_wE[, ts_lab := factor(ifelse(targetSuccess == 0L, "Soft (TS = 0)", "Hard (TS = 1)"),
                           levels = c("Hard (TS = 1)", "Soft (TS = 0)"))]

plot_marg_panel <- function(dt_m, ttl, xlab, show_legend = FALSE) {
  dl <- melt(dt_m, id.vars = c("targetSuccess", "xval", "param"), variable.name = "metric", value.name = "val")
  dl[, ts_lab := factor(ifelse(targetSuccess == 0L, "Soft (TS = 0)", "Hard (TS = 1)"),
                        levels = c("Hard (TS = 1)", "Soft (TS = 0)"))]
  p <- ggplot(dl, aes(x = xval, y = val, color = metric, linetype = ts_lab)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.9) +
    scale_color_manual(
      values = c(Tipping = "#009E73", Spillover = "#0072B2", Polarisation = "#7C3AED"),
      labels = c(Tipping = "Tipping P(Full Alt)", Spillover = "Normalised spillover", Polarisation = "Relative F_ST pol."),
      name = "Metric (A-C)"
    ) +
    scale_linetype_manual(
      values = c("Hard (TS = 1)" = "solid", "Soft (TS = 0)" = "42"),
      name = "Regime"
    ) +
    scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
    labs(title = ttl, x = xlab, y = "Mean outcome") +
    theme_pub(base_size = 9.4)
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p +
      guides(
        color = guide_legend(nrow = 1, order = 1),
        linetype = guide_legend(nrow = 1, order = 2, override.aes = list(linewidth = 0.9, color = "#111827"))
      ) +
      theme(
        legend.position = "bottom",
        legend.box = "vertical",
        legend.spacing.y = unit(0.15, "cm"),
        legend.key.width = unit(1.8, "cm"),
        legend.text = element_text(size = 8.4),
        legend.title = element_text(size = 8.6, face = "bold")
      )
  }
  p
}

pm1 <- plot_marg_panel(marg_mean, "A. Mean Organisational Amenability", "Mean amenability (-2 = EL-EL to +2 = ER-ER)", show_legend = FALSE)
pm2 <- plot_marg_panel(marg_gap,  "B. Between-Group Preference Gap", "Preference gap steps (0 = homogeneous to 4 = EL-ER)", show_legend = FALSE)
pm3 <- plot_marg_panel(marg_pout, "C. Outgroup Interaction (probOut)", "probOut", show_legend = TRUE)
pm4 <- ggplot(marg_wE, aes(x = factor(wE_inE), y = Tipping, color = interventionTarget,
                           group = interaction(interventionTarget, ts_lab), linetype = ts_lab)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target (D)") +
  scale_linetype_manual(values = c("Hard (TS = 1)" = "solid", "Soft (TS = 0)" = "42"), name = "Regime") +
  scale_y_continuous(limits = c(0, 0.85), labels = percent_format(accuracy = 1)) +
  labs(title = "D. Employee Peer vs. Manager Weight (wE_inE)",
       x = "wE_inE (0.2 = heed manager, 0.8 = heed peers)", y = "P(Full Alt Tipping)") +
  guides(
    color = guide_legend(nrow = 2, order = 1),
    linetype = guide_legend(nrow = 1, order = 2, override.aes = list(linewidth = 0.9, color = "#111827"))
  ) +
  theme_pub(base_size = 9.4) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0.15, "cm"),
    legend.key.width = unit(1.8, "cm"),
    legend.text = element_text(size = 8.4),
    legend.title = element_text(size = 8.6, face = "bold")
  )

fig02b <- (pm1 | pm2) / (pm3 | pm4) + plot_layout(heights = c(1, 1.18))
save_fig_pair(fig02b, "02b_marginal_effects_parameters", width = 12.2, height = 9.0)

cat("Module 3 complete: ANOVA, RF + SHAP tables and figures 02a-02b saved.\n\n")

# ==============================================================================
# MODULE 4: Stage 1 Environment Characterization (Adapting Slides 5-17)
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 4: Stage 1 Environment Characterization, Trees, Exact SHAP & Levers\n")
cat("=========================================================================\n")

org_feats <- c("g_res_pref", "g_amen_pref", "probOut", "wE_inE", "wM_M")
org_feat_labels <- c(
  g_res_pref  = "More resistant group (min)",
  g_amen_pref = "More amenable group (max)",
  probOut     = "Outgroup interaction (probOut)",
  wE_inE      = "Employee peer weight (wE_inE)",
  wM_M        = "Manager peer weight (wM_M)"
)

org_feats_4f <- c("pair_pref_label", "probOut", "wE_inE", "wM_M")
org_feat_labels_4f <- c(
  pair_pref_label = "Group pref. pair (15 pairs)",
  probOut         = "Outgroup interaction (probOut)",
  wE_inE          = "Employee peer weight (wE_inE)",
  wM_M            = "Manager peer weight (wM_M)"
)

# 4A. Classify the 660 organisational environments at representative budget phi = 0.20 (and 0.50)
classify_environments <- function(phi_ref, ts_val) {
  sub <- cell_dt[targetSuccess == ts_val & (interventionTarget == "M" | abs(phi - phi_ref) < 1e-9)]
  env_sum <- sub[, .(
    n_targets_tip50   = sum(p_full_alt >= 0.50),
    max_p_alt         = max(p_full_alt),
    min_p_alt         = min(p_full_alt),
    spread_p_alt      = max(p_full_alt) - min(p_full_alt),
    max_norm_spill    = max(norm_spillover_mean, na.rm = TRUE),
    max_raw_spill     = max(raw_spillover_mean),
    max_alt_t100      = max(alt_total_t100),
    max_p_pol         = max(p_pol),
    max_pol_t100      = max(pol_t100_mean),
    mean_p_pol        = mean(p_pol),
    mean_p_sq         = mean(p_sq),
    mean_p_alt        = mean(p_full_alt),
    mean_p_part       = mean(p_partial)
  ), by = .(env_id, pair_id, pair_pref_label, g_res_pref, g_amen_pref, org_mean_amen, org_pref_gap, probOut, wE_inE, wM_M, w_combo)]

  # Stage-1 CEO Environment Scenario classification (mutually exclusive, anchored on tipping):
  #  1. Broadly_Tippable: >= 3 of 4 targets reach Full Alt tipping (P(Full_Alt) >= 0.50)
  #  2. Target_Selective: 1 or 2 targets reach Full Alt tipping (Step 2 target choice determines tipping)
  #  3. Polarization_Prone: 0 targets reach Full Alt tipping, while at least one target induces
  #     substantial cross-group polarization (max P(Polarization) >= 0.30 or max |p1 - p2| >= 0.50)
  #  4. SQ_Locked: 0 targets reach Full Alt tipping and no polarization occurs (Step 1 groundwork needed)
  env_sum[, env_scenario := fifelse(
    n_targets_tip50 >= 3L, "Broadly_Tippable",
    fifelse(
      n_targets_tip50 >= 1L, "Target_Selective",
      fifelse(
        max_p_pol >= 0.30 | max_pol_t100 >= 0.50,
        "Polarization_Prone",
        "SQ_Locked"
      )
    )
  )]

  # Also compute modal run-level 4-category (Lisa Slide 14 style) across the 4 targets at this phi.
  modal_idx <- max.col(cbind(env_sum$mean_p_alt, env_sum$mean_p_sq, env_sum$mean_p_pol, env_sum$mean_p_part), ties.method = "first")
  modal_share <- pmax(env_sum$mean_p_alt, env_sum$mean_p_sq, env_sum$mean_p_pol, env_sum$mean_p_part)
  env_sum[, `:=`(
    modal_lisa = c("Full_Alt", "SQ", "Polarization", "Partial")[modal_idx],
    modal_lisa_share = modal_share,
    phi_ref = phi_ref,
    targetSuccess = ts_val
  )]
  env_sum
}

env_scenario_short <- c(
  Broadly_Tippable   = "Broadly Tippable",
  Target_Selective   = "Target-Selective",
  Polarization_Prone = "Polarization-Prone",
  SQ_Locked          = "SQ-Locked"
)

# 4A. Classify the 660 organisational environments across ALL phi in {0.1 .. 1.0} and TS in {0, 1}
all_phis <- round(seq(0.1, 1.0, by = 0.1), 1)
env_list <- list()
for (ts_v in c(0L, 1L)) {
  for (ph_v in all_phis) {
    env_list[[length(env_list) + 1L]] <- classify_environments(ph_v, ts_v)
  }
}
env_all <- rbindlist(env_list)
fwrite(env_all, file.path(tables_dir, "stage1_660_environments_classified.csv"))

env_ts0_p20 <- env_all[targetSuccess == 0L & abs(phi_ref - 0.20) < 1e-9]
env_ts1_p20 <- env_all[targetSuccess == 1L & abs(phi_ref - 0.20) < 1e-9]
env_ts0_p50 <- env_all[targetSuccess == 0L & abs(phi_ref - 0.50) < 1e-9]
env_ts1_p50 <- env_all[targetSuccess == 1L & abs(phi_ref - 0.50) < 1e-9]

stage1_shares <- env_all[, .N, by = .(targetSuccess, phi_ref, env_scenario)][
  , share_pct := 100.0 * N / sum(N), by = .(targetSuccess, phi_ref)
][order(targetSuccess, phi_ref, -N)]
fwrite(stage1_shares, file.path(tables_dir, "stage1_scenario_shares.csv"))

# Manifest collector for all Stage-1 and Stage-2 trees across phi
tree_manifest_rows <- list()

# 4B. Fit rpart trees (full + pruned) and exact 5-feature coalition SHAP for Stage 1
run_stage1_tree_and_shap <- function(env_dt, ts_label, phi_val, tree_stem,
                                     out_dir = fig_dir, compute_shap = TRUE) {
  df_mod <- as.data.frame(env_dt[, c(org_feats, "env_scenario"), with = FALSE])
  present_cls <- intersect(names(env_scenario_cols), unique(df_mod$env_scenario))
  if (length(present_cls) < 2L) {
    return(list(
      imp = NULL, shap = NULL,
      manifest = tibble(
        stage = "Stage1", targetSuccess = unique(env_dt$targetSuccess), phi = phi_val,
        n_env_used = nrow(df_mod), n_classes = length(present_cls),
        classes = paste(present_cls, collapse = "|"),
        pruned_accuracy = 1.0, status = "skipped_single_class", file_stem = NA_character_
      )
    ))
  }
  df_mod$env_scenario <- factor(df_mod$env_scenario, levels = present_cls)

  tree_full <- rpart(
    env_scenario ~ .,
    data = df_mod,
    method = "class",
    control = rpart.control(cp = 0.005, minbucket = 10L, xval = 10L)
  )
  tree_pruned <- prune_tree_clean(tree_full)
  pruned_acc <- mean(predict(tree_pruned, type = "class") == df_mod$env_scenario)

  save_rpart_pair(
    tree_pruned,
    stem = tree_stem,
    main_title = sprintf("Stage 1 CEO Environment Decision Tree (%s, phi = %.2f)", ts_label, phi_val),
    sub_title = sprintf("660 organisational environments; CV-pruned rpart tree (accuracy = %.1f%%)", 100.0 * pruned_acc),
    class_hex_map = env_scenario_cols,
    class_lab_map = env_scenario_short,
    extra = 104,
    width = 11.2, height = 6.9, tweak = 1.04,
    out_dir = out_dir
  )

  imp_tbl <- extract_rpart_importance(tree_full, org_feat_labels) %>%
    mutate(regime = ts_label, phi_ref = phi_val, tree_accuracy_pruned = pruned_acc)

  manifest_row <- tibble(
    stage = "Stage1", targetSuccess = unique(env_dt$targetSuccess), phi = phi_val,
    n_env_used = nrow(df_mod), n_classes = length(present_cls),
    classes = paste(present_cls, collapse = "|"),
    pruned_accuracy = pruned_acc, status = "generated", file_stem = tree_stem
  )

  if (!compute_shap) {
    return(list(imp = imp_tbl, shap_5f = NULL, shap_4f = NULL, manifest = manifest_row))
  }

  # Exact on-manifold conditional coalition SHAP on one-vs-rest probability ranger forests:
  #   (1) 4-factor strictly orthogonal Cartesian grid (15 x 11 x 2 x 2 = 660; 2^4 = 16 coalitions)
  #   (2) 5-feature on-manifold conditional split of pair into (min, max) (2^5 = 32 coalitions, zero min > max)
  cats <- names(env_scenario_cols)
  X_5f <- df_mod[, org_feats, drop = FALSE]
  X_4f <- as.data.frame(env_dt[, org_feats_4f, with = FALSE])
  X_4f$pair_pref_label <- factor(X_4f$pair_pref_label)

  fit_ovr_exact_shap <- function(X_use, feat_vec, lab_map) {
    lapply(cats, function(cat_nm) {
      y_bin <- as.integer(as.character(df_mod$env_scenario) == cat_nm)
      if (sum(y_bin) == 0L || sum(y_bin) == length(y_bin)) {
        return(tibble(
          regime = ts_label, category = cat_nm, parameter = feat_vec,
          label = unname(lab_map[feat_vec]), mean_abs_shap = 0.0, efficiency_max_err = 0.0
        ))
      }
      d_bin <- X_use
      d_bin$y <- factor(y_bin, levels = c(0L, 1L))
      rf_bin <- ranger(
        y ~ ., data = d_bin, probability = TRUE, num.trees = 250L,
        mtry = min(3L, length(feat_vec)), min.node.size = 5L,
        respect.unordered.factors = "order", num.threads = 4L, seed = 2026L
      )
      preds <- predict(rf_bin, data = X_use, num.threads = 4L)$predictions[, "1"]
      sh <- exact_coalition_shap_cond(
        pred_vec = preds, X_df = X_use, feat_names = feat_vec
      )
      tibble(
        regime = ts_label,
        category = cat_nm,
        parameter = feat_vec,
        label = unname(lab_map[feat_vec]),
        mean_abs_shap = as.numeric(sh$mean_abs_shap[feat_vec]),
        efficiency_max_err = sh$efficiency_max_err
      )
    }) %>% bind_rows()
  }

  shap_5f_tbl <- fit_ovr_exact_shap(X_5f, org_feats, org_feat_labels)
  shap_4f_tbl <- fit_ovr_exact_shap(X_4f, org_feats_4f, org_feat_labels_4f)

  list(imp = imp_tbl, shap_5f = shap_5f_tbl, shap_4f = shap_4f_tbl, manifest = manifest_row)
}

st1_ts0 <- run_stage1_tree_and_shap(env_ts0_p20, "Soft (targetSuccess = 0)", 0.20, "03b_stage1_tree_ts0", fig_dir, TRUE)
st1_ts1 <- run_stage1_tree_and_shap(env_ts1_p20, "Hard (targetSuccess = 1)", 0.20, "03c_stage1_tree_ts1", fig_dir, TRUE)

stage1_imp <- bind_rows(st1_ts0$imp, st1_ts1$imp)
stage1_shap_5f <- bind_rows(st1_ts0$shap_5f, st1_ts1$shap_5f)
stage1_shap_4f <- bind_rows(st1_ts0$shap_4f, st1_ts1$shap_4f)
fwrite(stage1_imp, file.path(tables_dir, "stage1_tree_importance.csv"))
fwrite(stage1_shap_5f, file.path(tables_dir, "stage1_exact_shap.csv"))
fwrite(stage1_shap_4f, file.path(tables_dir, "stage1_exact_shap_4f_orthogonal.csv"))

# Generate Stage-1 CV-pruned trees across all phi in {0.1 .. 1.0} inside by_phi/stage1_trees/
for (ts_v in c(0L, 1L)) {
  ts_lbl <- ifelse(ts_v == 0L, "Soft (targetSuccess = 0)", "Hard (targetSuccess = 1)")
  for (ph_v in all_phis) {
    ph_tag <- sprintf("phi%02d", as.integer(round(ph_v * 10)))
    sub_env <- env_all[targetSuccess == ts_v & abs(phi_ref - ph_v) < 1e-9]
    res_t <- run_stage1_tree_and_shap(
      sub_env, ts_lbl, ph_v,
      tree_stem = sprintf("stage1_tree_ts%d_%s", ts_v, ph_tag),
      out_dir = st1_tr_dir,
      compute_shap = FALSE
    )
    tree_manifest_rows[[length(tree_manifest_rows) + 1L]] <- res_t$manifest
  }
}

# Figure 03a & multi-phi Stage-1 lower-triangle heatmaps with unambiguous outer-vs-inner axis titles
make_lower_tri_heatmap <- function(dt_env, fill_col, col_map, lab_map, ttl, sub_ttl,
                                   legend_title, base_size = 8.8, show_outer_titles = TRUE) {
  d <- copy(dt_env)
  w_lvls <- c("E0.8_M0.8", "E0.8_M0.2", "E0.2_M0.8", "E0.2_M0.2")
  w_nice <- c("E0.8, M0.8", "E0.8, M0.2", "E0.2, M0.8", "E0.2, M0.2")
  d[, `:=`(
    g_res_f  = amen_to_label(g_res_pref),
    g_amen_f = amen_to_label(g_amen_pref),
    y_num    = match(w_combo, w_lvls),
    fill_val = factor(get(fill_col), levels = names(col_map))
  )]

  x_top_name <- if (show_outer_titles) "Columns: more resistant group (min, EL = -2 to ER = +2)" else NULL
  y_right_name <- if (show_outer_titles) "Rows: more amenable group (max, EL = -2 to ER = +2)" else NULL

  ggplot(d, aes(x = probOut, y = y_num, fill = fill_val)) +
    geom_tile(color = "white", linewidth = 0.14, show.legend = TRUE) +
    facet_grid(g_amen_f ~ g_res_f, drop = FALSE) +
    scale_fill_manual(values = col_map, labels = lab_map, name = legend_title, drop = FALSE) +
    scale_x_continuous(
      breaks = c(0, 0.5, 1.0), labels = c("0", "0.5", "1"), expand = c(0, 0),
      sec.axis = dup_axis(name = x_top_name, breaks = NULL, labels = NULL)
    ) +
    scale_y_continuous(
      breaks = 1:4, labels = w_nice, expand = c(0, 0),
      sec.axis = dup_axis(name = y_right_name, breaks = NULL, labels = NULL)
    ) +
    labs(
      title = ttl,
      subtitle = sub_ttl,
      x = "Outgroup interaction probability (probOut)",
      y = "Peer weights (wE_inE, wM_M)"
    ) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text = element_text(face = "bold", size = base_size * 0.90),
      axis.text.y.left = element_text(size = base_size * 0.74),
      axis.text.x.bottom = element_text(size = base_size * 0.78),
      axis.ticks.x.top = element_blank(),
      axis.ticks.y.right = element_blank(),
      axis.text.x.top = element_blank(),
      axis.text.y.right = element_blank(),
      axis.title.x.top = element_text(face = "bold", color = "#374151", size = base_size * 0.90, margin = margin(b = 4)),
      axis.title.y.right = element_text(face = "bold", color = "#374151", size = base_size * 0.90, margin = margin(l = 4)),
      plot.title = element_text(face = "bold", size = base_size * 1.18),
      plot.subtitle = element_text(size = base_size * 0.92, color = "#4B5563"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size * 0.95),
      plot.margin = margin(6, 14, 6, 8)
    )
}

p03a_ts0 <- make_lower_tri_heatmap(
  env_ts0_p20, "env_scenario", env_scenario_cols, env_scenario_labels,
  "A. Stage 1 Environment Map: Soft Intervention (TS = 0, phi = 0.20)",
  "660 organisational environments oriented on the lower triangle (g_res_pref <= g_amen_pref)",
  "Environment Scenario"
)
p03a_ts1 <- make_lower_tri_heatmap(
  env_ts1_p20, "env_scenario", env_scenario_cols, env_scenario_labels,
  "B. Stage 1 Environment Map: Hard Intervention (TS = 1, phi = 0.20)",
  "Switching from soft to hard expands Broadly Tippable and Target-Selective zones",
  "Environment Scenario"
)
fig03a <- (p03a_ts0 | p03a_ts1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig_pair(fig03a, "03a_stage1_heatmap_and_shares", width = 16.0, height = 8.4)

# New headline figure 03f: Stage 1 maps side-by-side for phi = 0.2, 0.5, 0.8 (Soft top, Hard bottom)
st1_comp_panels <- list()
panel_tags_03f <- c("A", "B", "C", "D", "E", "F")
idx_03f <- 0L
for (ts_v in c(0L, 1L)) {
  ts_short <- ifelse(ts_v == 0L, "Soft (TS = 0)", "Hard (TS = 1)")
  for (ph_v in c(0.2, 0.5, 0.8)) {
    idx_03f <- idx_03f + 1L
    sub_e <- env_all[targetSuccess == ts_v & abs(phi_ref - ph_v) < 1e-9]
    n_tip <- sum(sub_e$env_scenario %in% c("Broadly_Tippable", "Target_Selective"))
    st1_comp_panels[[idx_03f]] <- make_lower_tri_heatmap(
      sub_e, "env_scenario", env_scenario_cols, env_scenario_labels,
      sprintf("%s. %s, phi = %.1f", panel_tags_03f[idx_03f], ts_short, ph_v),
      sprintf("Tippable environments: %d / 660 (%.1f%%)", n_tip, 100.0 * n_tip / 660.0),
      "Environment Scenario",
      base_size = 7.8
    )
  }
}
fig03f <- wrap_plots(st1_comp_panels, ncol = 3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))
save_fig_pair(fig03f, "03f_stage1_heatmaps_phi_02_05_08", width = 18.4, height = 12.2)

# Generate Stage-1 heatmaps for ALL phi in {0.1 .. 1.0} inside by_phi/stage1_heatmaps/
for (ph_v in all_phis) {
  ph_tag <- sprintf("phi%02d", as.integer(round(ph_v * 10)))
  e0 <- env_all[targetSuccess == 0L & abs(phi_ref - ph_v) < 1e-9]
  e1 <- env_all[targetSuccess == 1L & abs(phi_ref - ph_v) < 1e-9]
  p_left <- make_lower_tri_heatmap(
    e0, "env_scenario", env_scenario_cols, env_scenario_labels,
    sprintf("A. Stage 1 Map: Soft (TS = 0), phi = %.1f", ph_v),
    sprintf("Broadly Tippable: %d | Target-Selective: %d | Pol.-Prone: %d | SQ-Locked: %d",
            sum(e0$env_scenario == "Broadly_Tippable"), sum(e0$env_scenario == "Target_Selective"),
            sum(e0$env_scenario == "Polarization_Prone"), sum(e0$env_scenario == "SQ_Locked")),
    "Environment Scenario"
  )
  p_right <- make_lower_tri_heatmap(
    e1, "env_scenario", env_scenario_cols, env_scenario_labels,
    sprintf("B. Stage 1 Map: Hard (TS = 1), phi = %.1f", ph_v),
    sprintf("Broadly Tippable: %d | Target-Selective: %d | Pol.-Prone: %d | SQ-Locked: %d",
            sum(e1$env_scenario == "Broadly_Tippable"), sum(e1$env_scenario == "Target_Selective"),
            sum(e1$env_scenario == "Polarization_Prone"), sum(e1$env_scenario == "SQ_Locked")),
    "Environment Scenario"
  )
  p_pair <- (p_left | p_right) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_fig_pair(p_pair, sprintf("stage1_heatmap_%s", ph_tag), width = 16.0, height = 8.4, out_dir = st1_hm_dir)
}

# Figure 03d: Two-panel Stage-1 Exact Coalition SHAP
#   Panel A: Strictly orthogonal 4-factor Cartesian grid (15-level group preference pair, 2^4 = 16 coalitions)
#   Panel B: On-manifold conditional 5-feature split separating min (resistant) vs. max (amenable) group (2^5 = 32 coalitions)
st1_shap_4f_plot <- stage1_shap_4f %>%
  mutate(
    regime = factor(regime, levels = TS_SHORT_LEVELS),
    label = factor(label, levels = rev(unname(org_feat_labels_4f))),
    category = factor(category, levels = names(env_scenario_cols))
  )
p03d_top <- ggplot(st1_shap_4f_plot, aes(x = label, y = mean_abs_shap, fill = category)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  facet_wrap(~ regime) +
  scale_fill_manual(values = env_scenario_cols, labels = env_scenario_labels, name = "Environment Category") +
  labs(
    title = "A. Strictly Orthogonal 4-Factor Exact Coalition SHAP (15-Level Group Preference Pair)",
    subtitle = "Exact Shapley values across all 2^4 = 16 coalitions on the complete 15 x 11 x 2 x 2 = 660 Cartesian grid (efficiency error < 1e-10)",
    x = NULL,
    y = "Mean |SHAP| (change in predicted probability)"
  ) +
  theme_pub(base_size = 9.6)

st1_shap_5f_plot <- stage1_shap_5f %>%
  mutate(
    regime = factor(regime, levels = TS_SHORT_LEVELS),
    label = factor(label, levels = rev(unname(org_feat_labels))),
    category = factor(category, levels = names(env_scenario_cols))
  )
p03d_bot <- ggplot(st1_shap_5f_plot, aes(x = label, y = mean_abs_shap, fill = category)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  facet_wrap(~ regime) +
  scale_fill_manual(values = env_scenario_cols, labels = env_scenario_labels, name = "Environment Category") +
  labs(
    title = "B. On-Manifold Conditional 5-Feature Exact Coalition SHAP (More Resistant vs. More Amenable Group)",
    subtitle = "Exact conditional expectations E[f(X) | X_S] across all 2^5 = 32 coalitions strictly on observed g_res_pref <= g_amen_pref rows",
    x = NULL,
    y = "Mean |SHAP| (change in predicted probability)"
  ) +
  theme_pub(base_size = 9.6)

fig03d <- (p03d_top / p03d_bot) +
  plot_layout(heights = c(0.88, 1.0), guides = "collect") &
  theme(legend.position = "bottom")
save_fig_pair(fig03d, "03d_stage1_exact_shap", width = 11.4, height = 8.8)

# 4C. Stage-1 Structural Levers Analysis (Answering Lisa's Slide 17!)
# Evaluate which single structural lever rescues SQ-Locked and Polarization-Prone environments under TS=0, phi=0.20.
stuck_envs <- env_ts0_p20[env_scenario %in% c("SQ_Locked", "Polarization_Prone")]
tip_lookup_ts0 <- env_ts0_p20[, .(g_res_pref, g_amen_pref, probOut, wE_inE, wM_M, tips_ts0 = max_p_alt >= 0.50)]
tip_lookup_ts1 <- env_ts1_p20[, .(env_id, tips_ts1 = max_p_alt >= 0.50)]
tip_lookup_p50 <- env_ts0_p50[, .(env_id, tips_p50 = max_p_alt >= 0.50)]

# For each stuck environment, test each single-step Stage-1 lever cleanly via joins.
lever_dt <- copy(stuck_envs[, .(env_id, env_scenario, g_res_pref, g_amen_pref, probOut, wE_inE, wM_M)])
lever_dt <- merge(lever_dt, tip_lookup_ts1, by = "env_id")
lever_dt <- merge(lever_dt, tip_lookup_p50, by = "env_id")

lever_dt[, `:=`(
  rescue_hard_ts1     = tips_ts1,
  rescue_expand_p50   = tips_p50,
  rescue_higher_pout  = vapply(seq_len(.N), function(i) {
    r <- lever_dt[i]
    any(tip_lookup_ts0[g_res_pref == r$g_res_pref & g_amen_pref == r$g_amen_pref &
                       wE_inE == r$wE_inE & wM_M == r$wM_M & probOut > r$probOut + 1e-9, tips_ts0])
  }, logical(1)),
  rescue_lower_pout   = vapply(seq_len(.N), function(i) {
    r <- lever_dt[i]
    any(tip_lookup_ts0[g_res_pref == r$g_res_pref & g_amen_pref == r$g_amen_pref &
                       wE_inE == r$wE_inE & wM_M == r$wM_M & probOut < r$probOut - 1e-9, tips_ts0])
  }, logical(1)),
  rescue_flip_wE      = vapply(seq_len(.N), function(i) {
    r <- lever_dt[i]
    wE_new <- ifelse(r$wE_inE < 0.5, 0.8, 0.2)
    any(tip_lookup_ts0[g_res_pref == r$g_res_pref & g_amen_pref == r$g_amen_pref &
                       abs(probOut - r$probOut) < 1e-9 & wE_inE == wE_new & wM_M == r$wM_M, tips_ts0])
  }, logical(1)),
  rescue_flip_wM      = vapply(seq_len(.N), function(i) {
    r <- lever_dt[i]
    wM_new <- ifelse(r$wM_M < 0.5, 0.8, 0.2)
    any(tip_lookup_ts0[g_res_pref == r$g_res_pref & g_amen_pref == r$g_amen_pref &
                       abs(probOut - r$probOut) < 1e-9 & wE_inE == r$wE_inE & wM_M == wM_new, tips_ts0])
  }, logical(1)),
  rescue_pref_plus1   = vapply(seq_len(.N), function(i) {
    r <- lever_dt[i]
    g1n <- min(r$g_res_pref + 1L, 2L)
    g2n <- r$g_amen_pref
    gr <- min(g1n, g2n); ga <- max(g1n, g2n)
    any(tip_lookup_ts0[g_res_pref == gr & g_amen_pref == ga &
                       abs(probOut - r$probOut) < 1e-9 & wE_inE == r$wE_inE & wM_M == r$wM_M, tips_ts0])
  }, logical(1))
)]

lever_summary <- lever_dt[, .(
  n_stuck             = .N,
  Hard_TS1_same_phi   = 100.0 * mean(rescue_hard_ts1),
  Expand_phi_02_to_05 = 100.0 * mean(rescue_expand_p50),
  Shift_res_pref_p1   = 100.0 * mean(rescue_pref_plus1),
  Lower_probOut       = 100.0 * mean(rescue_lower_pout),
  Raise_probOut       = 100.0 * mean(rescue_higher_pout),
  Flip_wE_inE         = 100.0 * mean(rescue_flip_wE),
  Flip_wM_M           = 100.0 * mean(rescue_flip_wM)
), by = env_scenario]
fwrite(lever_summary, file.path(tables_dir, "stage1_structural_levers.csv"))

lever_long <- melt(
  lever_summary,
  id.vars = c("env_scenario", "n_stuck"),
  variable.name = "lever", value.name = "rescue_pct"
)
lever_labels <- c(
  Hard_TS1_same_phi   = "Switch to hard intervention (TS: 0 -> 1)",
  Expand_phi_02_to_05 = "Increase coverage (phi: 0.2 -> 0.5, TS=0)",
  Shift_res_pref_p1   = "Shift resistant group pref. (+1 step, TS=0)",
  Lower_probOut       = "Decrease outgroup interaction (lower probOut)",
  Raise_probOut       = "Increase outgroup interaction (higher probOut)",
  Flip_wE_inE         = "Flip employee weight (wE_inE: 0.2 <-> 0.8)",
  Flip_wM_M           = "Flip manager weight (wM_M: 0.2 <-> 0.8)"
)
lever_long[, `:=`(
  lever_lab = factor(unname(lever_labels[as.character(lever)]), levels = rev(unname(lever_labels))),
  scen_lab  = sprintf("%s (n = %d)", env_scenario, n_stuck)
)]

fig03e <- ggplot(lever_long, aes(x = lever_lab, y = rescue_pct, fill = env_scenario)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(aes(label = sprintf("%.1f%%", rescue_pct)),
            position = position_dodge(width = 0.75), hjust = -0.12, size = 3.0) +
  coord_flip() +
  scale_fill_manual(
    values = env_scenario_cols[c("SQ_Locked", "Polarization_Prone")],
    labels = setNames(
      sprintf("%s (n = %d)", env_scenario_labels[lever_summary$env_scenario], lever_summary$n_stuck),
      lever_summary$env_scenario
    ),
    name = "Starting Non-Tipping Regime (TS = 0, phi = 0.20)"
  ) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "Stage 1 Structural Levers: Share of Non-Tipping Environments Rescued to Full Tipping",
    subtitle = "Evaluated on SQ-Locked and Polarization-Prone environments under Soft (TS = 0, phi = 0.20); rescued = P(Full Alt) >= 50%",
    x = NULL,
    y = "Non-tipping environments rescued (%)"
  ) +
  theme_pub(base_size = 10)
save_fig_pair(fig03e, "03e_stage1_structural_levers", width = 10.8, height = 5.6)

cat("Module 4 complete: Stage 1 tables, trees, exact SHAP, heatmaps, and levers saved.\n\n")

# ==============================================================================
# MODULE 5: Stage 2 Optimal Intervention Selection (Adapting Slides 18-34)
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 5: Stage 2 Optimal Target Selection, Trees, Exact SHAP & Heatmaps\n")
cat("=========================================================================\n")

compute_stage2_winners <- function(phi_ref, ts_val, tie_tol = 0.005, min_spill_tol = 0.02) {
  sub <- cell_dt[targetSuccess == ts_val & (interventionTarget == "M" | abs(phi - phi_ref) < 1e-9)]
  # Wide over the 4 targets for each of the 660 environments.
  w_alt <- dcast(sub, env_id + pair_id + pair_pref_label + g_res_pref + g_amen_pref +
                   org_mean_amen + org_pref_gap + probOut + wE_inE + wM_M + w_combo ~ interventionTarget,
                 value.var = "alt_total_t100")
  w_raw <- dcast(sub, env_id ~ interventionTarget, value.var = "raw_spillover_mean")
  setnames(w_raw, c("E_Amenable", "E_Random", "E_Resistant", "M"),
           c("raw_Amen", "raw_Rand", "raw_Res", "raw_M"))
  w_sp  <- dcast(sub, env_id ~ interventionTarget, value.var = "norm_spillover_mean")
  setnames(w_sp, c("E_Amenable", "E_Random", "E_Resistant", "M"),
           c("sp_Amen", "sp_Rand", "sp_Res", "sp_M"))
  w <- merge(merge(w_alt, w_raw, by = "env_id"), w_sp, by = "env_id")

  # Require >= 2pp genuine social-learning spillover above t = 1 direct responders so
  # direct-compliance-only lock-in (e.g. EL-EL at phi = 0.2, TS = 1) is never labeled a tipping tie.
  mat_alt <- as.matrix(w[, .(E_Amenable, E_Random, E_Resistant, M)])
  mat_raw <- as.matrix(w[, .(raw_Amen, raw_Rand, raw_Res, raw_M)])
  max_alt <- apply(mat_alt, 1L, max)
  max_raw <- apply(mat_raw, 1L, max)
  t_names <- c("E_Amenable", "E_Random", "E_Resistant", "M")
  t_short <- c("Amen", "Rand", "Res", "M")

  best_adopt_ties <- character(nrow(w))
  best_adopt_cost <- character(nrow(w))
  tie_members     <- rep(NA_character_, nrow(w))
  n_tied_targets  <- rep(NA_integer_, nrow(w))
  tie_includes_M  <- rep(NA, nrow(w))
  tie_includes_Res <- rep(NA, nrow(w))

  for (i in seq_len(nrow(w))) {
    if (max_raw[i] < min_spill_tol) {
      best_adopt_ties[i] <- "No_Spillover"
      best_adopt_cost[i] <- "No_Spillover"
    } else {
      near_best <- which(mat_alt[i, ] >= max_alt[i] - tie_tol)
      if (length(near_best) >= 2L) {
        best_adopt_ties[i]  <- "Tie_Multi_Tip"
        tie_members[i]      <- paste(t_short[near_best], collapse = " + ")
        n_tied_targets[i]   <- length(near_best)
        tie_includes_M[i]   <- 4L %in% near_best
        tie_includes_Res[i] <- 3L %in% near_best
        if (4L %in% near_best) {
          best_adopt_cost[i] <- "M"
        } else {
          best_adopt_cost[i] <- t_names[which.max(mat_alt[i, ])]
        }
      } else {
        best_adopt_ties[i] <- t_names[near_best[1L]]
        best_adopt_cost[i] <- t_names[near_best[1L]]
      }
    }
  }

  # Normalised spillover criterion
  mat_sp <- as.matrix(w[, .(sp_Amen, sp_Rand, sp_Res, sp_M)])
  max_sp <- apply(mat_sp, 1L, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE))
  best_spill_ties <- character(nrow(w))
  for (i in seq_len(nrow(w))) {
    if (max_raw[i] < min_spill_tol || is.na(max_sp[i])) {
      best_spill_ties[i] <- "No_Spillover"
    } else {
      near_best <- which(!is.na(mat_sp[i, ]) & mat_sp[i, ] >= max_sp[i] - tie_tol)
      best_spill_ties[i] <- if (length(near_best) >= 2L) "Tie_Multi_Tip" else t_names[near_best[1L]]
    }
  }

  w[, `:=`(
    phi_ref          = phi_ref,
    targetSuccess    = ts_val,
    max_alt          = max_alt,
    max_raw_spill    = max_raw,
    max_spill        = max_sp,
    best_adopt_ties  = best_adopt_ties,
    best_adopt_cost  = best_adopt_cost,
    best_spill_ties  = best_spill_ties,
    tie_members      = tie_members,
    n_tied_targets   = n_tied_targets,
    tie_includes_M   = tie_includes_M,
    tie_includes_Res = tie_includes_Res
  )]
  w
}

st2_list <- list()
for (ts_v in c(0L, 1L)) {
  for (ph_v in all_phis) {
    st2_list[[length(st2_list) + 1L]] <- compute_stage2_winners(ph_v, ts_v)
  }
}
st2_grid <- rbindlist(st2_list)
fwrite(st2_grid, file.path(tables_dir, "stage2_best_target_by_env.csv"))

st2_counts <- st2_grid[, .N, by = .(targetSuccess, phi_ref, best_adopt_ties)][
  , share_pct := 100.0 * N / sum(N), by = .(targetSuccess, phi_ref)
][order(targetSuccess, phi_ref, -N)]
st2_counts_cost <- st2_grid[, .N, by = .(targetSuccess, phi_ref, best_adopt_cost)][
  , share_pct := 100.0 * N / sum(N), by = .(targetSuccess, phi_ref)
][order(targetSuccess, phi_ref, -N)]
st2_counts_spill <- st2_grid[, .N, by = .(targetSuccess, phi_ref, best_spill_ties)][
  , share_pct := 100.0 * N / sum(N), by = .(targetSuccess, phi_ref)
][order(targetSuccess, phi_ref, -N)]

fwrite(st2_counts, file.path(tables_dir, "stage2_winner_counts_adopt_ties.csv"))
fwrite(st2_counts_cost, file.path(tables_dir, "stage2_winner_counts_adopt_cost_tiebreak.csv"))
fwrite(st2_counts_spill, file.path(tables_dir, "stage2_winner_counts_spillover.csv"))

# Exact decomposition of "Tie (Multiple Tip)" across all phi and targetSuccess
tie_breakdown <- st2_grid[best_adopt_ties == "Tie_Multi_Tip", .(
  n_envs = .N,
  n_tied_targets = first(n_tied_targets),
  includes_M = first(tie_includes_M),
  includes_Res = first(tie_includes_Res)
), by = .(targetSuccess, phi_ref, tie_members)][
  , `:=`(
    total_ties = sum(n_envs),
    share_of_ties_pct = 100.0 * n_envs / sum(n_envs),
    share_of_660_pct = 100.0 * n_envs / 660.0
  ), by = .(targetSuccess, phi_ref)
][order(targetSuccess, phi_ref, -n_envs)]
fwrite(tie_breakdown, file.path(tables_dir, "stage2_tie_composition_breakdown.csv"))

# Figure 04a: Best-target bar chart across (TS x phi in {0.2, 0.5, 0.8}) + lower-triangle heatmaps
bar_df <- copy(st2_counts[round(phi_ref, 1) %in% c(0.2, 0.5, 0.8)])
bar_df[, `:=`(
  ts_lab  = ts_short_factor(targetSuccess),
  phi_lab = factor(sprintf("phi = %.1f", phi_ref), levels = c("phi = 0.2", "phi = 0.5", "phi = 0.8")),
  best_adopt_ties = factor(best_adopt_ties, levels = names(stage2_cols))
)]
p04a_bar <- ggplot(bar_df, aes(x = best_adopt_ties, y = N, fill = best_adopt_ties)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = N), vjust = -0.3, size = 2.8) +
  facet_grid(ts_lab ~ phi_lab) +
  scale_fill_manual(values = stage2_cols, labels = stage2_labels, name = "Best Target (Final Alt Adoption)") +
  scale_x_discrete(labels = c("Amen.", "Rand.", "Res.", "Mgr", "Tie", "No Sp."), drop = FALSE) +
  scale_y_continuous(limits = c(0, 580)) +
  labs(
    title = "Stage 2 Best Target Counts Across All 660 Organisational Environments",
    subtitle = "No Spillover when all targets produce < 2pp diffusion above t = 1; Tie (Multiple Tip) when >= 2 targets tie within 0.5pp",
    x = NULL, y = "Number of environments (out of 660)"
  ) +
  theme_pub(base_size = 9.5)
save_fig_pair(p04a_bar, "04a_stage2_best_target_counts", width = 11.2, height = 6.2)

hm_ts0_p20 <- make_lower_tri_heatmap(
  st2_grid[targetSuccess == 0L & abs(phi_ref - 0.20) < 1e-9], "best_adopt_ties", stage2_cols, stage2_labels,
  "A. Best Target: Soft (TS = 0), phi = 0.20", "Gray: zero spillover (<2pp); Purple: Managers (low wE_inE); Blue/Green: Employees", "Best Target"
)
hm_ts0_p50 <- make_lower_tri_heatmap(
  st2_grid[targetSuccess == 0L & abs(phi_ref - 0.50) < 1e-9], "best_adopt_ties", stage2_cols, stage2_labels,
  "B. Best Target: Soft (TS = 0), phi = 0.50", "Larger phi reduces gray lock-in and expands multi-target tipping ties", "Best Target"
)
hm_ts1_p20 <- make_lower_tri_heatmap(
  st2_grid[targetSuccess == 1L & abs(phi_ref - 0.20) < 1e-9], "best_adopt_ties", stage2_cols, stage2_labels,
  "C. Best Target: Hard (TS = 1), phi = 0.20", "Resistant employees (orange) dominate high-wE_inE; Managers (purple) win low-wE_inE", "Best Target"
)
hm_ts1_p50 <- make_lower_tri_heatmap(
  st2_grid[targetSuccess == 1L & abs(phi_ref - 0.50) < 1e-9], "best_adopt_ties", stage2_cols, stage2_labels,
  "D. Best Target: Hard (TS = 1), phi = 0.50", "Resistant employees dominate all non-tied resistant and heterogeneous pairs", "Best Target"
)
fig04a_hm <- wrap_plots(hm_ts0_p20, hm_ts0_p50, hm_ts1_p20, hm_ts1_p50, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))
save_fig_pair(fig04a_hm, "04a_stage2_best_target_heatmaps", width = 16.4, height = 14.6)

# New headline figure 04d: Stage 2 best-target maps side-by-side for phi = 0.2, 0.5, 0.8 (Soft top, Hard bottom)
st2_comp_panels <- list()
panel_tags_04d <- c("A", "B", "C", "D", "E", "F")
idx_04d <- 0L
for (ts_v in c(0L, 1L)) {
  ts_short <- ifelse(ts_v == 0L, "Soft (TS = 0)", "Hard (TS = 1)")
  for (ph_v in c(0.2, 0.5, 0.8)) {
    idx_04d <- idx_04d + 1L
    sub_s2 <- st2_grid[targetSuccess == ts_v & abs(phi_ref - ph_v) < 1e-9]
    n_resp <- sum(sub_s2$best_adopt_ties != "No_Spillover")
    n_ties <- sum(sub_s2$best_adopt_ties == "Tie_Multi_Tip")
    st2_comp_panels[[idx_04d]] <- make_lower_tri_heatmap(
      sub_s2, "best_adopt_ties", stage2_cols, stage2_labels,
      sprintf("%s. %s, phi = %.1f", panel_tags_04d[idx_04d], ts_short, ph_v),
      sprintf("Responsive: %d / 660 | Ties: %d", n_resp, n_ties),
      "Best Target",
      base_size = 7.8
    )
  }
}
fig04d <- wrap_plots(st2_comp_panels, ncol = 3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))
save_fig_pair(fig04d, "04d_stage2_heatmaps_phi_02_05_08", width = 18.4, height = 12.2)

# Generate Stage-2 heatmaps across phi = 0.1..0.9 (Soft vs Hard) + phi = 1.0 (with Hard saturation note) inside by_phi/stage2_heatmaps/
for (ph_v in all_phis) {
  ph_tag <- sprintf("phi%02d", as.integer(round(ph_v * 10)))
  s0 <- st2_grid[targetSuccess == 0L & abs(phi_ref - ph_v) < 1e-9]
  s1 <- st2_grid[targetSuccess == 1L & abs(phi_ref - ph_v) < 1e-9]
  p_l <- make_lower_tri_heatmap(
    s0, "best_adopt_ties", stage2_cols, stage2_labels,
    sprintf("A. Best Target: Soft (TS = 0), phi = %.1f", ph_v),
    sprintf("Unique winners: %d | Ties: %d | No Spillover: %d",
            sum(!(s0$best_adopt_ties %in% c("Tie_Multi_Tip", "No_Spillover"))),
            sum(s0$best_adopt_ties == "Tie_Multi_Tip"), sum(s0$best_adopt_ties == "No_Spillover")),
    "Best Target"
  )
  sub_h_txt <- if (abs(ph_v - 1.0) < 1e-9) {
    "At phi = 1.0 (TS = 1), 100% of employees convert directly at t = 1 (0% untargeted)"
  } else {
    sprintf("Unique winners: %d | Ties: %d | No Spillover: %d",
            sum(!(s1$best_adopt_ties %in% c("Tie_Multi_Tip", "No_Spillover"))),
            sum(s1$best_adopt_ties == "Tie_Multi_Tip"), sum(s1$best_adopt_ties == "No_Spillover"))
  }
  p_r <- make_lower_tri_heatmap(
    s1, "best_adopt_ties", stage2_cols, stage2_labels,
    sprintf("B. Best Target: Hard (TS = 1), phi = %.1f", ph_v),
    sub_h_txt,
    "Best Target"
  )
  p_pair <- (p_l | p_r) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom") & guides(fill = guide_legend(nrow = 1))
  save_fig_pair(p_pair, sprintf("stage2_heatmap_%s", ph_tag), width = 16.0, height = 8.4, out_dir = st2_hm_dir)
}

# New headline figure 04e: Transparent decomposition of "Tie (Multiple Tip)" across phi = 0.1..0.9
tie_grp_levels <- c(
  "All 4 (Amen + Rand + Res + M)",
  "All 3 Emp. (Amen + Rand + Res)",
  "Res + M",
  "Rand + Res",
  "Rand + Res + M",
  "Amen + Rand",
  "Amen + Res",
  "Other M-inclusive tie"
)
tie_grp_cols <- c(
  "All 4 (Amen + Rand + Res + M)"  = "#1E3A8A",
  "All 3 Emp. (Amen + Rand + Res)" = "#0EA5E9",
  "Res + M"                        = "#7C3AED",
  "Rand + Res"                     = "#D55E00",
  "Rand + Res + M"                 = "#C026D3",
  "Amen + Rand"                    = "#009E73",
  "Amen + Res"                     = "#EAB308",
  "Other M-inclusive tie"          = "#9CA3AF"
)

tie_plot_dt <- copy(tie_breakdown[phi_ref <= 0.90 + 1e-9])
tie_plot_dt[, tie_group := fifelse(
  tie_members == "Amen + Rand + Res + M", "All 4 (Amen + Rand + Res + M)",
  fifelse(tie_members == "Amen + Rand + Res", "All 3 Emp. (Amen + Rand + Res)",
  fifelse(tie_members %in% c("Res + M", "Rand + Res", "Rand + Res + M", "Amen + Rand", "Amen + Res"),
          tie_members, "Other M-inclusive tie"))
)]
tie_agg_plot <- tie_plot_dt[, .(n_envs = sum(n_envs)), by = .(targetSuccess, phi_ref, tie_group)]
tie_agg_plot[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  tie_group = factor(tie_group, levels = tie_grp_levels)
)]

p04e_top <- ggplot(tie_agg_plot, aes(x = factor(sprintf("%.1f", phi_ref)), y = n_envs, fill = tie_group)) +
  geom_col(width = 0.72) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = tie_grp_cols, name = "Exact Tied Coalition") +
  scale_y_continuous(limits = c(0, 620), breaks = seq(0, 600, by = 100)) +
  labs(
    title = "A. Exact Composition of 'Tie (Multiple Tip)' Environments Across phi = 0.1 to 0.9",
    subtitle = "Stacked counts of the exact winning target coalitions tying within 0.5pp of maximum final Alt adoption (out of 660 environments)",
    x = NULL,
    y = "Tied environments (count)"
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  theme_pub(base_size = 9.4)

tie_member_shares <- st2_grid[best_adopt_ties == "Tie_Multi_Tip" & phi_ref <= 0.90 + 1e-9, .(
  n_ties = .N,
  share_includes_Res = mean(tie_includes_Res),
  share_includes_M   = mean(tie_includes_M),
  share_all_emp_only = mean(tie_members == "Amen + Rand + Res"),
  share_all_four     = mean(tie_members == "Amen + Rand + Res + M")
), by = .(targetSuccess, phi_ref)]

tie_share_long <- melt(
  tie_member_shares[, .(targetSuccess, phi_ref, share_includes_Res, share_includes_M, share_all_four)],
  id.vars = c("targetSuccess", "phi_ref"),
  variable.name = "membership", value.name = "share"
)
tie_share_long[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  membership = factor(
    membership,
    levels = c("share_includes_Res", "share_includes_M", "share_all_four"),
    labels = c("Tie includes Resistant (E)", "Tie includes Managers (M)", "All 4 targets tie equally")
  )
)]

hard_tie_stats <- tie_member_shares[targetSuccess == 1L]
sub_04e_bot <- sprintf(
  "Under Hard (TS = 1), Resistant (E) belongs to %.0f%% to %.0f%% of ties, and 2 Managers (M) match employees in %.0f%% to %.0f%% of ties",
  100 * min(hard_tie_stats$share_includes_Res), 100 * max(hard_tie_stats$share_includes_Res),
  100 * min(hard_tie_stats$share_includes_M),   100 * max(hard_tie_stats$share_includes_M)
)

p04e_bot <- ggplot(tie_share_long, aes(x = phi_ref, y = share, color = membership)) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.2) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(
    values = c("Tie includes Resistant (E)" = "#D55E00", "Tie includes Managers (M)" = "#7C3AED", "All 4 targets tie equally" = "#1E3A8A"),
    name = "Share of Tied Environments"
  ) +
  scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1)) +
  scale_y_continuous(limits = c(0, 1.04), labels = percent_format(accuracy = 1)) +
  labs(
    title = "B. Key Target Membership Inside Tied Environments",
    subtitle = sub_04e_bot,
    x = expression("Targeted employee share " * phi),
    y = "Share of tied environments"
  ) +
  theme_pub(base_size = 9.4) +
  theme(legend.key.width = unit(1.4, "cm"))

fig04e <- p04e_top / p04e_bot + plot_layout(heights = c(1.22, 1.0))
save_fig_pair(fig04e, "04e_stage2_tie_composition", width = 11.4, height = 8.6)

# Fit Stage-2 rpart decision trees + exact 5-feature coalition SHAP (on responsive non-tied environments)
stage2_target_short <- c(
  E_Amenable  = "Amenable (E)",
  E_Random    = "Random (E)",
  E_Resistant = "Resistant (E)",
  M           = "Managers (M)"
)

run_stage2_tree_and_shap <- function(phi_val, ts_val, label_str, tree_stem,
                                     out_dir = fig_dir, compute_shap = TRUE, min_n_tree = 15L) {
  sub <- st2_grid[targetSuccess == ts_val & abs(phi_ref - phi_val) < 1e-9 &
                    !(best_adopt_ties %in% c("No_Spillover", "Tie_Multi_Tip"))]
  present_lvls <- intersect(c("E_Amenable", "E_Random", "E_Resistant", "M"), unique(sub$best_adopt_ties))
  if (nrow(sub) < min_n_tree || length(present_lvls) < 2L) {
    return(list(
      imp = NULL, shap_5f = NULL, shap_4f = NULL,
      manifest = tibble(
        stage = "Stage2", targetSuccess = ts_val, phi = phi_val,
        n_env_used = nrow(sub), n_classes = length(present_lvls),
        classes = paste(present_lvls, collapse = "|"),
        pruned_accuracy = NA_real_,
        status = ifelse(nrow(sub) < min_n_tree, "skipped_few_unique_winners", "skipped_single_class"),
        file_stem = NA_character_
      )
    ))
  }

  df_mod <- as.data.frame(sub[, c(org_feats, "best_adopt_ties"), with = FALSE])
  df_mod$best_adopt_ties <- factor(df_mod$best_adopt_ties, levels = present_lvls)

  tree_full <- rpart(
    best_adopt_ties ~ .,
    data = df_mod,
    method = "class",
    control = rpart.control(cp = 0.005, minbucket = 8L, xval = 10L)
  )
  tree_pruned <- prune_tree_clean(tree_full)
  pruned_acc <- mean(predict(tree_pruned, type = "class") == df_mod$best_adopt_ties)

  save_rpart_pair(
    tree_pruned,
    stem = tree_stem,
    main_title = sprintf("Stage 2 Best-Target Decision Tree: %s (phi = %.2f)", label_str, phi_val),
    sub_title = sprintf(
      "Unique-winner responsive environments (n = %d / 660); CV-pruned accuracy = %.1f%%",
      nrow(df_mod), 100.0 * pruned_acc
    ),
    class_hex_map = target_cols,
    class_lab_map = stage2_target_short,
    extra = 104,
    width = 11.0, height = 6.8, tweak = 1.04,
    out_dir = out_dir
  )

  imp_tbl <- extract_rpart_importance(tree_full, org_feat_labels) %>%
    mutate(
      regime = label_str, phi_ref = phi_val, n_unique_winner = nrow(df_mod),
      pruned_accuracy = pruned_acc
    )

  manifest_row <- tibble(
    stage = "Stage2", targetSuccess = ts_val, phi = phi_val,
    n_env_used = nrow(df_mod), n_classes = length(present_lvls),
    classes = paste(present_lvls, collapse = "|"),
    pruned_accuracy = pruned_acc, status = "generated", file_stem = tree_stem
  )

  if (!compute_shap) {
    return(list(imp = imp_tbl, shap_5f = NULL, shap_4f = NULL, manifest = manifest_row))
  }

  # Exact on-manifold conditional coalition SHAP by winning target:
  #   (1) 4-factor (15-level pair_pref_label, probOut, wE_inE, wM_M; 2^4 = 16 coalitions)
  #   (2) 5-feature on-manifold split (g_res_pref min, g_amen_pref max, probOut, wE_inE, wM_M; 2^5 = 32 coalitions)
  X_5f <- df_mod[, org_feats, drop = FALSE]
  X_4f <- as.data.frame(sub[, org_feats_4f, with = FALSE])
  X_4f$pair_pref_label <- factor(X_4f$pair_pref_label)

  fit_st2_exact_shap <- function(X_use, feat_vec, lab_map) {
    lapply(c("E_Amenable", "E_Random", "E_Resistant", "M"), function(tgt) {
      y_bin <- as.integer(as.character(df_mod$best_adopt_ties) == tgt)
      if (sum(y_bin) < 5L || sum(y_bin) == length(y_bin)) {
        return(tibble(
          regime = label_str, phi_ref = phi_val, target = tgt, parameter = feat_vec,
          label = unname(lab_map[feat_vec]), mean_abs_shap = 0.0, efficiency_max_err = 0.0
        ))
      }
      d_bin <- X_use
      d_bin$y <- factor(y_bin, levels = c(0L, 1L))
      rf_bin <- ranger(
        y ~ ., data = d_bin, probability = TRUE, num.trees = 250L,
        mtry = min(3L, length(feat_vec)), min.node.size = 5L,
        respect.unordered.factors = "order", num.threads = 4L, seed = 2026L
      )
      preds <- predict(rf_bin, data = X_use, num.threads = 4L)$predictions[, "1"]
      sh <- exact_coalition_shap_cond(
        pred_vec = preds, X_df = X_use, feat_names = feat_vec
      )
      tibble(
        regime = label_str, phi_ref = phi_val, target = tgt, parameter = feat_vec,
        label = unname(lab_map[feat_vec]),
        mean_abs_shap = as.numeric(sh$mean_abs_shap[feat_vec]),
        efficiency_max_err = sh$efficiency_max_err
      )
    }) %>% bind_rows()
  }

  shap_5f_tbl <- fit_st2_exact_shap(X_5f, org_feats, org_feat_labels)
  shap_4f_tbl <- fit_st2_exact_shap(X_4f, org_feats_4f, org_feat_labels_4f)

  list(imp = imp_tbl, shap_5f = shap_5f_tbl, shap_4f = shap_4f_tbl, manifest = manifest_row)
}

s2_ts0_p20 <- run_stage2_tree_and_shap(0.20, 0L, "Soft (TS = 0)", "04b_stage2_tree_ts0_phi02", fig_dir, TRUE)
s2_ts1_p20 <- run_stage2_tree_and_shap(0.20, 1L, "Hard (TS = 1)", "04b_stage2_tree_ts1_phi02", fig_dir, TRUE)
s2_ts0_p50 <- run_stage2_tree_and_shap(0.50, 0L, "Soft (TS = 0)", "04b_stage2_tree_ts0_phi05", fig_dir, TRUE)
s2_ts1_p50 <- run_stage2_tree_and_shap(0.50, 1L, "Hard (TS = 1)", "04b_stage2_tree_ts1_phi05", fig_dir, TRUE)

stage2_imp <- bind_rows(s2_ts0_p20$imp, s2_ts1_p20$imp, s2_ts0_p50$imp, s2_ts1_p50$imp)
stage2_shap_5f <- bind_rows(s2_ts0_p20$shap_5f, s2_ts1_p20$shap_5f, s2_ts0_p50$shap_5f, s2_ts1_p50$shap_5f)
stage2_shap_4f <- bind_rows(s2_ts0_p20$shap_4f, s2_ts1_p20$shap_4f, s2_ts0_p50$shap_4f, s2_ts1_p50$shap_4f)
fwrite(stage2_imp, file.path(tables_dir, "stage2_tree_importance.csv"))
fwrite(stage2_shap_5f, file.path(tables_dir, "stage2_exact_shap.csv"))
fwrite(stage2_shap_4f, file.path(tables_dir, "stage2_exact_shap_4f_pair.csv"))

# Generate Stage-2 CV-pruned trees across all phi in {0.1 .. 1.0} inside by_phi/stage2_trees/
for (ts_v in c(0L, 1L)) {
  ts_lbl <- ifelse(ts_v == 0L, "Soft (TS = 0)", "Hard (TS = 1)")
  for (ph_v in all_phis) {
    ph_tag <- sprintf("phi%02d", as.integer(round(ph_v * 10)))
    if (ts_v == 1L && abs(ph_v - 1.0) < 1e-9) {
      tree_manifest_rows[[length(tree_manifest_rows) + 1L]] <- tibble(
        stage = "Stage2", targetSuccess = 1L, phi = 1.0,
        n_env_used = 0L, n_classes = 0L, classes = "",
        pruned_accuracy = NA_real_, status = "skipped_100pct_direct_conversion", file_stem = NA_character_
      )
      next
    }
    res_s2 <- run_stage2_tree_and_shap(
      ph_v, ts_v, ts_lbl,
      tree_stem = sprintf("stage2_tree_ts%d_%s", ts_v, ph_tag),
      out_dir = st2_tr_dir,
      compute_shap = FALSE
    )
    tree_manifest_rows[[length(tree_manifest_rows) + 1L]] <- res_s2$manifest
  }
}

tree_manifest_df <- bind_rows(tree_manifest_rows)
fwrite(tree_manifest_df, file.path(tables_dir, "by_phi_tree_manifest.csv"))

# Figure 04c: Exact on-manifold coalition SHAP for Stage 2 across TS=0/1 (Soft top, Hard bottom) and phi=0.20/0.50
#   Primary figure: 4-factor encoding with 15-level group preference pair (2^4 = 16 coalitions)
#   Companion reference figure: 5-feature on-manifold conditional split (min vs. max group, 2^5 = 32 coalitions)
st2_panel_levels <- c(
  "Soft (TS = 0), phi = 0.20", "Soft (TS = 0), phi = 0.50",
  "Hard (TS = 1), phi = 0.20", "Hard (TS = 1), phi = 0.50"
)
st2_shap_4f_plot <- stage2_shap_4f %>%
  mutate(
    label = factor(label, levels = rev(unname(org_feat_labels_4f))),
    panel_lab = factor(sprintf("%s, phi = %.2f", regime, phi_ref), levels = st2_panel_levels),
    target = factor(target, levels = names(target_cols))
  )
fig04c <- ggplot(st2_shap_4f_plot, aes(x = label, y = mean_abs_shap, fill = target)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  facet_wrap(~ panel_lab, ncol = 2) +
  scale_fill_manual(values = target_cols, labels = target_labels, name = "Winning Target") +
  labs(
    title = "Stage 2 Exact Coalition SHAP: Organisational Drivers of Optimal Target Choice (4 Factors)",
    subtitle = "Exact on-manifold conditional Shapley values across 2^4 = 16 coalitions on unique-winner responsive environments",
    x = NULL,
    y = "Mean |SHAP| (change in predicted probability of winning)"
  ) +
  theme_pub(base_size = 9.8)
save_fig_pair(fig04c, "04c_stage2_exact_shap", width = 11.4, height = 7.0)

st2_shap_5f_plot <- stage2_shap_5f %>%
  mutate(
    label = factor(label, levels = rev(unname(org_feat_labels))),
    panel_lab = factor(sprintf("%s, phi = %.2f", regime, phi_ref), levels = st2_panel_levels),
    target = factor(target, levels = names(target_cols))
  )
fig04c_5f <- ggplot(st2_shap_5f_plot, aes(x = label, y = mean_abs_shap, fill = target)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  coord_flip() +
  facet_wrap(~ panel_lab, ncol = 2) +
  scale_fill_manual(values = target_cols, labels = target_labels, name = "Winning Target") +
  labs(
    title = "Stage 2 On-Manifold Conditional 5-Feature Exact Coalition SHAP (More Resistant vs. More Amenable)",
    subtitle = "Exact conditional expectations E[f(X) | X_S] across 2^5 = 32 coalitions strictly on observed g_res_pref <= g_amen_pref rows",
    x = NULL,
    y = "Mean |SHAP| (change in predicted probability of winning)"
  ) +
  theme_pub(base_size = 9.8)
save_fig_pair(fig04c_5f, "04c_stage2_exact_shap_5f_onmanifold", width = 11.4, height = 7.4)

cat("Module 5 complete: Stage 2 tables, trees, exact SHAP, and heatmaps saved.\n\n")

# ==============================================================================
# MODULE 6: Minimal Tipping Threshold (phi*) & Reverse-Perspective Target Risk
# ==============================================================================
cat("=========================================================================\n")
cat("MODULE 6: Minimal Tipping Thresholds (phi*) & Reverse-Perspective Risk\n")
cat("=========================================================================\n")

# 6A. Compute exact minimum phi* reaching P(Full_Alt >= 80%) >= 0.50 (and >= 0.90) per environment
min_phi_emp <- cell_dt[interventionTarget != "M", .(
  phi_star_50 = if (any(p_full_alt >= 0.50)) min(phi[p_full_alt >= 0.50]) else NA_real_,
  phi_star_90 = if (any(p_full_alt >= 0.90)) min(phi[p_full_alt >= 0.90]) else NA_real_
), by = .(targetSuccess, env_id, pair_pref_label, g_res_pref, g_amen_pref, org_mean_amen, org_pref_gap, probOut, wE_inE, wM_M, w_combo, interventionTarget)]

phi_star_wide <- dcast(
  min_phi_emp,
  targetSuccess + env_id + pair_pref_label + g_res_pref + g_amen_pref +
    org_mean_amen + org_pref_gap + probOut + wE_inE + wM_M + w_combo ~ interventionTarget,
  value.var = "phi_star_50"
)
setnames(phi_star_wide, c("E_Amenable", "E_Random", "E_Resistant"),
         c("phi_star_amen", "phi_star_rand", "phi_star_res"))

mgr_tip <- cell_dt[interventionTarget == "M", .(
  targetSuccess, env_id,
  m_p_full_alt = p_full_alt,
  m_tips_50    = p_full_alt >= 0.50,
  m_tips_90    = p_full_alt >= 0.90
)]
phi_star_dt <- merge(phi_star_wide, mgr_tip, by = c("targetSuccess", "env_id"))

phi_star_dt[, min_emp_phi_star := pmin(phi_star_amen, phi_star_rand, phi_star_res, na.rm = TRUE)]
phi_star_dt[is.infinite(min_emp_phi_star), min_emp_phi_star := NA_real_]

# Minimum-cost winning strategy across all 660 environments:
#   M wins whenever 2 managers alone achieve P(Full_Alt) >= 50%;
#   otherwise whichever employee target achieves the strictly smallest phi* (or Tie_Employees / Never_Tips).
phi_star_dt[, min_cost_strategy := {
  out <- character(.N)
  for (i in seq_len(.N)) {
    if (isTRUE(m_tips_50[i])) {
      out[i] <- "M_2_Managers"
    } else if (is.na(min_emp_phi_star[i])) {
      out[i] <- "Never_Tips"
    } else {
      vals <- c(phi_star_amen[i], phi_star_rand[i], phi_star_res[i])
      winners <- which(!is.na(vals) & abs(vals - min_emp_phi_star[i]) < 1e-9)
      if (length(winners) >= 2L) {
        out[i] <- "Tie_Employees"
      } else {
        out[i] <- c("E_Amenable", "E_Random", "E_Resistant")[winners[1L]]
      }
    }
  }
  out
}]
fwrite(phi_star_dt, file.path(tables_dir, "minimal_tipping_thresholds.csv"))

min_cost_summary <- phi_star_dt[, .N, by = .(targetSuccess, min_cost_strategy)][
  , share_pct := 100.0 * N / sum(N), by = targetSuccess
][order(targetSuccess, -N)]
fwrite(min_cost_summary, file.path(tables_dir, "minimal_tipping_cost_winners.csv"))

# Regression tree on min_emp_phi_star (under TS = 1, where nearly all environments tip!)
ts1_phistar_df <- as.data.frame(phi_star_dt[targetSuccess == 1L & !is.na(min_emp_phi_star),
                                            c(org_feats, "min_emp_phi_star"), with = FALSE])
tree_phistar <- prune_tree_clean(rpart(
  min_emp_phi_star ~ ., data = ts1_phistar_df, method = "anova",
  control = rpart.control(cp = 0.008, minbucket = 10L, xval = 10L)
))
save_rpart_pair(
  tree_phistar,
  stem = "05c_minimal_phi_star_regression_tree_ts1",
  main_title = "Minimum Employee Tipping Size phi* (Hard Intervention, targetSuccess = 1)",
  sub_title = sprintf("Regression tree across n = %d tippable environments (mean min phi* = %.2f)",
                      nrow(ts1_phistar_df), mean(ts1_phistar_df$min_emp_phi_star)),
  box_palette = "GnYlRd",
  extra = 101,
  width = 10.6, height = 6.6, tweak = 1.05
)

# Figure 05a: Cumulative fraction of 660 environments tipped vs phi (comparing all 3 employee targets & M)
cum_tip_rows <- lapply(c(0L, 1L), function(ts_val) {
  d <- phi_star_dt[targetSuccess == ts_val]
  phis <- seq(0.1, 1.0, by = 0.1)
  bind_rows(
    tibble(
      targetSuccess = ts_val,
      phi = phis,
      E_Amenable  = vapply(phis, function(ph) mean(!is.na(d$phi_star_amen) & d$phi_star_amen <= ph + 1e-9), numeric(1)),
      E_Random    = vapply(phis, function(ph) mean(!is.na(d$phi_star_rand) & d$phi_star_rand <= ph + 1e-9), numeric(1)),
      E_Resistant = vapply(phis, function(ph) mean(!is.na(d$phi_star_res)  & d$phi_star_res  <= ph + 1e-9), numeric(1)),
      M_2_Managers = mean(d$m_tips_50)
    )
  )
})
cum_tip_df <- bind_rows(cum_tip_rows) %>%
  pivot_longer(cols = c(E_Amenable, E_Random, E_Resistant, M_2_Managers),
               names_to = "target", values_to = "share_tipped") %>%
  mutate(
    ts_lab = ts_long_factor(targetSuccess),
    target = recode(target, M_2_Managers = "M")
  )

p05a_top <- ggplot(filter(cum_tip_df, target != "M"), aes(x = phi, y = share_tipped, color = target)) +
  geom_hline(
    data = filter(cum_tip_df, target == "M") %>% distinct(ts_lab, share_tipped, target),
    aes(yintercept = share_tipped, color = target),
    linetype = "42", linewidth = 0.85
  ) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.2) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_x_continuous(breaks = seq(0.1, 1.0, by = 0.1)) +
  scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
  labs(
    title = "A. Share of 660 Organisational Environments Reaching Social Tipping by Intervention Size phi",
    subtitle = "Tipping criterion: P(Full Alt >= 80% in both groups) >= 50%; dashed purple line shows 2-manager intervention (M)",
    x = expression("Targeted employee share " * phi),
    y = "Environments tipped (%)"
  ) +
  theme_pub(base_size = 9.8) +
  theme(legend.key.width = unit(1.6, "cm"))

cost_cols <- c(
  M_2_Managers  = "#7C3AED",
  E_Resistant   = "#D55E00",
  E_Amenable    = "#0072B2",
  E_Random      = "#009E73",
  Tie_Employees = "#EAB308",
  Never_Tips    = "#9CA3AF"
)
cost_labs <- c(
  M_2_Managers  = "2 Managers (M)",
  E_Resistant   = "Resistant (E)",
  E_Amenable    = "Amenable (E)",
  E_Random      = "Random (E)",
  Tie_Employees = "Tie (Employees)",
  Never_Tips    = "Never Tips"
)
p05a_bot <- ggplot(
  copy(min_cost_summary)[, `:=`(
    ts_lab = ts_short_factor(targetSuccess),
    min_cost_strategy = factor(min_cost_strategy, levels = names(cost_cols))
  )],
  aes(x = min_cost_strategy, y = N, fill = min_cost_strategy)
) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", N, share_pct)), vjust = -0.2, size = 2.9) +
  facet_wrap(~ ts_lab) +
  scale_fill_manual(values = cost_cols) +
  scale_x_discrete(labels = cost_labs) +
  scale_y_continuous(limits = c(0, 440)) +
  labs(
    title = "B. Minimum-Cost Strategy Achieving Social Tipping Across All 660 Environments",
    subtitle = "2 Managers (M) selected whenever managers alone tip; else the employee target with strictly lowest phi*",
    x = NULL, y = "Number of environments (out of 660)"
  ) +
  theme_pub(base_size = 9.6)

fig05a <- p05a_top / p05a_bot
save_fig_pair(fig05a, "05a_minimal_tipping_phi_star", width = 10.8, height = 8.4)

# 6B. Reverse-Perspective Risk & Regret Profile (Answering Lisa's Slide 34!)
# "If you commit to targeting X at a given phi, what outcomes and regret relative to optimal occur?"
risk_rows <- lapply(c(0.20, 0.50), function(ph) {
  sub <- cell_dt[interventionTarget == "M" | abs(phi - ph) < 1e-9]
  sub[, best_env_alt := max(alt_total_t100), by = .(targetSuccess, env_id)]
  sub[, regret_alt := best_env_alt - alt_total_t100]
  sub[, .(
    phi_ref         = ph,
    mean_alt_t100   = mean(alt_total_t100),
    mean_norm_spill = mean(norm_spillover_mean, na.rm = TRUE),
    p_full_alt      = mean(p_full_alt),
    p_pol           = mean(p_pol),
    p_sq            = mean(p_sq),
    mean_regret_pp  = 100.0 * mean(regret_alt),
    p90_regret_pp   = 100.0 * quantile(regret_alt, 0.90),
    share_optimal   = mean(regret_alt <= 0.005)
  ), by = .(targetSuccess, interventionTarget)]
})
risk_dt <- rbindlist(risk_rows)[order(targetSuccess, phi_ref, interventionTarget)]
fwrite(risk_dt, file.path(tables_dir, "target_risk_and_regret.csv"))

risk_plot_dt <- copy(risk_dt)
risk_plot_dt[, `:=`(
  ts_lab = ts_short_factor(targetSuccess),
  phi_lab = sprintf("Employee phi = %.1f (vs. 2 Mgrs)", phi_ref),
  interventionTarget = factor(interventionTarget, levels = names(target_cols))
)]

p05b_left <- ggplot(risk_plot_dt, aes(x = interventionTarget, y = mean_regret_pp, fill = interventionTarget)) +
  geom_col(width = 0.56) +
  geom_errorbar(aes(ymin = mean_regret_pp, ymax = p90_regret_pp), width = 0.16, linewidth = 0.55, color = "#111827") +
  geom_text(aes(label = sprintf("%.1f pp", mean_regret_pp)),
            position = position_nudge(x = 0.14), vjust = -0.35, hjust = 0, size = 2.65, color = "#111827") +
  facet_grid(ts_lab ~ phi_lab) +
  scale_fill_manual(values = target_cols, labels = target_labels, name = "Committed Target") +
  scale_x_discrete(labels = c("Amen.", "Rand.", "Res.", "Mgr"), expand = expansion(add = c(0.45, 0.72))) +
  scale_y_continuous(limits = c(0, 108)) +
  labs(
    title = "A. Downside Regret of Committing to Target X (Mean Bar + 90th-Percentile Whisker)",
    subtitle = "Adoption lost (percentage points at t = 100) relative to the environment's optimal target across 660 environments",
    x = NULL, y = "Adoption regret vs. optimal (pp)"
  ) +
  theme_pub(base_size = 9.5)

p05b_right <- ggplot(risk_plot_dt, aes(x = p_pol, y = p_full_alt, color = interventionTarget, shape = factor(phi_ref))) +
  geom_point(size = 3.6) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_cols, labels = target_labels, name = "Target") +
  scale_shape_manual(values = c("0.2" = 16, "0.5" = 17), name = "Employee phi") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "B. Tipping Reward vs. Polarization Risk Frontier",
    subtitle = "Upper-left is ideal (high Full Alt tipping with low cross-group polarization)",
    x = "Polarization risk P(Polarization)",
    y = "Social tipping rate P(Full Alt)"
  ) +
  theme_pub(base_size = 9.5)

fig05b <- p05b_left / p05b_right
save_fig_pair(fig05b, "05b_target_risk_and_regret", width = 10.8, height = 8.4)

# ==============================================================================
# Key Numerical Findings Summary Report
# ==============================================================================
summary_lines <- c(
  "=========================================================================",
  "NormsABM Full Production Analysis (n_sim = 100, 4,092,000 Trajectories)",
  "=========================================================================",
  sprintf("Total runtime: %.1f s", proc.time()[["elapsed"]] - t_script_start),
  "",
  "1. GLOBAL OUTCOME REGIMES (Run-level across all 4,092,000 trajectories):",
  sprintf("   Soft (TS = 0): Full Alt = %.1f%%, SQ = %.1f%%, Polarization = %.1f%%, Partial = %.1f%%",
          100 * mean(cell_dt[targetSuccess == 0L, p_full_alt]),
          100 * mean(cell_dt[targetSuccess == 0L, p_sq]),
          100 * mean(cell_dt[targetSuccess == 0L, p_pol]),
          100 * mean(cell_dt[targetSuccess == 0L, p_partial])),
  sprintf("   Hard (TS = 1): Full Alt = %.1f%%, SQ = %.1f%%, Polarization = %.1f%%, Partial = %.1f%%",
          100 * mean(cell_dt[targetSuccess == 1L, p_full_alt]),
          100 * mean(cell_dt[targetSuccess == 1L, p_sq]),
          100 * mean(cell_dt[targetSuccess == 1L, p_pol]),
          100 * mean(cell_dt[targetSuccess == 1L, p_partial])),
  "",
  "2. NORMALISED SPILLOVER & F_ST/F_ST_MAX POLARISATION (phi = 0.20 and 0.50 vs. 2 Managers):",
  paste(capture.output(print(desc_target_phi[
    (interventionTarget == "M") | (phi %in% c(0.2, 0.5)),
    .(TS = targetSuccess, Target = interventionTarget, phi,
      Alt100 = round(100 * mean_alt_t100, 1),
      NormSpill = round(100 * mean_norm_spillover, 1),
      FST_rel100 = round(100 * mean_fst_rel_t100, 1),
      dFST_t1_100 = round(mean_cfst_norm_t1_t100, 3),
      FullTip = round(100 * share_full_alt, 1),
      Pol80_20 = round(100 * share_pol, 1))
  ])), collapse = "\n"),
  "",
  "3A. GLOBAL PARAMETER IMPORTANCE (Exact 7-Factor Orthogonal Pair Mean |SHAP|, 40,920 Cells):",
  paste(capture.output(print(
    shap_global_tbl %>%
      filter(subset == "Pooled_7f_Pair", outcome %in% c("Full_Alt_Tipping", "Normalised_Spillover", "Relative_FST_Polarisation")) %>%
      select(outcome, parameter, mean_abs_shap, shap_share_pct, rf_r2) %>%
      mutate(mean_abs_shap = round(mean_abs_shap, 4), shap_share_pct = round(shap_share_pct, 1), rf_r2 = round(rf_r2, 4))
  )), collapse = "\n"),
  "",
  "3B. GLOBAL PARAMETER IMPORTANCE (Exact 8-Feature On-Manifold Conditional Min/Max Split, 40,920 Cells):",
  paste(capture.output(print(
    shap_global_tbl %>%
      filter(subset == "Pooled_8f_OnManifold", outcome %in% c("Full_Alt_Tipping", "Relative_FST_Polarisation")) %>%
      select(outcome, parameter, mean_abs_shap, shap_share_pct, rf_r2) %>%
      mutate(mean_abs_shap = round(mean_abs_shap, 4), shap_share_pct = round(shap_share_pct, 1), rf_r2 = round(rf_r2, 4))
  )), collapse = "\n"),
  "",
  "4. STAGE 1 ENVIRONMENT SCENARIOS (660 Environments, phi = 0.20, 0.50, 0.80):",
  paste(capture.output(print(stage1_shares[round(phi_ref, 1) %in% c(0.2, 0.5, 0.8)])), collapse = "\n"),
  "",
  "4B. STAGE 1 EXACT COALITION SHAP (4-Factor Strictly Orthogonal vs. 5-Feature On-Manifold Conditional, phi = 0.20):",
  paste(capture.output(print(
    stage1_shap_4f %>%
      group_by(regime, parameter) %>%
      summarise(avg_mean_abs_shap = round(mean(mean_abs_shap), 4), .groups = "drop") %>%
      arrange(regime, desc(avg_mean_abs_shap))
  )), collapse = "\n"),
  paste(capture.output(print(
    stage1_shap_5f %>%
      group_by(regime, parameter) %>%
      summarise(avg_mean_abs_shap = round(mean(mean_abs_shap), 4), .groups = "drop") %>%
      arrange(regime, desc(avg_mean_abs_shap))
  )), collapse = "\n"),
  "",
  "5. STAGE 1 STRUCTURAL LEVERS RESCUING STUCK ENVIRONMENTS (TS = 0, phi = 0.20):",
  paste(capture.output(print(lever_summary)), collapse = "\n"),
  "",
  "6. STAGE 2 BEST TARGET COUNTS (660 Environments, Final Alt Adoption, phi = 0.20, 0.50, 0.80):",
  paste(capture.output(print(st2_counts[round(phi_ref, 1) %in% c(0.2, 0.5, 0.8)])), collapse = "\n"),
  "",
  "7. STAGE 2 TIE COMPOSITION BREAKDOWN (phi = 0.20 and 0.50):",
  paste(capture.output(print(tie_breakdown[round(phi_ref, 1) %in% c(0.2, 0.5), .(
    TS = targetSuccess, phi = phi_ref, tie_members, n_envs,
    pct_ties = round(share_of_ties_pct, 1), pct_660 = round(share_of_660_pct, 1)
  )])), collapse = "\n"),
  "",
  "8. MINIMUM-COST TIPPING STRATEGY ACROSS 660 ENVIRONMENTS:",
  paste(capture.output(print(min_cost_summary)), collapse = "\n"),
  "========================================================================="
)

writeLines(summary_lines, file.path(tables_dir, "analysis_key_findings.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
