#!/usr/bin/env Rscript
# ==============================================================================
# NormsABM Distribution Plots & Smoke-Test Diagnostics
#
# Job 1: Plot theoretical Beta(alpha, beta) distributions (Panel E, kappa = 20)
#        versus realised Monte Carlo quantile-bin populations (M = 500,000/group):
#        - Combined 5x3 publication figure:
#            Col 1: Theoretical Beta PDF
#            Col 2: Equal-probability quantile-bin empirical density (50 bins
#                   from M = 500,000 draws) + 50 employee bin means + manager mean
#            Col 3: Realised 50-employee ECDF vs. Theoretical Beta CDF
#          Saved to figures/distributions_theoretical_vs_realised_5x3.{pdf,png}
#        - Standalone Overleaf panels (figures/distributions_individual/), each
#          with its own explicit legend, saved as both PDF and 300-dpi PNG:
#            * 5 theoretical PDF panels (theoretical_<SHAPE>)
#            * 5 realised quantile-bin density panels (realised_density_<SHAPE>)
#            * 5 realised vs. theoretical ECDF panels (realised_ecdf_<SHAPE>)
#            * 15 per-pair panels (pair_01_EL-EL .. pair_15_SYM-SYM)
#            * 1 combined 15-pair overview (all_15_pairs_realised_check)
#
# Job 2: Read smoke-test Arrow & CSV outputs (results/smoke/), run strict
#        schema, baseline, targeting, ordering, variance, and aggregation checks,
#        and export diagnostic trajectory plots (figures/smoke_checks/).
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# Resolve repository root whether called from project root or scripts/.
resolve_repo_root <- function() {
  if (file.exists("Project.toml") && dir.exists("src")) {
    return(normalizePath(".", winslash = "/", mustWork = TRUE))
  }
  if (file.exists("../Project.toml") && dir.exists("../src")) {
    return(normalizePath("..", winslash = "/", mustWork = TRUE))
  }
  stop("Run this script from the repository root or scripts/ directory.")
}

repo_root <- resolve_repo_root()
data_csv_path <- file.path(repo_root, "data", "realised_xi_by_pair.csv")
smoke_dir <- file.path(repo_root, "results", "smoke")
fig_root <- file.path(repo_root, "figures")
fig_indiv_dir <- file.path(fig_root, "distributions_individual")
fig_smoke_dir <- file.path(fig_root, "smoke_checks")

dir.create(fig_root, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_indiv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_smoke_dir, recursive = TRUE, showWarnings = FALSE)

# Helper to save both vector PDF and 300-dpi PNG cleanly.
save_fig_pair <- function(plot_obj, path_stem, width, height, dpi = 300) {
  ggsave(
    filename = paste0(path_stem, ".pdf"),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    device = "pdf"
  )
  ggsave(
    filename = paste0(path_stem, ".png"),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    dpi = dpi
  )
}

# Clean publication theme.
theme_pub <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.35),
      axis.line = element_line(color = "#374151", linewidth = 0.45),
      axis.ticks = element_line(color = "#374151", linewidth = 0.35),
      axis.title = element_text(color = "#111827", face = "plain"),
      axis.text = element_text(color = "#374151"),
      plot.title = element_text(color = "#111827", face = "bold", size = base_size * 1.04),
      plot.subtitle = element_text(color = "#4B5563", size = base_size * 0.86),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text = element_text(color = "#111827", face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "center",
      legend.title = element_text(face = "bold", size = base_size * 0.88),
      legend.text = element_text(size = base_size * 0.86),
      legend.spacing.y = unit(2, "pt"),
      legend.margin = margin(2, 4, 2, 4),
      plot.margin = margin(6, 8, 6, 8)
    )
}

# Authoritative Panel E (kappa = 20) metadata ordered from ER to EL.
shape_specs <- tibble(
  shape = c("ER", "MR", "SYM", "ML", "EL"),
  label_long = c(
    "Extreme Right (ER)",
    "Modest Right (MR)",
    "Symmetric (SYM)",
    "Modest Left (ML)",
    "Extreme Left (EL)"
  ),
  alpha = c(4, 7, 10, 13, 16),
  beta  = c(16, 13, 10, 7, 4),
  mode_val = (c(4, 7, 10, 13, 16) - 1) / 18,
  mean_val = c(4, 7, 10, 13, 16) / 20,
  color_hex = c("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00")
)

target_color_map <- c(
  E_Amenable  = "#0072B2",
  E_Random    = "#009E73",
  E_Resistant = "#D55E00",
  M           = "#CC79A7"
)
target_label_map <- c(
  E_Amenable  = "Employees: Amenable",
  E_Random    = "Employees: Random",
  E_Resistant = "Employees: Resistant",
  M           = "Managers (M)"
)

# Exact analytical conditional bin means and theoretical quantile-bin edges.
quantile_bin_reference <- function(alpha, beta, K = 50L) {
  edges <- qbeta(0:K / K, shape1 = alpha, shape2 = beta)
  edges[1] <- 0.0
  edges[K + 1] <- 1.0
  u_upper <- edges[-1]
  cdfs <- pbeta(u_upper, shape1 = alpha + 1, shape2 = beta)
  cdfs_prev <- c(0.0, cdfs[-K])
  mu_analytic <- K * (alpha / (alpha + beta)) * (cdfs - cdfs_prev)
  tibble(
    bin_id = seq_len(K),
    a_prev = edges[-(K + 1)],
    a_curr = u_upper,
    bin_width = u_upper - edges[-(K + 1)],
    mu_analytic = mu_analytic
  )
}

cat("=========================================================================\n")
cat("JOB 1: Verifying realised_xi_by_pair.csv and Generating Distribution Plots\n")
cat("=========================================================================\n")

stopifnot(file.exists(data_csv_path))
xi_df <- read_csv(
  data_csv_path,
  col_types = cols(
    pair_id = col_integer(),
    pair_label = col_character(),
    group = col_integer(),
    shape = col_character(),
    agent_role = col_character(),
    bin_id = col_integer(),
    x_i = col_double(),
    bin_draw_count = col_integer()
  ),
  show_col_types = FALSE
)

# Core data integrity checks on realised_xi_by_pair.csv.
stopifnot(
  nrow(xi_df) == 1530L,
  identical(
    names(xi_df),
    c("pair_id", "pair_label", "group", "shape", "agent_role", "bin_id", "x_i", "bin_draw_count")
  ),
  sum(xi_df$agent_role == "E") == 1500L,
  sum(xi_df$agent_role == "M") == 30L,
  !any(is.na(xi_df$x_i)),
  !any(is.nan(xi_df$x_i)),
  min(xi_df$x_i) > 0.040,
  all(is.na(xi_df$bin_id[xi_df$agent_role == "M"])),
  all(is.na(xi_df$bin_draw_count[xi_df$agent_role == "M"])),
  !any(is.na(xi_df$bin_id[xi_df$agent_role == "E"])),
  !any(is.na(xi_df$bin_draw_count[xi_df$agent_role == "E"]))
)

emp_df <- xi_df %>% filter(agent_role == "E")
mgr_df <- xi_df %>% filter(agent_role == "M")

group_check <- emp_df %>%
  group_by(pair_id, pair_label, group, shape) %>%
  summarise(
    n_emp = n(),
    min_x = min(x_i),
    mean_emp = mean(x_i),
    total_draws = sum(bin_draw_count),
    min_bin_draws = min(bin_draw_count),
    .groups = "drop"
  ) %>%
  left_join(
    mgr_df %>% select(pair_id, group, x_mgr = x_i),
    by = c("pair_id", "group")
  ) %>%
  mutate(mgr_diff = abs(x_mgr - mean_emp))

stopifnot(
  nrow(group_check) == 30L,
  all(group_check$n_emp == 50L),
  all(group_check$min_x > 0.040),
  all(group_check$total_draws == 500000L),
  all(group_check$min_bin_draws > 0L),
  all(group_check$mgr_diff < 1e-14)
)

# Attach theoretical quantile-bin edges, exact empirical bin densities, and analytical means.
bin_ref <- shape_specs %>%
  rowwise() %>%
  mutate(bin_tbl = list(quantile_bin_reference(alpha, beta, 50L))) %>%
  ungroup() %>%
  select(shape, bin_tbl) %>%
  unnest(bin_tbl)

emp_with_ref <- emp_df %>%
  left_join(bin_ref, by = c("shape", "bin_id")) %>%
  mutate(
    emp_prob = bin_draw_count / 500000.0,
    emp_density = emp_prob / bin_width,
    abs_err = abs(x_i - mu_analytic)
  )

# Check exact unit area of the 50 quantile-bin bars in every group.
area_check <- emp_with_ref %>%
  group_by(pair_id, group) %>%
  summarise(total_area = sum(emp_density * bin_width), .groups = "drop")
stopifnot(all(abs(area_check$total_area - 1.0) < 1e-12))

cat(sprintf(
  "realised_xi_by_pair.csv verified: 1,530 rows (30 groups), min(x_i)=%.6f, max|x_mgr-mean(x_emp)|=%.2e, max|bin-analytic|=%.2e\n",
  min(xi_df$x_i),
  max(group_check$mgr_diff),
  max(emp_with_ref$abs_err)
))

# Consistent semantic keys used across legends (no reused linetypes or symbols).
KEY_THEO_MEAN  <- "Theoretical mean E[X]"
KEY_THEO_PDF   <- "Theoretical Beta PDF"
KEY_THEO_CDF   <- "Theoretical Beta CDF"
KEY_MGR_LINE   <- "Manager threshold (x_M = mean(x_i))"
KEY_SQ_BOUND   <- "SQ stability bound (x = 0.04)"
KEY_EMP_TICKS  <- "50 employee bin means (x_i)"
KEY_MGR_PT     <- "Manager mean marker (x_M)"

# Shared manual scale palettes for lines and markers.
line_color_vals <- c(
  setNames("#4B5563", KEY_THEO_MEAN),
  setNames("#111827", KEY_THEO_PDF),
  setNames("#111827", KEY_THEO_CDF),
  setNames("#111827", KEY_MGR_LINE),
  setNames("#B91C1C", KEY_SQ_BOUND)
)
line_type_vals <- c(
  setNames("dotdash", KEY_THEO_MEAN),
  setNames("dashed",  KEY_THEO_PDF),
  setNames("dashed",  KEY_THEO_CDF),
  setNames("solid",   KEY_MGR_LINE),
  setNames("dotted",  KEY_SQ_BOUND)
)

# ------------------------------------------------------------------------------
# Column 1 Builder: Theoretical Beta PDF
# ------------------------------------------------------------------------------
make_theoretical_plot <- function(shape_code, compact = FALSE, show_legend = TRUE) {
  sp <- shape_specs %>% filter(shape == shape_code)
  x_grid <- seq(0.0005, 0.9995, length.out = 600)
  dens_df <- tibble(
    x = x_grid,
    y = dbeta(x_grid, shape1 = sp$alpha, shape2 = sp$beta)
  )

  vlines_df <- tibble(
    xint = c(sp$mean_val, 0.04),
    key = factor(c(KEY_THEO_MEAN, KEY_SQ_BOUND), levels = c(KEY_THEO_MEAN, KEY_SQ_BOUND))
  )

  ann_x <- if (sp$mean_val <= 0.50) 0.98 else 0.02
  ann_hjust <- if (sp$mean_val <= 0.50) 1.0 else 0.0
  ann_txt <- sprintf(
    "Beta(%d, %d)\nMode = %.3f\nMean = %.3f",
    sp$alpha, sp$beta, sp$mode_val, sp$mean_val
  )

  p <- ggplot(dens_df, aes(x = x, y = y)) +
    geom_ribbon(aes(ymin = 0, ymax = y, fill = "Theoretical Beta PDF"), alpha = 0.25) +
    geom_line(color = sp$color_hex, linewidth = 0.95) +
    geom_vline(
      data = vlines_df,
      aes(xintercept = xint, color = key, linetype = key),
      linewidth = 0.65
    ) +
    annotate(
      "label",
      x = ann_x, y = 5.45, hjust = ann_hjust, vjust = 1,
      label = ann_txt, size = if (compact) 2.6 else 3.05,
      fill = "white", alpha = 0.90, label.size = 0.25, color = "#111827"
    ) +
    scale_fill_manual(values = c("Theoretical Beta PDF" = sp$color_hex), name = NULL) +
    scale_color_manual(values = line_color_vals[c(KEY_THEO_MEAN, KEY_SQ_BOUND)], name = NULL) +
    scale_linetype_manual(values = line_type_vals[c(KEY_THEO_MEAN, KEY_SQ_BOUND)], name = NULL) +
    coord_cartesian(xlim = c(0, 1), ylim = c(-0.22, 5.65)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
    scale_y_continuous(breaks = seq(0, 5, by = 1)) +
    labs(
      title = if (compact) sp$label_long else sprintf("%s: Theoretical Beta(%d, %d)", sp$label_long, sp$alpha, sp$beta),
      subtitle = if (compact) NULL else "Panel E (kappa = 20); analytical probability density function",
      x = expression("Resistance threshold " * x[i]),
      y = "Density"
    ) +
    theme_pub(base_size = if (compact) 9.2 else 10.5) +
    guides(
      fill = guide_legend(order = 1, override.aes = list(alpha = 0.35)),
      color = guide_legend(order = 2, nrow = 1),
      linetype = guide_legend(order = 2, nrow = 1)
    )

  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  }
  p
}

# ------------------------------------------------------------------------------
# Column 2 Builder: Equal-Probability Quantile-Bin Density (M = 500,000 draws)
#                   + 50 Representative Employee Markers + Manager Mean
# ------------------------------------------------------------------------------
make_realised_density_plot <- function(shape_code, compact = FALSE, show_legend = TRUE) {
  sp <- shape_specs %>% filter(shape == shape_code)
  sub_emp <- emp_with_ref %>% filter(shape == shape_code)
  sub_mgr <- mgr_df %>% filter(shape == shape_code)

  self_lbl <- paste0(shape_code, "-", shape_code)
  canon_emp <- sub_emp %>% filter(pair_label == self_lbl, group == 1L)
  canon_mgr <- sub_mgr %>% filter(pair_label == self_lbl, group == 1L)

  # Cross-occurrence consistency summary across all 6 independent realisations.
  bin_spread <- sub_emp %>%
    group_by(bin_id) %>%
    summarise(spread = max(x_i) - min(x_i), .groups = "drop")
  max_spread <- max(bin_spread$spread)
  max_err <- max(sub_emp$abs_err)
  min_xi_all <- min(sub_emp$x_i)
  mgr_mean_all <- mean(sub_mgr$x_i)
  mgr_range_all <- max(sub_mgr$x_i) - min(sub_mgr$x_i)

  x_grid <- seq(0.0005, 0.9995, length.out = 600)
  theo_df <- tibble(
    x = x_grid,
    y = dbeta(x_grid, shape1 = sp$alpha, shape2 = sp$beta),
    key = factor(KEY_THEO_PDF, levels = c(KEY_THEO_PDF, KEY_MGR_LINE, KEY_SQ_BOUND))
  )

  vlines_df <- tibble(
    xint = c(canon_mgr$x_i[1], 0.04),
    key = factor(c(KEY_MGR_LINE, KEY_SQ_BOUND), levels = c(KEY_THEO_PDF, KEY_MGR_LINE, KEY_SQ_BOUND))
  )

  mgr_y <- dbeta(canon_mgr$x_i[1], shape1 = sp$alpha, shape2 = sp$beta)
  pts_df <- bind_rows(
    tibble(x = canon_emp$x_i, y = -0.13, pkey = KEY_EMP_TICKS),
    tibble(x = canon_mgr$x_i[1], y = mgr_y, pkey = KEY_MGR_PT)
  ) %>%
    mutate(pkey = factor(pkey, levels = c(KEY_EMP_TICKS, KEY_MGR_PT)))

  ann_x <- if (sp$mean_val <= 0.50) 0.98 else 0.02
  ann_hjust <- if (sp$mean_val <= 0.50) 1.0 else 0.0
  ann_txt <- sprintf(
    "6 realisations (50 E + 1 M)\nmin(x_i) = %.4f (> 0.04)\nmean(x_M) = %.4f (rng %.1e)\nmax bin spread = %.1e",
    min_xi_all, mgr_mean_all, mgr_range_all, max_spread
  )

  bar_label <- "50 quantile bins (M = 500,000 draws)"

  p <- ggplot() +
    geom_rect(
      data = canon_emp,
      aes(xmin = a_prev, xmax = a_curr, ymin = 0, ymax = emp_density, fill = bar_label),
      color = "white",
      alpha = 0.42,
      linewidth = 0.16
    ) +
    geom_line(
      data = theo_df,
      aes(x = x, y = y, color = key, linetype = key),
      linewidth = 0.72
    ) +
    geom_vline(
      data = vlines_df,
      aes(xintercept = xint, color = key, linetype = key),
      linewidth = 0.65
    ) +
    geom_point(
      data = filter(pts_df, pkey == KEY_EMP_TICKS),
      aes(x = x, y = y, shape = pkey),
      color = sp$color_hex,
      size = if (compact) 1.9 else 2.4,
      stroke = 0.7
    ) +
    geom_point(
      data = filter(pts_df, pkey == KEY_MGR_PT),
      aes(x = x, y = y, shape = pkey),
      fill = "#111827",
      color = "white",
      size = if (compact) 2.8 else 3.4,
      stroke = 0.7
    ) +
    annotate(
      "label",
      x = ann_x, y = 5.45, hjust = ann_hjust, vjust = 1,
      label = ann_txt, size = if (compact) 2.4 else 2.85,
      fill = "white", alpha = 0.90, label.size = 0.25, color = "#111827"
    ) +
    scale_fill_manual(values = setNames(sp$color_hex, bar_label), name = NULL) +
    scale_color_manual(
      values = line_color_vals[c(KEY_THEO_PDF, KEY_MGR_LINE, KEY_SQ_BOUND)],
      name = NULL
    ) +
    scale_linetype_manual(
      values = line_type_vals[c(KEY_THEO_PDF, KEY_MGR_LINE, KEY_SQ_BOUND)],
      name = NULL
    ) +
    scale_shape_manual(
      values = setNames(c(124, 23), c(KEY_EMP_TICKS, KEY_MGR_PT)),
      name = NULL
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(-0.22, 5.65)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
    scale_y_continuous(breaks = seq(0, 5, by = 1)) +
    labs(
      title = if (compact) sprintf("%s (Quantile-Bin Density)", sp$shape) else sprintf("%s: Realised Quantile-Bin Density", sp$label_long),
      subtitle = if (compact) NULL else sprintf("Equal-probability bins (%s G1, M = 500,000 draws); max bin-mean error vs. exact = %.1e", self_lbl, max_err),
      x = expression("Realised threshold " * x[i]),
      y = "Density"
    ) +
    theme_pub(base_size = if (compact) 9.2 else 10.5) +
    guides(
      fill = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = 0.55, color = "#6B7280")),
      color = guide_legend(order = 2, nrow = 2),
      linetype = guide_legend(order = 2, nrow = 2),
      shape = guide_legend(
        order = 3,
        nrow = 1,
        override.aes = list(
          color = c(sp$color_hex, "#111827"),
          fill = c(NA, "#111827"),
          size = c(3.2, 3.0)
        )
      )
    )

  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  }
  p
}

# ------------------------------------------------------------------------------
# Column 3 Builder: Realised 50-Employee ECDF vs. Theoretical Beta CDF
# ------------------------------------------------------------------------------
make_realised_ecdf_plot <- function(shape_code, compact = FALSE, show_legend = TRUE) {
  sp <- shape_specs %>% filter(shape == shape_code)
  sub_emp <- emp_with_ref %>% filter(shape == shape_code)
  sub_mgr <- mgr_df %>% filter(shape == shape_code)

  self_lbl <- paste0(shape_code, "-", shape_code)
  canon_emp <- sub_emp %>%
    filter(pair_label == self_lbl, group == 1L) %>%
    arrange(bin_id)
  canon_mgr <- sub_mgr %>% filter(pair_label == self_lbl, group == 1L)

  # Build exact right-continuous 50-step ECDF from (0, 0) to (1, 1).
  ecdf_df <- tibble(
    x = c(0.0, canon_emp$x_i, 1.0),
    y = c(0.0, seq_len(nrow(canon_emp)) / nrow(canon_emp), 1.0),
    lkey = "Realised 50-employee ECDF"
  )

  # Midpoint CDF fidelity metric across all 6 occurrences (300 bin means).
  cdf_mid_err <- max(abs(pbeta(sub_emp$x_i, sp$alpha, sp$beta) - (sub_emp$bin_id - 0.5) / 50.0))
  max_err <- max(sub_emp$abs_err)

  x_grid <- seq(0.0, 1.0, length.out = 600)
  theo_cdf_df <- tibble(
    x = x_grid,
    y = pbeta(x_grid, shape1 = sp$alpha, shape2 = sp$beta),
    lkey = KEY_THEO_CDF
  )

  vlines_df <- tibble(
    xint = c(canon_mgr$x_i[1], 0.04),
    lkey = c(KEY_MGR_LINE, KEY_SQ_BOUND)
  )

  mgr_cdf_y <- pbeta(canon_mgr$x_i[1], shape1 = sp$alpha, shape2 = sp$beta)
  ecdf_levels <- c("Realised 50-employee ECDF", KEY_THEO_CDF, KEY_MGR_LINE, KEY_SQ_BOUND)

  ecdf_colors <- c(
    setNames(sp$color_hex, "Realised 50-employee ECDF"),
    line_color_vals[c(KEY_THEO_CDF, KEY_MGR_LINE, KEY_SQ_BOUND)]
  )
  ecdf_ltypes <- c(
    setNames("solid", "Realised 50-employee ECDF"),
    line_type_vals[c(KEY_THEO_CDF, KEY_MGR_LINE, KEY_SQ_BOUND)]
  )

  ann_x <- if (sp$mean_val <= 0.50) 0.98 else 0.02
  ann_hjust <- if (sp$mean_val <= 0.50) 1.0 else 0.0
  ann_y <- if (sp$mean_val <= 0.50) 0.10 else 0.96
  ann_vjust <- if (sp$mean_val <= 0.50) 0.0 else 1.0
  ann_txt <- sprintf(
    "max |x_i - mu_exact| = %.1e\nmax |F(x_i) - mid| = %.3f",
    max_err, cdf_mid_err
  )

  p <- ggplot() +
    geom_step(
      data = mutate(ecdf_df, lkey = factor(lkey, levels = ecdf_levels)),
      aes(x = x, y = y, color = lkey, linetype = lkey),
      direction = "hv",
      linewidth = 0.85
    ) +
    geom_line(
      data = mutate(theo_cdf_df, lkey = factor(lkey, levels = ecdf_levels)),
      aes(x = x, y = y, color = lkey, linetype = lkey),
      linewidth = 0.72
    ) +
    geom_vline(
      data = mutate(vlines_df, lkey = factor(lkey, levels = ecdf_levels)),
      aes(xintercept = xint, color = lkey, linetype = lkey),
      linewidth = 0.62
    ) +
    geom_point(
      data = tibble(x = canon_mgr$x_i[1], y = mgr_cdf_y, pkey = KEY_MGR_PT),
      aes(x = x, y = y, shape = pkey),
      fill = "#111827",
      color = "white",
      size = if (compact) 2.8 else 3.4,
      stroke = 0.7
    ) +
    annotate(
      "label",
      x = ann_x, y = ann_y, hjust = ann_hjust, vjust = ann_vjust,
      label = ann_txt, size = if (compact) 2.4 else 2.85,
      fill = "white", alpha = 0.90, label.size = 0.25, color = "#111827"
    ) +
    scale_color_manual(values = ecdf_colors, name = NULL) +
    scale_linetype_manual(values = ecdf_ltypes, name = NULL) +
    scale_shape_manual(values = setNames(23, KEY_MGR_PT), name = NULL) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.03)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
    labs(
      title = if (compact) sprintf("%s (Realised ECDF vs. CDF)", sp$shape) else sprintf("%s: Realised ECDF vs. Theoretical CDF", sp$label_long),
      subtitle = if (compact) NULL else sprintf("50 representative employee thresholds (%s G1) overlaid with exact Beta(%d, %d) CDF", self_lbl, sp$alpha, sp$beta),
      x = expression("Threshold " * x[i]),
      y = "Cumulative probability"
    ) +
    theme_pub(base_size = if (compact) 9.2 else 10.5) +
    guides(
      color = guide_legend(order = 1, nrow = 2),
      linetype = guide_legend(order = 1, nrow = 2),
      shape = guide_legend(order = 2, override.aes = list(fill = "#111827", color = "#111827", size = 3.0))
    )

  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  }
  p
}

# Build dedicated shared legend strip for the combined 5x3 figure so every
# symbol, fill, and linetype is documented once cleanly at the bottom.
make_shared_legend_strip <- function() {
  # Row 1: fills & curves; Row 2: reference lines & markers.
  leg_lines <- tibble(
    x = c(0.02, 0.27, 0.54, 0.80),
    xend = c(0.06, 0.31, 0.58, 0.84),
    y = c(0.72, 0.72, 0.72, 0.72),
    col = c("#4B5563", "#111827", "#111827", "#B91C1C"),
    lty = c("dotdash", "dashed", "solid", "dotted"),
    lbl = c(
      "Theoretical mean E[X] (Col. 1)",
      "Theoretical Beta PDF / CDF overlay (Cols. 2-3)",
      "Manager threshold x_M = mean(x_i) (Cols. 2-3)",
      "SQ stability bound x = 0.04 (Cols. 1-3)"
    )
  )

  ggplot() +
    # Row 1: Line legend entries
    geom_segment(
      data = leg_lines,
      aes(x = x, xend = xend, y = y, yend = y),
      color = leg_lines$col,
      linetype = leg_lines$lty,
      linewidth = 0.85
    ) +
    geom_text(
      data = leg_lines,
      aes(x = xend + 0.008, y = y, label = lbl),
      hjust = 0, size = 3.0, color = "#111827"
    ) +
    # Row 2: Shaded bars, solid colored ECDF, 50 employee ticks, manager diamond
    geom_rect(
      aes(xmin = 0.02, xmax = 0.055, ymin = 0.16, ymax = 0.42),
      fill = "#0072B2", alpha = 0.40, color = "#374151", linewidth = 0.25
    ) +
    annotate(
      "text", x = 0.062, y = 0.29, hjust = 0, size = 2.9, color = "#111827",
      label = "Shaded: Theoretical PDF (Col. 1) / 50 quantile bins, M=500k (Col. 2)"
    ) +
    geom_segment(
      aes(x = 0.445, xend = 0.48, y = 0.29, yend = 0.29),
      color = "#0072B2", linewidth = 1.05
    ) +
    annotate(
      "text", x = 0.487, y = 0.29, hjust = 0, size = 2.9, color = "#111827",
      label = "50-employee ECDF (Col. 3)"
    ) +
    geom_point(
      aes(x = 0.655, y = 0.29), shape = 124, size = 3.6, color = "#0072B2", stroke = 0.9
    ) +
    annotate(
      "text", x = 0.666, y = 0.29, hjust = 0, size = 2.9, color = "#111827",
      label = "50 employee means x_i (Col. 2)"
    ) +
    geom_point(
      aes(x = 0.845, y = 0.29), shape = 23, size = 3.1, fill = "#111827", color = "white", stroke = 0.7
    ) +
    annotate(
      "text", x = 0.856, y = 0.29, hjust = 0, size = 2.9, color = "#111827",
      label = "Manager x_M (Cols. 2-3)"
    ) +
    coord_cartesian(xlim = c(0, 1.02), ylim = c(0, 1.0), expand = FALSE) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "#F9FAFB", color = "#D1D5DB", linewidth = 0.4),
      plot.margin = margin(4, 8, 4, 8)
    )
}

# Build combined 5x3 figure AND export all 15 standalone panels individually.
panel_rows <- vector("list", nrow(shape_specs))
for (k in seq_len(nrow(shape_specs))) {
  sc <- shape_specs$shape[k]

  # Standalone Overleaf exports (each with full explicit legend).
  p_theo_ind <- make_theoretical_plot(sc, compact = FALSE, show_legend = TRUE)
  p_dens_ind <- make_realised_density_plot(sc, compact = FALSE, show_legend = TRUE)
  p_ecdf_ind <- make_realised_ecdf_plot(sc, compact = FALSE, show_legend = TRUE)

  save_fig_pair(p_theo_ind, file.path(fig_indiv_dir, paste0("theoretical_", sc)), width = 5.6, height = 4.2)
  save_fig_pair(p_dens_ind, file.path(fig_indiv_dir, paste0("realised_density_", sc)), width = 5.8, height = 4.5)
  save_fig_pair(p_ecdf_ind, file.path(fig_indiv_dir, paste0("realised_ecdf_", sc)), width = 5.8, height = 4.5)

  # Compact panels for combined 5x3 layout (shared legend strip at bottom).
  p_c1 <- make_theoretical_plot(sc, compact = TRUE, show_legend = FALSE)
  p_c2 <- make_realised_density_plot(sc, compact = TRUE, show_legend = FALSE) + labs(y = NULL)
  p_c3 <- make_realised_ecdf_plot(sc, compact = TRUE, show_legend = FALSE)

  if (k == 1L) {
    p_c1 <- p_c1 + labs(subtitle = "Col. 1: Theoretical Beta PDF")
    p_c2 <- p_c2 + labs(subtitle = "Col. 2: Quantile-Bin Density (500,000 draws)")
    p_c3 <- p_c3 + labs(subtitle = "Col. 3: Realised 50-Employee ECDF vs. CDF")
  }
  if (k < nrow(shape_specs)) {
    p_c1 <- p_c1 + labs(x = NULL)
    p_c2 <- p_c2 + labs(x = NULL)
    p_c3 <- p_c3 + labs(x = NULL)
  }
  panel_rows[[k]] <- p_c1 | p_c2 | p_c3
}

legend_strip <- make_shared_legend_strip()
combined_5x3 <- wrap_plots(c(panel_rows, list(legend_strip)), ncol = 1, heights = c(1, 1, 1, 1, 1, 0.36)) +
  plot_annotation(
    title = "Theoretical Beta Distributions vs. Realised Monte Carlo Quantile-Bin Populations",
    subtitle = "Panel E (kappa = 20): 50 equal-probability quantile bins (M = 500,000 draws/group) yielding 50 employees + 1 dedicated mean-threshold manager",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, color = "#111827"),
      plot.subtitle = element_text(size = 10.2, color = "#4B5563")
    )
  )

save_fig_pair(
  combined_5x3,
  file.path(fig_root, "distributions_theoretical_vs_realised_5x3"),
  width = 14.4,
  height = 14.8
)

# ------------------------------------------------------------------------------
# Per-pair check plots covering all 15 combinations x 2 groups (quantile-bin bars)
# ------------------------------------------------------------------------------
pair_meta_tbl <- xi_df %>%
  distinct(pair_id, pair_label) %>%
  arrange(pair_id)

make_pair_plot <- function(pid, plab, compact = FALSE) {
  sub_e <- emp_with_ref %>%
    filter(pair_id == pid) %>%
    mutate(grp_lab = paste0("Group ", group, " (", shape, ")"))
  sub_m <- mgr_df %>%
    filter(pair_id == pid) %>%
    mutate(grp_lab = paste0("Group ", group, " (", shape, ")"))

  g_info <- sub_m %>% arrange(group)
  g1_lab <- g_info$grp_lab[1]
  g2_lab <- g_info$grp_lab[2]
  col_pair <- setNames(c("#1D4ED8", "#D97706"), c(g1_lab, g2_lab))

  x_grid <- seq(0.001, 0.999, length.out = 300)
  theo_pair <- bind_rows(
    lapply(seq_len(nrow(g_info)), function(idx) {
      sp <- shape_specs %>% filter(shape == g_info$shape[idx])
      tibble(
        x = x_grid,
        y = dbeta(x_grid, sp$alpha, sp$beta),
        grp_lab = g_info$grp_lab[idx]
      )
    })
  )

  sub_m <- sub_m %>%
    left_join(shape_specs %>% select(shape, alpha, beta), by = "shape") %>%
    mutate(y_mgr = dbeta(x_i, alpha, beta))

  ggplot() +
    geom_rect(
      data = sub_e,
      aes(xmin = a_prev, xmax = a_curr, ymin = 0, ymax = emp_density, fill = grp_lab),
      alpha = 0.30,
      color = NA
    ) +
    geom_line(
      data = theo_pair,
      aes(x = x, y = y, color = grp_lab),
      linetype = "dashed",
      linewidth = if (compact) 0.55 else 0.80
    ) +
    geom_point(
      data = sub_e,
      aes(x = x_i, y = -0.13, color = grp_lab),
      shape = 124,
      size = if (compact) 1.5 else 2.2,
      alpha = 0.80
    ) +
    geom_vline(
      data = sub_m,
      aes(xintercept = x_i, color = grp_lab),
      linewidth = if (compact) 0.55 else 0.75
    ) +
    geom_point(
      data = sub_m,
      aes(x = x_i, y = y_mgr, fill = grp_lab),
      shape = 23,
      size = if (compact) 2.2 else 3.2,
      color = "white",
      stroke = 0.55
    ) +
    geom_vline(xintercept = 0.04, linetype = "dotted", color = "#B91C1C", linewidth = 0.45) +
    scale_fill_manual(values = col_pair, name = NULL) +
    scale_color_manual(values = col_pair, name = NULL) +
    coord_cartesian(xlim = c(0, 1), ylim = c(-0.22, 5.65)) +
    scale_x_continuous(breaks = seq(0, 1, by = 0.25)) +
    labs(
      title = sprintf("Pair %02d: %s", pid, plab),
      subtitle = if (compact) NULL else sprintf(
        "Bars: 50 quantile bins (M=500k) | Dashed: theoretical PDF | Solid + diamond: manager x_M | Dotted: 0.04\nG1 min=%.4f, x_M=%.4f  |  G2 min=%.4f, x_M=%.4f",
        min(sub_e$x_i[sub_e$group == 1L]), sub_m$x_i[sub_m$group == 1L],
        min(sub_e$x_i[sub_e$group == 2L]), sub_m$x_i[sub_m$group == 2L]
      ),
      x = if (compact) NULL else expression("Realised threshold " * x[i]),
      y = if (compact) NULL else "Density"
    ) +
    theme_pub(base_size = if (compact) 8.5 else 10.2) +
    theme(legend.key.width = unit(0.9, "lines"))
}

pair_plots_compact <- vector("list", nrow(pair_meta_tbl))
for (k in seq_len(nrow(pair_meta_tbl))) {
  pid <- pair_meta_tbl$pair_id[k]
  plab <- pair_meta_tbl$pair_label[k]

  p_single <- make_pair_plot(pid, plab, compact = FALSE)
  stem <- sprintf("pair_%02d_%s", pid, plab)
  save_fig_pair(p_single, file.path(fig_indiv_dir, stem), width = 6.2, height = 4.3)

  pair_plots_compact[[k]] <- make_pair_plot(pid, plab, compact = TRUE)
}

all_pairs_grid <- wrap_plots(pair_plots_compact, ncol = 5) +
  plot_annotation(
    title = "Realised Quantile-Bin Threshold Distributions Across All 15 Canonical Group Pairs (30 Independent Groups)",
    subtitle = "Bars: 50 equal-probability quantile bins (M = 500,000/group); bottom ticks: 50 employee bin means; dashed curves: theoretical PDFs; solid lines & diamonds: managers; dotted red: x = 0.04",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13, color = "#111827"),
      plot.subtitle = element_text(size = 9.3, color = "#4B5563")
    )
  )

save_fig_pair(
  all_pairs_grid,
  file.path(fig_indiv_dir, "all_15_pairs_realised_check"),
  width = 16.5,
  height = 9.9
)

cat("Distribution figures saved:\n")
cat("  - figures/distributions_theoretical_vs_realised_5x3.{pdf,png}\n")
cat("  - figures/distributions_individual/ (5 theoretical + 5 realised_density + 5 realised_ecdf + 15 pairs + 1 overview = 31 figures, PDF & 300-dpi PNG)\n\n")

# ==============================================================================
# JOB 2: Smoke-Test Arrow Verification & Diagnostic Plots
# ==============================================================================

cat("=========================================================================\n")
cat("JOB 2: Verifying Smoke-Test Outputs (results/smoke/) & Diagnostic Plots\n")
cat("=========================================================================\n")

grid_arrow_path <- file.path(smoke_dir, "parameter_grid.arrow")
grid_csv_path <- file.path(smoke_dir, "parameter_grid.csv")
sum_arrow_path <- file.path(smoke_dir, "summary_trajectories.arrow")
runs_dir <- file.path(smoke_dir, "runs_by_pair")

stopifnot(
  file.exists(grid_arrow_path),
  file.exists(grid_csv_path),
  file.exists(sum_arrow_path),
  dir.exists(runs_dir)
)

grid_arrow <- read_feather(grid_arrow_path)
grid_csv <- read_csv(
  grid_csv_path,
  col_types = cols(pop_seed = col_character(), base_seed = col_character()),
  show_col_types = FALSE
)
sum_df <- read_feather(sum_arrow_path)

# 1. Row counts and schema integrity.
stopifnot(
  nrow(grid_arrow) == 40920L,
  nrow(grid_csv) == 40920L,
  identical(names(grid_arrow), names(grid_csv)),
  identical(as.integer(grid_arrow$cell_id), as.integer(grid_csv$cell_id)),
  identical(as.character(grid_arrow$interventionTarget), as.character(grid_csv$interventionTarget)),
  all(abs(grid_arrow$phi - grid_csv$phi) < 1e-12),
  all(grid_arrow$n_sim == 10L),
  nrow(sum_df) == 40920L * 101L,
  min(sum_df$t) == 0L,
  max(sum_df$t) == 100L
)

# 2. Absence of unexpected NA/NaN values across summary_trajectories.arrow.
no_na_cols <- c(
  "cell_id", "n_sim", "t", "pair_id", "wE_inE", "wM_M", "probOut", "phi",
  "interventionTarget", "targetSuccess", "n_targeted_intended",
  "freq_choice_sq_group1", "freq_choice_alt_group1",
  "freq_choice_sq_group2", "freq_choice_alt_group2",
  "manager_choice_group1", "manager_choice_group2",
  "freq_coord_sq_total", "freq_coord_alt_total",
  "gini_coefficient_group1", "gini_coefficient_group2",
  "sd_freq_choice_alt_group1", "sd_freq_choice_alt_group2",
  "sd_manager_choice_group1", "sd_manager_choice_group2",
  "sd_freq_coord_sq_total", "sd_freq_coord_alt_total",
  "sd_gini_coefficient_group1", "sd_gini_coefficient_group2"
)
for (cn in no_na_cols) {
  v <- sum_df[[cn]]
  if (any(is.na(v))) {
    stop(sprintf("Unexpected NA in summary column %s", cn))
  }
}

num_cols <- names(sum_df)[vapply(sum_df, is.numeric, logical(1))]
for (cn in num_cols) {
  if (any(is.nan(sum_df[[cn]]))) {
    stop(sprintf("Unexpected NaN in summary column %s", cn))
  }
}

stopifnot(
  identical(is.na(sum_df$avg_payoff_alt_group1), sum_df$freq_choice_alt_group1 == 0),
  identical(is.na(sum_df$avg_payoff_alt_group2), sum_df$freq_choice_alt_group2 == 0),
  identical(is.na(sum_df$avg_payoff_sq_group1),  sum_df$freq_choice_sq_group1 == 0),
  identical(is.na(sum_df$avg_payoff_sq_group2),  sum_df$freq_choice_sq_group2 == 0)
)

# 3. Verify t = 0 all-SQ baseline across all 40,920 cells.
t0 <- sum_df %>% filter(t == 0L)
stopifnot(
  nrow(t0) == 40920L,
  all(t0$freq_choice_sq_group1 == 50),
  all(t0$freq_choice_sq_group2 == 50),
  all(t0$freq_choice_alt_group1 == 0),
  all(t0$freq_choice_alt_group2 == 0),
  all(t0$manager_choice_group1 == 0),
  all(t0$manager_choice_group2 == 0),
  all(t0$freq_coord_sq_total == 50),
  all(t0$freq_coord_alt_total == 0)
)

# 4. Verify immediate t = 1 adoption under targetSuccess == 1.
t1 <- sum_df %>%
  filter(t == 1L) %>%
  mutate(total_emp_alt = freq_choice_alt_group1 + freq_choice_alt_group2)

t1_det_emp <- t1 %>% filter(targetSuccess == 1L, interventionTarget != "M")
t1_det_mgr <- t1 %>% filter(targetSuccess == 1L, interventionTarget == "M")

stopifnot(
  all(abs(t1_det_emp$total_emp_alt - t1_det_emp$n_targeted_intended) < 1e-12),
  all(t1_det_emp$manager_choice_group1 == 0),
  all(t1_det_emp$manager_choice_group2 == 0),
  all(t1_det_mgr$manager_choice_group1 == 1),
  all(t1_det_mgr$manager_choice_group2 == 1),
  all(t1_det_mgr$freq_choice_alt_group1 == 0),
  all(t1_det_mgr$freq_choice_alt_group2 == 0)
)

# 5. Verify expected target ordering under targetSuccess == 0 at t = 1 (phi in 0.1..0.9).
t1_order <- t1 %>%
  filter(targetSuccess == 0L, interventionTarget != "M", phi < 0.999) %>%
  group_by(phi, interventionTarget) %>%
  summarise(mean_alt = mean(total_emp_alt), .groups = "drop") %>%
  pivot_wider(names_from = interventionTarget, values_from = mean_alt)

stopifnot(
  all(t1_order$E_Amenable > t1_order$E_Random),
  all(t1_order$E_Random > t1_order$E_Resistant)
)

# 6. Verify zero choice variance in deterministic cells and positive variance in stochastic cells.
det_rows <- sum_df %>%
  filter(targetSuccess == 1L, interventionTarget %in% c("E_Amenable", "E_Resistant", "M"))
stoch_rows <- sum_df %>%
  filter(targetSuccess == 0L | interventionTarget == "E_Random")

stopifnot(
  max(det_rows$sd_freq_choice_alt_group1) == 0,
  max(det_rows$sd_freq_choice_alt_group2) == 0,
  max(det_rows$sd_manager_choice_group1) == 0,
  max(det_rows$sd_manager_choice_group2) == 0,
  max(stoch_rows$sd_freq_choice_alt_group1) > 0,
  max(stoch_rows$sd_freq_choice_alt_group2) > 0
)

# 7. Verify all 15 partitioned runs_by_pair/*.arrow files and exact mean aggregation parity.
pair_files <- sort(list.files(runs_dir, pattern = "\\.arrow$", full.names = TRUE))
stopifnot(length(pair_files) == 15L)

total_ind_rows <- 0
max_agg_diff <- 0.0
for (pf in pair_files) {
  plab <- sub("\\.arrow$", "", basename(pf))
  rtbl <- read_feather(pf)
  stopifnot(
    nrow(rtbl) == 2728L * 10L * 101L,
    identical(
      names(rtbl),
      c(
        "cell_id", "sim", "t",
        "freq_choice_alt_group1", "freq_choice_alt_group2",
        "manager_choice_group1", "manager_choice_group2",
        "freq_coord_sq_total", "freq_coord_alt_total"
      )
    ),
    !any(is.na(rtbl$freq_choice_alt_group1)),
    !any(is.na(rtbl$freq_choice_alt_group2)),
    !any(is.na(rtbl$manager_choice_group1)),
    !any(is.na(rtbl$manager_choice_group2)),
    min(rtbl$sim) == 1L && max(rtbl$sim) == 10L,
    min(rtbl$t) == 0L && max(rtbl$t) == 100L
  )
  total_ind_rows <- total_ind_rows + nrow(rtbl)

  grp_key <- as.double(rtbl$cell_id) * 1000 + as.double(rtbl$t)
  mat <- cbind(
    alt1 = as.double(rtbl$freq_choice_alt_group1),
    alt2 = as.double(rtbl$freq_choice_alt_group2),
    mgr1 = as.double(rtbl$manager_choice_group1),
    mgr2 = as.double(rtbl$manager_choice_group2),
    csq  = as.double(rtbl$freq_coord_sq_total),
    calt = as.double(rtbl$freq_coord_alt_total)
  )
  agg_means <- rowsum(mat, grp_key, reorder = TRUE) / 10.0

  sub_sum <- sum_df %>%
    filter(pair_label == plab) %>%
    mutate(gk = as.double(cell_id) * 1000 + as.double(t)) %>%
    arrange(gk)

  stopifnot(nrow(agg_means) == nrow(sub_sum))
  diffs <- c(
    max(abs(agg_means[, "alt1"] - sub_sum$freq_choice_alt_group1)),
    max(abs(agg_means[, "alt2"] - sub_sum$freq_choice_alt_group2)),
    max(abs(agg_means[, "mgr1"] - sub_sum$manager_choice_group1)),
    max(abs(agg_means[, "mgr2"] - sub_sum$manager_choice_group2)),
    max(abs(agg_means[, "csq"]  - sub_sum$freq_coord_sq_total)),
    max(abs(agg_means[, "calt"] - sub_sum$freq_coord_alt_total))
  )
  max_agg_diff <- max(max_agg_diff, max(diffs))
}
stopifnot(
  total_ind_rows == 40920L * 10L * 101L,
  max_agg_diff < 1e-12
)

cat(sprintf(
  "Smoke-test Arrow & CSV checks PASSED: 40,920 cells, 4,132,920 summary rows, %s individual rows (15 pair files), max agg diff=%.2e\n",
  format(total_ind_rows, big.mark = ","), max_agg_diff
))

# ------------------------------------------------------------------------------
# Diagnostic Plot 1: Immediate t = 1 employee adoption vs phi
# ------------------------------------------------------------------------------
t1_plot_df <- t1 %>%
  group_by(targetSuccess, interventionTarget, phi) %>%
  summarise(mean_alt_pct = mean(total_emp_alt), .groups = "drop") %>%
  mutate(
    ts_lab = ifelse(targetSuccess == 1L, "targetSuccess = 1 (Guaranteed)", "targetSuccess = 0 (Probabilistic 1 - x_i)")
  )

p_smoke_1 <- ggplot(t1_plot_df, aes(x = phi, y = mean_alt_pct, color = interventionTarget)) +
  geom_abline(slope = 100, intercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_line(data = filter(t1_plot_df, interventionTarget != "M"), linewidth = 0.85) +
  geom_point(size = 2.3) +
  facet_wrap(~ ts_lab) +
  scale_color_manual(values = target_color_map, labels = target_label_map, name = "Target") +
  scale_x_continuous(breaks = seq(0.1, 1.0, by = 0.1)) +
  scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "Smoke Check 1: Immediate Period-1 Employee Adoption vs. Targeted Share",
    subtitle = "Under targetSuccess = 1, employee targets sit on the 100 * phi diagonal while M has 0% employee adoption at t = 1",
    x = expression("Targeted employee share " * phi),
    y = "Employees choosing Alt at t = 1 (%)"
  ) +
  theme_pub(base_size = 10.5)

save_fig_pair(p_smoke_1, file.path(fig_smoke_dir, "smoke_01_t1_adoption_check"), width = 9.5, height = 4.4)

# ------------------------------------------------------------------------------
# Diagnostic Plot 2: Representative t = 0..100 trajectories across targets
# ------------------------------------------------------------------------------
rep_pairs <- c("ER-ER", "EL-ER", "SYM-SYM", "EL-EL")
traj_df <- sum_df %>%
  filter(
    pair_label %in% rep_pairs,
    wE_inE == 0.2,
    wM_M == 0.2,
    abs(probOut - 0.2) < 1e-9,
    (interventionTarget == "M" & abs(phi - 1.0) < 1e-9) |
      (interventionTarget != "M" & abs(phi - 0.3) < 1e-9)
  ) %>%
  mutate(
    pair_label = factor(pair_label, levels = rep_pairs),
    ts_lab = ifelse(targetSuccess == 1L, "targetSuccess = 1", "targetSuccess = 0"),
    total_alt = freq_choice_alt_group1 + freq_choice_alt_group2,
    approx_sd = sqrt(sd_freq_choice_alt_group1^2 + sd_freq_choice_alt_group2^2),
    lo = pmax(0, total_alt - approx_sd),
    hi = pmin(100, total_alt + approx_sd)
  )

p_smoke_2 <- ggplot(traj_df, aes(x = t, y = total_alt, color = interventionTarget, fill = interventionTarget)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, color = NA) +
  geom_line(linewidth = 0.85) +
  facet_grid(ts_lab ~ pair_label) +
  scale_color_manual(values = target_color_map, labels = target_label_map, name = "Target") +
  scale_fill_manual(values = target_color_map, labels = target_label_map, name = "Target") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 25)) +
  labs(
    title = "Smoke Check 2: Adoption Trajectories (t = 0..100) by Intervention Target",
    subtitle = "Representative slice: phi = 0.3 for employees (phi = 1.0 for M), wE_inE = 0.2, wM_M = 0.2, probOut = 0.2 (mean +/- SD ribbon)",
    x = "Period t (t = 0 is all-SQ baseline; intervention at t = 1)",
    y = "Employees choosing Alt (%)"
  ) +
  theme_pub(base_size = 10)

save_fig_pair(p_smoke_2, file.path(fig_smoke_dir, "smoke_02_trajectories_by_target"), width = 11.2, height = 5.8)

# ------------------------------------------------------------------------------
# Diagnostic Plot 3: Final (t = 100) adoption vs phi by probOut & targetSuccess
# ------------------------------------------------------------------------------
t100_sub <- sum_df %>%
  filter(
    t == 100L,
    pair_label %in% c("EL-ER", "SYM-SYM"),
    wE_inE == 0.2,
    wM_M == 0.2,
    probOut %in% c(0.0, 0.5, 1.0)
  ) %>%
  mutate(
    total_alt = freq_choice_alt_group1 + freq_choice_alt_group2,
    pout_lab = sprintf("probOut = %.1f", probOut),
    ts_lab = ifelse(targetSuccess == 1L, "targetSuccess = 1", "targetSuccess = 0")
  )

t100_emp <- t100_sub %>% filter(interventionTarget != "M")
t100_mgr <- t100_sub %>% filter(interventionTarget == "M")

p_smoke_3 <- ggplot() +
  geom_hline(
    data = t100_mgr,
    aes(yintercept = total_alt, color = interventionTarget),
    linetype = "dashed",
    linewidth = 0.75
  ) +
  geom_line(
    data = t100_emp,
    aes(x = phi, y = total_alt, color = interventionTarget),
    linewidth = 0.85
  ) +
  geom_point(
    data = t100_emp,
    aes(x = phi, y = total_alt, color = interventionTarget),
    size = 1.8
  ) +
  facet_grid(pair_label + ts_lab ~ pout_lab) +
  scale_color_manual(values = target_color_map, labels = target_label_map, name = "Target") +
  scale_x_continuous(breaks = seq(0.2, 1.0, by = 0.2)) +
  scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, by = 25)) +
  labs(
    title = "Smoke Check 3: Final Period (t = 100) Adoption vs. Targeted Share",
    subtitle = "Slice: wE_inE = 0.2, wM_M = 0.2 across probOut in {0.0, 0.5, 1.0}; dashed purple line shows Manager (M) outcome",
    x = expression("Targeted employee share " * phi),
    y = "Employees choosing Alt at t = 100 (%)"
  ) +
  theme_pub(base_size = 9.5)

save_fig_pair(p_smoke_3, file.path(fig_smoke_dir, "smoke_03_final_adoption_vs_phi"), width = 10.2, height = 8.4)

# ------------------------------------------------------------------------------
# Diagnostic Plot 4: Deterministic zero choice SD vs stochastic positive choice SD
# ------------------------------------------------------------------------------
sd_summary <- sum_df %>%
  group_by(cell_id, interventionTarget, targetSuccess) %>%
  summarise(
    max_choice_sd = max(sd_freq_choice_alt_group1, sd_freq_choice_alt_group2),
    .groups = "drop"
  ) %>%
  mutate(
    regime_type = ifelse(
      targetSuccess == 1L & interventionTarget != "E_Random",
      "Deterministic (exact 0 SD)",
      "Stochastic (positive SD)"
    ),
    cell_group = paste0(interventionTarget, "\n(TS=", targetSuccess, ")")
  )

p_smoke_4 <- ggplot(sd_summary, aes(x = cell_group, y = max_choice_sd, fill = regime_type)) +
  geom_boxplot(outlier.size = 0.6, outlier.alpha = 0.35, width = 0.55) +
  scale_fill_manual(
    values = c("Deterministic (exact 0 SD)" = "#0072B2", "Stochastic (positive SD)" = "#E69F00"),
    name = "Cell Variance Regime"
  ) +
  labs(
    title = "Smoke Check 4: Cross-Replication Choice SD Across All 40,920 Cells (n_sim = 10)",
    subtitle = "Deterministic cells (E_Amenable, E_Resistant, M with targetSuccess = 1) exhibit exact zero choice SD across replications",
    x = "Intervention Target & targetSuccess (TS)",
    y = "Max over t of group Alt choice SD"
  ) +
  theme_pub(base_size = 10)

save_fig_pair(p_smoke_4, file.path(fig_smoke_dir, "smoke_04_deterministic_vs_stochastic_sd"), width = 9.6, height = 4.6)

cat("Smoke-test diagnostic figures saved under figures/smoke_checks/ (4 figures, PDF & 300-dpi PNG).\n")
cat("=========================================================================\n")
cat("ALL R CHECKS AND FIGURES COMPLETED SUCCESSFULLY.\n")
cat("=========================================================================\n")
