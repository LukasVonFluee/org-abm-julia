# org-abm-julia (NormsABM)

This repository contains the Julia agent-based model, pre-computed analysis tables, publication figures, draft report, and R statistical pipeline for a study of norm interventions, social tipping, and cultural polarisation in two-group organisations. It is structured for two workflows. Collaborators and data users can start analyzing the finished outputs immediately, and external researchers can replicate either the statistical analysis or the complete simulation sweep from source.

## Model Overview

Every simulated organisation contains `100` employees split into `2` equal groups of `50` plus `1` dedicated formal manager per group (`102` agents total). Each agent holds a fixed personal resistance threshold `x_i` in `(0.04, 1)` drawn from one of five Panel E (`kappa = alpha + beta = 20`) Beta distributions using equal-probability quantile-bin averaging over `500,000` Monte Carlo draws per group (`data/realised_xi_by_pair.csv`). Starting from unanimous status quo (`SQ`) at `t = 0`, a single intervention at `t = 1` targets either both formal managers (`M`) or a fraction `phi` of employees (`E_Amenable`, `E_Random`, or `E_Resistant`) under soft compliance (`targetSuccess = 0`, stochastic conversion with probability `1 - x_i`) or hard compliance (`targetSuccess = 1`, guaranteed permanent conversion). From `t = 1` to `100`, untargeted agents update perceived adoption beliefs `q_i` from prior choices and adopt the alternative norm (`Alt`) whenever `q_i >= x_i`.

Crossing `15` unordered group preference pairs, `11` outgroup contact probabilities (`probOut` in `0.0, 0.1, ..., 1.0`), `2` employee peer-vs-manager weights (`wE_inE` in `{0.2, 0.8}`), and `2` manager peer-vs-employee weights (`wM_M` in `{0.2, 0.8}`) defines `660` organisational environments. Crossing those `660` environments with `2` compliance regimes and `31` intervention arms (`3` employee targets across `10` values of `phi`, plus deduplicated manager targeting `M`) yields `40,920` parameter cells and `4,092,000` simulated trajectories (`n_sim = 100` replications per cell, deterministic seeds `pop_seed = 20261201` and `base_seed = 20261202`).

| Shape code | Numeric code | Beta parameters | Mean `x_i` | Behavioral meaning |
| :--- | :---: | :---: | :---: | :--- |
| `EL` (Extreme Left) | `-2` | `Beta(16, 4)` | `0.800` | High resistance to `Alt` |
| `ML` (Modest Left) | `-1` | `Beta(13, 7)` | `0.650` | Moderate resistance |
| `SYM` (Symmetric) | `0` | `Beta(10, 10)` | `0.500` | Balanced thresholds centered at `0.500` |
| `MR` (Modest Right) | `+1` | `Beta(7, 13)` | `0.350` | Moderate amenability |
| `ER` (Extreme Right) | `+2` | `Beta(4, 16)` | `0.200` | High amenability to `Alt` |

## Repository Structure and Data Hosting

To keep `git clone` fast and stay well below GitHub's `100 MB` per-file limit, this repository tracks all code, documentation, pre-computed tables, and figures directly in Git (`~75 MB` total), while hosting the large raw simulation outputs (`results/full/`, `486 MB`) as a free GitHub Release archive (`results_full_v1.0.0.zip`).

| Path | Hosted in | Size | Contents |
| :--- | :--- | :---: | :--- |
| `results/analysis_tables/` | Git repo | `33 MB` | Master cell table (`cell_level_metrics.arrow` and `.csv`), `24` thematic summary CSVs, `analysis_key_findings.txt`, and `figure_and_methods_guide.md` |
| `results/full/` | GitHub Release `v1.0.0` | `486 MB` | Raw `n_sim = 100` simulation outputs (`parameter_grid.{arrow,csv}`, `summary_trajectories.arrow`, and `15` files in `runs_by_pair/`) |
| `data/` | Git repo | `72 KB` | Fixed individual agent thresholds `x_i` (`realised_xi_by_pair.csv`, `realised_xi_metadata.csv`) |
| `figures/` | Git repo | `39 MB` | Publication `.pdf` and `.png` plots in `analysis/` (`25` main figures plus `by_phi/`) and `distributions_individual/` |
| `scripts/` | Git repo | `224 KB` | Simulation (`verify_model.jl`, `run_simulation.jl`), analysis (`plot_and_check.R`, `analyze_results.R`), and release packaging (`build_release_archive.sh`) scripts |
| `src/` | Git repo | `92 KB` | Core Julia ABM implementation (`Config.jl`, `NormsABM.jl`) |
| `overleaf_results_draft/` | Git repo | `1.2 MB` | Standalone compiled report (`main.pdf`), LaTeX source (`main.tex`), and selected figures |
| `diagnostics.pdf` | Git repo | `2.1 MB` | Design note comparing candidate Beta threshold regimes and justifying Panel E (`kappa = 20`) |
| `Project.toml`, `Manifest.toml` | Git repo | `68 KB` | Locked Julia package environment |

## Track A. Quick Start for Data Analysis

You can analyze `results/analysis_tables/` right after cloning without downloading anything else. If you also need full `t = 0` to `100` trajectories, payoffs, Gini dynamics, or individual simulation runs (`results/full/`), download `results_full_v1.0.0.zip` from the **Releases** page on GitHub and unzip it into the repository root so that `results/full/summary_trajectories.arrow` sits directly under `results/full/` (avoid creating a double-nested folder).

From the repository root on macOS or Linux, you can also fetch and verify the public Release archive from the terminal (replace `LukasVonFluee` with the repository owner's GitHub username).

```bash
curl -L -o results_full_v1.0.0.zip \
  https://github.com/LukasVonFluee/org-abm-julia/releases/download/v1.0.0/results_full_v1.0.0.zip
unzip results_full_v1.0.0.zip
rm results_full_v1.0.0.zip
```

### Which Output File to Use for Which Analysis

| Analysis goal | Start with this file | Granularity and size | What is inside |
| :--- | :--- | :--- | :--- |
| Cross-sectional comparisons, regressions, heatmaps, or custom plots at `t = 1` and `t = 100` | `results/analysis_tables/cell_level_metrics.arrow` (or `.csv`) | `40,920` rows, `96` cols (`5.1 MB` Arrow, `24 MB` CSV) | All parameters, canonical group order (`g_res_pref <= g_amen_pref`), adoption, spillover, `F_ST` and gap polarisation, regime probabilities, coordination, and Gini change |
| Time-series trajectories (`t = 0` to `100`), convergence speed, group payoffs, or Gini dynamics | `results/full/summary_trajectories.arrow` | `4,132,920` rows (`40,920` cells x `101` steps), `45` cols (`255 MB`) | Cell means and SDs across `100` runs for group adoption, manager choices, coordination, `avg_payoff_sq/alt_group*`, and `gini_coefficient_group*` |
| Run-level distributions (`sim = 1` to `100`), custom equilibrium cutoffs, or per-run time to tipping | `results/full/runs_by_pair/<PAIR>.arrow` joined with `results/full/parameter_grid.arrow` | `15` pair files (`221 MB` total, `413,292,000` rows, `9` cols) + `40,920` grid rows (`39` cols) | Individual trajectory counts (`cell_id`, `sim`, `t`, `freq_choice_alt_group1/2`, `manager_choice_group1/2`, `freq_coord_sq/alt_total`), joined on `cell_id` to attach parameters |
| Pre-computed summary tables (Stage 1, Stage 2, ANOVA, SHAP, `phi*`, regret) | `results/analysis_tables/*.csv` (`25` CSVs + `analysis_key_findings.txt`) | Ready-to-plot tables (`< 1 KB` to `2.1 MB`) | Grouped into five themes listed directly below |
| Individual agent resistance thresholds `x_i` (`50` employees + `1` manager per group) | `data/realised_xi_by_pair.csv` | `1,530` rows, `8` cols (`65 KB`) | Exact fixed `x_i` thresholds and Monte Carlo bin counts across all `15` pairs (`30` groups) |

The pre-computed tables in `results/analysis_tables/` fall into five thematic groups.

* **Descriptive and welfare summaries.** `desc_by_target_and_phi.csv`, `desc_by_pair_and_pref_gap.csv`, `desc_by_org_params.csv`, `welfare_coordination_by_regime.csv`, and plain-text overview `analysis_key_findings.txt`.
* **Global parameter importance.** `parameter_importance_anova.csv` (balanced factorial ANOVA) and `parameter_importance_shap.csv` (exact `7`-factor orthogonal and `8`-feature on-manifold SHAP).
* **Stage 1 environment typology.** `stage1_660_environments_classified.csv`, `stage1_scenario_shares.csv`, `stage1_structural_levers.csv`, `stage1_tree_importance.csv`, `stage1_exact_shap.csv`, and `stage1_exact_shap_4f_orthogonal.csv`.
* **Stage 2 best-target selection.** `stage2_best_target_by_env.csv`, `stage2_winner_counts_*.csv` (three tie-breaking definitions), `stage2_tie_composition_breakdown.csv`, `stage2_tree_importance.csv`, `stage2_exact_shap.csv`, and `stage2_exact_shap_4f_pair.csv`.
* **Minimal tipping thresholds and risk.** `minimal_tipping_thresholds.csv` (`phi*` per environment), `minimal_tipping_cost_winners.csv`, `target_risk_and_regret.csv`, and `by_phi_tree_manifest.csv` (index of single-`phi` trees in `figures/analysis/by_phi/`).

### Four Essential Conventions Before Writing Code

1. **Manager interventions (`interventionTarget == "M"`) are deduplicated at `phi = 1.0`.** Targeting managers always targets both managers (`2` agents) for every `phi > 0`, so `M` appears once per `(environment, targetSuccess)` at canonical `phi = 1.0` (`1,320` cells vs. `39,600` employee cells). Filtering `phi == 0.2` drops managers unless you write `phi == 0.2 | interventionTarget == "M"`.
2. **Group 1 and Group 2 ordering differs between `results/full/` and `cell_level_metrics`.** In raw Julia outputs (`results/full/`), pairs follow alphabetical shape order (`EL`, `ER`, `ML`, `MR`, `SYM`), so in `ER-SYM`, `group1` is `ER` (amenable) and `group2` is `SYM`. In `cell_level_metrics`, groups are oriented canonically by resistance (`g_res_pref <= g_amen_pref`). The boolean column `flip_groups` marks swapped pairs, and `alt_res_t100` and `alt_amen_t100` follow that canonical order.
3. **Counts vs. proportions and period indexing.** Raw files in `results/full/` store employee adoption as counts out of `50` (`0` to `50`) and coordination as pair counts out of `50`, whereas `cell_level_metrics` stores proportions in `[0, 1]`. Period `t = 0` records the unanimous `SQ` baseline, `t = 1` records direct intervention responders before social learning, and `t = 2` to `100` capture pure social diffusion.
4. **Boundary `NA`s and payoff locations.** At hard compliance (`targetSuccess = 1`) and `phi = 1.0` for employee targets, zero untargeted employees remain, so `norm_spillover_mean` is `NA` (while `spillover_legacy_mean` records `0`). Payoffs and per-period Gini values live in `summary_trajectories.arrow` (with `gini_mean_t0`, `gini_mean_t100`, and `gini_delta` carried into `cell_level_metrics`), not in `runs_by_pair/*.arrow`.

### Starter Code Snippets

All `.arrow` files use Zstandard-compressed Apache Arrow Feather v2 format. In R, load compact files with `arrow::read_feather()` and query large files lazily with `arrow::open_dataset(..., format = "feather")` before calling `collect()`.

```r
library(arrow)
library(dplyr)

# 1. Cell-level analysis (works directly after git clone)
cells <- read_feather("results/analysis_tables/cell_level_metrics.arrow")

# Compare all four targets at phi = 0.2 (keep M explicitly because M uses phi = 1.0)
cells %>%
  filter(targetSuccess == 1, phi == 0.2 | interventionTarget == "M") %>%
  group_by(interventionTarget) %>%
  summarise(
    mean_alt = mean(alt_total_t100),
    mean_spill = mean(norm_spillover_mean, na.rm = TRUE),
    p_full_tip = mean(p_full_alt),
    mean_fst_rel = mean(fst_rel_t100_mean),
    .groups = "drop"
  )

# 2. Time-series trajectories and payoffs (requires results_full_v1.0.0.zip)
traj <- open_dataset("results/full/summary_trajectories.arrow", format = "feather") %>%
  filter(
    pair_label == "EL-ER", probOut == 0.2, wE_inE == 0.8, wM_M == 0.2,
    targetSuccess == 1, interventionTarget == "E_Resistant", phi == 0.2
  ) %>%
  select(t, freq_choice_alt_group1, freq_choice_alt_group2, avg_payoff_alt_group1, gini_coefficient_group1) %>%
  collect() %>%
  arrange(t)

# 3. Run-level custom metrics (requires results_full_v1.0.0.zip)
grid <- read_feather("results/full/parameter_grid.arrow")
runs_eler <- open_dataset("results/full/runs_by_pair/EL-ER.arrow", format = "feather") %>%
  filter(t == 100L) %>%
  collect() %>%
  left_join(grid, by = "cell_id") %>%
  mutate(both_ge_90pct = freq_choice_alt_group1 >= 45L & freq_choice_alt_group2 >= 45L)
```

Python and Julia load the exact same Arrow files directly.

```python
import pandas as pd  # requires pandas and pyarrow
cells = pd.read_feather("results/analysis_tables/cell_level_metrics.arrow")
```

```julia
using Arrow, DataFrames
cells = DataFrame(Arrow.Table("results/analysis_tables/cell_level_metrics.arrow"))
```

## Track B. Full Replication from Source

### Software and Storage Requirements

* **Julia.** Tested on Julia `1.9.2` (dependencies locked in `Project.toml` and `Manifest.toml`).
* **R.** Tested on R `4.3.1` with packages `arrow`, `data.table`, `dplyr`, `tidyr`, `readr`, `ggplot2`, `patchwork`, `scales`, `viridis`, `rpart`, `rpart.plot`, and `ranger`.
* **Disk space.** Reserve at least `1.5 GB` free space when running both the full sweep (`486 MB`), optional smoke test (`251 MB`), and regenerated analysis outputs (`72 MB`).

Install the required R packages once in an R console.

```r
install.packages(c(
  "arrow", "data.table", "dplyr", "tidyr", "readr", "ggplot2",
  "patchwork", "scales", "viridis", "rpart", "rpart.plot", "ranger"
))
```

### Path 1. Analysis-Only Replication (Using Archived Simulation Output)

Skip the Julia simulation by downloading and unzipping `results_full_v1.0.0.zip` into the repository root so `results/full/` is populated, then rebuild every production table and analysis figure in roughly `2.5` minutes.

```bash
Rscript scripts/analyze_results.R
```

### Path 2. Complete Replication from Source

Instantiate the locked Julia environment, run the unit test suite (`8` testsets verifying Panel E shapes, quantile-bin invariants, local SQ stability, targeting exactness, Gini parity, zero-allocation inner loop, and thread bit-identity), run the `n_sim = 100` production sweep (roughly `6` minutes on a multi-core laptop), and regenerate all tables and figures.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --threads=auto --project=. scripts/verify_model.jl
julia --threads=auto --project=. scripts/run_simulation.jl --full
Rscript scripts/analyze_results.R
```

To also reproduce the theoretical-vs-realised Beta distribution panels (`figures/distributions_individual/`) and the `n_sim = 10` smoke diagnostic checks (`figures/smoke_checks/`), generate `results/smoke/` first and then run `scripts/plot_and_check.R`.

```bash
julia --threads=auto --project=. scripts/run_simulation.jl --smoke
Rscript scripts/plot_and_check.R
```

### Expected Completion Checks

* `scripts/run_simulation.jl --full` verifies `40,920` rows in `results/full/parameter_grid.arrow` and `.csv`, `4,132,920` rows in `results/full/summary_trajectories.arrow`, and `15` pair files totaling `413,292,000` rows in `results/full/runs_by_pair/`.
* `scripts/analyze_results.R` verifies all metric bounds across all `4,092,000` runs, asserts exact Shapley efficiency error `< 1e-10`, and writes `cell_level_metrics.arrow`, `25` CSV tables, `analysis_key_findings.txt`, and all figures in `figures/analysis/`.

## Supporting Documentation

* [overleaf_results_draft/main.pdf](overleaf_results_draft/main.pdf) provides the full standalone results report and tables.
* [results/analysis_tables/figure_and_methods_guide.md](results/analysis_tables/figure_and_methods_guide.md) documents every outcome metric, variable encoding, statistical method, and figure reading convention.
* [diagnostics.pdf](diagnostics.pdf) provides the mathematical design note justifying the Panel E (`kappa = 20`) Beta threshold distributions.
