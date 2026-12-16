# org-abm-julia (NormsABM)

Julia agent-based model, simulation outputs, and R analysis pipeline for norm interventions, social tipping, and cultural polarisation in two-group organisations (`40,920` parameter cells, `4,092,000` simulated trajectories at `n_sim = 100`).

## Start Here for R Analysis (Which Single File to Open)

* **Main dataset for almost all R analyses (already in this repo, no Release download needed).** Open **`results/analysis_tables/cell_level_metrics.csv`** (or its faster identical twin **`results/analysis_tables/cell_level_metrics.arrow`**). Both hold the exact same `40,920` rows and `96` columns (all parameters, canonical group orientation `g_res_pref <= g_amen_pref`, final adoption, spillover, `F_ST` and gap polarisation, regime probabilities, coordination, and Gini shift across `t = 1` and `t = 100`).
* **When you need the `486 MB` GitHub Release (`results_full_v1.0.0.zip`).** Download it only if you need either (1) period-by-period time curves, payoffs, or Gini across `t = 0` to `100` (`results/full/summary_trajectories.arrow`), or (2) individual simulation runs `sim = 1` to `100` to build custom run-level metrics (`results/full/runs_by_pair/*.arrow` joined with `results/full/parameter_grid.arrow`).
* **The other `24` CSV files in `results/analysis_tables/` are optional report snapshots.** They are exported outputs of `scripts/analyze_results.R` used for our paper's tables and figures. No script reads them as inputs, and you can ignore them for new R analyses.

### Quick FAQ on Formats, Release ZIPs, and `results/full/`

* **Why `.arrow` and `.csv`? Is `.arrow` only for Julia?** No. `.arrow` (Apache Arrow Feather format) is a fast, compressed cross-language format that **R reads natively** via `arrow::read_feather()` and `arrow::open_dataset(..., format = "feather")`. Both Julia and R use `.arrow` because storing `413` million raw rows as `.csv` would take `15` to `20 GB` and crash R or Excel. Whenever `.arrow` and `.csv` share a name (`parameter_grid`, `cell_level_metrics`), they are identical copies of the same table.
* **Why does GitHub Releases show multiple ZIP files?** GitHub automatically attaches `Source code (zip)` and `Source code (tar.gz)` to every Release. Ignore those two automatic links and download **only `results_full_v1.0.0.zip`** (`486 MB`, plus optional `.sha256` checksum) from the **Releases** sidebar.
* **Why does `results_full_v1.0.0.zip` unpack three parts inside `results/full/`?** Combining all `413` million raw runs, all `39` parameter columns, and period-level payoffs into one flat table would create a multi-gigabyte file that fails to load in RAM. Splitting `results/full/` into three compact parts keeps R fast.
  1. `parameter_grid.arrow` (`1.3 MB`, plus identical `.csv` copy `8.6 MB`) is **only the parameter codebook** (`cell_id = 1` to `40,920`, zero simulation outcomes).
  2. `summary_trajectories.arrow` (`255 MB`, `4,132,920` rows) holds **cell averages and SDs over `t = 0` to `100`**, including group payoffs and Gini at every period.
  3. `runs_by_pair/*.arrow` (`15` pair files, `221 MB` total, `413,292,000` rows) holds **every individual run (`sim = 1` to `100`)**, split by group pair so R reads one pair at a time and joins parameters via `cell_id`.

## Complete Script-to-File Map

Only two scripts produce data (`run_simulation.jl` in Julia and `analyze_results.R` in R). Every other file in the repository is either an input threshold table, a figure, or a pre-computed paper summary.

| Script | Reads | Writes | Needed for new R analysis? |
| :--- | :--- | :--- | :--- |
| `scripts/run_simulation.jl --full` (Julia) | `src/Config.jl`, `src/NormsABM.jl`, `data/realised_xi_by_pair.csv` | `results/full/parameter_grid.{arrow,csv}`, `results/full/summary_trajectories.arrow`, `results/full/runs_by_pair/*.arrow` (`15` files) | No (archived in Release `v1.0.0`) |
| `scripts/analyze_results.R` (R) | `data/realised_xi_by_pair.csv`, `results/full/parameter_grid.arrow`, `results/full/summary_trajectories.arrow`, `results/full/runs_by_pair/*.arrow` | `results/analysis_tables/cell_level_metrics.{arrow,csv}` (main R file), `24` paper CSVs, `analysis_key_findings.txt`, and `figures/analysis/` | No (outputs already in Git) |
| `scripts/plot_and_check.R` (R) | `data/realised_xi_by_pair.csv`, plus `results/smoke/*` (if generated via `--smoke`) | `figures/distributions_individual/`, `figures/distributions_theoretical_vs_realised_5x3.*`, `figures/smoke_checks/` | No (diagnostics only) |
| `scripts/verify_model.jl` (Julia) | `src/Config.jl`, `src/NormsABM.jl` | None permanent (runs `8` unit testsets in temp folders) | No (model tests only) |
| `scripts/build_release_archive.sh` (Bash) | `results/full/` | `release_assets/results_full_v1.0.0.zip` and `.sha256` | No (maintainer packager) |

**What sits inside `results/analysis_tables/` (`28` files, all written by `scripts/analyze_results.R`).**

* **Main master dataset (Module 1, use this in R).** `cell_level_metrics.arrow` (`5.1 MB`) and identical twin `cell_level_metrics.csv` (`24 MB`).
* **Report guide (documentation).** [figure_and_methods_guide.md](results/analysis_tables/figure_and_methods_guide.md) (metric formulas and figure notes).
* **Pre-computed paper snapshots (read by no script, optional).** Module 2 descriptives (`desc_by_target_and_phi.csv`, `desc_by_pair_and_pref_gap.csv`, `desc_by_org_params.csv`, `welfare_coordination_by_regime.csv`, `analysis_key_findings.txt`), Module 3 importance (`parameter_importance_anova.csv`, `parameter_importance_shap.csv`), Module 4 Stage 1 (`stage1_660_environments_classified.csv`, `stage1_scenario_shares.csv`, `stage1_structural_levers.csv`, `stage1_tree_importance.csv`, `stage1_exact_shap.csv`, `stage1_exact_shap_4f_orthogonal.csv`), Module 5 Stage 2 (`stage2_best_target_by_env.csv`, `stage2_winner_counts_adopt_ties.csv`, `stage2_winner_counts_adopt_cost_tiebreak.csv`, `stage2_winner_counts_spillover.csv`, `stage2_tie_composition_breakdown.csv`, `stage2_tree_importance.csv`, `stage2_exact_shap.csv`, `stage2_exact_shap_4f_pair.csv`, `by_phi_tree_manifest.csv`), and Module 6 thresholds and risk (`minimal_tipping_thresholds.csv`, `minimal_tipping_cost_winners.csv`, `target_risk_and_regret.csv`).

## Model Snapshot and Four Essential Data Conventions

Each simulated firm has `100` employees split into `2` equal groups of `50` plus `1` manager per group (`102` agents). Fixed individual resistance thresholds `x_i` in `(0.04, 1)` come from five Panel E (`kappa = 20`) Beta shapes (`data/realised_xi_by_pair.csv`). Crossing `15` unordered group pairs, `11` outgroup contact levels (`probOut` `0.0` to `1.0`), `2` employee peer weights (`wE_inE` `0.2` or `0.8`), and `2` manager peer weights (`wM_M` `0.2` or `0.8`) defines `660` environments, crossed with `2` compliance regimes (`targetSuccess` `0` Soft, `1` Hard) and `31` intervention arms (`40,920` cells, `n_sim = 100`, seeds `pop_seed = 20261201`, `base_seed = 20261202`).

| Shape | Code | Beta parameters | Mean `x_i` | Behavioral meaning |
| :--- | :---: | :---: | :---: | :--- |
| `EL` | `-2` | `Beta(16, 4)` | `0.800` | High resistance to `Alt` |
| `ML` | `-1` | `Beta(13, 7)` | `0.650` | Moderate resistance |
| `SYM` | `0` | `Beta(10, 10)` | `0.500` | Balanced thresholds |
| `MR` | `+1` | `Beta(7, 13)` | `0.350` | Moderate amenability |
| `ER` | `+2` | `Beta(4, 16)` | `0.200` | High amenability to `Alt` |

1. **Manager rows (`interventionTarget == "M"`) sit at canonical `phi = 1.0`.** Because targeting managers always targets both managers (`2` agents) for every `phi > 0`, `M` is stored once per `(environment, targetSuccess)` at `phi = 1.0`. Filtering `phi == 0.2` drops managers unless you write `phi == 0.2 | interventionTarget == "M"`.
2. **Group 1 vs. Group 2 order differs between `results/full/` and `cell_level_metrics`.** Raw files in `results/full/` follow alphabetical shape order (`EL, ER, ML, MR, SYM`), so in `ER-SYM`, `group1` is `ER`. `cell_level_metrics` is already oriented canonically by resistance (`g_res_pref <= g_amen_pref`, with `flip_groups` marking swapped pairs and `alt_res_t100` / `alt_amen_t100` aligned).
3. **Counts vs. proportions and time steps.** Raw files in `results/full/` store employee adoption as counts out of `50` and coordination as pair counts out of `50`, whereas `cell_level_metrics` stores proportions in `[0, 1]`. Period `t = 0` is the unanimous `SQ` baseline, `t = 1` records direct responders before social learning, and `t = 2` to `100` capture pure social diffusion.
4. **Boundary `NA`s and payoffs.** At Hard compliance (`targetSuccess = 1`) and `phi = 1.0` for employee targets, zero untargeted employees remain, so `norm_spillover_mean` is `NA` (`spillover_legacy_mean` records `0`). Period-level payoffs and Gini live in `summary_trajectories.arrow` (with `gini_mean_t0`, `gini_mean_t100`, and `gini_delta` in `cell_level_metrics`), not in `runs_by_pair/*.arrow`.

## Quick-Start Code in R (plus Python and Julia)

If you need `results/full/`, download `results_full_v1.0.0.zip` from **Releases** (`v1.0.0`) and unzip it into the repository root (or run the `curl` block below).

```bash
curl -L -o results_full_v1.0.0.zip \
  https://github.com/LukasVonFluee/org-abm-julia/releases/download/v1.0.0/results_full_v1.0.0.zip
unzip results_full_v1.0.0.zip && rm results_full_v1.0.0.zip
```

```r
library(arrow)
library(dplyr)

# 1. MAIN R DATASET (works immediately after download/clone, no Release ZIP needed)
cells <- read_feather("results/analysis_tables/cell_level_metrics.arrow")
# Identical CSV option (no arrow package required):
# cells <- read.csv("results/analysis_tables/cell_level_metrics.csv")

# Compare all four targets at phi = 0.2 (include M explicitly because M uses phi = 1.0)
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

# 3. Individual simulation runs (requires results_full_v1.0.0.zip)
grid <- read_feather("results/full/parameter_grid.arrow")
runs_eler <- open_dataset("results/full/runs_by_pair/EL-ER.arrow", format = "feather") %>%
  filter(t == 100L) %>%
  collect() %>%
  left_join(grid, by = "cell_id") %>%
  mutate(both_ge_90pct = freq_choice_alt_group1 >= 45L & freq_choice_alt_group2 >= 45L)
```

Python (`pandas` + `pyarrow`) and Julia (`Arrow` + `DataFrames`) read the same `.arrow` file directly.

```python
import pandas as pd  # requires pandas and pyarrow
cells = pd.read_feather("results/analysis_tables/cell_level_metrics.arrow")
```

```julia
using Arrow, DataFrames
cells = DataFrame(Arrow.Table("results/analysis_tables/cell_level_metrics.arrow"))
```

## Full Replication from Source

Tested on **Julia `1.9.2`** (`Project.toml` / `Manifest.toml` locked) and **R `4.3.1`** (`arrow`, `data.table`, `dplyr`, `tidyr`, `readr`, `ggplot2`, `patchwork`, `scales`, `viridis`, `rpart`, `rpart.plot`, `ranger`, reserve `1.5 GB` disk space).

* **Analysis-only replication (~`2.5` min).** Unzip `results_full_v1.0.0.zip` into the repository root and run `Rscript scripts/analyze_results.R`.
* **Complete simulation + analysis from source (~`9` min total).** Run the four commands below (to also regenerate `figures/distributions_individual/` and smoke checks, run `scripts/run_simulation.jl --smoke` before `Rscript scripts/plot_and_check.R`).

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --threads=auto --project=. scripts/verify_model.jl
julia --threads=auto --project=. scripts/run_simulation.jl --full
Rscript scripts/analyze_results.R
```

## Supporting Reports

* [overleaf_results_draft/main.pdf](overleaf_results_draft/main.pdf) provides the full standalone results report (`18` figures, `5` tables).
* [results/analysis_tables/figure_and_methods_guide.md](results/analysis_tables/figure_and_methods_guide.md) documents exact metric formulas and figure conventions.
* [diagnostics.pdf](diagnostics.pdf) justifies the Panel E (`kappa = 20`) Beta threshold distributions.
