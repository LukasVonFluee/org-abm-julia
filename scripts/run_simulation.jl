using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using Arrow
using CSV
using DataFrames
using NormsABM
using Printf
using Statistics

# ==============================================================================
# Editable Mode Switch (used when neither --smoke nor --full is passed on CLI)
#   SMOKE_TEST = true   -> n_sim = 10,  outputs written to results/smoke/
#   SMOKE_TEST = false  -> n_sim = 100, outputs written to results/full/
# ==============================================================================
const SMOKE_TEST = true

function parse_cli_args(args::Vector{String})
    mode_override = nothing
    n_sim_override = nothing
    output_dir_override = nothing
    save_individual_override = nothing
    regen_pop = false
    seed_override = nothing
    pop_seed_override = nothing

    for arg in args
        if arg == "--smoke"
            mode_override = :smoke
        elseif arg == "--full"
            mode_override = :full
        elseif arg == "--no-individual-runs"
            save_individual_override = false
        elseif arg == "--regen-pop"
            regen_pop = true
        elseif startswith(arg, "--n-sim=")
            n_sim_override = parse(Int, split(arg, "="; limit = 2)[2])
        elseif startswith(arg, "--output-dir=")
            output_dir_override = String(split(arg, "="; limit = 2)[2])
        elseif startswith(arg, "--seed=")
            seed_override = parse(UInt64, split(arg, "="; limit = 2)[2])
        elseif startswith(arg, "--pop-seed=")
            pop_seed_override = parse(UInt64, split(arg, "="; limit = 2)[2])
        elseif arg == "--help" || arg == "-h"
            println("""
            Usage: julia --threads=auto --project=. scripts/run_simulation.jl [options]

            Options:
              --smoke                 Run smoke test (n_sim = 10) writing to results/smoke/
              --full                  Run full production sweep (n_sim = 100) writing to results/full/
              --n-sim=K               Override replications per cell
              --output-dir=PATH       Override output directory
              --no-individual-runs    Skip saving runs_by_pair/*.arrow files
              --regen-pop             Force regeneration of data/realised_xi_by_pair.csv
              --seed=UINT64           Override simulation base RNG seed
              --pop-seed=UINT64       Override population generation RNG seed
              --help, -h              Show this message
            """)
            exit(0)
        else
            throw(ArgumentError("Unknown CLI argument: $arg"))
        end
    end

    smoke_mode = mode_override === nothing ? SMOKE_TEST : (mode_override === :smoke)
    return (
        smoke = smoke_mode,
        n_sim = n_sim_override,
        output_dir = output_dir_override,
        save_individual_runs = save_individual_override,
        regen_pop = regen_pop,
        seed = seed_override,
        pop_seed = pop_seed_override,
    )
end

function main()
    opts = parse_cli_args(copy(ARGS))
    root_dir = dirname(@__DIR__)

    cfg = make_grid_config(
        smoke = opts.smoke,
        root_dir = root_dir,
        n_sim = opts.n_sim,
        save_individual_runs = opts.save_individual_runs === nothing ? true : opts.save_individual_runs,
        base_seed = opts.seed === nothing ? DEFAULT_BASE_SEED : opts.seed,
        pop_seed = opts.pop_seed === nothing ? DEFAULT_POP_SEED : opts.pop_seed,
        output_dir = opts.output_dir,
    )

    cells = build_parameter_grid(cfg)
    n_cells = length(cells)
    n_steps = cfg.include_t0 ? (cfg.t_max + 1) : cfg.t_max
    n_raw_cells = length(cfg.pairs) * length(cfg.wE_inE) * length(cfg.wM_M) *
                  length(cfg.probOut) * length(cfg.interventionTarget) *
                  length(cfg.targetSuccess) * length(cfg.phi)
    n_saved_cells = n_raw_cells - n_cells
    n_trajectories = n_cells * cfg.n_sim
    n_agent_periods = Int64(n_trajectories) * Int64(cfg.t_max) * Int64(cfg.N + cfg.G)
    shapes = beta_shape_params()

    println("=========================================================================")
    println("NormsABM Multi-Threaded Simulation (Panel E, kappa = 20)")
    println("=========================================================================")
    @printf("Mode              : %s\n", opts.smoke ? "SMOKE TEST (results/smoke/)" : "FULL PRODUCTION (results/full/)")
    @printf("Beta shapes       : ER=(%.0f,%.0f) MR=(%.0f,%.0f) SYM=(%.0f,%.0f) ML=(%.0f,%.0f) EL=(%.0f,%.0f)\n",
        shapes.ER.alpha, shapes.ER.beta,
        shapes.MR.alpha, shapes.MR.beta,
        shapes.SYM.alpha, shapes.SYM.beta,
        shapes.ML.alpha, shapes.ML.beta,
        shapes.EL.alpha, shapes.EL.beta,
    )
    @printf("Population init   : Pre-generated MC quantile-bin means (M=%d/group, 50 E + 1 mean-x M)\n", cfg.mc_draws)
    @printf("Timing & baseline : interventionTime=%d, t_max=%d, include_t0=%s (%d rows/run)\n",
        cfg.interventionTime, cfg.t_max, string(cfg.include_t0), n_steps)
    @printf("Threads           : %d\n", Threads.nthreads())
    if Threads.nthreads() == 1
        println("Note              : Running single-threaded. Launch with --threads=auto for parallel execution.")
    end
    @printf("Parameter cells   : %d unique cells (%d raw; %d redundant :M phi cells skipped)\n",
        n_cells, n_raw_cells, n_saved_cells)
    @printf("Replications      : n_sim = %d/cell (%d trajectories, %d agent-periods)\n",
        cfg.n_sim, n_trajectories, n_agent_periods)
    @printf("Realised x_i CSV  : %s\n", cfg.realised_xi_path)
    @printf("Output directory  : %s\n", cfg.output_dir)
    println("-------------------------------------------------------------------------")

    # Step 1: Load or generate the 30 pre-generated group threshold profiles once.
    t_pop = @elapsed begin
        pop_res = load_or_generate_realised_populations(cfg; force_regen = opts.regen_pop)
    end
    pop_store = pop_res.store
    global_min_x = minimum(minimum(pp.x_all) for pp in pop_store.by_pair_id)
    @printf("Population store  : %s in %.3f s (30 groups, 1,530 rows, min(x_i)=%.6f > 0.040)\n",
        pop_res.regenerated ? "GENERATED & SAVED" : "LOADED (matching seed & config)",
        t_pop, global_min_x)

    # Step 2: 1-cell warmup to separate JIT compilation time from steady-state runtime.
    warmup_cfg = SimGridConfig(
        n_sim = 1,
        t_max = cfg.t_max,
        interventionTime = cfg.interventionTime,
        include_t0 = cfg.include_t0,
        N = cfg.N,
        G = cfg.G,
        base_seed = cfg.base_seed,
    )
    t_warmup = @elapsed begin
        run_parameter_grid(warmup_cfg, pop_store; cells = cells[1:1], runs_dir = nothing)
    end
    @printf("Warmup (1 cell x 1 sim, includes JIT) : %.3f s\n", t_warmup)

    # Step 3: Execute parameter grid and write outputs.
    GC.gc()
    sim_out = run_parameter_grid(
        cfg,
        pop_store;
        cells = cells,
        runs_dir = cfg.save_individual_runs ? cfg.runs_dir : nothing,
    )
    t_compute = sim_out.compute_seconds
    t_runs_io = sim_out.runs_io_seconds

    t_grid_io = @elapsed begin
        save_parameter_grid_arrow(cfg.param_grid_arrow_path, cfg, cells)
        save_parameter_grid_csv(cfg.param_grid_csv_path, cfg, cells)
    end
    t_summary_io = @elapsed begin
        save_summary_trajectories_arrow(cfg.output_path, cfg, sim_out)
    end

    # Step 4: Verify all output files exist with exact expected row counts.
    isfile(cfg.param_grid_arrow_path) || error("Missing parameter grid Arrow file: $(cfg.param_grid_arrow_path)")
    grid_tbl = Arrow.Table(cfg.param_grid_arrow_path)
    length(grid_tbl.cell_id) == n_cells || error("Parameter grid Arrow row mismatch")
    grid_arrow_mb = filesize(cfg.param_grid_arrow_path) / (1024.0^2)

    isfile(cfg.param_grid_csv_path) || error("Missing parameter grid CSV file: $(cfg.param_grid_csv_path)")
    grid_csv_df = CSV.read(cfg.param_grid_csv_path, DataFrame)
    nrow(grid_csv_df) == n_cells || error("Parameter grid CSV row mismatch")
    grid_csv_mb = filesize(cfg.param_grid_csv_path) / (1024.0^2)

    isfile(cfg.output_path) || error("Missing summary trajectories Arrow file: $(cfg.output_path)")
    sum_tbl = Arrow.Table(cfg.output_path)
    sum_rows = length(sum_tbl.t)
    expected_sum_rows = n_cells * n_steps
    sum_rows == expected_sum_rows || error("Summary row mismatch: expected $expected_sum_rows, got $sum_rows")
    sum_mb = filesize(cfg.output_path) / (1024.0^2)

    runs_mb = sim_out.runs_total_bytes / (1024.0^2)
    verified_run_rows = Int64(0)
    if cfg.save_individual_runs
        pair_counts = Dict{String, Int}()
        for c in cells
            pair_counts[c.pair_label_hyphen] = get(pair_counts, c.pair_label_hyphen, 0) + 1
        end
        sim_out.n_pair_files == length(pair_counts) || error("Pair file count mismatch")
        for (plab, cnt) in sort!(collect(pair_counts); by = first)
            pfile = joinpath(cfg.runs_dir, "$(plab).arrow")
            isfile(pfile) || error("Missing individual-run file: $pfile")
            ptbl = Arrow.Table(pfile)
            nrows = length(ptbl.t)
            exp_rows = cnt * cfg.n_sim * n_steps
            nrows == exp_rows || error("Row mismatch in $pfile: expected $exp_rows, got $nrows")
            verified_run_rows += nrows
        end
    end

    total_steady = t_compute + t_runs_io + t_grid_io + t_summary_io
    total_with_jit = t_pop + t_warmup + total_steady
    total_disk_mb = grid_arrow_mb + grid_csv_mb + sum_mb + runs_mb

    scale_100 = 100.0 / cfg.n_sim
    est_100_compute = scale_100 * t_compute
    est_100_runs_io = scale_100 * t_runs_io
    est_100_total = est_100_compute + est_100_runs_io + t_grid_io + t_summary_io
    est_100_disk_mb = grid_arrow_mb + grid_csv_mb + sum_mb + scale_100 * runs_mb

    println("-------------------------------------------------------------------------")
    @printf("Simulation compute (%d trajectories)   : %.3f s\n", n_trajectories, t_compute)
    if cfg.save_individual_runs
        @printf("Individual runs Zstd I/O (%d files)    : %.3f s (%.2f MB, %d rows)\n",
            sim_out.n_pair_files, t_runs_io, runs_mb, verified_run_rows)
    end
    @printf("Parameter grid I/O (%d rows)        : %.3f s (Arrow %.2f MB, CSV %.2f MB)\n",
        n_cells, t_grid_io, grid_arrow_mb, grid_csv_mb)
    @printf("Summary trajectories I/O (%d rows) : %.3f s (%.2f MB, %d cols)\n",
        sum_rows, t_summary_io, sum_mb, length(propertynames(sum_tbl)))
    println("-------------------------------------------------------------------------")
    @printf("Total disk usage   : %.2f MB (in %s)\n", total_disk_mb, cfg.output_dir)
    @printf("Actual wall time   : %.3f s steady-state (%.3f s total incl. pop + JIT)\n",
        total_steady, total_with_jit)
    @printf("Projected n_sim=100: %.1f s (%.2f min) [compute %.1fs + runs I/O %.1fs + meta/sum %.1fs], ~%.1f MB on disk\n",
        est_100_total, est_100_total / 60.0, est_100_compute, est_100_runs_io,
        t_grid_io + t_summary_io, est_100_disk_mb)
    println("=========================================================================")
end

main()
