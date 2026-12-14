using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using Arrow
using CSV
using DataFrames
using Distributions
using NormsABM
using Random
using Statistics
using Test

function r_formula_gini(x::AbstractVector{<:Real})
    n = length(x)
    s = Float64(sum(x))
    sx = Float64.(sort(x))
    num = sum(2.0 * i * sx[i] for i in 1:n)
    return num / (n * s) - (n + 1) / n
end

function run_standalone_trajectory(
    cell::GridCell,
    pair_profile::RealisedPairProfile,
    seed::UInt64;
    include_t0::Bool = true,
)
    rng = Xoshiro(seed)
    pop = initialize_agents(cell.params, pair_profile)
    st = initialize_summary_table(cell.t_max, cell.params.G; include_t0 = include_t0)
    if include_t0
        record_initial_baseline!(st, pop, cell.params)
    end
    for t in 1:cell.t_max
        if t == cell.intervention_time
            apply_intervention!(
                pop, cell.params;
                phi = cell.phi,
                intervention_target = cell.intervention_target,
                target_success = cell.target_success,
                target_scope = cell.target_scope,
                rng = rng,
            )
        end
        coord = step_simulation!(pop, cell.params; compute_payoffs = true, rng = rng)
        record_summary_statistics!(st, t, pop, coord.freq_coord_sq_total, coord.freq_coord_alt_total)
    end
    return st
end

function measure_inner_loop_allocs!(ws::SimulationWorkspace, cell::GridCell)
    @inbounds for t in 1:cell.t_max
        if t == cell.intervention_time
            apply_intervention!(
                ws.pop, cell.params;
                phi = cell.phi,
                intervention_target = cell.intervention_target,
                target_success = cell.target_success,
                target_scope = cell.target_scope,
                rng = ws.rng,
                ws = ws,
            )
        end
        coord = step_simulation!(ws.pop, cell.params; compute_payoffs = true, rng = ws.rng, ws = ws)
        record_summary_statistics!(
            ws.summary, t, ws.pop,
            coord.freq_coord_sq_total, coord.freq_coord_alt_total;
            gini_buf = ws.gini_buf,
        )
    end
    return nothing
end

@testset "NormsABM Authoritative Verification Suite" begin

    # Pre-generate once for tests 2 through 8.
    cfg_default = SimGridConfig()
    pop_store = generate_realised_populations(cfg_default)

    @testset "1. Panel E (kappa=20) Shapes, Analytical Bin Means, and Grid Dimensions" begin
        @test ACTIVE_BETA_REGIME === :panel_e_kappa20
        @test BETA_KAPPA == 20.0
        shapes = beta_shape_params()
        @test shapes.ER  == (alpha = 4.0,  beta = 16.0)
        @test shapes.MR  == (alpha = 7.0,  beta = 13.0)
        @test shapes.SYM == (alpha = 10.0, beta = 10.0)
        @test shapes.ML  == (alpha = 13.0, beta = 7.0)
        @test shapes.EL  == (alpha = 16.0, beta = 4.0)

        expected_modes = (ER = 1 / 6, MR = 2 / 6, SYM = 3 / 6, ML = 4 / 6, EL = 5 / 6)
        expected_means = (ER = 0.20,  MR = 0.35,  SYM = 0.50,  ML = 0.65,  EL = 0.80)
        for s in SHAPE_PLOT_ORDER
            d = beta_distribution(s)
            @test mode(d) ≈ expected_modes[s] atol = 1e-12
            @test mean(d) ≈ expected_means[s] atol = 1e-12
            abm = analytical_bin_means(s, 50)
            @test length(abm) == 50
            @test issorted(abm; lt = <)
            @test mean(abm) ≈ expected_means[s] atol = 1e-12
            @test minimum(abm) > 0.040
        end

        p_def = SimParams()
        @test p_def.N == 100 && p_def.G == 2
        @test p_def.n_E_in == 50 && p_def.n_E_out == 50 && p_def.n_M == 50
        @test p_def.a == 0.75 && p_def.b == 0.0 && p_def.d == 1.0
        @test p_def.g_payoff == 0.0 && p_def.h_payoff == 2.0
        @test p_def.wE_outE == 1.0
        @test isinf(p_def.choice_lambda)

        @test cfg_default.n_sim == 100
        @test cfg_default.t_max == 100
        @test cfg_default.interventionTime == 1
        @test cfg_default.include_t0 == true
        @test cfg_default.targetScope === :population
        @test cfg_default.phi == collect(0.1:0.1:1.0)
        @test cfg_default.probOut == collect(0.0:0.1:1.0)
        @test cfg_default.wE_inE == [0.2, 0.8]
        @test cfg_default.wM_M == [0.2, 0.8]
        @test cfg_default.targetSuccess == [0, 1]
        @test length(cfg_default.pairs) == 15

        cfg_smoke = smoke_grid_config()
        @test cfg_smoke.n_sim == 10
        @test endswith(cfg_smoke.output_dir, joinpath("results", "smoke"))
        cfg_full = full_grid_config()
        @test cfg_full.n_sim == 100
        @test endswith(cfg_full.output_dir, joinpath("results", "full"))

        cells_dedup = build_parameter_grid(cfg_default)
        @test length(cells_dedup) == 40_920
        m_cells = filter(c -> c.intervention_target === :M, cells_dedup)
        @test length(m_cells) == 1_320
        @test unique(c.phi for c in m_cells) == [1.0]
        @test all(c -> c.n_targeted_intended == 2, m_cells)

        emp_cells = filter(c -> c.intervention_target !== :M, cells_dedup)
        @test length(emp_cells) == 39_600
        @test sort(unique(c.n_targeted_intended for c in emp_cells)) == collect(10:10:100)

        cfg_raw = SimGridConfig(deduplicate_manager_phi = false)
        @test length(build_parameter_grid(cfg_raw)) == 52_800
    end

    @testset "2. Monte Carlo Quantile-Bin Population Invariants and CSV Round-Trip" begin
        @test length(pop_store.by_pair_id) == 15
        @test pop_store.mc_draws == 500_000

        # Determinism check: regenerating with same pop_seed yields bit-identical store.
        pop_store_2 = generate_realised_populations(cfg_default)
        for pid in 1:15
            @test pop_store.by_pair_id[pid].x_all == pop_store_2.by_pair_id[pid].x_all
            @test pop_store.by_pair_id[pid].g1.bin_draw_counts == pop_store_2.by_pair_id[pid].g1.bin_draw_counts
            @test pop_store.by_pair_id[pid].g2.bin_draw_counts == pop_store_2.by_pair_id[pid].g2.bin_draw_counts
        end

        # Precompute analytical conditional bin means for all five shapes.
        exact_means = Dict(s => analytical_bin_means(s, 50) for s in SHAPE_PLOT_ORDER)

        expected_bin_n = 500_000 * 0.02
        expected_bin_sd = sqrt(500_000 * 0.02 * 0.98)
        total_chi2 = 0.0
        max_abs_z = 0.0
        max_bin_mean_err = 0.0
        signed_err_sum = 0.0
        n_bins_total = 0
        global_min_x = Inf

        for pp in pop_store.by_pair_id
            @test length(pp.x_all) == 102
            # Two groups in self-pairs are independent Monte Carlo realisations.
            if pp.pair[1] === pp.pair[2]
                @test pp.g1.x_emp != pp.g2.x_emp
            end

            for gp in (pp.g1, pp.g2)
                @test length(gp.x_emp) == 50
                @test length(gp.bin_draw_counts) == 50
                @test sum(gp.bin_draw_counts) == 500_000
                @test all(>(0), gp.bin_draw_counts)
                @test issorted(gp.x_emp; lt = <)
                @test minimum(gp.x_emp) > 0.040
                @test gp.x_mgr > 0.040
                @test abs(gp.x_mgr - mean(gp.x_emp)) < 1e-14
                global_min_x = min(global_min_x, minimum(gp.x_emp))

                abm = exact_means[gp.shape]
                for r in 1:50
                    c = gp.bin_draw_counts[r]
                    z = abs(c - expected_bin_n) / expected_bin_sd
                    max_abs_z = max(max_abs_z, z)
                    total_chi2 += (c - expected_bin_n)^2 / expected_bin_n

                    err = gp.x_emp[r] - abm[r]
                    max_bin_mean_err = max(max_bin_mean_err, abs(err))
                    signed_err_sum += err
                    n_bins_total += 1
                end
            end
        end

        @test n_bins_total == 1_500
        @test global_min_x > 0.040
        @test max_abs_z < 5.0
        # Total chi-square across 30 independent groups (df = 30 * 49 = 1470).
        df_chi2 = 30 * 49
        @test 0.80 < (total_chi2 / df_chi2) < 1.20
        @test max_bin_mean_err < 1.5e-3
        @test abs(signed_err_sum / n_bins_total) < 5e-5

        # CSV round-trip preserves exact 1,530 rows, schema, and bit-identical Float64 thresholds.
        mktempdir() do tmpdir
            csv_p = joinpath(tmpdir, "realised_xi_by_pair.csv")
            meta_p = joinpath(tmpdir, "realised_xi_metadata.csv")
            save_realised_populations_csv(csv_p, meta_p, pop_store)

            df = CSV.read(csv_p, DataFrame)
            @test nrow(df) == 1_530
            @test names(df) == [
                "pair_id", "pair_label", "group", "shape",
                "agent_role", "bin_id", "x_i", "bin_draw_count",
            ]
            @test count(==("E"), df.agent_role) == 1_500
            @test count(==("M"), df.agent_role) == 30
            mgr_rows = filter(r -> r.agent_role == "M", df)
            @test all(ismissing, mgr_rows.bin_id)
            @test all(ismissing, mgr_rows.bin_draw_count)

            loaded = load_realised_populations_csv(csv_p, meta_p)
            @test loaded.pop_seed == pop_store.pop_seed
            @test loaded.mc_draws == pop_store.mc_draws
            for pid in 1:15
                @test loaded.by_pair_id[pid].x_all == pop_store.by_pair_id[pid].x_all
                @test loaded.by_pair_id[pid].g1.bin_draw_counts == pop_store.by_pair_id[pid].g1.bin_draw_counts
                @test loaded.by_pair_id[pid].g2.bin_draw_counts == pop_store.by_pair_id[pid].g2.bin_draw_counts
            end
        end
    end

    @testset "3. Local All-SQ Stability Against 1-Employee and 2-Employee Trembles" begin
        rng = Xoshiro(2026)
        n_tremble_checks = 0
        for pid in 1:15
            pp = pop_store.by_pair_id[pid]
            for w_e in (0.2, 0.8), w_m in (0.2, 0.8), p_out in (0.0, 0.5, 1.0)
                pars = SimParams(wE_inE = w_e, wM_M = w_m, probOut = p_out)
                # Lowest-x_i employees sit at index 1, 2 in G1 and 52, 53 in G2.
                tremble_sets = (
                    (1,),
                    (52,),
                    (1, 2),
                    (52, 53),
                    (1, 52),
                )
                for tset in tremble_sets
                    pop = initialize_agents(pars, pp)
                    for idx in tset
                        pop.choice[idx] = 1
                    end
                    step_simulation!(pop, pars; compute_payoffs = false, rng = rng)
                    @test sum(pop.choice) == 0
                    n_tremble_checks += 1
                end
            end
        end
        @test n_tremble_checks == 15 * 2 * 2 * 3 * 5
    end

    @testset "4. Explicit phi == 0.0 Guard Across All Targets (Including :M) and All 15 Pairs" begin
        ws = SimulationWorkspace(100, 2, 100; include_t0 = true)
        n_checked = 0
        for pid in 1:15
            pp = pop_store.by_pair_id[pid]
            for w_e in (0.2, 0.8), w_m in (0.2, 0.8), p_out in (0.0, 0.5, 1.0),
                tgt in (:E_Amenable, :E_Resistant, :E_Random, :M), ts in (0, 1)

                n_checked += 1
                pars = SimParams(wE_inE = w_e, wM_M = w_m, probOut = p_out)
                cell = GridCell(
                    n_checked, pars, pid, pp.pair,
                    pp.pair_label, pair_label(pp.pair; style = :legacy_r),
                    100, 1, 0.0, tgt, ts, :population, 0,
                )
                st = run_single_simulation!(ws, cell, pp; sim_seed = cell_sim_seed(UInt64(42), n_checked, 1))
                @test st.n_steps == 101
                @test all(==(0), ws.pop.respond)
                @test all(==(50), st.freq_choice_sq)
                @test all(==(0), st.freq_choice_alt)
                @test all(==(0), st.manager_choice)
                @test all(==(50), st.freq_coord_sq_total)
                @test all(==(0), st.freq_coord_alt_total)
                @test all(isnan, st.avg_payoff_alt)
                @test all(isfinite, st.avg_payoff_sq)
            end
        end
        @test n_checked == 15 * 2 * 2 * 3 * 4 * 2
    end

    @testset "5. Period-1 Myopic Sequence, Payoff h = 2.0, :M Parity, and Targeting Exactness" begin
        # Inspect agent-level beliefs, choices, and payoffs at t = 1 and across t = 1..100.
        for (pid, tgt, ph) in ((2, :E_Amenable, 0.2), (2, :E_Resistant, 0.3), (2, :M, 1.0), (15, :E_Random, 0.4))
            pp = pop_store.by_pair_id[pid]
            pars = SimParams(wE_inE = 0.2, wM_M = 0.2, probOut = 0.0)
            pop = initialize_agents(pars, pp)
            rng = Xoshiro(9001 + pid)

            # t = 0 baseline check
            @test all(==(0), pop.choice)
            @test all(==(0), pop.respond)
            @test all(==(0.0), pop.q)

            # Period 1: intervention, then belief update from t=0 all-SQ, then choices & payoffs.
            apply_intervention!(pop, pars; phi = ph, intervention_target = tgt, target_success = 1, rng = rng)
            expected_resp = (tgt === :M) ? 2 : round(Int, 100 * ph)
            @test count(==(1), pop.respond) == expected_resp

            update_manager_beliefs!(pop, pars; rng = rng)
            update_employee_beliefs!(pop, pars; rng = rng)
            @test all(==(0.0), pop.q)

            manager_coordination!(pop, pars; rng = rng)
            belief_to_choice!(pop, pars; rng = rng)
            employee_coordination!(pop, pars; rng = rng)

            for i in eachindex(pop.id)
                if pop.respond[i] == 1
                    @test pop.expSQ[i] == 0.0
                    @test pop.expAlt[i] == 2.0
                    @test pop.choice[i] == 1
                    @test pop.payoff[i] == 2.0
                else
                    @test pop.q[i] == 0.0
                    @test pop.choice[i] == 0
                end
            end

            # Periods 2..100: intervened agents always choose Alt (1) and receive payoff h = 2.0.
            for t in 2:100
                step_simulation!(pop, pars; compute_payoffs = true, rng = rng)
                if t == 2 && tgt === :M
                    # Employees observe manager Alt choice (weight 1 - wE_inE = 0.8) with probOut = 0.0.
                    @test all(i -> pop.q[i] ≈ 0.8, pop.employee_indices)
                end
                for i in eachindex(pop.id)
                    if pop.respond[i] == 1
                        @test pop.choice[i] == 1
                        @test pop.payoff[i] == 2.0
                    end
                end
            end
        end

        # Verify :M produces bit-identical trajectories across phi = 0.1, 0.5, 1.0.
        pp_eler = pop_store.by_pair_id[2]
        for ts in (0, 1)
            pars = SimParams(probOut = 0.4, wE_inE = 0.2, wM_M = 0.8)
            results = map((0.1, 0.5, 1.0)) do ph
                cell = GridCell(1, pars, 2, pp_eler.pair, pp_eler.pair_label, "g1ELg2ER", 100, 1, ph, :M, ts, :population, 2)
                run_standalone_trajectory(cell, pp_eler, UInt64(555))
            end
            for k in 2:3
                @test results[k].freq_choice_sq == results[1].freq_choice_sq
                @test results[k].freq_choice_alt == results[1].freq_choice_alt
                @test results[k].manager_choice == results[1].manager_choice
                @test isequal(results[k].avg_payoff_sq, results[1].avg_payoff_sq)
                @test isequal(results[k].avg_payoff_alt, results[1].avg_payoff_alt)
                @test isequal(results[k].gini_coefficient, results[1].gini_coefficient)
            end
        end

        # Verify exact population-wide ranking for E_Amenable and E_Resistant at phi = 0.2.
        pars_t = SimParams()
        pop_a = initialize_agents(pars_t, pp_eler)
        apply_intervention!(pop_a, pars_t; phi = 0.2, intervention_target = :E_Amenable, target_success = 1)
        sorted_asc = sort(pop_a.employee_indices; by = i -> pop_a.x_i[i])
        @test count(==(1), pop_a.respond) == 20
        @test all(i -> pop_a.respond[i] == 1, sorted_asc[1:20])
        @test all(i -> pop_a.respond[i] == 0, sorted_asc[21:end])

        pop_r = initialize_agents(pars_t, pp_eler)
        apply_intervention!(pop_r, pars_t; phi = 0.2, intervention_target = :E_Resistant, target_success = 1)
        sorted_desc = sort(pop_r.employee_indices; by = i -> pop_r.x_i[i], rev = true)
        @test count(==(1), pop_r.respond) == 20
        @test all(i -> pop_r.respond[i] == 1, sorted_desc[1:20])
        @test all(i -> pop_r.respond[i] == 0, sorted_desc[21:end])
    end

    @testset "6. Boundary probOut Pairing, Gini Parity, and Zero-Allocation Inner Loop" begin
        pp_sym = pop_store.by_pair_id[15]
        for p_out in (0.0, 1.0)
            pars = SimParams(probOut = p_out, wE_inE = 0.8, wE_outE = 1.0, a = 0.75, b = 0.0, d = 1.0)
            pop = initialize_agents(pars, pp_sym)
            for i in pop.group_employees[1]
                pop.choice[i] = 0
            end
            for i in pop.group_employees[2]
                pop.choice[i] = 1
            end
            # Set Group 2 manager to 1 to verify employees place zero weight on outgroup managers.
            pop.choice[pop.group_managers[1]] = 0
            pop.choice[pop.group_managers[2]] = 1

            update_employee_beliefs!(pop, pars; rng = Xoshiro(4))
            if p_out == 0.0
                @test all(i -> pop.q[i] ≈ 0.0, pop.group_employees[1])
                @test all(i -> pop.q[i] ≈ 1.0, pop.group_employees[2])
            else
                # Group 1 observes Group 2 employees (1.0) with wE_outE = 1.0; Group 2 observes G1 employees (0.0).
                @test all(i -> pop.q[i] ≈ 1.0, pop.group_employees[1])
                @test all(i -> pop.q[i] ≈ 0.0, pop.group_employees[2])
            end

            # Verify managers place zero weight on outgroup employees.
            update_manager_beliefs!(pop, pars; rng = Xoshiro(5))
            @test pop.q[pop.group_managers[1]] ≈ (1.0 - pars.wM_M) * 0.0 + pars.wM_M * 1.0
            @test pop.q[pop.group_managers[2]] ≈ (1.0 - pars.wM_M) * 1.0 + pars.wM_M * 0.0

            coord = employee_coordination!(pop, pars; rng = Xoshiro(6))
            if p_out == 0.0
                @test coord.n_within_games == 50
                @test coord.n_cross_games == 0
                @test coord.freq_coord_sq_total == 25
                @test coord.freq_coord_alt_total == 25
            else
                @test coord.n_within_games == 0
                @test coord.n_cross_games == 50
                @test coord.freq_coord_sq_total == 0
                @test coord.freq_coord_alt_total == 0
            end
        end

        # Gini formula parity and guards
        @test isnan(my_gini(Float64[]))
        @test isnan(my_gini(zeros(50)))
        @test my_gini(fill(2.0, 50)) ≈ 0.0 atol = 1e-15
        @test my_gini([0.0, 0.0, 0.0, 10.0]) ≈ 0.75 atol = 1e-15
        rng_g = Xoshiro(98765)
        for _ in 1:20
            v = rand(rng_g, 50) .+ 0.1
            expected = r_formula_gini(v)
            @test my_gini(v) ≈ expected atol = 1e-14
            buf = copy(v)
            @test NormsABM._my_gini_inplace!(buf, length(buf)) ≈ expected atol = 1e-14
        end

        # Workspace parity and zero-allocation inner loop
        ws = SimulationWorkspace(100, 2, 100; include_t0 = true)
        pp_eler = pop_store.by_pair_id[2]
        pars_alloc = SimParams(probOut = 0.3, wE_inE = 0.8, wM_M = 0.2)
        cell_alloc = GridCell(1, pars_alloc, 2, pp_eler.pair, pp_eler.pair_label, "g1ELg2ER", 100, 1, 0.5, :E_Random, 0, :population, 50)
        s_seed = cell_sim_seed(UInt64(2026), 1, 7)

        st_ref = run_standalone_trajectory(cell_alloc, pp_eler, s_seed; include_t0 = true)
        st_ws = run_single_simulation!(ws, cell_alloc, pp_eler; sim_seed = s_seed)
        @test st_ws.freq_choice_sq == st_ref.freq_choice_sq
        @test st_ws.freq_choice_alt == st_ref.freq_choice_alt
        @test isequal(st_ws.avg_payoff_sq, st_ref.avg_payoff_sq)
        @test isequal(st_ws.avg_payoff_alt, st_ref.avg_payoff_alt)
        @test isequal(st_ws.gini_coefficient, st_ref.gini_coefficient)
        @test st_ws.manager_choice == st_ref.manager_choice
        @test st_ws.freq_coord_sq_total == st_ref.freq_coord_sq_total
        @test st_ws.freq_coord_alt_total == st_ref.freq_coord_alt_total

        # Warm up and measure allocations
        run_single_simulation!(ws, cell_alloc, pp_eler; sim_seed = nothing)
        measure_inner_loop_allocs!(ws, cell_alloc)
        alloc_inner = @allocated measure_inner_loop_allocs!(ws, cell_alloc)
        alloc_no_reseed = @allocated run_single_simulation!(ws, cell_alloc, pp_eler; sim_seed = nothing)
        @test alloc_inner == 0
        @test alloc_no_reseed == 0
    end

    @testset "7. Deterministic Zero Choice Variance vs Stochastic Positive Variance" begin
        cfg_var = SimGridConfig(
            n_sim = 10,
            pairs = [(:EL, :ER), (:ER, :SYM), (:SYM, :SYM)],
            wE_inE = [0.2, 0.8],
            wM_M = [0.2],
            probOut = [0.4],
            phi = [0.3],
            interventionTarget = [:E_Amenable, :E_Resistant, :E_Random, :M],
            targetSuccess = [0, 1],
        )
        cells_var = build_parameter_grid(cfg_var)
        out_var = run_parameter_grid(cfg_var, pop_store; cells = cells_var, runs_dir = nothing)

        choice_metrics = (
            NormsABM.METRIC_FREQ_SQ_G1,
            NormsABM.METRIC_FREQ_ALT_G1,
            NormsABM.METRIC_MGR_G1,
            NormsABM.METRIC_FREQ_SQ_G2,
            NormsABM.METRIC_FREQ_ALT_G2,
            NormsABM.METRIC_MGR_G2,
        )

        n_det_checked = 0
        n_stoch_positive_var = 0
        n_stoch_total = 0

        for (c_idx, cell) in enumerate(cells_var)
            is_det = (cell.target_success == 1) && (cell.intervention_target !== :E_Random)
            if is_det
                n_det_checked += 1
                for m_idx in choice_metrics
                    @test all(==(0.0), @view out_var.m2s[:, m_idx, c_idx])
                end
            else
                n_stoch_total += 1
                max_m2 = maximum(maximum(@view out_var.m2s[:, m_idx, c_idx]) for m_idx in choice_metrics)
                if max_m2 > 0.0
                    n_stoch_positive_var += 1
                end
            end
        end

        @test n_det_checked > 0
        @test n_stoch_total > 0
        @test n_stoch_positive_var == n_stoch_total
    end

    @testset "8. Single-Threaded vs Multi-Threaded Bit-Identity, Read-Only Safety, & I/O" begin
        snapshot = deepcopy(pop_store)
        @info "Thread parity check running with $(Threads.nthreads()) threads"

        mktempdir() do tmpdir
            runs_serial = joinpath(tmpdir, "runs_serial")
            runs_mt = joinpath(tmpdir, "runs_mt")
            grid_arrow = joinpath(tmpdir, "parameter_grid.arrow")
            grid_csv = joinpath(tmpdir, "parameter_grid.csv")
            sum_arrow = joinpath(tmpdir, "summary_trajectories.arrow")

            cfg_sub = SimGridConfig(
                n_sim = 5,
                pairs = [(:EL, :ER), (:ER, :SYM), (:SYM, :SYM)],
                wE_inE = [0.2, 0.8],
                wM_M = [0.2, 0.8],
                probOut = [0.0, 0.5, 1.0],
                phi = [0.2, 0.6, 1.0],
                interventionTarget = [:E_Amenable, :E_Resistant, :E_Random, :M],
                targetSuccess = [0, 1],
            )
            cells_sub = build_parameter_grid(cfg_sub)

            out_serial = run_parameter_grid(cfg_sub, pop_store; cells = cells_sub, runs_dir = runs_serial, n_workers = 1)
            out_mt = run_parameter_grid(cfg_sub, pop_store; cells = cells_sub, runs_dir = runs_mt, n_workers = Threads.nthreads())

            # Bit-identical aggregated arrays
            @test isequal(out_serial.means, out_mt.means)
            @test isequal(out_serial.m2s, out_mt.m2s)
            @test out_serial.counts == out_mt.counts
            @test out_mt.n_pair_files == 3

            # Verify zero mutation of shared read-only RealisedPopulationStore
            for pid in 1:15
                @test pop_store.by_pair_id[pid].x_all == snapshot.by_pair_id[pid].x_all
                @test pop_store.by_pair_id[pid].g1.x_emp == snapshot.by_pair_id[pid].g1.x_emp
                @test pop_store.by_pair_id[pid].g1.x_mgr == snapshot.by_pair_id[pid].g1.x_mgr
                @test pop_store.by_pair_id[pid].g2.x_emp == snapshot.by_pair_id[pid].g2.x_emp
                @test pop_store.by_pair_id[pid].g2.x_mgr == snapshot.by_pair_id[pid].g2.x_mgr
            end

            # Verify bit-identical pair Arrow files between serial and multi-threaded runs
            save_parameter_grid_arrow(grid_arrow, cfg_sub, cells_sub)
            save_parameter_grid_csv(grid_csv, cfg_sub, cells_sub)
            save_summary_trajectories_arrow(sum_arrow, cfg_sub, out_mt)

            ptbl = DataFrame(Arrow.Table(grid_arrow))
            pcsv = CSV.read(grid_csv, DataFrame; types = Dict(:pop_seed => String, :base_seed => String))
            @test nrow(ptbl) == length(cells_sub)
            @test nrow(pcsv) == length(cells_sub)
            @test names(ptbl) == names(pcsv)
            @test ptbl.cell_id == pcsv.cell_id
            @test ptbl.phi == pcsv.phi
            @test ptbl.interventionTarget == pcsv.interventionTarget

            stbl = Arrow.Table(sum_arrow)
            @test length(stbl.t) == length(cells_sub) * 101
            @test extrema(stbl.t) == (0, 100)

            sum_alt1 = Dict((stbl.cell_id[k], stbl.t[k]) => stbl.freq_choice_alt_group1[k] for k in eachindex(stbl.cell_id))
            sum_alt2 = Dict((stbl.cell_id[k], stbl.t[k]) => stbl.freq_choice_alt_group2[k] for k in eachindex(stbl.cell_id))
            sum_mgr1 = Dict((stbl.cell_id[k], stbl.t[k]) => stbl.manager_choice_group1[k] for k in eachindex(stbl.cell_id))

            for plab in ("EL-ER", "ER-SYM", "SYM-SYM")
                t_ser = Arrow.Table(joinpath(runs_serial, "$(plab).arrow"))
                t_mt = Arrow.Table(joinpath(runs_mt, "$(plab).arrow"))
                for col in propertynames(t_ser)
                    @test collect(getproperty(t_ser, col)) == collect(getproperty(t_mt, col))
                end

                # Aggregate pair Arrow file back to summary_trajectories.arrow
                agg1 = Dict{Tuple{Int32, Int16}, Float64}()
                agg2 = Dict{Tuple{Int32, Int16}, Float64}()
                aggm1 = Dict{Tuple{Int32, Int16}, Float64}()
                aggc = Dict{Tuple{Int32, Int16}, Int}()
                for k in eachindex(t_mt.cell_id)
                    key = (t_mt.cell_id[k], t_mt.t[k])
                    agg1[key] = get(agg1, key, 0.0) + Float64(t_mt.freq_choice_alt_group1[k])
                    agg2[key] = get(agg2, key, 0.0) + Float64(t_mt.freq_choice_alt_group2[k])
                    aggm1[key] = get(aggm1, key, 0.0) + Float64(t_mt.manager_choice_group1[k])
                    aggc[key] = get(aggc, key, 0) + 1
                end
                for (key, cnt) in aggc
                    @test cnt == cfg_sub.n_sim
                    @test agg1[key] / cnt ≈ sum_alt1[key] atol = 1e-13
                    @test agg2[key] / cnt ≈ sum_alt2[key] atol = 1e-13
                    @test aggm1[key] / cnt ≈ sum_mgr1[key] atol = 1e-13
                end
            end
        end
    end

end
