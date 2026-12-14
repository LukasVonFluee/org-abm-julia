module NormsABM

using Arrow
using CSV
using DataFrames
using Distributions
using Random
using StatsBase

include("Config.jl")

export GROUP_TYPE_LEVELS,
       SHAPE_PLOT_ORDER,
       ACTIVE_BETA_REGIME,
       BETA_KAPPA,
       PANEL_E_SHAPES,
       DEFAULT_MC_DRAWS,
       DEFAULT_POP_SEED,
       DEFAULT_BASE_SEED,
       MIN_SQ_STABILITY_THRESHOLD,
       SimParams,
       SimGridConfig,
       GridCell,
       RealisedGroupProfile,
       RealisedPairProfile,
       RealisedPopulationStore,
       AgentPopulation,
       SummaryTable,
       SimulationWorkspace,
       GridSimulationOutput,
       beta_shape_params,
       beta_distribution,
       shapes_signature,
       analytical_bin_means,
       group_type_levels,
       all_group_pairs,
       canonicalize_pair,
       resolve_group_pair,
       pair_label,
       make_grid_config,
       smoke_grid_config,
       full_grid_config,
       build_parameter_grid,
       group_pop_seed,
       generate_realised_group,
       generate_realised_populations,
       realised_populations_dataframe,
       save_realised_populations_csv,
       load_realised_populations_csv,
       load_or_generate_realised_populations,
       initialize_agents,
       reinitialize_agents!,
       initialize_summary_table,
       reset_summary_table!,
       record_initial_baseline!,
       record_summary_statistics!,
       summary_table_to_dataframe,
       update_manager_beliefs!,
       update_employee_beliefs!,
       manager_coordination!,
       belief_to_choice!,
       employee_coordination!,
       apply_intervention!,
       my_gini,
       step_simulation!,
       cell_sim_seed,
       run_single_simulation!,
       run_parameter_grid,
       parameter_grid_dataframe,
       save_parameter_grid_arrow,
       save_parameter_grid_csv,
       save_summary_trajectories_arrow

const METRIC_FREQ_SQ_G1    = 1
const METRIC_FREQ_ALT_G1   = 2
const METRIC_PAY_SQ_G1     = 3
const METRIC_PAY_ALT_G1    = 4
const METRIC_GINI_G1       = 5
const METRIC_MGR_G1        = 6
const METRIC_FREQ_SQ_G2    = 7
const METRIC_FREQ_ALT_G2   = 8
const METRIC_PAY_SQ_G2     = 9
const METRIC_PAY_ALT_G2    = 10
const METRIC_GINI_G2       = 11
const METRIC_MGR_G2        = 12
const METRIC_COORD_SQ_TOT  = 13
const METRIC_COORD_ALT_TOT = 14
const N_SUMMARY_METRICS    = 14

# ==============================================================================
# Deterministic 64-bit SplitMix64 Hashing
# ==============================================================================

function _splitmix64_mix(seed::UInt64, a::UInt64, b::UInt64)::UInt64
    z = seed ⊻ (a * 0x9e3779b97f4a7c15) ⊻ (b * 0xbf58476d1ce4e5b9)
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return z == 0 ? UInt64(1) : z
end

"""
Compute a deterministic 64-bit seed per `(pair_id, group)` for Monte Carlo population generation.
"""
group_pop_seed(pop_seed::Integer, pair_id::Integer, group::Integer)::UInt64 =
    _splitmix64_mix(UInt64(pop_seed), UInt64(pair_id), UInt64(group))

"""
Compute a deterministic 64-bit seed per `(cell_id, sim)` for simulation replications.
"""
cell_sim_seed(base_seed::Integer, cell_id::Integer, sim::Integer)::UInt64 =
    _splitmix64_mix(UInt64(base_seed), UInt64(cell_id), UInt64(sim))

# ==============================================================================
# Pre-Generated Monte Carlo Quantile-Bin Population Store
# ==============================================================================

"""
Read-only realised threshold profile for one group (`K = 50` employees plus `1` mean-threshold manager).
"""
struct RealisedGroupProfile
    pair_id::Int
    pair_label::String
    group::Int
    shape::Symbol
    x_emp::Vector{Float64}
    x_mgr::Float64
    bin_draw_counts::Vector{Int}
end

"""
Read-only realised threshold profile for one canonical two-group pair (`102` agents total).
Layout in `x_all` is fixed: indices `1:K` are Group 1 employees, `K + 1` is Group 1 manager,
`(K + 2):(2K + 1)` are Group 2 employees, and `2K + 2` is Group 2 manager.
"""
struct RealisedPairProfile
    pair_id::Int
    pair_label::String
    pair::Tuple{Symbol, Symbol}
    g1::RealisedGroupProfile
    g2::RealisedGroupProfile
    x_all::Vector{Float64}
end

"""
Read-only store of pre-generated realised thresholds across all 15 canonical unordered pairs
(30 independent group realisations total). Shared across threads without mutation.
"""
struct RealisedPopulationStore
    pop_seed::UInt64
    mc_draws::Int
    N::Int
    G::Int
    b::Float64
    d::Float64
    by_pair_id::Vector{RealisedPairProfile}
end

"""
Generate one realised group threshold profile via Monte Carlo quantile-bin averaging.

Draws `mc_draws` (`500_000`) independent unbinned samples from `(d - b) * Beta(alpha, beta)`,
assigns each draw to its theoretical equal-probability quantile interval `(a_{r-1}, a_r]`
for `r = 1..K`, asserts that every bin is non-empty, sets employee threshold `x_emp[r]` to
the sample mean of draws in bin `r`, and sets the dedicated manager threshold `x_mgr = mean(x_emp)`.
"""
function generate_realised_group(
    pair_id::Int,
    pair_lbl::String,
    group::Int,
    shape::Symbol,
    K::Int,
    b::Float64,
    d::Float64,
    mc_draws::Int,
    seed::UInt64,
)
    K >= 1 || throw(ArgumentError("Need K >= 1; got $K"))
    d > b || throw(ArgumentError("Need d > b; got b=$b, d=$d"))
    mc_draws >= K || throw(ArgumentError("Need mc_draws >= K; got $mc_draws"))

    span = d - b
    dist = beta_distribution(shape)

    # Precompute upper edges a_r = (d - b) * Q(r / K) for intervals (a_{r-1}, a_r].
    upper_edges = Vector{Float64}(undef, K)
    for r in 1:(K - 1)
        upper_edges[r] = span * quantile(dist, r / K)
    end
    upper_edges[K] = span

    bin_sums = zeros(Float64, K)
    bin_comps = zeros(Float64, K)  # Kahan summation compensation
    bin_counts = zeros(Int, K)

    rng = Xoshiro(seed)
    @inbounds for _ in 1:mc_draws
        x = span * rand(rng, dist)
        r = searchsortedfirst(upper_edges, x)
        if r > K
            r = K
        end
        # Kahan compensated addition for accurate sample bin means over ~10,000 draws.
        y = x - bin_comps[r]
        t = bin_sums[r] + y
        bin_comps[r] = (t - bin_sums[r]) - y
        bin_sums[r] = t
        bin_counts[r] += 1
    end

    @inbounds for r in 1:K
        bin_counts[r] > 0 || error(
            "Empty quantile bin r=$r for pair=$pair_lbl group=$group shape=$shape (mc_draws=$mc_draws)"
        )
    end

    x_emp = Vector{Float64}(undef, K)
    @inbounds for r in 1:K
        x_emp[r] = bin_sums[r] / bin_counts[r]
    end
    x_mgr = sum(x_emp) / K

    min_allowed = MIN_SQ_STABILITY_THRESHOLD * span
    minimum(x_emp) > min_allowed || error(
        "Realised min(x_emp)=$(minimum(x_emp)) fails stability bound > $min_allowed for $pair_lbl G$group ($shape)"
    )
    x_mgr > min_allowed || error(
        "Realised x_mgr=$x_mgr fails stability bound > $min_allowed for $pair_lbl G$group ($shape)"
    )

    return RealisedGroupProfile(pair_id, pair_lbl, group, shape, x_emp, x_mgr, bin_counts)
end

function _build_pair_profile(
    pair_id::Int,
    pair::Tuple{Symbol, Symbol},
    g1::RealisedGroupProfile,
    g2::RealisedGroupProfile,
)
    K1 = length(g1.x_emp)
    K2 = length(g2.x_emp)
    x_all = Vector{Float64}(undef, K1 + K2 + 2)
    @inbounds begin
        for k in 1:K1
            x_all[k] = g1.x_emp[k]
        end
        x_all[K1 + 1] = g1.x_mgr
        for k in 1:K2
            x_all[K1 + 1 + k] = g2.x_emp[k]
        end
        x_all[K1 + K2 + 2] = g2.x_mgr
    end
    return RealisedPairProfile(pair_id, pair_label(pair; style = :hyphen), pair, g1, g2, x_all)
end

"""
Generate all 30 independent group realisations across all 15 canonical unordered pairs.
"""
function generate_realised_populations(
    cfg::SimGridConfig = SimGridConfig();
    pop_seed::UInt64 = cfg.pop_seed,
    mc_draws::Int = cfg.mc_draws,
)
    cfg.G == 2 || throw(ArgumentError("Current generator targets G = 2; got G = $(cfg.G)"))
    cfg.N % cfg.G == 0 || throw(ArgumentError("Need N divisible by G; got N=$(cfg.N), G=$(cfg.G)"))
    K = div(cfg.N, cfg.G)
    canonical_pairs = all_group_pairs(; include_self = true)

    by_pair_id = Vector{RealisedPairProfile}(undef, length(canonical_pairs))
    for (pid, pair) in enumerate(canonical_pairs)
        plab = pair_label(pair; style = :hyphen)
        s1 = group_pop_seed(pop_seed, pid, 1)
        s2 = group_pop_seed(pop_seed, pid, 2)
        g1 = generate_realised_group(pid, plab, 1, pair[1], K, cfg.b, cfg.d, mc_draws, s1)
        g2 = generate_realised_group(pid, plab, 2, pair[2], K, cfg.b, cfg.d, mc_draws, s2)
        by_pair_id[pid] = _build_pair_profile(pid, pair, g1, g2)
    end

    return RealisedPopulationStore(pop_seed, mc_draws, cfg.N, cfg.G, cfg.b, cfg.d, by_pair_id)
end

"""
Convert a `RealisedPopulationStore` into the tidy 1,530-row `DataFrame` with columns
`pair_id`, `pair_label`, `group`, `shape`, `agent_role`, `bin_id`, `x_i`, `bin_draw_count`.
"""
function realised_populations_dataframe(store::RealisedPopulationStore)
    n_pairs = length(store.by_pair_id)
    K = div(store.N, store.G)
    total_rows = n_pairs * store.G * (K + 1)

    pair_id_col = Vector{Int}(undef, total_rows)
    pair_label_col = Vector{String}(undef, total_rows)
    group_col = Vector{Int}(undef, total_rows)
    shape_col = Vector{String}(undef, total_rows)
    role_col = Vector{String}(undef, total_rows)
    bin_id_col = Vector{Union{Int, Missing}}(undef, total_rows)
    x_i_col = Vector{Float64}(undef, total_rows)
    count_col = Vector{Union{Int, Missing}}(undef, total_rows)

    pos = 0
    for pp in store.by_pair_id
        for gp in (pp.g1, pp.g2)
            shape_str = String(gp.shape)
            for r in 1:K
                pos += 1
                pair_id_col[pos] = gp.pair_id
                pair_label_col[pos] = gp.pair_label
                group_col[pos] = gp.group
                shape_col[pos] = shape_str
                role_col[pos] = "E"
                bin_id_col[pos] = r
                x_i_col[pos] = gp.x_emp[r]
                count_col[pos] = gp.bin_draw_counts[r]
            end
            pos += 1
            pair_id_col[pos] = gp.pair_id
            pair_label_col[pos] = gp.pair_label
            group_col[pos] = gp.group
            shape_col[pos] = shape_str
            role_col[pos] = "M"
            bin_id_col[pos] = missing
            x_i_col[pos] = gp.x_mgr
            count_col[pos] = missing
        end
    end

    return DataFrame(
        pair_id = pair_id_col,
        pair_label = pair_label_col,
        group = group_col,
        shape = shape_col,
        agent_role = role_col,
        bin_id = bin_id_col,
        x_i = x_i_col,
        bin_draw_count = count_col,
    )
end

"""
Save `store::RealisedPopulationStore` to `csv_path` (1,530 tidy rows) and write
seed/config provenance to `meta_path`.
"""
function save_realised_populations_csv(
    csv_path::AbstractString,
    meta_path::AbstractString,
    store::RealisedPopulationStore,
)
    df = realised_populations_dataframe(store)
    mkpath(dirname(abspath(csv_path)))
    mkpath(dirname(abspath(meta_path)))
    CSV.write(csv_path, df)

    meta_df = DataFrame(
        pop_seed = [string(store.pop_seed)],
        mc_draws = [store.mc_draws],
        N = [store.N],
        G = [store.G],
        b = [store.b],
        d = [store.d],
        regime = [String(ACTIVE_BETA_REGIME)],
        shapes_signature = [shapes_signature()],
        n_pairs = [length(store.by_pair_id)],
        n_rows = [nrow(df)],
    )
    CSV.write(meta_path, meta_df)
    return csv_path
end

function _metadata_matches_config(meta_path::AbstractString, cfg::SimGridConfig)
    isfile(meta_path) || return false
    meta_df = CSV.read(meta_path, DataFrame; types = Dict(:pop_seed => String))
    nrow(meta_df) == 1 || return false
    row = meta_df[1, :]
    return row.pop_seed == string(cfg.pop_seed) &&
           Int(row.mc_draws) == cfg.mc_draws &&
           Int(row.N) == cfg.N &&
           Int(row.G) == cfg.G &&
           Float64(row.b) == cfg.b &&
           Float64(row.d) == cfg.d &&
           String(row.regime) == String(ACTIVE_BETA_REGIME) &&
           String(row.shapes_signature) == shapes_signature() &&
           Int(row.n_pairs) == length(all_group_pairs(; include_self = true))
end

"""
Load and validate a `RealisedPopulationStore` from `csv_path` and `meta_path`.
"""
function load_realised_populations_csv(
    csv_path::AbstractString,
    meta_path::AbstractString,
)
    isfile(csv_path) || throw(ArgumentError("Missing realised_xi CSV file: $csv_path"))
    isfile(meta_path) || throw(ArgumentError("Missing realised_xi metadata CSV file: $meta_path"))

    meta_df = CSV.read(meta_path, DataFrame; types = Dict(:pop_seed => String))
    nrow(meta_df) == 1 || error("Expected 1 row in metadata CSV; got $(nrow(meta_df))")
    mrow = meta_df[1, :]
    pop_seed = parse(UInt64, mrow.pop_seed)
    mc_draws = Int(mrow.mc_draws)
    N = Int(mrow.N)
    G = Int(mrow.G)
    b = Float64(mrow.b)
    d = Float64(mrow.d)
    span = d - b
    K = div(N, G)
    canonical_pairs = all_group_pairs(; include_self = true)

    df = CSV.read(
        csv_path,
        DataFrame;
        types = Dict(
            :pair_id => Int,
            :pair_label => String,
            :group => Int,
            :shape => String,
            :agent_role => String,
            :bin_id => Union{Int, Missing},
            :x_i => Float64,
            :bin_draw_count => Union{Int, Missing},
        ),
    )

    expected_rows = length(canonical_pairs) * G * (K + 1)
    nrow(df) == expected_rows || error(
        "Expected $expected_rows rows in $csv_path; got $(nrow(df))"
    )

    by_pair_id = Vector{RealisedPairProfile}(undef, length(canonical_pairs))
    min_allowed = MIN_SQ_STABILITY_THRESHOLD * span

    for (pid, pair) in enumerate(canonical_pairs)
        plab = pair_label(pair; style = :hyphen)
        groups = Vector{RealisedGroupProfile}(undef, G)
        for g in 1:G
            sub = filter(r -> r.pair_id == pid && r.group == g, df)
            nrow(sub) == K + 1 || error("Expected $(K + 1) rows for pair $plab group $g; got $(nrow(sub))")

            emps = filter(r -> r.agent_role == "E", sub)
            mgrs = filter(r -> r.agent_role == "M", sub)
            nrow(emps) == K || error("Expected $K employees for pair $plab group $g; got $(nrow(emps))")
            nrow(mgrs) == 1 || error("Expected 1 manager for pair $plab group $g; got $(nrow(mgrs))")

            sort!(emps, :bin_id)
            emps.bin_id == collect(1:K) || error("Invalid bin_id sequence for pair $plab group $g")

            shape_sym = Symbol(emps.shape[1])
            shape_sym === pair[g] || error("Shape mismatch for pair $plab group $g: expected $(pair[g]), got $shape_sym")
            all(==(emps.shape[1]), sub.shape) || error("Inconsistent shape labels in pair $plab group $g")
            all(==(plab), sub.pair_label) || error("Inconsistent pair_label in pair $plab group $g")

            x_emp = Float64.(emps.x_i)
            x_mgr = Float64(mgrs.x_i[1])
            counts = Int.(emps.bin_draw_count)

            sum(counts) == mc_draws || error("Bin draw count sum mismatch for $plab G$g")
            all(>(0), counts) || error("Empty bin draw count in $plab G$g")
            abs(x_mgr - sum(x_emp) / K) < 1e-14 || error("Manager threshold mismatch in $plab G$g")
            minimum(x_emp) > min_allowed || error("min(x_emp) violates stability bound in $plab G$g")
            x_mgr > min_allowed || error("x_mgr violates stability bound in $plab G$g")

            groups[g] = RealisedGroupProfile(pid, plab, g, shape_sym, x_emp, x_mgr, counts)
        end
        by_pair_id[pid] = _build_pair_profile(pid, pair, groups[1], groups[2])
    end

    return RealisedPopulationStore(pop_seed, mc_draws, N, G, b, d, by_pair_id)
end

"""
Load the pre-generated `RealisedPopulationStore` if `cfg.realised_xi_path` and
`cfg.realised_xi_meta_path` exist with matching seed and configuration; otherwise generate,
validate, and save both files first.
"""
function load_or_generate_realised_populations(
    cfg::SimGridConfig;
    force_regen::Bool = false,
)
    if !force_regen && isfile(cfg.realised_xi_path) && _metadata_matches_config(cfg.realised_xi_meta_path, cfg)
        store = load_realised_populations_csv(cfg.realised_xi_path, cfg.realised_xi_meta_path)
        return (store = store, regenerated = false)
    end
    store = generate_realised_populations(cfg)
    save_realised_populations_csv(cfg.realised_xi_path, cfg.realised_xi_meta_path, store)
    return (store = store, regenerated = true)
end

# ==============================================================================
# Mutable Agent Population, Summary Table, and Thread-Local Workspace
# ==============================================================================

"""
Mutable agent population state with fixed layout:
Group 1 employees `1:K`, Group 1 manager `K + 1`, Group 2 employees `(K + 2):(2K + 1)`,
Group 2 manager `2K + 2`.
"""
mutable struct AgentPopulation
    id::Vector{Int}
    x_i::Vector{Float64}
    group::Vector{Int}
    respond::Vector{Int}
    expSQ::Vector{Float64}
    expAlt::Vector{Float64}
    choice::Vector{Int}
    payoff::Vector{Float64}
    role::Vector{Symbol}
    q::Vector{Float64}
    group_employees::Vector{Vector{Int}}
    group_managers::Vector{Int}
    employee_indices::Vector{Int}
    manager_indices::Vector{Int}
end

"""
Preallocated summary storage for one trajectory across `t = 0:t_max` (when `include_t0 = true`).
"""
struct SummaryTable
    t_max::Int
    G::Int
    include_t0::Bool
    n_steps::Int
    freq_choice_sq::Matrix{Int}
    freq_choice_alt::Matrix{Int}
    avg_payoff_sq::Matrix{Float64}
    avg_payoff_alt::Matrix{Float64}
    gini_coefficient::Matrix{Float64}
    manager_choice::Matrix{Int}
    freq_coord_sq_total::Vector{Int}
    freq_coord_alt_total::Vector{Int}
end

@inline _summary_row(st::SummaryTable, t::Int) = st.include_t0 ? (t + 1) : t

"""
Create an empty `SummaryTable` for `t_max` post-intervention periods and `G` groups.
"""
function initialize_summary_table(t_max::Int, G::Int; include_t0::Bool = true)
    n_steps = include_t0 ? (t_max + 1) : t_max
    return SummaryTable(
        t_max,
        G,
        include_t0,
        n_steps,
        zeros(Int, n_steps, G),
        zeros(Int, n_steps, G),
        fill(NaN, n_steps, G),
        fill(NaN, n_steps, G),
        fill(NaN, n_steps, G),
        zeros(Int, n_steps, G),
        zeros(Int, n_steps),
        zeros(Int, n_steps),
    )
end

"""
Reset all entries of `st::SummaryTable` in-place for reuse across simulations.
"""
function reset_summary_table!(st::SummaryTable)
    fill!(st.freq_choice_sq, 0)
    fill!(st.freq_choice_alt, 0)
    fill!(st.avg_payoff_sq, NaN)
    fill!(st.avg_payoff_alt, NaN)
    fill!(st.gini_coefficient, NaN)
    fill!(st.manager_choice, 0)
    fill!(st.freq_coord_sq_total, 0)
    fill!(st.freq_coord_alt_total, 0)
    return st
end

function _empty_population_shell(N::Int, G::Int)
    G == 2 || throw(ArgumentError("Current layout targets G = 2; got G = $G"))
    N % G == 0 || throw(ArgumentError("Need N divisible by G; got N=$N, G=$G"))
    K = div(N, G)
    total = N + G

    id = collect(1:total)
    x_i = zeros(Float64, total)
    group = Vector{Int}(undef, total)
    role = fill(:E, total)

    g1_emps = collect(1:K)
    g1_mgr = K + 1
    g2_emps = collect((K + 2):(2K + 1))
    g2_mgr = 2K + 2

    group[1:(K + 1)] .= 1
    group[(K + 2):total] .= 2
    role[g1_mgr] = :M
    role[g2_mgr] = :M

    group_employees = [g1_emps, g2_emps]
    group_managers = [g1_mgr, g2_mgr]
    employee_indices = vcat(g1_emps, g2_emps)
    manager_indices = [g1_mgr, g2_mgr]

    return AgentPopulation(
        id,
        x_i,
        group,
        zeros(Int, total),
        zeros(Float64, total),
        zeros(Float64, total),
        zeros(Int, total),
        zeros(Float64, total),
        role,
        zeros(Float64, total),
        group_employees,
        group_managers,
        employee_indices,
        manager_indices,
    )
end

"""
Initialize a two-group all-SQ population (`t = 0`) by copying read-only thresholds
from `pair_profile::RealisedPairProfile`.
"""
function initialize_agents(
    params::SimParams,
    pair_profile::RealisedPairProfile,
)
    total = params.N + params.G
    length(pair_profile.x_all) == total ||
        throw(ArgumentError("Threshold vector length mismatch: expected $total, got $(length(pair_profile.x_all))"))
    pop = _empty_population_shell(params.N, params.G)
    copyto!(pop.x_i, pair_profile.x_all)
    return pop
end

"""
Reset `pop::AgentPopulation` in-place to the all-SQ `t = 0` baseline using read-only thresholds
from `pair_profile::RealisedPairProfile` with zero heap allocations.
"""
function reinitialize_agents!(
    pop::AgentPopulation,
    params::SimParams,
    pair_profile::RealisedPairProfile,
)
    total = params.N + params.G
    length(pop.id) == total || throw(ArgumentError("Population length mismatch: expected $total, got $(length(pop.id))"))
    length(pair_profile.x_all) == total ||
        throw(ArgumentError("Threshold vector length mismatch: expected $total, got $(length(pair_profile.x_all))"))

    copyto!(pop.x_i, pair_profile.x_all)
    fill!(pop.respond, 0)
    fill!(pop.expSQ, 0.0)
    fill!(pop.expAlt, 0.0)
    fill!(pop.choice, 0)
    fill!(pop.payoff, 0.0)
    fill!(pop.q, 0.0)
    return pop
end

"""
Preallocated thread-local workspace for allocation-free simulation trajectories.
"""
mutable struct SimulationWorkspace
    rng::Xoshiro
    pop::AgentPopulation
    summary::SummaryTable
    group_emp_sums::Vector{Int}
    group_emp_counts::Vector{Int}
    mgr_perm::Vector{Int}
    emp_perms::Vector{Vector{Int}}
    used_pairs::Vector{Vector{Bool}}
    outgroup_buf::Vector{Int}
    avail_buf::Vector{Int}
    sample_pool::Vector{Int}
    intervention_buf::Vector{Int}
    gini_buf::Vector{Float64}
end

function SimulationWorkspace(
    N::Int,
    G::Int,
    t_max::Int;
    include_t0::Bool = true,
    seed::UInt64 = UInt64(1),
)
    rng = Xoshiro(seed)
    pop = _empty_population_shell(N, G)
    st = initialize_summary_table(t_max, G; include_t0 = include_t0)

    total = N + G
    emp_perms = [Vector{Int}(undef, length(pop.group_employees[g])) for g in 1:G]
    used_pairs = [Vector{Bool}(undef, div(length(pop.group_employees[g]), 2)) for g in 1:G]
    max_pairs = maximum(length, used_pairs; init = 0)

    return SimulationWorkspace(
        rng,
        pop,
        st,
        zeros(Int, G),
        zeros(Int, G),
        zeros(Int, G),
        emp_perms,
        used_pairs,
        zeros(Int, max(G - 1, 0)),
        zeros(Int, max_pairs),
        zeros(Int, total),
        zeros(Int, total),
        zeros(Float64, total),
    )
end

# ==============================================================================
# Core ABM Game Mechanics
# ==============================================================================

function _sample_choice_mean(
    choice::Vector{Int},
    pool::AbstractVector{Int},
    n_pool::Int,
    k::Int,
    work_buf::Vector{Int},
    rng::AbstractRNG,
)
    n_pool == 0 && return 0.0
    if k >= n_pool
        s = 0
        @inbounds for j in 1:n_pool
            s += choice[pool[j]]
        end
        return s / n_pool
    end
    @inbounds for j in 1:n_pool
        work_buf[j] = pool[j]
    end
    s = 0
    @inbounds for j in 1:k
        r = rand(rng, j:n_pool)
        tmp = work_buf[j]
        work_buf[j] = work_buf[r]
        work_buf[r] = tmp
        s += choice[work_buf[j]]
    end
    return s / k
end

"""
Update manager beliefs `q` from ingroup employees (weight `1 - wM_M`) and outgroup managers
(weight `wM_M`), with zero weight on outgroup employees.
"""
function update_manager_beliefs!(
    pop::AgentPopulation,
    params::SimParams;
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    work_buf = ws === nothing ? nothing : ws.sample_pool
    @inbounds for m_idx in pop.manager_indices
        g = pop.group[m_idx]
        in_emps = pop.group_employees[g]
        n_in = length(in_emps)
        if n_in == 0
            emp_mean_in = 0.0
        elseif params.n_M >= n_in
            s = 0
            for idx in in_emps
                s += pop.choice[idx]
            end
            emp_mean_in = s / n_in
        else
            buf = work_buf === nothing ? Vector{Int}(undef, n_in) : work_buf
            emp_mean_in = _sample_choice_mean(pop.choice, in_emps, n_in, params.n_M, buf, rng)
        end

        out_sum = 0
        out_cnt = 0
        for g2 in 1:params.G
            g2 == g && continue
            out_sum += pop.choice[pop.group_managers[g2]]
            out_cnt += 1
        end
        mgr_mean_out = out_cnt > 0 ? (out_sum / out_cnt) : 0.0

        pop.q[m_idx] = (1.0 - params.wM_M) * emp_mean_in + params.wM_M * mgr_mean_out
    end
    return pop
end

"""
Update employee beliefs `q` from ingroup peers (excluding self, weight `wE_inE`), ingroup
manager (weight `1 - wE_inE`), outgroup peers (weight `wE_outE = 1.0`), and outgroup managers
(weight `1 - wE_outE = 0.0`), combined via `probOut`.
"""
function update_employee_beliefs!(
    pop::AgentPopulation,
    params::SimParams;
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    group_emp_sums = ws === nothing ? Vector{Int}(undef, params.G) : ws.group_emp_sums
    group_emp_counts = ws === nothing ? Vector{Int}(undef, params.G) : ws.group_emp_counts
    work_buf = ws === nothing ? nothing : ws.sample_pool

    @inbounds for g in 1:params.G
        emps = pop.group_employees[g]
        s = 0
        for idx in emps
            s += pop.choice[idx]
        end
        group_emp_sums[g] = s
        group_emp_counts[g] = length(emps)
    end

    @inbounds for i in pop.employee_indices
        g = pop.group[i]
        n_in_peers = group_emp_counts[g] - 1

        if n_in_peers <= 0
            emp_mean_in = 0.0
        elseif params.n_E_in >= n_in_peers
            emp_mean_in = (group_emp_sums[g] - pop.choice[i]) / n_in_peers
        else
            buf = work_buf === nothing ? Vector{Int}(undef, n_in_peers) : work_buf
            pos = 0
            for idx in pop.group_employees[g]
                idx == i && continue
                pos += 1
                buf[pos] = idx
            end
            s_in = 0
            for j in 1:params.n_E_in
                r = rand(rng, j:n_in_peers)
                tmp = buf[j]
                buf[j] = buf[r]
                buf[r] = tmp
                s_in += pop.choice[buf[j]]
            end
            emp_mean_in = s_in / params.n_E_in
        end

        mgr_choice_in = Float64(pop.choice[pop.group_managers[g]])
        q_in = params.wE_inE * emp_mean_in + (1.0 - params.wE_inE) * mgr_choice_in

        out_emp_sum = 0
        out_emp_cnt = 0
        out_mgr_sum = 0
        out_mgr_cnt = 0

        for g2 in 1:params.G
            g2 == g && continue
            n_out = group_emp_counts[g2]
            if n_out > 0
                if params.n_E_out >= n_out
                    out_emp_sum += group_emp_sums[g2]
                    out_emp_cnt += n_out
                else
                    out_emps = pop.group_employees[g2]
                    buf = work_buf === nothing ? Vector{Int}(undef, n_out) : work_buf
                    for j in 1:n_out
                        buf[j] = out_emps[j]
                    end
                    for j in 1:params.n_E_out
                        r = rand(rng, j:n_out)
                        tmp = buf[j]
                        buf[j] = buf[r]
                        buf[r] = tmp
                        out_emp_sum += pop.choice[buf[j]]
                    end
                    out_emp_cnt += params.n_E_out
                end
            end
            out_mgr_sum += pop.choice[pop.group_managers[g2]]
            out_mgr_cnt += 1
        end

        emp_mean_out = out_emp_cnt > 0 ? (out_emp_sum / out_emp_cnt) : 0.0
        mgr_mean_out = out_mgr_cnt > 0 ? (out_mgr_sum / out_mgr_cnt) : 0.0
        q_out = params.wE_outE * emp_mean_out + (1.0 - params.wE_outE) * mgr_mean_out

        pop.q[i] = (1.0 - params.probOut) * q_in + params.probOut * q_out
    end
    return pop
end

"""
Manager expected payoff evaluation, deterministic best-response choice (`expAlt >= expSQ`),
and pairwise manager coordination payoffs. Responders (`respond == 1`) receive `h_payoff`.
"""
function manager_coordination!(
    pop::AgentPopulation,
    params::SimParams;
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    mgrs = pop.manager_indices
    n_mgrs = length(mgrs)
    if n_mgrs >= 2
        shuffled = ws === nothing ? Vector{Int}(undef, n_mgrs) : ws.mgr_perm
        @inbounds for k in 1:n_mgrs
            shuffled[k] = mgrs[k]
        end
        shuffle!(rng, shuffled)
        half = div(n_mgrs, 2)

        @inbounds for k in 1:n_mgrs
            m = shuffled[k]
            if pop.respond[m] == 1
                pop.expSQ[m] = params.g_payoff
                pop.expAlt[m] = params.h_payoff
            else
                q_m = pop.q[m]
                x_m = pop.x_i[m]
                pop.expSQ[m] = (1.0 - q_m) * (params.a + x_m) + q_m * (params.b + x_m)
                pop.expAlt[m] = (1.0 - q_m) * params.a + q_m * params.d
            end
            pop.choice[m] = pop.expAlt[m] >= pop.expSQ[m] ? 1 : 0
        end

        @inbounds for k in 1:half
            p1 = shuffled[k]
            p2 = shuffled[half + k]
            c1 = pop.choice[p1]
            c2 = pop.choice[p2]
            if c1 == 0 && c2 == 0
                pop.payoff[p1] = params.a + pop.x_i[p1]
                pop.payoff[p2] = params.a + pop.x_i[p2]
            elseif c1 == 1 && c2 == 1
                pop.payoff[p1] = params.d
                pop.payoff[p2] = params.d
            elseif c1 == 0 && c2 == 1
                pop.payoff[p1] = params.b + pop.x_i[p1]
                pop.payoff[p2] = params.a
            else
                pop.payoff[p1] = params.a
                pop.payoff[p2] = params.b + pop.x_i[p2]
            end
        end
    end

    @inbounds for i in eachindex(pop.respond)
        if pop.respond[i] == 1
            pop.payoff[i] = params.h_payoff
        end
    end
    return pop
end

"""
Employee expected payoff evaluation and choice rule.
Under the authoritative fixed `choice_lambda = Inf`, applies deterministic best response
`expAlt >= expSQ`. Responders (`respond == 1`) receive `expSQ = g_payoff`, `expAlt = h_payoff`.
"""
function belief_to_choice!(
    pop::AgentPopulation,
    params::SimParams;
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    det = isinf(params.choice_lambda)
    @inbounds for i in pop.employee_indices
        if pop.respond[i] == 1
            pop.expSQ[i] = params.g_payoff
            pop.expAlt[i] = params.h_payoff
        else
            q_i = pop.q[i]
            x_i = pop.x_i[i]
            pop.expSQ[i] = (1.0 - q_i) * (params.a + x_i) + q_i * (params.b + x_i)
            pop.expAlt[i] = (1.0 - q_i) * params.a + q_i * params.d
        end

        if det
            pop.choice[i] = pop.expAlt[i] >= pop.expSQ[i] ? 1 : 0
        else
            diffU = pop.expAlt[i] - pop.expSQ[i]
            p_alt = 1.0 / (1.0 + exp(-params.choice_lambda * diffU))
            pop.choice[i] = rand(rng) < p_alt ? 1 : 0
        end
    end
    return pop
end

@inline function _assign_pair_payoff!(
    pop::AgentPopulation,
    p1::Int,
    p2::Int,
    params::SimParams,
)
    @inbounds begin
        c1 = pop.choice[p1]
        c2 = pop.choice[p2]
        if c1 == 0 && c2 == 0
            pop.payoff[p1] = params.a + pop.x_i[p1]
            pop.payoff[p2] = params.a + pop.x_i[p2]
            return (1, 0)
        elseif c1 == 1 && c2 == 1
            pop.payoff[p1] = params.d
            pop.payoff[p2] = params.d
            return (0, 1)
        elseif c1 == 0 && c2 == 1
            pop.payoff[p1] = params.b + pop.x_i[p1]
            pop.payoff[p2] = params.a
            return (0, 0)
        else
            pop.payoff[p1] = params.a
            pop.payoff[p2] = params.b + pop.x_i[p2]
            return (0, 0)
        end
    end
end

"""
Pair employees within and across groups with probability `probOut` and compute coordination
payoffs. Every responder (`respond == 1`) is assigned payoff `h_payoff`.
"""
function employee_coordination!(
    pop::AgentPopulation,
    params::SimParams;
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    freq_coord_sq_total = 0
    freq_coord_alt_total = 0
    n_within_games = 0
    n_cross_games = 0

    G = params.G
    if ws === nothing
        emp_perms = [copy(pop.group_employees[g]) for g in 1:G]
        used_pairs = Vector{Vector{Bool}}(undef, G)
        max_pairs = 0
        for g in 1:G
            n_emp = length(emp_perms[g])
            n_emp % 2 == 0 || throw(ArgumentError("Group $g has odd number of employees ($n_emp)."))
            n_pairs = div(n_emp, 2)
            max_pairs = max(max_pairs, n_pairs)
            used_pairs[g] = fill(false, n_pairs)
        end
        outgroup_buf = Vector{Int}(undef, max(G - 1, 0))
        avail_buf = Vector{Int}(undef, max_pairs)
    else
        emp_perms = ws.emp_perms
        used_pairs = ws.used_pairs
        outgroup_buf = ws.outgroup_buf
        avail_buf = ws.avail_buf
        @inbounds for g in 1:G
            emps = pop.group_employees[g]
            n_emp = length(emps)
            n_emp % 2 == 0 || throw(ArgumentError("Group $g has odd number of employees ($n_emp)."))
            perm = emp_perms[g]
            for k in 1:n_emp
                perm[k] = emps[k]
            end
            fill!(used_pairs[g], false)
        end
    end

    for g in 1:G
        shuffle!(rng, emp_perms[g])
    end

    @inbounds for g in 1:G
        perm_g = emp_perms[g]
        used_g = used_pairs[g]
        n_pairs = length(used_g)
        for p_idx in 1:n_pairs
            used_g[p_idx] && continue
            p1_a = perm_g[2 * p_idx - 1]
            p1_b = perm_g[2 * p_idx]
            matched = false

            if rand(rng) < params.probOut
                pos = 0
                for og in 1:G
                    og == g && continue
                    pos += 1
                    outgroup_buf[pos] = og
                end
                shuffle!(rng, outgroup_buf)

                for k in 1:length(outgroup_buf)
                    og = outgroup_buf[k]
                    used_og = used_pairs[og]
                    n_avail = 0
                    for j in 1:length(used_og)
                        if !used_og[j]
                            n_avail += 1
                            avail_buf[n_avail] = j
                        end
                    end
                    if n_avail > 0
                        chosen_j = avail_buf[rand(rng, 1:n_avail)]
                        perm_og = emp_perms[og]
                        p2_a = perm_og[2 * chosen_j - 1]
                        p2_b = perm_og[2 * chosen_j]

                        sq1, alt1 = _assign_pair_payoff!(pop, p1_a, p2_a, params)
                        sq2, alt2 = _assign_pair_payoff!(pop, p1_b, p2_b, params)
                        freq_coord_sq_total += sq1 + sq2
                        freq_coord_alt_total += alt1 + alt2
                        n_cross_games += 2

                        used_g[p_idx] = true
                        used_og[chosen_j] = true
                        matched = true
                        break
                    end
                end
            end

            if !matched
                sq1, alt1 = _assign_pair_payoff!(pop, p1_a, p1_b, params)
                freq_coord_sq_total += sq1
                freq_coord_alt_total += alt1
                n_within_games += 1
                used_g[p_idx] = true
            end
        end
    end

    @inbounds for g in 1:G
        for flag in used_pairs[g]
            flag || error("employee_coordination!: at least one employee pair was not assigned to a game.")
        end
    end

    @inbounds for i in eachindex(pop.respond)
        if pop.respond[i] == 1
            pop.payoff[i] = params.h_payoff
        end
    end

    return (
        freq_coord_sq_total = freq_coord_sq_total,
        freq_coord_alt_total = freq_coord_alt_total,
        n_within_games = n_within_games,
        n_cross_games = n_cross_games,
    )
end

function _insertion_sort_by_xi!(
    buf::Vector{Int},
    n::Int,
    x_i::Vector{Float64},
    rev::Bool,
)
    @inbounds for i in 2:n
        idx = buf[i]
        key = x_i[idx]
        j = i - 1
        if rev
            while j >= 1 && x_i[buf[j]] < key
                buf[j + 1] = buf[j]
                j -= 1
            end
        else
            while j >= 1 && x_i[buf[j]] > key
                buf[j + 1] = buf[j]
                j -= 1
            end
        end
        buf[j + 1] = idx
    end
    return buf
end

"""
Apply an intervention to targeted managers or employees (`:M`, `:E_Amenable`, `:E_Resistant`,
`:E_Random`). When `phi == 0.0`, zero agents are targeted across every `intervention_target`
including `:M`.
"""
function apply_intervention!(
    pop::AgentPopulation,
    params::SimParams;
    phi::Float64 = 1.0,
    intervention_target::Symbol = :M,
    target_success::Int = 1,
    target_scope::Symbol = :population,
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    (0.0 <= phi <= 1.0) || throw(ArgumentError("phi must lie in [0, 1]; got $phi"))
    (intervention_target === :M || intervention_target === :E_Amenable ||
     intervention_target === :E_Resistant || intervention_target === :E_Random) ||
        throw(ArgumentError("Unknown intervention_target: $intervention_target"))
    (target_scope === :population || target_scope === :group) ||
        throw(ArgumentError("Unknown target_scope: $target_scope"))
    (target_success == 0 || target_success == 1) ||
        throw(ArgumentError("Invalid target_success: $target_success"))

    # Guard phi == 0.0 so zero agents are targeted across all targets including :M.
    phi == 0.0 && return pop

    targeted_buf = ws === nothing ? Vector{Int}(undef, length(pop.id)) : ws.intervention_buf
    pool_buf = ws === nothing ? Vector{Int}(undef, length(pop.id)) : ws.sample_pool
    n_targeted = 0

    if intervention_target === :M
        @inbounds for idx in pop.manager_indices
            n_targeted += 1
            targeted_buf[n_targeted] = idx
        end
    else
        rev = intervention_target === :E_Resistant
        is_rand = intervention_target === :E_Random

        if target_scope === :population
            emps = pop.employee_indices
            n_emps = length(emps)
            num = floor(Int, n_emps * phi + 1e-12)
            if num > 0
                if is_rand
                    @inbounds for k in 1:n_emps
                        pool_buf[k] = emps[k]
                    end
                    @inbounds for j in 1:num
                        r = rand(rng, j:n_emps)
                        tmp = pool_buf[j]
                        pool_buf[j] = pool_buf[r]
                        pool_buf[r] = tmp
                        n_targeted += 1
                        targeted_buf[n_targeted] = pool_buf[j]
                    end
                else
                    @inbounds for k in 1:n_emps
                        pool_buf[k] = emps[k]
                    end
                    _insertion_sort_by_xi!(pool_buf, n_emps, pop.x_i, rev)
                    @inbounds for j in 1:num
                        n_targeted += 1
                        targeted_buf[n_targeted] = pool_buf[j]
                    end
                end
            end
        else
            for g in 1:params.G
                emps = pop.group_employees[g]
                n_emps = length(emps)
                num = floor(Int, n_emps * phi + 1e-12)
                if num > 0
                    if is_rand
                        @inbounds for k in 1:n_emps
                            pool_buf[k] = emps[k]
                        end
                        @inbounds for j in 1:num
                            r = rand(rng, j:n_emps)
                            tmp = pool_buf[j]
                            pool_buf[j] = pool_buf[r]
                            pool_buf[r] = tmp
                            n_targeted += 1
                            targeted_buf[n_targeted] = pool_buf[j]
                        end
                    else
                        @inbounds for k in 1:n_emps
                            pool_buf[k] = emps[k]
                        end
                        _insertion_sort_by_xi!(pool_buf, n_emps, pop.x_i, rev)
                        @inbounds for j in 1:num
                            n_targeted += 1
                            targeted_buf[n_targeted] = pool_buf[j]
                        end
                    end
                end
            end
        end
    end

    span = params.d - params.b
    @inbounds for k in 1:n_targeted
        idx = targeted_buf[k]
        if target_success == 1
            pop.respond[idx] = 1
        else
            pop.respond[idx] = rand(rng) <= (1.0 - pop.x_i[idx] / span) ? 1 : 0
        end
    end
    return pop
end

"""
Gini coefficient (`sum(2*i*sorted_x[i]) / (n * sum_x) - (n + 1) / n`), guarded against
empty vectors and zero sums (`sum_x == 0` returns `NaN`).
"""
function my_gini(x::AbstractVector{<:Real})
    n = length(x)
    n == 0 && return NaN
    sum_x = Float64(sum(x))
    (sum_x == 0.0 || isnan(sum_x)) && return NaN
    sorted_x = sort(x)
    num = 0.0
    @inbounds for i in 1:n
        num += 2.0 * i * Float64(sorted_x[i])
    end
    denom = n * sum_x
    return num / denom - (n + 1) / n
end

function _my_gini_inplace!(buf::Vector{Float64}, n::Int)
    n == 0 && return NaN
    sum_x = 0.0
    @inbounds for i in 1:n
        sum_x += buf[i]
    end
    (sum_x == 0.0 || isnan(sum_x)) && return NaN
    @inbounds for i in 2:n
        key = buf[i]
        j = i - 1
        while j >= 1 && buf[j] > key
            buf[j + 1] = buf[j]
            j -= 1
        end
        buf[j + 1] = key
    end
    num = 0.0
    @inbounds for i in 1:n
        num += 2.0 * i * buf[i]
    end
    denom = n * sum_x
    return num / denom - (n + 1) / n
end

"""
Record the pre-intervention `t = 0` all-SQ baseline into row 1 of `st::SummaryTable` without
consuming RNG draws.
"""
function record_initial_baseline!(
    st::SummaryTable,
    pop::AgentPopulation,
    params::SimParams;
    gini_buf::Union{Nothing, Vector{Float64}} = nothing,
)
    st.include_t0 || throw(ArgumentError("SummaryTable was created with include_t0 = false"))

    all_sq = true
    @inbounds for i in eachindex(pop.choice)
        if pop.choice[i] != 0 || pop.respond[i] != 0
            all_sq = false
            break
        end
    end

    if all_sq
        @inbounds for g in 1:st.G
            emps = pop.group_employees[g]
            n_emp = length(emps)
            gbuf = gini_buf === nothing ? Vector{Float64}(undef, n_emp) : gini_buf
            sum_pay = 0.0
            for k in 1:n_emp
                pay = params.a + pop.x_i[emps[k]]
                gbuf[k] = pay
                sum_pay += pay
            end
            st.freq_choice_sq[1, g] = n_emp
            st.freq_choice_alt[1, g] = 0
            st.avg_payoff_sq[1, g] = n_emp > 0 ? (sum_pay / n_emp) : NaN
            st.avg_payoff_alt[1, g] = NaN
            st.gini_coefficient[1, g] = _my_gini_inplace!(gbuf, n_emp)
            st.manager_choice[1, g] = 0
        end
        @inbounds begin
            st.freq_coord_sq_total[1] = div(length(pop.employee_indices), 2)
            st.freq_coord_alt_total[1] = 0
        end
    else
        @inbounds for g in 1:st.G
            emps = pop.group_employees[g]
            n_emp = length(emps)
            n_sq = 0
            n_alt = 0
            for k in 1:n_emp
                if pop.choice[emps[k]] == 0
                    n_sq += 1
                else
                    n_alt += 1
                end
            end
            st.freq_choice_sq[1, g] = n_sq
            st.freq_choice_alt[1, g] = n_alt
            st.avg_payoff_sq[1, g] = NaN
            st.avg_payoff_alt[1, g] = NaN
            st.gini_coefficient[1, g] = NaN
            st.manager_choice[1, g] = pop.choice[pop.group_managers[g]]
        end
        @inbounds begin
            st.freq_coord_sq_total[1] = 0
            st.freq_coord_alt_total[1] = 0
        end
    end
    return st
end

"""
Record period `t` summary statistics into `st::SummaryTable`.
"""
function record_summary_statistics!(
    st::SummaryTable,
    t::Int,
    pop::AgentPopulation,
    freq_coord_sq_total::Int,
    freq_coord_alt_total::Int;
    gini_buf::Union{Nothing, Vector{Float64}} = nothing,
)
    r = _summary_row(st, t)
    @inbounds for g in 1:st.G
        emps = pop.group_employees[g]
        n_emp = length(emps)
        n_sq = 0
        n_alt = 0
        sum_pay_sq = 0.0
        sum_pay_alt = 0.0
        gbuf = gini_buf === nothing ? Vector{Float64}(undef, n_emp) : gini_buf

        for k in 1:n_emp
            idx = emps[k]
            c = pop.choice[idx]
            p = pop.payoff[idx]
            gbuf[k] = p
            if c == 0
                n_sq += 1
                sum_pay_sq += p
            else
                n_alt += 1
                sum_pay_alt += p
            end
        end

        st.freq_choice_sq[r, g] = n_sq
        st.freq_choice_alt[r, g] = n_alt
        st.avg_payoff_sq[r, g] = n_sq > 0 ? (sum_pay_sq / n_sq) : NaN
        st.avg_payoff_alt[r, g] = n_alt > 0 ? (sum_pay_alt / n_alt) : NaN
        st.gini_coefficient[r, g] = _my_gini_inplace!(gbuf, n_emp)
        st.manager_choice[r, g] = pop.choice[pop.group_managers[g]]
    end

    @inbounds begin
        st.freq_coord_sq_total[r] = freq_coord_sq_total
        st.freq_coord_alt_total[r] = freq_coord_alt_total
    end
    return st
end

"""
Convert a single-run `SummaryTable` into a tidy `DataFrame` with R-compatible `missing` values.
"""
function summary_table_to_dataframe(st::SummaryTable)
    t_vals = st.include_t0 ? Int32.(0:st.t_max) : Int32.(1:st.t_max)
    df = DataFrame(t = t_vals)
    for g in 1:st.G
        df[!, Symbol("freq_choice_sq_group$g")] = Int32.(st.freq_choice_sq[:, g])
        df[!, Symbol("freq_choice_alt_group$g")] = Int32.(st.freq_choice_alt[:, g])
        df[!, Symbol("avg_payoff_sq_group$g")] = Union{Float64, Missing}[
            isnan(v) ? missing : v for v in @view st.avg_payoff_sq[:, g]
        ]
        df[!, Symbol("avg_payoff_alt_group$g")] = Union{Float64, Missing}[
            isnan(v) ? missing : v for v in @view st.avg_payoff_alt[:, g]
        ]
        df[!, Symbol("gini_coefficient_group$g")] = Union{Float64, Missing}[
            isnan(v) ? missing : v for v in @view st.gini_coefficient[:, g]
        ]
        df[!, Symbol("manager_choice_group$g")] = Int32.(st.manager_choice[:, g])
    end
    df[!, :freq_coord_sq_total] = Int32.(st.freq_coord_sq_total)
    df[!, :freq_coord_alt_total] = Int32.(st.freq_coord_alt_total)
    return df
end

"""
Advance the ABM by one period in exact sequence:
1. `update_manager_beliefs!`
2. `update_employee_beliefs!`
3. `manager_coordination!`
4. `belief_to_choice!`
5. `employee_coordination!` (when `compute_payoffs = true`)
"""
function step_simulation!(
    pop::AgentPopulation,
    params::SimParams;
    compute_payoffs::Bool = false,
    rng::AbstractRNG = Random.default_rng(),
    ws::Union{Nothing, SimulationWorkspace} = nothing,
)
    update_manager_beliefs!(pop, params; rng = rng, ws = ws)
    update_employee_beliefs!(pop, params; rng = rng, ws = ws)
    manager_coordination!(pop, params; rng = rng, ws = ws)
    belief_to_choice!(pop, params; rng = rng, ws = ws)
    if compute_payoffs
        return employee_coordination!(pop, params; rng = rng, ws = ws)
    end
    return nothing
end

"""
Run a single full trajectory of `cell.t_max` post-intervention periods inside `ws::SimulationWorkspace`,
reading pre-generated thresholds from `pair_profile::RealisedPairProfile`.
"""
function run_single_simulation!(
    ws::SimulationWorkspace,
    cell::GridCell,
    pair_profile::RealisedPairProfile;
    sim_seed::Union{Nothing, UInt64} = nothing,
)
    if sim_seed !== nothing
        Random.seed!(ws.rng, sim_seed)
    end
    reinitialize_agents!(ws.pop, cell.params, pair_profile)
    reset_summary_table!(ws.summary)
    if ws.summary.include_t0
        record_initial_baseline!(ws.summary, ws.pop, cell.params; gini_buf = ws.gini_buf)
    end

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
    return ws.summary
end

# ==============================================================================
# Multi-Threaded Grid Execution and Arrow/CSV Storage
# ==============================================================================

@inline function _welford_update!(
    means::Array{Float64, 3},
    m2s::Array{Float64, 3},
    counts::Array{Int32, 3},
    r::Int,
    m_idx::Int,
    c_idx::Int,
    val::Float64,
)
    isnan(val) && return nothing
    @inbounds begin
        cnt = counts[r, m_idx, c_idx] + Int32(1)
        counts[r, m_idx, c_idx] = cnt
        old_mean = means[r, m_idx, c_idx]
        delta = val - old_mean
        new_mean = old_mean + delta / cnt
        means[r, m_idx, c_idx] = new_mean
        m2s[r, m_idx, c_idx] += delta * (val - new_mean)
    end
    return nothing
end

function _accumulate_summary!(
    means::Array{Float64, 3},
    m2s::Array{Float64, 3},
    counts::Array{Int32, 3},
    c_idx::Int,
    st::SummaryTable,
)
    @inbounds for r in 1:st.n_steps
        _welford_update!(means, m2s, counts, r, METRIC_FREQ_SQ_G1, c_idx, Float64(st.freq_choice_sq[r, 1]))
        _welford_update!(means, m2s, counts, r, METRIC_FREQ_ALT_G1, c_idx, Float64(st.freq_choice_alt[r, 1]))
        _welford_update!(means, m2s, counts, r, METRIC_PAY_SQ_G1, c_idx, st.avg_payoff_sq[r, 1])
        _welford_update!(means, m2s, counts, r, METRIC_PAY_ALT_G1, c_idx, st.avg_payoff_alt[r, 1])
        _welford_update!(means, m2s, counts, r, METRIC_GINI_G1, c_idx, st.gini_coefficient[r, 1])
        _welford_update!(means, m2s, counts, r, METRIC_MGR_G1, c_idx, Float64(st.manager_choice[r, 1]))

        _welford_update!(means, m2s, counts, r, METRIC_FREQ_SQ_G2, c_idx, Float64(st.freq_choice_sq[r, 2]))
        _welford_update!(means, m2s, counts, r, METRIC_FREQ_ALT_G2, c_idx, Float64(st.freq_choice_alt[r, 2]))
        _welford_update!(means, m2s, counts, r, METRIC_PAY_SQ_G2, c_idx, st.avg_payoff_sq[r, 2])
        _welford_update!(means, m2s, counts, r, METRIC_PAY_ALT_G2, c_idx, st.avg_payoff_alt[r, 2])
        _welford_update!(means, m2s, counts, r, METRIC_GINI_G2, c_idx, st.gini_coefficient[r, 2])
        _welford_update!(means, m2s, counts, r, METRIC_MGR_G2, c_idx, Float64(st.manager_choice[r, 2]))

        _welford_update!(means, m2s, counts, r, METRIC_COORD_SQ_TOT, c_idx, Float64(st.freq_coord_sq_total[r]))
        _welford_update!(means, m2s, counts, r, METRIC_COORD_ALT_TOT, c_idx, Float64(st.freq_coord_alt_total[r]))
    end
    return nothing
end

"""
Reusable preallocated column buffer storing slim individual-run trajectories for one group pair.
"""
struct PairRunsBuffer
    cell_id::Vector{Int32}
    sim::Vector{Int16}
    t::Vector{Int16}
    freq_choice_alt_group1::Vector{Int16}
    freq_choice_alt_group2::Vector{Int16}
    manager_choice_group1::Vector{Int8}
    manager_choice_group2::Vector{Int8}
    freq_coord_sq_total::Vector{Int16}
    freq_coord_alt_total::Vector{Int16}
end

function PairRunsBuffer(capacity::Int)
    return PairRunsBuffer(
        Vector{Int32}(undef, capacity),
        Vector{Int16}(undef, capacity),
        Vector{Int16}(undef, capacity),
        Vector{Int16}(undef, capacity),
        Vector{Int16}(undef, capacity),
        Vector{Int8}(undef, capacity),
        Vector{Int8}(undef, capacity),
        Vector{Int16}(undef, capacity),
        Vector{Int16}(undef, capacity),
    )
end

@inline function _copy_sim_to_pair_buffer!(
    buf::PairRunsBuffer,
    local_c_idx::Int,
    sim::Int,
    n_sim::Int,
    cell_id::Int,
    st::SummaryTable,
)
    n_steps = st.n_steps
    base = ((local_c_idx - 1) * n_sim + (sim - 1)) * n_steps
    cid32 = Int32(cell_id)
    sim16 = Int16(sim)
    t_offset = st.include_t0 ? 1 : 0
    @inbounds for r in 1:n_steps
        idx = base + r
        buf.cell_id[idx] = cid32
        buf.sim[idx] = sim16
        buf.t[idx] = Int16(r - t_offset)
        buf.freq_choice_alt_group1[idx] = Int16(st.freq_choice_alt[r, 1])
        buf.freq_choice_alt_group2[idx] = Int16(st.freq_choice_alt[r, 2])
        buf.manager_choice_group1[idx] = Int8(st.manager_choice[r, 1])
        buf.manager_choice_group2[idx] = Int8(st.manager_choice[r, 2])
        buf.freq_coord_sq_total[idx] = Int16(st.freq_coord_sq_total[r])
        buf.freq_coord_alt_total[idx] = Int16(st.freq_coord_alt_total[r])
    end
    return nothing
end

_slice_or_full(v::Vector, n_rows::Int) = (n_rows == length(v) ? v : v[1:n_rows])

function _write_pair_runs_arrow(
    pair_path::AbstractString,
    buf::PairRunsBuffer,
    n_rows::Int,
)
    df_pair = DataFrame(
        Pair{Symbol, AbstractVector}[
            :cell_id => _slice_or_full(buf.cell_id, n_rows),
            :sim => _slice_or_full(buf.sim, n_rows),
            :t => _slice_or_full(buf.t, n_rows),
            :freq_choice_alt_group1 => _slice_or_full(buf.freq_choice_alt_group1, n_rows),
            :freq_choice_alt_group2 => _slice_or_full(buf.freq_choice_alt_group2, n_rows),
            :manager_choice_group1 => _slice_or_full(buf.manager_choice_group1, n_rows),
            :manager_choice_group2 => _slice_or_full(buf.manager_choice_group2, n_rows),
            :freq_coord_sq_total => _slice_or_full(buf.freq_coord_sq_total, n_rows),
            :freq_coord_alt_total => _slice_or_full(buf.freq_coord_alt_total, n_rows),
        ];
        copycols = false,
    )
    Arrow.write(pair_path, df_pair; compress = :zstd)
    return filesize(pair_path)
end

"""
Aggregated output arrays across `n_sim` replications for every `(cell, t)`,
together with timing and individual-run storage statistics.
"""
struct GridSimulationOutput
    cells::Vector{GridCell}
    means::Array{Float64, 3}
    m2s::Array{Float64, 3}
    counts::Array{Int32, 3}
    n_sim::Int
    t_max::Int
    include_t0::Bool
    n_steps::Int
    compute_seconds::Float64
    runs_io_seconds::Float64
    runs_total_bytes::Int64
    n_pair_files::Int
end

function _run_worker_slice!(
    ws::SimulationWorkspace,
    worker_id::Int,
    n_workers::Int,
    global_c_indices::Vector{Int},
    cells::Vector{GridCell},
    pop_store::RealisedPopulationStore,
    base_seed::UInt64,
    n_sim::Int,
    means::Array{Float64, 3},
    m2s::Array{Float64, 3},
    counts::Array{Int32, 3},
    pair_buf::Union{Nothing, PairRunsBuffer},
)
    n_pair_cells = length(global_c_indices)
    for local_c_idx in worker_id:n_workers:n_pair_cells
        c_idx = global_c_indices[local_c_idx]
        cell = cells[c_idx]
        pair_profile = pop_store.by_pair_id[cell.pair_id]
        for sim in 1:n_sim
            s_seed = cell_sim_seed(base_seed, cell.cell_id, sim)
            run_single_simulation!(ws, cell, pair_profile; sim_seed = s_seed)
            _accumulate_summary!(means, m2s, counts, c_idx, ws.summary)
            if pair_buf !== nothing
                _copy_sim_to_pair_buffer!(pair_buf, local_c_idx, sim, n_sim, cell.cell_id, ws.summary)
            end
        end
    end
    return nothing
end

"""
Run all `cells` across `1:cfg.n_sim` using `n_workers` preallocated thread-local workspaces
and read-only threshold arrays from `pop_store::RealisedPopulationStore`.
"""
function run_parameter_grid(
    cfg::SimGridConfig,
    pop_store::RealisedPopulationStore;
    cells::Vector{GridCell} = build_parameter_grid(cfg),
    runs_dir::Union{Nothing, AbstractString} = nothing,
    n_workers::Int = Threads.nthreads(),
)
    n_workers >= 1 || throw(ArgumentError("Need n_workers >= 1; got $n_workers"))
    pop_store.N == cfg.N && pop_store.G == cfg.G ||
        throw(ArgumentError("Population store (N=$(pop_store.N), G=$(pop_store.G)) mismatches config (N=$(cfg.N), G=$(cfg.G))"))
    pop_store.b == cfg.b && pop_store.d == cfg.d ||
        throw(ArgumentError("Population store (b=$(pop_store.b), d=$(pop_store.d)) mismatches config (b=$(cfg.b), d=$(cfg.d))"))

    n_cells = length(cells)
    t_max = cfg.t_max
    n_sim = cfg.n_sim
    n_steps = cfg.include_t0 ? (t_max + 1) : t_max

    means = zeros(Float64, n_steps, N_SUMMARY_METRICS, n_cells)
    m2s = zeros(Float64, n_steps, N_SUMMARY_METRICS, n_cells)
    counts = zeros(Int32, n_steps, N_SUMMARY_METRICS, n_cells)

    if n_cells == 0
        return GridSimulationOutput(cells, means, m2s, counts, n_sim, t_max, cfg.include_t0, n_steps, 0.0, 0.0, Int64(0), 0)
    end

    if runs_dir !== nothing
        n_sim <= typemax(Int16) || throw(ArgumentError("n_sim exceeds Int16 max for individual-run Arrow storage"))
        t_max <= typemax(Int16) || throw(ArgumentError("t_max exceeds Int16 max for individual-run Arrow storage"))
    end

    pair_groups = Pair{String, Vector{Int}}[]
    pair_pos = Dict{String, Int}()
    for (c_idx, cell) in enumerate(cells)
        lbl = cell.pair_label_hyphen
        grp_idx = get(pair_pos, lbl, 0)
        if grp_idx == 0
            push!(pair_groups, lbl => Int[c_idx])
            pair_pos[lbl] = length(pair_groups)
        else
            push!(pair_groups[grp_idx].second, c_idx)
        end
    end

    pair_buf = nothing
    if runs_dir !== nothing
        mkpath(runs_dir)
        for fn in readdir(runs_dir; join = true)
            endswith(fn, ".arrow") && rm(fn; force = true)
        end
        max_pair_cells = maximum(pg -> length(pg.second), pair_groups)
        pair_buf = PairRunsBuffer(max_pair_cells * n_sim * n_steps)
    end

    workspaces = [
        SimulationWorkspace(cfg.N, cfg.G, t_max; include_t0 = cfg.include_t0)
        for _ in 1:n_workers
    ]

    compute_seconds = 0.0
    runs_io_seconds = 0.0
    runs_total_bytes = Int64(0)
    n_pair_files = 0

    for (pair_lbl, global_c_indices) in pair_groups
        n_pair_cells = length(global_c_indices)
        t_comp_start = time_ns()
        if n_workers == 1
            _run_worker_slice!(
                workspaces[1], 1, 1, global_c_indices, cells, pop_store,
                cfg.base_seed, n_sim, means, m2s, counts, pair_buf,
            )
        else
            Threads.@threads for worker_id in 1:n_workers
                _run_worker_slice!(
                    workspaces[worker_id], worker_id, n_workers, global_c_indices, cells, pop_store,
                    cfg.base_seed, n_sim, means, m2s, counts, pair_buf,
                )
            end
        end
        compute_seconds += (time_ns() - t_comp_start) / 1.0e9

        if pair_buf !== nothing
            n_pair_rows = n_pair_cells * n_sim * n_steps
            pair_path = joinpath(runs_dir, "$(pair_lbl).arrow")
            t_io_start = time_ns()
            fsize = _write_pair_runs_arrow(pair_path, pair_buf, n_pair_rows)
            runs_io_seconds += (time_ns() - t_io_start) / 1.0e9
            runs_total_bytes += Int64(fsize)
            n_pair_files += 1
        end
    end

    return GridSimulationOutput(
        cells, means, m2s, counts,
        n_sim, t_max, cfg.include_t0, n_steps,
        compute_seconds, runs_io_seconds, runs_total_bytes, n_pair_files,
    )
end

@inline function _extract_mean_vec(means::Array{Float64, 3}, m_idx::Int, n_cells::Int, n_steps::Int)
    out = Vector{Float64}(undef, n_cells * n_steps)
    pos = 0
    @inbounds for c_idx in 1:n_cells
        for r in 1:n_steps
            pos += 1
            out[pos] = means[r, m_idx, c_idx]
        end
    end
    return out
end

@inline function _extract_mean_missing_vec(
    means::Array{Float64, 3},
    counts::Array{Int32, 3},
    m_idx::Int,
    n_cells::Int,
    n_steps::Int,
)
    out = Vector{Union{Float64, Missing}}(undef, n_cells * n_steps)
    pos = 0
    @inbounds for c_idx in 1:n_cells
        for r in 1:n_steps
            pos += 1
            out[pos] = counts[r, m_idx, c_idx] > 0 ? means[r, m_idx, c_idx] : missing
        end
    end
    return out
end

@inline function _extract_sd_vec(
    m2s::Array{Float64, 3},
    counts::Array{Int32, 3},
    m_idx::Int,
    n_cells::Int,
    n_steps::Int,
)
    out = Vector{Union{Float64, Missing}}(undef, n_cells * n_steps)
    pos = 0
    @inbounds for c_idx in 1:n_cells
        for r in 1:n_steps
            pos += 1
            cnt = counts[r, m_idx, c_idx]
            out[pos] = cnt >= 2 ? sqrt(max(0.0, m2s[r, m_idx, c_idx] / (cnt - 1))) : missing
        end
    end
    return out
end

"""
Construct the normalized parameter lookup `DataFrame` (one row per `cell_id`) shared by
both `parameter_grid.arrow` and `parameter_grid.csv`.
"""
function parameter_grid_dataframe(
    cfg::SimGridConfig,
    cells::Vector{GridCell},
)
    n_cells = length(cells)

    cell_id_col = Vector{Int32}(undef, n_cells)
    n_sim_col = fill(Int32(cfg.n_sim), n_cells)
    regime_col = fill(String(ACTIVE_BETA_REGIME), n_cells)
    thresh_init_col = fill("mc_quantile_bin_mean", n_cells)
    mgr_thresh_col = fill("group_emp_mean", n_cells)
    mc_draws_col = fill(Int32(cfg.mc_draws), n_cells)
    pop_seed_col = fill(string(cfg.pop_seed), n_cells)
    base_seed_col = fill(string(cfg.base_seed), n_cells)

    sym_cache = Dict{Symbol, String}()
    get_sym_str(s::Symbol) = get!(sym_cache, s) do
        String(s)
    end

    pair_id_col = Vector{Int16}(undef, n_cells)
    pair_g1_col = Vector{String}(undef, n_cells)
    pair_g2_col = Vector{String}(undef, n_cells)
    pair_label_col = Vector{String}(undef, n_cells)
    pair_label_r_col = Vector{String}(undef, n_cells)
    t_max_col = Vector{Int16}(undef, n_cells)
    int_time_col = Vector{Int16}(undef, n_cells)
    include_t0_col = fill(cfg.include_t0, n_cells)
    N_col = Vector{Int16}(undef, n_cells)
    G_col = Vector{Int16}(undef, n_cells)
    n_E_in_col = Vector{Int16}(undef, n_cells)
    n_E_out_col = Vector{Int16}(undef, n_cells)
    n_M_col = Vector{Int16}(undef, n_cells)
    a_col = Vector{Float64}(undef, n_cells)
    b_col = Vector{Float64}(undef, n_cells)
    d_col = Vector{Float64}(undef, n_cells)
    g_col = Vector{Float64}(undef, n_cells)
    h_col = Vector{Float64}(undef, n_cells)
    lambda_col = Vector{Float64}(undef, n_cells)
    wE_inE_col = Vector{Float64}(undef, n_cells)
    wE_inM_col = Vector{Float64}(undef, n_cells)
    wE_outE_col = Vector{Float64}(undef, n_cells)
    wE_outM_col = Vector{Float64}(undef, n_cells)
    wM_M_col = Vector{Float64}(undef, n_cells)
    wM_inE_col = Vector{Float64}(undef, n_cells)
    probOut_col = Vector{Float64}(undef, n_cells)
    phi_col = Vector{Float64}(undef, n_cells)
    target_col = Vector{String}(undef, n_cells)
    target_success_col = Vector{Int16}(undef, n_cells)
    target_scope_col = Vector{String}(undef, n_cells)
    n_targ_col = Vector{Int16}(undef, n_cells)

    @inbounds for i in 1:n_cells
        cell = cells[i]
        p = cell.params
        cell_id_col[i] = Int32(cell.cell_id)
        pair_id_col[i] = Int16(cell.pair_id)
        pair_g1_col[i] = get_sym_str(cell.pair[1])
        pair_g2_col[i] = get_sym_str(cell.pair[2])
        pair_label_col[i] = cell.pair_label_hyphen
        pair_label_r_col[i] = cell.pair_label_r
        t_max_col[i] = Int16(cell.t_max)
        int_time_col[i] = Int16(cell.intervention_time)
        N_col[i] = Int16(p.N)
        G_col[i] = Int16(p.G)
        n_E_in_col[i] = Int16(p.n_E_in)
        n_E_out_col[i] = Int16(p.n_E_out)
        n_M_col[i] = Int16(p.n_M)
        a_col[i] = p.a
        b_col[i] = p.b
        d_col[i] = p.d
        g_col[i] = p.g_payoff
        h_col[i] = p.h_payoff
        lambda_col[i] = p.choice_lambda
        wE_inE_col[i] = p.wE_inE
        wE_inM_col[i] = round(1.0 - p.wE_inE; digits = 12)
        wE_outE_col[i] = p.wE_outE
        wE_outM_col[i] = round(1.0 - p.wE_outE; digits = 12)
        wM_M_col[i] = p.wM_M
        wM_inE_col[i] = round(1.0 - p.wM_M; digits = 12)
        probOut_col[i] = p.probOut
        phi_col[i] = cell.phi
        target_col[i] = get_sym_str(cell.intervention_target)
        target_success_col[i] = Int16(cell.target_success)
        target_scope_col[i] = get_sym_str(cell.target_scope)
        n_targ_col[i] = Int16(cell.n_targeted_intended)
    end

    return DataFrame(
        Pair{Symbol, AbstractVector}[
            :cell_id => cell_id_col,
            :n_sim => n_sim_col,
            :regime => regime_col,
            :threshold_init => thresh_init_col,
            :manager_threshold => mgr_thresh_col,
            :mc_draws => mc_draws_col,
            :pop_seed => pop_seed_col,
            :base_seed => base_seed_col,
            :pair_id => pair_id_col,
            :pair_g1 => pair_g1_col,
            :pair_g2 => pair_g2_col,
            :pair_label => pair_label_col,
            :pair_label_r => pair_label_r_col,
            :t_max => t_max_col,
            :interventionTime => int_time_col,
            :include_t0 => include_t0_col,
            :N => N_col,
            :G => G_col,
            :n_E_in => n_E_in_col,
            :n_E_out => n_E_out_col,
            :n_M => n_M_col,
            :a => a_col,
            :b => b_col,
            :d => d_col,
            :g => g_col,
            :h => h_col,
            :choice_lambda => lambda_col,
            :wE_inE => wE_inE_col,
            :wE_inM => wE_inM_col,
            :wE_outE => wE_outE_col,
            :wE_outM => wE_outM_col,
            :wM_M => wM_M_col,
            :wM_inE => wM_inE_col,
            :probOut => probOut_col,
            :phi => phi_col,
            :interventionTarget => target_col,
            :targetSuccess => target_success_col,
            :targetScope => target_scope_col,
            :n_targeted_intended => n_targ_col,
        ];
        copycols = false,
    )
end

"""
Save the parameter lookup table as a Zstandard-compressed Apache Arrow Feather v2 file.
"""
function save_parameter_grid_arrow(
    param_path::AbstractString,
    cfg::SimGridConfig,
    cells::Vector{GridCell},
)
    df_grid = parameter_grid_dataframe(cfg, cells)
    mkpath(dirname(abspath(param_path)))
    Arrow.write(param_path, df_grid; compress = :zstd)
    return param_path
end

"""
Save the parameter lookup table as a tidy CSV file readable directly in R or spreadsheets.
"""
function save_parameter_grid_csv(
    csv_path::AbstractString,
    cfg::SimGridConfig,
    cells::Vector{GridCell},
)
    df_grid = parameter_grid_dataframe(cfg, cells)
    mkpath(dirname(abspath(csv_path)))
    CSV.write(csv_path, df_grid)
    return csv_path
end

"""
Save aggregated cell-by-period means and cross-replication standard deviations as a
Zstandard-compressed Apache Arrow Feather v2 file readable via `arrow::read_feather` in R.
"""
function save_summary_trajectories_arrow(
    output_path::AbstractString,
    cfg::SimGridConfig,
    sim_out::GridSimulationOutput,
)
    cells = sim_out.cells
    n_cells = length(cells)
    n_steps = sim_out.n_steps
    t_offset = sim_out.include_t0 ? 1 : 0
    total_rows = n_cells * n_steps

    cell_id_col = Vector{Int32}(undef, total_rows)
    n_sim_col = fill(Int32(sim_out.n_sim), total_rows)
    t_col = Vector{Int16}(undef, total_rows)
    regime_col = fill(String(ACTIVE_BETA_REGIME), total_rows)

    sym_cache = Dict{Symbol, String}()
    get_sym_str(s::Symbol) = get!(sym_cache, s) do
        String(s)
    end

    pair_id_col = Vector{Int16}(undef, total_rows)
    pair_g1_col = Vector{String}(undef, total_rows)
    pair_g2_col = Vector{String}(undef, total_rows)
    pair_label_col = Vector{String}(undef, total_rows)
    pair_label_r_col = Vector{String}(undef, total_rows)
    int_time_col = Vector{Int16}(undef, total_rows)
    N_col = Vector{Int16}(undef, total_rows)
    G_col = Vector{Int16}(undef, total_rows)

    wE_inE_col = Vector{Float64}(undef, total_rows)
    wM_M_col = Vector{Float64}(undef, total_rows)
    probOut_col = Vector{Float64}(undef, total_rows)
    phi_col = Vector{Float64}(undef, total_rows)

    target_col = Vector{String}(undef, total_rows)
    target_success_col = Vector{Int16}(undef, total_rows)
    n_targ_col = Vector{Int16}(undef, total_rows)

    pos = 0
    @inbounds for c_idx in 1:n_cells
        cell = cells[c_idx]
        p = cell.params
        cid = Int32(cell.cell_id)
        pid = Int16(cell.pair_id)
        pg1 = get_sym_str(cell.pair[1])
        pg2 = get_sym_str(cell.pair[2])
        plab = cell.pair_label_hyphen
        plab_r = cell.pair_label_r
        itime_i = Int16(cell.intervention_time)
        N_i = Int16(p.N)
        G_i = Int16(p.G)
        tgt_s = get_sym_str(cell.intervention_target)
        tsucc_i = Int16(cell.target_success)
        ntarg_i = Int16(cell.n_targeted_intended)

        for r in 1:n_steps
            pos += 1
            cell_id_col[pos] = cid
            t_col[pos] = Int16(r - t_offset)
            pair_id_col[pos] = pid
            pair_g1_col[pos] = pg1
            pair_g2_col[pos] = pg2
            pair_label_col[pos] = plab
            pair_label_r_col[pos] = plab_r
            int_time_col[pos] = itime_i
            N_col[pos] = N_i
            G_col[pos] = G_i
            wE_inE_col[pos] = p.wE_inE
            wM_M_col[pos] = p.wM_M
            probOut_col[pos] = p.probOut
            phi_col[pos] = cell.phi
            target_col[pos] = tgt_s
            target_success_col[pos] = tsucc_i
            n_targ_col[pos] = ntarg_i
        end
    end

    means = sim_out.means
    m2s = sim_out.m2s
    counts = sim_out.counts

    df = DataFrame(
        Pair{Symbol, AbstractVector}[
            :cell_id => cell_id_col,
            :n_sim => n_sim_col,
            :t => t_col,
            :regime => regime_col,
            :pair_id => pair_id_col,
            :pair_g1 => pair_g1_col,
            :pair_g2 => pair_g2_col,
            :pair_label => pair_label_col,
            :pair_label_r => pair_label_r_col,
            :interventionTime => int_time_col,
            :N => N_col,
            :G => G_col,
            :wE_inE => wE_inE_col,
            :wM_M => wM_M_col,
            :probOut => probOut_col,
            :phi => phi_col,
            :interventionTarget => target_col,
            :targetSuccess => target_success_col,
            :n_targeted_intended => n_targ_col,
            :freq_choice_sq_group1 => _extract_mean_vec(means, METRIC_FREQ_SQ_G1, n_cells, n_steps),
            :freq_choice_alt_group1 => _extract_mean_vec(means, METRIC_FREQ_ALT_G1, n_cells, n_steps),
            :avg_payoff_sq_group1 => _extract_mean_missing_vec(means, counts, METRIC_PAY_SQ_G1, n_cells, n_steps),
            :avg_payoff_alt_group1 => _extract_mean_missing_vec(means, counts, METRIC_PAY_ALT_G1, n_cells, n_steps),
            :gini_coefficient_group1 => _extract_mean_missing_vec(means, counts, METRIC_GINI_G1, n_cells, n_steps),
            :manager_choice_group1 => _extract_mean_vec(means, METRIC_MGR_G1, n_cells, n_steps),
            :freq_choice_sq_group2 => _extract_mean_vec(means, METRIC_FREQ_SQ_G2, n_cells, n_steps),
            :freq_choice_alt_group2 => _extract_mean_vec(means, METRIC_FREQ_ALT_G2, n_cells, n_steps),
            :avg_payoff_sq_group2 => _extract_mean_missing_vec(means, counts, METRIC_PAY_SQ_G2, n_cells, n_steps),
            :avg_payoff_alt_group2 => _extract_mean_missing_vec(means, counts, METRIC_PAY_ALT_G2, n_cells, n_steps),
            :gini_coefficient_group2 => _extract_mean_missing_vec(means, counts, METRIC_GINI_G2, n_cells, n_steps),
            :manager_choice_group2 => _extract_mean_vec(means, METRIC_MGR_G2, n_cells, n_steps),
            :freq_coord_sq_total => _extract_mean_vec(means, METRIC_COORD_SQ_TOT, n_cells, n_steps),
            :freq_coord_alt_total => _extract_mean_vec(means, METRIC_COORD_ALT_TOT, n_cells, n_steps),
            :sd_freq_choice_alt_group1 => _extract_sd_vec(m2s, counts, METRIC_FREQ_ALT_G1, n_cells, n_steps),
            :sd_freq_choice_alt_group2 => _extract_sd_vec(m2s, counts, METRIC_FREQ_ALT_G2, n_cells, n_steps),
            :sd_manager_choice_group1 => _extract_sd_vec(m2s, counts, METRIC_MGR_G1, n_cells, n_steps),
            :sd_manager_choice_group2 => _extract_sd_vec(m2s, counts, METRIC_MGR_G2, n_cells, n_steps),
            :sd_freq_coord_sq_total => _extract_sd_vec(m2s, counts, METRIC_COORD_SQ_TOT, n_cells, n_steps),
            :sd_freq_coord_alt_total => _extract_sd_vec(m2s, counts, METRIC_COORD_ALT_TOT, n_cells, n_steps),
            :sd_avg_payoff_sq_group1 => _extract_sd_vec(m2s, counts, METRIC_PAY_SQ_G1, n_cells, n_steps),
            :sd_avg_payoff_alt_group1 => _extract_sd_vec(m2s, counts, METRIC_PAY_ALT_G1, n_cells, n_steps),
            :sd_avg_payoff_sq_group2 => _extract_sd_vec(m2s, counts, METRIC_PAY_SQ_G2, n_cells, n_steps),
            :sd_avg_payoff_alt_group2 => _extract_sd_vec(m2s, counts, METRIC_PAY_ALT_G2, n_cells, n_steps),
            :sd_gini_coefficient_group1 => _extract_sd_vec(m2s, counts, METRIC_GINI_G1, n_cells, n_steps),
            :sd_gini_coefficient_group2 => _extract_sd_vec(m2s, counts, METRIC_GINI_G2, n_cells, n_steps),
        ];
        copycols = false,
    )

    mkpath(dirname(abspath(output_path)))
    Arrow.write(output_path, df; compress = :zstd)
    return output_path
end

end # module NormsABM
