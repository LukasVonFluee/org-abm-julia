using Distributions

"""
Canonical ordering of the five group Beta distribution shapes used to define the
15 unique unordered group-type pairs (from `EL-EL` through `SYM-SYM`).
"""
const GROUP_TYPE_LEVELS = (:EL, :ER, :ML, :MR, :SYM)

"""
Ordering of the five Beta shapes from lowest to highest resistance (mode `1/6` to `5/6`),
used for reporting and publication figures.
"""
const SHAPE_PLOT_ORDER = (:ER, :MR, :SYM, :ML, :EL)

"""
Active Beta distribution regime identifier (Panel E of `orgmodel_diagnostics.pdf`, `kappa = 20`).
"""
const ACTIVE_BETA_REGIME = :panel_e_kappa20

"""
Shared concentration parameter `kappa = alpha + beta` for Panel E Beta shapes.
"""
const BETA_KAPPA = 20.0

"""
Authoritative Panel E (`kappa = 20`) Beta shape parameters `(alpha, beta)` with evenly spaced
modes (`1/6`, `2/6`, `3/6`, `4/6`, `5/6`) and means (`0.20`, `0.35`, `0.50`, `0.65`, `0.80`).
"""
const PANEL_E_SHAPES = (
    ER  = (alpha = 4.0,  beta = 16.0),  # mode = 1/6 ≈ 0.1667, mean = 0.200
    MR  = (alpha = 7.0,  beta = 13.0),  # mode = 2/6 ≈ 0.3333, mean = 0.350
    SYM = (alpha = 10.0, beta = 10.0),  # mode = 3/6 = 0.5000, mean = 0.500
    ML  = (alpha = 13.0, beta = 7.0),   # mode = 4/6 ≈ 0.6667, mean = 0.650
    EL  = (alpha = 16.0, beta = 4.0),   # mode = 5/6 ≈ 0.8333, mean = 0.800
)

"""
Default Monte Carlo draw count per group realisation when computing quantile-bin means.
"""
const DEFAULT_MC_DRAWS = 500_000

"""
Default deterministic base seed for pre-generating the 30 realised group threshold profiles.
"""
const DEFAULT_POP_SEED = UInt64(20261201)

"""
Default deterministic base seed for simulation replications.
"""
const DEFAULT_BASE_SEED = UInt64(20261202)

"""
Lower bound on realised resistance thresholds `x_i / (d - b)` guaranteeing local stability
of the all-SQ equilibrium against one-employee and two-employee trembles across the grid.
"""
const MIN_SQ_STABILITY_THRESHOLD = 0.040

"""
Return the NamedTuple of authoritative Panel E (`kappa = 20`) Beta `(alpha, beta)` tuples.
"""
beta_shape_params() = PANEL_E_SHAPES

"""
Construct the `Distributions.Beta` object for `shape` under Panel E (`kappa = 20`).
"""
function beta_distribution(shape::Symbol)
    haskey(PANEL_E_SHAPES, shape) || throw(ArgumentError("Unknown group shape: $shape"))
    pars = PANEL_E_SHAPES[shape]
    return Beta(pars.alpha, pars.beta)
end

"""
Canonical string signature of the Panel E Beta shape parameters for metadata validation.
"""
function shapes_signature()
    parts = String[]
    for s in SHAPE_PLOT_ORDER
        p = PANEL_E_SHAPES[s]
        push!(parts, "$(s)($(p.alpha),$(p.beta))")
    end
    return join(parts, "|")
end

"""
Compute the exact analytical conditional means of `X ~ (d - b) * Beta(alpha, beta)`
across `K` equal-probability quantile intervals `(a_{r-1}, a_r]`, where
`a_r = (d - b) * quantile(Beta(alpha, beta), r / K)`.
"""
function analytical_bin_means(shape::Symbol, K::Int; b::Float64 = 0.0, d::Float64 = 1.0)
    K >= 1 || throw(ArgumentError("Need K >= 1; got $K"))
    d > b || throw(ArgumentError("Need d > b; got b=$b, d=$d"))
    haskey(PANEL_E_SHAPES, shape) || throw(ArgumentError("Unknown group shape: $shape"))

    pars = PANEL_E_SHAPES[shape]
    a_val = pars.alpha
    b_val = pars.beta
    dist = Beta(a_val, b_val)
    shifted = Beta(a_val + 1.0, b_val)
    span = d - b
    scale = span * K * (a_val / (a_val + b_val))

    means = Vector{Float64}(undef, K)
    cdf_prev = 0.0
    for r in 1:K
        u_curr = (r == K) ? 1.0 : quantile(dist, r / K)
        cdf_curr = (r == K) ? 1.0 : cdf(shifted, u_curr)
        means[r] = scale * (cdf_curr - cdf_prev)
        cdf_prev = cdf_curr
    end
    return means
end

"""
Return the canonical tuple of group shape symbols.
"""
group_type_levels() = GROUP_TYPE_LEVELS

"""
Return all unique unordered group-type pairs in canonical order.
When `include_self = true` (default), returns all 15 pairs from `(:EL, :EL)` to `(:SYM, :SYM)`.
"""
function all_group_pairs(; include_self::Bool = true)
    levels = GROUP_TYPE_LEVELS
    pairs = Tuple{Symbol, Symbol}[]
    for i in eachindex(levels)
        j_start = include_self ? i : (i + 1)
        j_start > length(levels) && continue
        for j in j_start:length(levels)
            push!(pairs, (levels[i], levels[j]))
        end
    end
    return pairs
end

"""
Canonicalize an unordered group-type pair according to `GROUP_TYPE_LEVELS`.
"""
function canonicalize_pair(tp::Tuple{Symbol, Symbol})
    i1 = findfirst(==(tp[1]), GROUP_TYPE_LEVELS)
    i2 = findfirst(==(tp[2]), GROUP_TYPE_LEVELS)
    (i1 === nothing || i2 === nothing) && throw(ArgumentError("Invalid group pair: $tp"))
    return i1 <= i2 ? (tp[1], tp[2]) : (tp[2], tp[1])
end

"""
Resolve a group pair either from `types_pair` (canonicalized) or by canonical `combo_id`.
"""
function resolve_group_pair(;
    combo_id::Int = 1,
    types_pair::Union{Nothing, Tuple{Symbol, Symbol}} = nothing,
    include_self::Bool = true,
)
    if types_pair !== nothing
        return canonicalize_pair(types_pair)
    end
    combos = all_group_pairs(; include_self = include_self)
    (1 <= combo_id <= length(combos)) ||
        throw(ArgumentError("combo_id $combo_id out of range 1:$(length(combos))"))
    return combos[combo_id]
end

"""
Format a canonicalized pair label.
Use `style = :hyphen` for `"EL-ER"` or `style = :legacy_r` for `"g1ELg2ER"`.
"""
function pair_label(tp::Tuple{Symbol, Symbol}; style::Symbol = :hyphen)
    p = canonicalize_pair(tp)
    if style === :hyphen
        return "$(p[1])-$(p[2])"
    elseif style === :legacy_r
        return "g1$(p[1])g2$(p[2])"
    else
        throw(ArgumentError("Unknown label style: $style"))
    end
end

"""
Authoritative model parameters for a single simulation trajectory.
"""
Base.@kwdef struct SimParams
    N::Int = 100
    G::Int = 2
    n_E_in::Int = 50
    n_E_out::Int = 50
    n_M::Int = 50
    a::Float64 = 0.75
    b::Float64 = 0.0
    d::Float64 = 1.0
    g_payoff::Float64 = 0.0
    h_payoff::Float64 = 2.0
    wE_inE::Float64 = 0.8
    wE_outE::Float64 = 1.0
    wM_M::Float64 = 0.2
    probOut::Float64 = 0.2
    choice_lambda::Float64 = Inf
end

"""
Authoritative experimental design and execution configuration for `NormsABM`.

Fixed model parameters sit outside the parameter grid. Grid dimensions vary across all 15
canonical unordered pairs, `wE_inE in [0.2, 0.8]`, `wM_M in [0.2, 0.8]`, `probOut in 0.0:0.1:1.0`,
`interventionTarget in [:E_Amenable, :E_Resistant, :E_Random, :M]`, `phi in 0.1:0.1:1.0`, and
`targetSuccess in [0, 1]`. With `deduplicate_manager_phi = true`, `:M` runs once at canonical
`phi = 1.0`, yielding `40,920` unique cells (`1,320 * 31`).
"""
Base.@kwdef struct SimGridConfig
    # Fixed model parameters
    n_sim::Int = 100
    t_max::Int = 100
    interventionTime::Int = 1
    include_t0::Bool = true
    N::Int = 100
    G::Int = 2
    n_E_in::Int = 50
    n_E_out::Int = 50
    n_M::Int = 50
    a::Float64 = 0.75
    b::Float64 = 0.0
    d::Float64 = 1.0
    g::Float64 = 0.0
    h::Float64 = 2.0
    wE_outE::Float64 = 1.0
    choice_lambda::Float64 = Inf
    targetScope::Symbol = :population

    # Parameter grid dimensions
    pairs::Vector{Tuple{Symbol, Symbol}} = all_group_pairs(; include_self = true)
    wE_inE::Vector{Float64} = [0.2, 0.8]
    wM_M::Vector{Float64} = [0.2, 0.8]
    probOut::Vector{Float64} = collect(0.0:0.1:1.0)
    interventionTarget::Vector{Symbol} = [:E_Amenable, :E_Resistant, :E_Random, :M]
    phi::Vector{Float64} = collect(0.1:0.1:1.0)
    targetSuccess::Vector{Int} = [0, 1]
    deduplicate_manager_phi::Bool = true

    # Pre-generated Monte Carlo quantile-bin population settings
    mc_draws::Int = DEFAULT_MC_DRAWS
    pop_seed::UInt64 = DEFAULT_POP_SEED
    realised_xi_path::String = "data/realised_xi_by_pair.csv"
    realised_xi_meta_path::String = "data/realised_xi_metadata.csv"

    # Execution and storage paths
    save_individual_runs::Bool = true
    base_seed::UInt64 = DEFAULT_BASE_SEED
    output_dir::String = "results/full"
    runs_dir::String = "results/full/runs_by_pair"
    param_grid_arrow_path::String = "results/full/parameter_grid.arrow"
    param_grid_csv_path::String = "results/full/parameter_grid.csv"
    output_path::String = "results/full/summary_trajectories.arrow"
end

"""
Construct a `SimGridConfig` targeting either `results/smoke/` (`smoke = true`, `n_sim = 10`)
or `results/full/` (`smoke = false`, `n_sim = 100`) rooted at `root_dir`.
"""
function make_grid_config(;
    smoke::Bool = false,
    root_dir::AbstractString = ".",
    n_sim::Union{Nothing, Int} = nothing,
    save_individual_runs::Bool = true,
    base_seed::UInt64 = DEFAULT_BASE_SEED,
    pop_seed::UInt64 = DEFAULT_POP_SEED,
    mc_draws::Int = DEFAULT_MC_DRAWS,
    output_dir::Union{Nothing, AbstractString} = nothing,
)
    resolved_n_sim = n_sim === nothing ? (smoke ? 10 : 100) : n_sim
    out_dir = output_dir === nothing ?
        joinpath(root_dir, "results", smoke ? "smoke" : "full") :
        abspath(String(output_dir))
    data_dir = joinpath(root_dir, "data")

    return SimGridConfig(
        n_sim = resolved_n_sim,
        mc_draws = mc_draws,
        pop_seed = pop_seed,
        realised_xi_path = joinpath(data_dir, "realised_xi_by_pair.csv"),
        realised_xi_meta_path = joinpath(data_dir, "realised_xi_metadata.csv"),
        save_individual_runs = save_individual_runs,
        base_seed = base_seed,
        output_dir = out_dir,
        runs_dir = joinpath(out_dir, "runs_by_pair"),
        param_grid_arrow_path = joinpath(out_dir, "parameter_grid.arrow"),
        param_grid_csv_path = joinpath(out_dir, "parameter_grid.csv"),
        output_path = joinpath(out_dir, "summary_trajectories.arrow"),
    )
end

smoke_grid_config(; kwargs...) = make_grid_config(; smoke = true, kwargs...)
full_grid_config(; kwargs...) = make_grid_config(; smoke = false, kwargs...)

"""
Immutable specification of one parameter-pair cell in the experimental grid.
"""
struct GridCell
    cell_id::Int
    params::SimParams
    pair_id::Int
    pair::Tuple{Symbol, Symbol}
    pair_label_hyphen::String
    pair_label_r::String
    t_max::Int
    intervention_time::Int
    phi::Float64
    intervention_target::Symbol
    target_success::Int
    target_scope::Symbol
    n_targeted_intended::Int
end

function _intended_target_count(
    N::Int,
    G::Int,
    phi::Float64,
    target::Symbol,
    scope::Symbol,
)
    phi == 0.0 && return 0
    target === :M && return G
    if scope === :population
        return floor(Int, N * phi + 1e-12)
    elseif scope === :group
        N % G == 0 || throw(ArgumentError("Need N divisible by G; got N=$N, G=$G"))
        emp_g = div(N, G)
        return G * floor(Int, emp_g * phi + 1e-12)
    else
        throw(ArgumentError("Unknown targetScope: $scope"))
    end
end

"""
Expand `cfg::SimGridConfig` into a flat vector of `GridCell` specifications.
"""
function build_parameter_grid(cfg::SimGridConfig)
    cfg.n_sim >= 1 || throw(ArgumentError("Need n_sim >= 1; got $(cfg.n_sim)"))
    cfg.t_max >= 1 || throw(ArgumentError("Need t_max >= 1; got $(cfg.t_max)"))
    cfg.interventionTime >= 1 || throw(ArgumentError("Need interventionTime >= 1; got $(cfg.interventionTime)"))
    cfg.G == 2 || throw(ArgumentError("Current model targets G = 2; got G = $(cfg.G)"))
    cfg.N >= cfg.G || throw(ArgumentError("Need N >= G; got N=$(cfg.N), G=$(cfg.G)"))
    cfg.N % cfg.G == 0 || throw(ArgumentError("Need N divisible by G; got N=$(cfg.N), G=$(cfg.G)"))
    group_size = div(cfg.N, cfg.G)
    group_size % 2 == 0 || throw(ArgumentError("Need even employee group size N/G; got $group_size"))
    cfg.d > cfg.b || throw(ArgumentError("Need d > b; got b=$(cfg.b), d=$(cfg.d)"))
    cfg.mc_draws >= group_size || throw(ArgumentError("Need mc_draws >= N/G; got $(cfg.mc_draws)"))
    (0.0 <= cfg.wE_outE <= 1.0) || throw(ArgumentError("wE_outE must lie in [0, 1]; got $(cfg.wE_outE)"))
    (cfg.targetScope === :population || cfg.targetScope === :group) ||
        throw(ArgumentError("Unknown targetScope: $(cfg.targetScope)"))

    for w in cfg.wE_inE
        (0.0 <= w <= 1.0) || throw(ArgumentError("wE_inE must lie in [0, 1]; got $w"))
    end
    for w in cfg.wM_M
        (0.0 <= w <= 1.0) || throw(ArgumentError("wM_M must lie in [0, 1]; got $w"))
    end
    for ph in cfg.phi
        (0.0 <= ph <= 1.0) || throw(ArgumentError("phi must lie in [0, 1]; got $ph"))
    end
    for po in cfg.probOut
        (0.0 <= po <= 1.0) || throw(ArgumentError("probOut must lie in [0, 1]; got $po"))
    end
    for ts in cfg.targetSuccess
        (ts == 0 || ts == 1) || throw(ArgumentError("targetSuccess must be 0 or 1; got $ts"))
    end
    for tgt in cfg.interventionTarget
        (tgt === :E_Amenable || tgt === :E_Resistant || tgt === :E_Random || tgt === :M) ||
            throw(ArgumentError("Unknown interventionTarget: $tgt"))
    end

    canonical_pairs = all_group_pairs(; include_self = true)
    pair_meta = map(cfg.pairs) do raw_pair
        p = canonicalize_pair(raw_pair)
        pid = findfirst(==(p), canonical_pairs)
        pid === nothing && throw(ArgumentError("Pair $p not found in canonical pairs"))
        (pid = pid, pair = p, hyphen = pair_label(p; style = :hyphen), r_lab = pair_label(p; style = :legacy_r))
    end

    # Deduplicate :M across non-zero phi values because :M targets all G managers for any phi > 0.
    manager_phis = if cfg.deduplicate_manager_phi
        vals = Float64[]
        any(==(0.0), cfg.phi) && push!(vals, 0.0)
        any(>(0.0), cfg.phi) && push!(vals, 1.0)
        vals
    else
        copy(cfg.phi)
    end

    cells = GridCell[]
    cell_id = 0

    for pm in pair_meta,
        w_e_in in cfg.wE_inE,
        w_m in cfg.wM_M,
        p_out in cfg.probOut,
        tgt in cfg.interventionTarget,
        t_succ in cfg.targetSuccess

        phi_values = (tgt === :M) ? manager_phis : cfg.phi
        pars = SimParams(
            N = cfg.N,
            G = cfg.G,
            n_E_in = cfg.n_E_in,
            n_E_out = cfg.n_E_out,
            n_M = cfg.n_M,
            a = cfg.a,
            b = cfg.b,
            d = cfg.d,
            g_payoff = cfg.g,
            h_payoff = cfg.h,
            wE_inE = w_e_in,
            wE_outE = cfg.wE_outE,
            wM_M = w_m,
            probOut = p_out,
            choice_lambda = cfg.choice_lambda,
        )

        for ph in phi_values
            cell_id += 1
            n_targ = _intended_target_count(cfg.N, cfg.G, ph, tgt, cfg.targetScope)
            push!(cells, GridCell(
                cell_id,
                pars,
                pm.pid,
                pm.pair,
                pm.hyphen,
                pm.r_lab,
                cfg.t_max,
                cfg.interventionTime,
                Float64(ph),
                tgt,
                t_succ,
                cfg.targetScope,
                n_targ,
            ))
        end
    end

    return cells
end
