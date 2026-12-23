module ADRIA

# Utility packages
using
    PrecompileTools,
    RelocatableFolders,
    TOML,
    CpuId,
    PkgVersion,
    ProgressMeter,
    Dates

# IO and functionality packages
import GeoDataFrames as GDF
import GeoFormatTypes as GFT
import ArchGDAL as AG
using
    CSV,
    DataFrames,
    Distributed,
    FileIO,
    GeoInterface,
    Graphs,
    ImageIO,
    NetCDF,
    SimpleWeightedGraphs,
    Zarr

# Modelling packages
using
    Combinatorics,
    DataStructures,
    DimensionalData,
    Distances,
    Distributions,
    CoralBlox,
    LinearAlgebra,
    OrderedCollections,
    Setfield,
    Statistics,
    StaticArrays,
    SparseArrays,
    Random,
    YAXArrays

# Counter-based random streams (Philox4x64-10); the streams of the core model are defined
# where they are used, in `ecosystem/corals/growth.jl` and `model_phases.jl`.
using ADRIAinterfaces: philox_words, unit_open, stream_rng, factor_hash, core_stream_id

include("utils/text_display.jl")  # need better name for this file
include("utils/setup.jl")
include("utils/scale.jl")
include("factors/Factors.jl")
include("factors/spec_rows.jl")
include("factors/const_params.jl")

include("ecosystem/corals/coral_factors.jl")
include("ecosystem/corals/growth.jl")
include("ecosystem/corals/thermal_tolerance.jl")
include("ecosystem/corals/CoralGrowth.jl")
include("ecosystem/Ecosystem.jl")
include("ecosystem/DepthAttenuation.jl")
include("ecosystem/LowDHWBleaching.jl")
include("ecosystem/corals/Corals.jl")
include("ecosystem/corals/GrowthAcceleration.jl")
include("ecosystem/corals/growth_limits.jl")
include("ecosystem/cyclones.jl")
include("ecosystem/connectivity.jl")

include("Domain.jl")
include("io/datacubes.jl")
include("io/inputs.jl")  # Need to define input types before MCDA to make types available
include("io/initial_coral_cover.jl")
include("io/calib_params.jl")

include("decision/Decision.jl")
include("interventions/Interventions.jl")
include("interventions/CAq.jl")
include("interventions/Fog.jl")
include("interventions/LvM.jl")
include("submodels.jl")
include("spec_table.jl")

include("io/ResultSet.jl")
include("spatial/spatial.jl")

# External model interfaces: domains and result sets.
# Must precede metrics/metrics.jl, which includes model-specific metric
# implementations (e.g. metrics/cscape.jl) that dispatch on these types.
include("ExtInterface/ADRIA/Domain.jl")
include("ExtInterface/ReefMod/RMEDomain.jl")
include("ExtInterface/ReefMod/ReefModDomain.jl")
include("ExtInterface/ReefMod/RMEResultSet.jl")
include("ExtInterface/CScape/CScapeResultSet.jl")
# CScape outcome loading (`_load_variable!` and helpers): kept in the ADRIA module,
# not the `metrics` submodule, so it can use NetCDF/ProgressMeter directly. Consumed
# by metrics/cscape.jl.
include("ExtInterface/CScape/CScapeOutcomes.jl")

include("io/result_post_processing.jl")
include("io/result_io.jl")
include("io/sampling/sampling.jl")
include("metrics/metrics.jl")
include("metrics/performance.jl")

include("scenario.jl")
include("io/scenario_results.jl")
include("model_phases.jl")
include("analysis/analysis.jl")

# Depends on metrics, so it is loaded after metrics/metrics.jl.
include("ExtInterface/ReefMod/RMEExport.jl")

include("viz/viz.jl")

export
    run_scenario, coral_spec, bin_edges,
    create_coral_struct, create_coral_instance,
    create_growth_acceleration_instance, Intervention, SimConstants, DepthAttenuation,
    LowDHWBleaching,
    CAqCriteriaWeights, FogCriteriaWeights, LvMCriteriaWeights,
    loc_area, site_k_area, loc_k_area, loc_coral_cover, loc_recruits_cover,
    Domain, ADRIADomain, attach!, submodel_context,
    metrics, select, timesteps, env_stats, viz

public location_connectivity

using .analysis: AnnotatedOutcomes, attach_scenario_metadata
export AnnotatedOutcomes, attach_scenario_metadata

# Interfaces for external models
export RMEDomain
export ReefModDomain

export RMEResultSet
export CScapeResultSet
# metric helper methods
# export dims, ndims

# List out compatible domain datapackages
const COMPAT_DPKG = ["0.8.0"]

# Precompile-time budgets (seconds). Measured healthy values: model assembly ~4.5 s when
# the rest of ADRIA is already compiled (domain test) and ~38 s cold in a fresh
# environment (precompile budget test); `load_domain` + `run_scenarios` ~60-120 s (the
# run budget below leaves headroom above that range for loaded machines and
# `--check-bounds=yes`);
# ~100-150 s for the whole workload. The budget guards against a repeat of the Flatten /
# ModelParameters specialisation regression (357 s in the former `Model` based assembly).
# Exceeding a budget prints a loud warning during `Pkg.precompile()`; it never fails the build.
const _WORKLOAD_BUDGET_MODEL_S = 90.0
const _WORKLOAD_BUDGET_RUN_S = 180.0
const _WORKLOAD_BUDGET_TOTAL_S = 240.0

function _warn_slow_precompile(label::AbstractString, secs::Real, budget::Real)
    secs <= budget && return nothing
    bar = "#"^78
    msg = string(
        "\n", bar, "\n",
        "## ADRIA PRECOMPILATION TIME REGRESSION\n",
        "## ", label, " took ", round(secs; digits=1), " s (budget ", budget, " s).\n",
        "## Every user's fresh `Pkg.precompile()` is now much slower. Do NOT merge/push\n",
        "## without investigating. Likely cause: a new component or factor type in the\n",
        "## parameter table (src/spec_table.jl). Run test/precompile_budget/precompile_budget.jl.\n",
        bar, "\n"
    )
    printstyled(stderr, msg; color=:light_red, bold=true)
    @warn "Slow ADRIA precompile workload" label secs budget
    return nothing
end

"""
Submodel attached in the precompile workload, so that the run loop is compiled with a
submodel stepped, logged and stored. It declares one parameter and one log, and leaves
cover unchanged.
"""
struct _PrecompileSubmodel <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::_PrecompileSubmodel)::Symbol = :precompile_mock
ADRIAinterfaces.phases(::_PrecompileSubmodel)::Tuple =
    (ADRIAinterfaces.AfterDisturbances(),)
function ADRIAinterfaces.parameters(
    ::_PrecompileSubmodel
)::Vector{ADRIAinterfaces.ParamSpec}
    return [ADRIAinterfaces.ParamSpec(:precompile_mock_p, 1.0, (0.0, 2.0))]
end
function ADRIAinterfaces.log_specs(
    ::_PrecompileSubmodel, ctx::ADRIAinterfaces.SubmodelContext
)::Vector{ADRIAinterfaces.LogSpec}
    return [ADRIAinterfaces.LogSpec(:calls, [:timesteps], [ctx.tf])]
end
function ADRIAinterfaces.step!(
    ::_PrecompileSubmodel, ::ADRIAinterfaces.AfterDisturbances, state,
    ::ADRIAinterfaces.SubmodelContext,
    ::ADRIAinterfaces.CoralStepView, tstep::Int, year::Int
)::Nothing
    return nothing
end
function ADRIAinterfaces.record!(
    ::_PrecompileSubmodel, bufs::NamedTuple, state, tstep::Int
)::Nothing
    bufs.calls[tstep] = tstep
    return nothing
end

@compile_workload begin
    _wl_t0 = time()
    # DataCube / ZeroDataCube constructors — covers Dim{:timesteps/:scenarios/:locations} triples
    dc = DataCube(zeros(Float64, 5, 3, 10); timesteps=1:5, scenarios=1:3, locations=1:10)
    ZeroDataCube((:timesteps, :scenarios, :locations), (5, 3, 10))

    # Analysis helpers — pure computation, no filesystem I/O
    analysis.series_confint(randn(Float64, 10, 4))
    analysis.normalize(randn(Float64, 20))
    analysis.discretize_outcomes(randn(Float64, 20))

    # Metric dispatch paths — cover common array-input routing
    # scenario_total_cover: in_dims = (:timesteps, :locations, :scenarios)
    metrics.scenario_total_cover(rand(Float64, 5, 10, 3))
    # relative_cover: 5D plain-array path (timesteps×groups×sizes×locations×scenarios)
    metrics.relative_cover(rand(Float64, 5, 3, 10, 8, 2))
    # coral_evenness: in_dims = (:timesteps, :groups, :locations)
    metrics.coral_evenness(rand(Float64, 5, 3, 10))

    precompile(CSV.read, (String, Type{DataFrame}))
    # kwargs are dispatched through a generated "kwfunc" — precompile that too:
    precompile(
        Core.kwcall,
        (NamedTuple{(:comment,),Tuple{String}}, typeof(CSV.read), String, Type{DataFrame})
    )

    precompile(_build_dist_types, (DataFrame,))
    precompile(ADRIA.sample, (ADRIADomain, Int))
    precompile(ADRIA.sample_cf, (ADRIADomain, Int))
    precompile(ADRIA.sample_guided, (ADRIADomain, Int))
    precompile(ADRIA.sample_unguided, (ADRIADomain, Int))
    precompile(ADRIA.model_spec, (ADRIADomain, DataFrame))
    # `fix_factor!` writes the mutated spec back through `update!`; the workload block
    # below exercises the underlying reconstruct path against the assembled model.
    precompile(ADRIA.update!, (ADRIADomain, DataFrame))
    precompile(ADRIA.fix_factor!, (ADRIADomain, Symbol))
    precompile(ADRIA.fix_factor!, (ADRIADomain, Vector{Symbol}))

    # Sampling dispatch — synthetic spec covers QMC + Distributions path without file IO
    # let
    #     spec = DataFrame(
    #         fieldname=[:p1, :p2],
    #         val=[0.5, 0.5],
    #         is_constant=[false, false],
    #         dist=[Uniform, Uniform],
    #         dist_params=[(0.0, 1.0), (0.0, 1.0)]
    #     )
    #     sample(spec, 4)
    # end

    # MCDA dispatch chain — all production methods, mixed directions for MooraMethod
    redirect_stdio(stdout=devnull, stderr=devnull) do
        let
            n_locs, n_crit = 10, 4
            loc_names = Symbol.(:loc_, 1:n_locs)
            crit_names = [:in_conn, :out_conn, :heat_stress, :coral_cover]

            # Non-constant data (all-constant triggers filter_criteria, a separate path)
            dm_data = reshape(range(0.1, 1.0; length=n_locs * n_crit), n_locs, n_crit)

            # Mixed directions: MooraMethod requires at least one min and one max
            weights = fill(0.25, n_crit)
            directions = [maximum, maximum, minimum, maximum]

            dp = decision.DecisionPreferences(crit_names, weights, directions)
            dm = decision.decision_matrix(loc_names, crit_names, Matrix(dm_data))

            for method in decision.mcda_methods()
                try
                    decision.criteria_aggregated_scores(dp, dm, method)
                catch
                end
            end
        end
    end

    # Parameter table of the domain: assembly from the component definitions and the
    # write-back paths (`update!`, `update_params!`, `fix_factor!`, ...) that run on it.
    # Guarded so a failure degrades coverage rather than breaking `using ADRIA`.
    _wl_model_t0 = time()
    _wl_model_err = nothing
    redirect_stdio(stdout=devnull, stderr=devnull) do
        try
            _arr = ones(Float32, 1, 1, 1)
            _store = build_spec_store(EnvironmentalLayer(_arr, _arr, _arr), Intervention())
            _ms = model_spec(_store)
            update!(_store, _ms)
            update_params!(_store, first(eachrow(param_table(_store))))
            component_params(_store, CAqCriteriaWeights)
            component_params(_store, [Coral, LowDHWBleaching])
        catch err
            _wl_model_err = err
        end
    end
    if _wl_model_err !== nothing
        # Reported after the redirect block so it reaches the real stderr.
        @warn "ADRIA precompile workload for the parameter table failed; the first " *
            "parameter table operations in each session will be slow." exception =
            _wl_model_err
    end

    _warn_slow_precompile(
        "Domain parameter table workload", time() - _wl_model_t0, _WORKLOAD_BUDGET_MODEL_S
    )

    # `load_domain` and a minimal `run_scenarios` on the bundled test data package.
    # Without this the data loading path (datapackage/CSV/NetCDF/GeoPackage readers,
    # DataFrame handling, connectivity, `_cap_growth_bounds!`) and the whole simulation
    # path (scenario closure, result store/Zarr writes, ...) are JIT-compiled on the
    # first `load_domain` / `run_scenarios` of every session (~60 s and ~80 s cold).
    # Skipped if the data package is absent (e.g. a stripped install), and guarded so a
    # failure degrades coverage rather than breaking `using ADRIA`.
    _wl_run_t0 = time()
    _wl_err = nothing
    let _dpkg = joinpath(pkgdir(@__MODULE__), "test", "data", "Test_domain")
        if isdir(_dpkg)
            redirect_stdio(stdout=devnull, stderr=devnull) do
                try
                    mktempdir() do _out
                        # Run from the temp dir so a user's `./config.toml` is not picked
                        # up by `setup()` / `load_domain`.
                        cd(_out) do
                            # `run_scenarios` calls `setup()`, which resets
                            # ADRIA_OUTPUT_DIR to `./Outputs` (or config.toml) unless
                            # setup has already run. Run it first, then redirect results
                            # to the temp dir, so precompiling never writes into the
                            # user's working directory.
                            setup()
                            withenv("ADRIA_OUTPUT_DIR" => _out) do
                                _dom = load_domain(_dpkg, "45")
                                attach!(_dom, _PrecompileSubmodel())
                                _scens = ADRIA.sample(_dom, 4)
                                run_scenarios(_dom, _scens, "45"; show_progress=false)
                            end
                        end
                    end
                catch err
                    _wl_err = err
                end
            end
        end
    end
    if _wl_err !== nothing
        # Reported after the redirect block so it reaches the real stderr.
        @warn "ADRIA precompile workload for load_domain/run_scenarios failed; " *
            "the first `load_domain`/`run_scenarios` call in each session will be slow." exception =
            _wl_err
    end
    _warn_slow_precompile(
        "load_domain + run_scenarios workload", time() - _wl_run_t0, _WORKLOAD_BUDGET_RUN_S
    )

    _warn_slow_precompile(
        "Entire ADRIA @compile_workload", time() - _wl_t0, _WORKLOAD_BUDGET_TOTAL_S
    )
end

end
