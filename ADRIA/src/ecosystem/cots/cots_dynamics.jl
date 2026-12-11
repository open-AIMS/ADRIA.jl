# ADRIA adapter for the crown-of-thorns starfish (COTS) submodel in COTSMod.jl.
#
# ADRIA owns the parameter table, domain wiring, coral-cover tensors, result logging and
# scenario timing. COTSMod owns the COTS state transition, predation, larval dispersal and
# initialisation. Units follow COTSMod: COTS densities are COTS ha^-1.

"""
    cots_runtime_params(param_set::YAXArray)::COTSMod.COTSParams
    cots_runtime_params(params::NamedTuple)::COTSMod.COTSParams

Build COTSMod's runtime parameters from a scenario's `CotsParams` factors, following
`COTS_PARAM_MAP`: from the scenario's parameter set, or from the factor values the run loop
hands to the submodel (`parameters`, by name). Mechanisms that are not exposed as factors
keep COTSMod's defaults (off).
"""
function cots_runtime_params(param_set::YAXArray)::COTSMod.COTSParams
    return _cots_runtime_params(factor -> param_set[At(String(factor))])
end
function cots_runtime_params(params::NamedTuple)::COTSMod.COTSParams
    return _cots_runtime_params(factor -> getproperty(params, factor))
end

"""
    _cots_runtime_params(factor_value)

Build `COTSMod.COTSParams` from `factor_value(factor)`, which returns the value of each COTS
factor.
"""
function _cots_runtime_params(factor_value)::COTSMod.COTSParams
    kwargs = (
        field => _cots_param_value(factor, factor_value(factor))
        for (factor, field) in pairs(COTS_PARAM_MAP)
    )
    return COTSMod.COTSParams(; kwargs...)
end

# Convert a factor value to the type COTSMod expects, from the factor's `ptype`
function _cots_param_value(factor::Symbol, val)
    ptype = getproperty(COTS_FACTOR_SPECS, factor).ptype
    ptype == "unordered categorical" && return val == 1
    ptype == "ordered discrete" && return round(Int, val)
    return Float64(val)
end

"""
    cots_inputs(domain::Domain)::CotsInputs

The optional COTS inputs of `domain`. Domain types that do not carry any (e.g. ReefMod)
have none; `ADRIADomain` returns those loaded from its data package.
"""
cots_inputs(::Domain)::CotsInputs = CotsInputs()

"""
    cots_connectivity(domain::Domain)

The source-to-sink connectivity used for COTS larval dispersal: the data package's
`cots_connectivity/` when it has one (see `CotsInputs`), else the coral connectivity.
"""
function cots_connectivity(domain::Domain)
    conn = cots_inputs(domain).conn
    return isnothing(conn) ? domain.conn : conn
end

"""
    check_cots_settings(inputs::CotsInputs, separated::Bool, conn_mode::Integer, outbreak_production::Real)

Throw an `ErrorException` when a scenario with COTS on asks for something the domain's
`inputs` cannot supply. Call this for COTS-on scenarios only.
"""
function check_cots_settings(
    inputs::CotsInputs, separated::Bool, conn_mode::Integer, outbreak_production::Real
)::Nothing
    forcing = inputs.reef_forcing
    (separated || conn_mode != 0) && isnothing(forcing) &&
        error(
            "Separated recruitment and annual larval connectivity need annual reef " *
            "connectivity in the data package (cots_connectivity/annual_forcing/)"
        )
    outbreak_production > 0.0 && !separated &&
        error("External outbreak supply needs separated recruitment")
    outbreak_production > 0.0 && isempty(forcing.outbreak_years) &&
        error("External outbreak supply needs an outbreak boundary in the data package")
    return nothing
end

"""
    CotsSubmodel()

The crown-of-thorns starfish (COTS) model of COTSMod.jl as an `ADRIAinterfaces.Submodel`.
Every domain runs it implicitly, before the submodels attached to the domain: it takes part
in a scenario when the scenario sets `cots_on` = 1 (`active`). Its factors are
`COTS_PARAM_SPECS`, its inputs those of the data package (`CotsInputs`), and its logs the
`pop` and `condition` logs of the `cots` group (`cots_group_log_specs`).

COTS acts at the `AfterDisturbances` phase: grazing reduces coral cover, then larvae
disperse between locations and arrive from outside the domain.
"""
struct CotsSubmodel <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::CotsSubmodel)::Symbol = COTS_LOG_GROUP
ADRIAinterfaces.phases(::CotsSubmodel)::Tuple = (ADRIAinterfaces.AfterDisturbances(),)
ADRIAinterfaces.parameters(::CotsSubmodel)::Vector{ADRIAinterfaces.ParamSpec} =
    COTS_PARAM_SPECS
ADRIAinterfaces.active(::CotsSubmodel, params::NamedTuple)::Bool = params.cots_on == 1

"""
    ADRIAinterfaces.load_inputs(::CotsSubmodel, dpkg_path, info)

Load the COTS inputs of the data package at `dpkg_path` for the domain described by `info`.
"""
function ADRIAinterfaces.load_inputs(
    ::CotsSubmodel, dpkg_path::AbstractString, info::ADRIAinterfaces.DomainInfo
)::CotsInputs
    return load_cots_inputs(String(dpkg_path), info.loc_ids, info.timeframe)
end

"""
    ADRIAinterfaces.validate(::CotsSubmodel, inputs::CotsInputs, scens)::Nothing

Check every COTS-on scenario in `scens` against the `inputs` the domain provides (see
[`check_cots_settings`](@ref)), so a bad setting fails before any scenario runs.
"""
function ADRIAinterfaces.validate(::CotsSubmodel, inputs::CotsInputs, scens)::Nothing
    "cots_on" in names(scens) || return nothing
    for (i, row) in enumerate(eachrow(scens))
        row.cots_on == 1 || continue
        try
            check_cots_settings(
                inputs,
                row.cots_separated_recruitment == 1,
                round(Int64, row.cots_larval_conn_mode),
                row.cots_external_outbreak_production
            )
        catch err
            err isa ErrorException || rethrow()
            error("Scenario $i: $(err.msg)")
        end
    end
    return nothing
end

"""
    ADRIAinterfaces.prepare(::CotsSubmodel, ctx)::SparseMatrixCSC{Float64,Int64}

The source-to-sink connectivity used for COTS larval dispersal as a sparse matrix, built
once per run and shared by all scenarios: the data package's `cots_connectivity/` when it
has one (see `CotsInputs`), else the coral connectivity.
"""
function ADRIAinterfaces.prepare(
    ::CotsSubmodel, ctx::ADRIAinterfaces.SubmodelContext{CotsInputs}
)::SparseMatrixCSC{Float64,Int64}
    conn = ctx.inputs.conn
    return sparse(isnothing(conn) ? ctx.connectivity : conn.data)
end

"""
Per-scenario state of [`CotsSubmodel`](@ref): the COTSMod population of every location, the
prey map and the settings read from the scenario's `CotsParams` factors.
"""
struct CotsState
    models::COTSMod.COTSState
    prey_map::COTSMod.COTSPreyMap
    conn::SparseMatrixCSC{Float64,Int64}
    inputs::CotsInputs
    separated::Bool
    conn_mode::Int64
    conn_seed::Int64
    outbreak_production::Float64
    mean_reef_conn::Union{Nothing,Matrix{Float64}}
    habitable_fraction::Union{Nothing,Vector{Float64}}
end

"""
    ADRIAinterfaces.init_state(::CotsSubmodel, ctx, params::NamedTuple, rng)::CotsState

Initialise the COTS state for one scenario from its `CotsParams` factors (`params`).
"""
function ADRIAinterfaces.init_state(
    ::CotsSubmodel, ctx::ADRIAinterfaces.SubmodelContext{CotsInputs}, params::NamedTuple,
    rng::AbstractRNG
)::CotsState
    isnothing(ctx.cache) &&
        error(
            "COTS cache not prepared: no scenario given to `_prepare_submodels` had COTS on"
        )
    inputs = ctx.inputs
    separated::Bool = params.cots_separated_recruitment == 1
    conn_mode = round(Int64, params.cots_larval_conn_mode)
    outbreak_production::Float64 = params.cots_external_outbreak_production
    check_cots_settings(inputs, separated, conn_mode, outbreak_production)

    models = COTSMod.initialize_cots(ctx.n_locs, cots_runtime_params(params); rng=rng)
    if !isnothing(inputs.initial_state)
        COTSMod.set_cots_state!(
            models, params.cots_initial_state_scale .* inputs.initial_state
        )
    end

    forcing = inputs.reef_forcing
    # Reef connectivity averaged over the annual matrices (larval connectivity mode 0)
    mean_reef_conn =
        separated && conn_mode == 0 ?
        reduce(+, forcing.reef_connectivity) ./ length(forcing.reef_connectivity) :
        nothing
    # Per-capita grazing converts adults per hectare into habitable-cover fractions
    habitable_fraction =
        params.cots_per_capita_consumption == 1 ? ctx.habitable_fraction : nothing

    return CotsState(
        models,
        # Fast prey: the three Acropora groups; slow prey: the two massive groups
        COTSMod.COTSPreyMap([1, 2, 3], [4, 5]),
        ctx.cache,
        inputs,
        separated,
        conn_mode,
        round(Int64, params.cots_larval_conn_seed),
        outbreak_production,
        mean_reef_conn,
        habitable_fraction
    )
end

"""
    ADRIAinterfaces.log_specs(::CotsSubmodel, ctx)::Vector{LogSpec}

The COTS logs (see [`cots_group_log_specs`](@ref)), sized to the run's timeframe and
locations.
"""
function ADRIAinterfaces.log_specs(
    ::CotsSubmodel, ctx::ADRIAinterfaces.SubmodelContext
)::Vector{ADRIAinterfaces.LogSpec}
    return cots_group_log_specs(ctx.tf, ctx.n_locs)
end

"""
    ADRIAinterfaces.step!(
        ::CotsSubmodel, ::AfterDisturbances, state, ctx, view, tstep, year
    )

Advance the COTS population one year and apply its grazing to the cover in `view`.
"""
function ADRIAinterfaces.step!(
    ::CotsSubmodel, ::ADRIAinterfaces.AfterDisturbances, state::CotsState,
    ::ADRIAinterfaces.SubmodelContext, view::ADRIAinterfaces.CoralStepView, tstep::Int,
    year::Int
)::Nothing
    return cots_step!(state, ADRIAinterfaces.cover(view), tstep, year)
end

"""
    ADRIAinterfaces.record!(::CotsSubmodel, bufs, state::CotsState, tstep::Int)::Nothing

Record each location's COTS densities (`bufs.pop`, timesteps x 3 x locations) and body
condition (`bufs.condition`, timesteps x locations) for `tstep`.
"""
function ADRIAinterfaces.record!(
    ::CotsSubmodel, bufs::NamedTuple, state::CotsState, tstep::Int
)::Nothing
    for (loc, model) in enumerate(state.models)
        bufs.pop[tstep, :, loc] .= model.N
        bufs.condition[tstep, loc] = model.body_condition
    end
    return nothing
end

"""
    cots_step!(cots::CotsState, coral_cover, tstep::Int64, year::Int64)

Advance COTS one year: grazing on `coral_cover` (groups x sizes x locations), then larval
dispersal between locations and larvae arriving from outside the domain. `tstep` is the
timestep index and `year` its calendar year.
"""
function cots_step!(
    cots::CotsState, coral_cover::AbstractArray{Float64,3}, tstep::Int64, year::Int64
)::Nothing
    models = cots.models
    forcing = cots.inputs.reef_forcing

    COTSMod.apply_predation!(
        coral_cover, models, cots.prey_map; habitable_fraction=cots.habitable_fraction
    )
    if cots.separated
        isnothing(cots.inputs.larval_survival) || COTSMod.scale_larval_production!(
            models, @view(cots.inputs.larval_survival[tstep, :])
        )
        isnothing(cots.inputs.settlement_modifier) ||
            COTSMod.scale_settlement!(models, cots.inputs.settlement_modifier)
    end

    forcing_idx = 0  # 0 = no annual matrix in use
    if cots.conn_mode == 0 && !cots.separated
        COTSMod.disperse_larvae!(models, cots.conn)
    elseif cots.conn_mode == 0
        COTSMod.disperse_larvae_by_reef!(
            models, cots.mean_reef_conn, forcing.site_to_reef;
            reef_areas=forcing.reef_habitable_area_ha
        )
    else
        forcing_idx = larval_conn_index(
            forcing, tstep - 1, cots.conn_mode, cots.conn_seed
        )
        COTSMod.disperse_larvae_by_reef!(
            models, forcing.reef_connectivity[forcing_idx], forcing.site_to_reef;
            reef_areas=cots.separated ? forcing.reef_habitable_area_ha : nothing
        )
    end

    if cots.outbreak_production > 0.0
        # The supply is passed as both the potential and the pelagic (post-survival)
        # supply, so pelagic survival is not applied again
        supply = outbreak_supply_by_location(
            forcing, forcing_idx, year, cots.outbreak_production
        )
        COTSMod.apply_external_larval_supply!(models, supply, supply)
    end
    return nothing
end

"""
    cots_log_specs(tf::Int, n_locs::Int)::Vector{LogSpec}
    cots_log_specs(domain::Domain)::Vector{LogSpec}

The output logs of the COTS submodel, as `LogSpec`s: `cots_pop_log` (COTS density by age
class, per hectare) and `cots_condition_log` (body condition). In a result set they are
`rs.logs.cots.pop` and `rs.logs.cots.condition`, stored as `logs/cots/pop` and
`logs/cots/condition` (see `COTS_LOG_NAMES` and [`cots_group_log_specs`](@ref)).
`CotsSubmodel` declares these as its `log_specs`.
"""
function cots_log_specs(tf::Int, n_locs::Int)::Vector{ADRIAinterfaces.LogSpec}
    return [
        ADRIAinterfaces.LogSpec(
            :cots_pop_log, [:timesteps, :age_class, :locations], [tf, 3, n_locs];
            labels=Dict(:age_class => ["recruits", "juveniles", "adults"]),
            units="COTS ha^-1"
        ),
        ADRIAinterfaces.LogSpec(
            :cots_condition_log, [:timesteps, :locations], [tf, n_locs]
        )
    ]
end
function cots_log_specs(domain::Domain)::Vector{ADRIAinterfaces.LogSpec}
    return cots_log_specs(length(timesteps(domain)), domain.coral_growth.n_locs)
end

"""
Group of the COTS logs in a result set (`rs.logs.cots`).
"""
const COTS_LOG_GROUP = :cots

"""
Where the COTS logs live in the `cots` group of a result set, with the model prefix dropped
from the log names (`rs.logs.cots.pop`). This is the explicit mapping from the `LogSpec`
names of `cots_log_specs` to the names in the group. Result sets stored before logs were
grouped hold the arrays flat under the `LogSpec` names (`cots_pop_log`); they load through
the same mapping.
"""
const COTS_LOG_NAMES = (cots_pop_log=:pop, cots_condition_log=:condition)

"""
    cots_group_log_specs(tf::Int, n_locs::Int)::Vector{LogSpec}
    cots_group_log_specs(domain::Domain)::Vector{LogSpec}

[`cots_log_specs`](@ref) with the names the logs have in the `cots` group of a result set,
as given by `COTS_LOG_NAMES` (`pop`, `condition`). These are the logs [`CotsSubmodel`](@ref)
declares.
"""
function cots_group_log_specs(tf::Int, n_locs::Int)::Vector{ADRIAinterfaces.LogSpec}
    return [
        ADRIAinterfaces.LogSpec(
            COTS_LOG_NAMES[s.name], s.dims, s.size;
            labels=s.labels, units=s.units, description=s.description
        ) for s in cots_log_specs(tf, n_locs)
    ]
end
function cots_group_log_specs(domain::Domain)::Vector{ADRIAinterfaces.LogSpec}
    return cots_group_log_specs(length(timesteps(domain)), domain.coral_growth.n_locs)
end

"""
    larval_conn_index(forcing::CotsReefForcing, timestep::Int, mode::Int, seed::Int)::Int

Index of the annual reef matrix used at `timestep`: in turn (`mode` 1) or drawn with a
generator seeded by `seed + timestep` (`mode` 2), so the draws do not depend on other
random numbers in the scenario.
"""
function larval_conn_index(
    forcing::CotsReefForcing, timestep::Int, mode::Int, seed::Int
)::Int
    mode == 1 && return mod1(timestep, length(forcing.years))
    mode == 2 && return rand(MersenneTwister(seed + timestep), eachindex(forcing.years))
    throw(ArgumentError("Larval connectivity mode must be 1 or 2 for annual matrices"))
end

"""
    outbreak_supply_by_location(forcing, forcing_idx, calendar_year, production)::Vector{Float64}

Larvae arriving at each location from outbreaks outside the domain in `calendar_year`:
`production` times the reef's outbreak-boundary coefficient for that year, under annual
matrix `forcing_idx` (0 = the mean over the annual matrices). Zero in years the boundary
does not cover.
"""
function outbreak_supply_by_location(
    forcing::CotsReefForcing, forcing_idx::Int, calendar_year::Int, production::Float64
)::Vector{Float64}
    year_idx = findfirst(==(calendar_year), forcing.outbreak_years)
    isnothing(year_idx) && return zeros(Float64, length(forcing.site_to_reef))
    coefficients = if forcing_idx == 0
        vec(mean(@view(forcing.outbreak_supply[:, year_idx, :]); dims=2))
    else
        forcing.outbreak_supply[:, year_idx, forcing_idx]
    end
    return [production * coefficients[reef] for reef in forcing.site_to_reef]
end
