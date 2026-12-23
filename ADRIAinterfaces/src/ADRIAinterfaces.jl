"""
    ADRIAinterfaces

Contracts between the ADRIA run loop and optional submodels (models that run alongside the
coral model, for example a predator or a disease model).

This package holds the contracts (hooks, phases and small concrete types such as
[`SubmodelContext`](@ref) and [`SubmodelStreams`](@ref)) and the counter-based random streams
(Philox4x64-10) that the host and the submodels share. It has no ADRIA types, no model code and
no simulation loop. ADRIA depends on it and calls the hooks defined here at fixed points of a
scenario run; a submodel package (or an ADRIA-side adapter for it) depends on it and implements
them.

# Call order (per scenario run)

1. Once per run: [`validate`](@ref), then [`prepare`](@ref) (read-only; the result is shared
   by all scenarios and threads). [`load_inputs`](@ref) is called once when the submodel is
   attached to a domain.
2. Once per scenario: [`log_specs`](@ref) is queried, log buffers are allocated, and
   [`init_state`](@ref) is called.
3. Every timestep, in each [`Phase`](@ref) the submodel lists in [`phases`](@ref):
   [`step!`](@ref), then [`record!`](@ref).

Within a phase, the order is the one documented on the phase type: core model processes
first, then the submodels in an order chosen by the host (which can affect results, see
[`AfterDisturbances`](@ref)), then the core model carries on.

Every hook has a no-op default, so a submodel implements only what it needs. State returned
by [`init_state`](@ref) and the context/view types are concretely typed so that hooks can be
type-stable and allocation free inside the timestep loop; implementations should keep their
state concrete too.
"""
module ADRIAinterfaces

using Random
using Random: AbstractRNG

export Submodel, Phase, AfterDisturbances
export ParamSpec, LogSpec, DomainInfo, SubmodelContext, CoralStepView
export phases, has_phase, step!, record!, init_state, log_specs, validate, prepare
export load_inputs, parameters, submodel_name
export cover, dhw, habitable_area, with_cache, with_streams, alloc_logs
export SubmodelStreams, stream_rng, unit_uniform
export test_contract, contract_results, ContractResult

public interface_version, philox_words, unit_open, factor_hash
public submodel_stream_id, core_stream_id

"""
    interface_version()::VersionNumber

Version of this interface, which is the version of the ADRIAinterfaces package. Breaking
changes to a hook signature bump the major version; adding phases or optional hooks does not.
"""
interface_version()::VersionNumber = pkgversion(@__MODULE__)

include("random_streams.jl")

# --- Types -------------------------------------------------------------------------------

"""
    Submodel

Supertype of all submodels. Subtype it and implement the hooks you need; the generic
functions below have no-op defaults. Instances are immutable configuration: anything that
changes during a scenario belongs in the state returned by [`init_state`](@ref).
"""
abstract type Submodel end

"""
    Phase

A point in the yearly cycle of the core model at which submodels are stepped. A submodel
lists the phases it takes part in with [`phases`](@ref) and implements
[`step!`](@ref) for each of them. New phases can be added without breaking this interface.
"""
abstract type Phase end

"""
    AfterDisturbances()

The only phase currently called. It happens in each timestep after the core model's
disturbances (bleaching and cyclone mortality) and before survival is propagated to the
coral groups. Order within the phase: core disturbances, then the submodels the host runs,
then survival propagation. The order of the submodels is up to the host and may change;
because each submodel sees the cover left by the ones before it, the order can affect
results, so do not rely on a position.

At this phase a submodel may only reduce coral cover (see [`CoralStepView`](@ref)).
"""
struct AfterDisturbances <: Phase end

"""
    ParamSpec(name, default, bounds; label=string(name), kind=nothing, levels=Float64[],
              ptype=nothing, dist=nothing, dist_params=[bounds...], constant=true,
              description="")

Declaration of one scenario parameter (factor) of a submodel. Plain data (strings, symbols
and numbers only): the host decides how to turn it into a sampled/constant factor (ADRIA
does so in `ADRIA.spec_rows`).

- `name::Symbol`: unique and prefixed with the submodel name, e.g. `:mymodel_rate`.
- `label::String`: human-readable name shown in the parameter table (defaults to `name`).
- `default::Float64` and `bounds::Tuple{Float64,Float64}` (lower, upper). Equal bounds
  declare a constant.
- `kind::Symbol`: `:real`, `:integer`, `:bool` or `:categorical`. Derived from `ptype` when
  not given (`"real"`, `"integer"`, `"categorical"`), `:real` if neither is given.
- `levels::Vector{Float64}`: the values of a `:bool` (`[0, 1]`, filled in) or
  `:categorical` factor (required).
- `ptype::String`: `"real"`, `"integer"` or `"categorical"`. Derived from `kind` when not
  given (`:bool` is `"categorical"`).
- `dist::Symbol`: sampling distribution, with parameters `dist_params` (the full range):
  `:uniform` (lo, hi), `:triang` (lo, hi, mode), `:discrete_ordered` (lo, hi, step),
  `:discrete_uniform` (lo, hi) or `:categorical` (the host uses `levels`, `dist_params` is
  ignored). Defaults
  to `:categorical` for `:bool`/`:categorical` kinds and `:uniform` otherwise.
- `constant::Bool`: if `true` (the default) the factor is held at `default` when sampling
  and `dist_params` is only the range it may be widened to.

Use the keyword constructor: the positional one has changed between releases.
"""
struct ParamSpec
    name::Symbol
    default::Float64
    bounds::Tuple{Float64,Float64}
    ptype::String
    dist::Symbol
    dist_params::Vector{Float64}
    description::String
    label::String
    kind::Symbol
    levels::Vector{Float64}
    constant::Bool
end

const _PARAM_KINDS = (:real, :integer, :bool, :categorical)
const _PTYPE_KIND = Dict(
    "real" => :real, "integer" => :integer, "categorical" => :categorical
)

function ParamSpec(
    name::Symbol, default::Real, bounds::Tuple{<:Real,<:Real};
    ptype::Union{Nothing,AbstractString}=nothing, dist::Union{Nothing,Symbol}=nothing,
    dist_params::AbstractVector{<:Real}=Float64[bounds[1], bounds[2]],
    description::AbstractString="", label::AbstractString=String(name),
    kind::Union{Nothing,Symbol}=nothing, levels::AbstractVector{<:Real}=Float64[],
    constant::Bool=true
)
    lo, hi = Float64(bounds[1]), Float64(bounds[2])
    lo <= hi || throw(ArgumentError("$name: lower bound $lo exceeds upper bound $hi"))
    lo <= default <= hi ||
        throw(ArgumentError("$name: default $default is outside bounds ($lo, $hi)"))

    if kind === nothing
        kind = ptype === nothing ? :real : get(_PTYPE_KIND, String(ptype), nothing)
        kind === nothing && throw(ArgumentError("$name: unknown ptype \"$ptype\""))
    end
    kind in _PARAM_KINDS ||
        throw(ArgumentError("$name: kind must be one of $_PARAM_KINDS, got :$kind"))
    if ptype !== nothing && get(_PTYPE_KIND, String(ptype), kind) !== kind &&
        !(kind === :bool && ptype == "categorical")
        throw(ArgumentError("$name: ptype \"$ptype\" does not match kind :$kind"))
    end
    kind === :bool && !(default in (0, 1)) &&
        throw(ArgumentError("$name: a :bool factor has default 0 or 1"))
    ptype === nothing && (ptype = if kind === :real
        "real"
    elseif kind === :integer
        "integer"
    else
        "categorical"
    end)

    levels = Float64.(levels)
    if kind === :bool
        isempty(levels) && (levels = [0.0, 1.0])
        levels == [0.0, 1.0] ||
            throw(ArgumentError("$name: a :bool factor has levels [0, 1]"))
    elseif kind === :categorical
        length(levels) >= 2 ||
            throw(ArgumentError("$name: a :categorical factor needs at least 2 levels"))
        default in levels ||
            throw(ArgumentError("$name: default $default is not one of the levels"))
    end
    if dist === nothing
        dist = kind in (:bool, :categorical) ? :categorical : :uniform
    end

    return ParamSpec(
        name, Float64(default), (lo, hi), String(ptype), dist,
        Float64.(dist_params), String(description), String(label), kind, levels,
        constant
    )
end

"""
    LogSpec(name, dims, size; labels=Dict(), units="", description="")

Declaration of one per-scenario output log of a submodel. The host allocates a
`Float64` array of `size` for it, passes it to [`record!`](@ref) and returns it among the
run results, grouped by submodel: `submodel_logs.<submodel_name>.<name>`, so `name` only
needs to be unique within the submodel. When the host stores logs in a result set it
appends a scenario axis.

`dims` names each axis (e.g. `[:timesteps, :age_class, :locations]`); `labels` optionally
maps a dim to its labels.
"""
struct LogSpec
    name::Symbol
    dims::Vector{Symbol}
    size::Vector{Int}
    labels::Dict{Symbol,Vector{String}}
    units::String
    description::String
end
function LogSpec(
    name::Symbol, dims::AbstractVector{Symbol}, size::AbstractVector{<:Integer};
    labels::AbstractDict=Dict{Symbol,Vector{String}}(), units::AbstractString="",
    description::AbstractString=""
)
    length(dims) == length(size) ||
        throw(ArgumentError("LogSpec $name: dims and size must have equal length"))
    return LogSpec(
        name, collect(dims), collect(Int, size),
        Dict{Symbol,Vector{String}}(labels), String(units), String(description)
    )
end

"""
    DomainInfo(loc_ids, timeframe)

What a submodel may know about the domain when its inputs are loaded ([`load_inputs`](@ref)):
`loc_ids` (location ids in domain order) and `timeframe` (calendar year of each timestep).
Plain data, so that submodels can align their input files to the domain.
"""
struct DomainInfo
    loc_ids::Vector{String}
    timeframe::Vector{Int}
end

"""
    SubmodelContext{I,C,M}

What a submodel may see about the domain and run; built by the host (once per scenario run)
and passed to [`init_state`](@ref), [`log_specs`](@ref) and [`step!`](@ref). Read-only by
contract. `inputs::I` is the result of [`load_inputs`](@ref) and `cache::C` the result of
[`prepare`](@ref); both concrete type parameters so field access is type-stable.
`connectivity::M` is the domain's connectivity matrix (`M <: AbstractMatrix{Float64}`;
source locations in rows, sink locations in columns, `n_locs x n_locs`, as used by the
core model, i.e. not normalised to transition probabilities). It is shared with the host,
not copied: read-only by contract.

Fields: `n_locs`, `n_groups`, `n_sizes`, `tf` (number of timesteps), `timeframe` (year of
each timestep), `group_names` (functional group names, so submodels map groups by name and
not by position), `habitable_area` (habitable area per location, absolute), `habitable_fraction`
(habitable area as a fraction of each location's area), `connectivity`, `inputs`, `cache`,
`streams` (the [`SubmodelStreams`](@ref) of this submodel in this scenario: keyed random
numbers for every hook; the host sets it per scenario, before that it is a placeholder keyed
by seed 0 and no name).

The constructor without `streams` gives that placeholder.
"""
struct SubmodelContext{I,C,M<:AbstractMatrix{Float64}}
    n_locs::Int
    n_groups::Int
    n_sizes::Int
    tf::Int
    timeframe::Vector{Int}
    group_names::Vector{Symbol}
    habitable_area::Vector{Float64}
    habitable_fraction::Vector{Float64}
    connectivity::M
    inputs::I
    cache::C
    streams::SubmodelStreams
end

function SubmodelContext(
    n_locs::Int, n_groups::Int, n_sizes::Int, tf::Int, timeframe::Vector{Int},
    group_names::Vector{Symbol}, habitable_area::Vector{Float64},
    habitable_fraction::Vector{Float64}, connectivity::AbstractMatrix{Float64}, inputs,
    cache
)::SubmodelContext
    return SubmodelContext(
        n_locs, n_groups, n_sizes, tf, timeframe, group_names, habitable_area,
        habitable_fraction, connectivity, inputs, cache,
        SubmodelStreams(UInt64(0), UInt64(0))
    )
end

"""
    with_cache(ctx::SubmodelContext, cache)

Copy of `ctx` with `cache` set (type parameter `C` follows).
"""
function with_cache(ctx::SubmodelContext, cache)
    return SubmodelContext(
        ctx.n_locs, ctx.n_groups, ctx.n_sizes, ctx.tf, ctx.timeframe, ctx.group_names,
        ctx.habitable_area, ctx.habitable_fraction, ctx.connectivity, ctx.inputs, cache,
        ctx.streams
    )
end

"""
    with_streams(ctx::SubmodelContext, streams::SubmodelStreams)::SubmodelContext

Copy of `ctx` with `streams` set. Called by the host once per scenario.
"""
function with_streams(ctx::SubmodelContext, streams::SubmodelStreams)::SubmodelContext
    return SubmodelContext(
        ctx.n_locs, ctx.n_groups, ctx.n_sizes, ctx.tf, ctx.timeframe, ctx.group_names,
        ctx.habitable_area, ctx.habitable_fraction, ctx.connectivity, ctx.inputs, ctx.cache,
        streams
    )
end

"""
    CoralStepView(cover, dhw, habitable_area)

The only window a [`step!`](@ref) hook has on the coral model at a phase.

- `cover(v)`: coral cover (`n_groups x n_sizes x n_locs`) as a **fraction of each
  location's habitable area** (not absolute area; multiply by `habitable_area` for area).
  **Mutable in place, decrease only**: a hook may reduce any entry (down to zero) and must
  never increase one. The host snapshots cover before the submodel phase and, when any
  submodel is attached, checks per cell that the value after the phase is `<=` the value
  before (exact comparison) and raises an error otherwise, so an increase of any size is
  caught, including one that only offsets a disturbance loss or fills an empty cell. The
  reduction is then propagated to the coral groups through the survival ratio.
- `dhw(v)`: degree heating weeks of this timestep per location. Read-only by contract.
- `habitable_area(v)`: habitable area per location (absolute area). Read-only by contract.

Immutable; the fields are references to host arrays, so building one does not copy.
"""
struct CoralStepView{A<:AbstractArray{Float64,3},V<:AbstractVector{Float64}}
    cover::A
    dhw::V
    habitable_area::V
end

cover(v::CoralStepView) = v.cover
dhw(v::CoralStepView) = v.dhw
habitable_area(v::CoralStepView) = v.habitable_area

# --- Hooks (all with no-op defaults) -------------------------------------------------------

"""
    submodel_name(sm::Submodel)::Symbol

Name of the submodel. It identifies the submodel in messages and provenance records and
names the group of its logs: `submodel_logs.<name>` among the results of a run and
`rs.logs.<name>` in a result set. It must be a `Symbol` that is a valid identifier, unique
among the submodels attached to a domain (define it per instance to attach two instances
of one type), and not `core` or the name of a core log array; the host checks this
when the submodel is attached. Default: the type name.
"""
submodel_name(sm::Submodel)::Symbol = nameof(typeof(sm))

"""
    phases(sm::Submodel)::Tuple

Phases (instances of [`Phase`](@ref) subtypes) in which `sm` is stepped. Default `()`: never
stepped.
"""
phases(::Submodel)::Tuple = ()

"""
    has_phase(sm::Submodel, phase::Phase)::Bool

Whether `phase` is listed in `phases(sm)`.
"""
has_phase(sm::Submodel, phase::Phase)::Bool = any(p -> p isa typeof(phase), phases(sm))

"""
    parameters(sm::Submodel)::Vector{ParamSpec}

Scenario parameters the submodel declares. Default: none.
"""
parameters(::Submodel)::Vector{ParamSpec} = ParamSpec[]

"""
    load_inputs(sm::Submodel, data_path::AbstractString)
    load_inputs(sm::Submodel, data_path::AbstractString, info::DomainInfo)

Called once when the submodel is attached to a domain, with the path of the domain data
package and what is known about the domain ([`DomainInfo`](@ref)). The host calls the
three-argument method, which by default calls the two-argument one, so a submodel that
does not need the domain implements only the latter. Returns the submodel's static inputs
(stored as `ctx.inputs`; must be treated as read-only afterwards). Default: `nothing`.
"""
load_inputs(::Submodel, ::AbstractString) = nothing
load_inputs(sm::Submodel, path::AbstractString, ::DomainInfo) = load_inputs(sm, path)

"""
    validate(sm::Submodel, inputs, scenarios)::Nothing

Called once per run, before any scenario runs, with the scenario table (a `DataFrame`-like
object with one column per factor). Throw an error to reject a run, e.g. when parameters
need inputs the domain does not provide. Must not mutate its arguments. Default: no-op.
"""
validate(::Submodel, inputs, scenarios)::Nothing = nothing

"""
    prepare(sm::Submodel, ctx::SubmodelContext)

Called once per run (after [`validate`](@ref)) with a context whose `cache` is `nothing` and
whose `streams` is a placeholder that is the same for every submodel and scenario: do not draw
from it. Returns a cache (stored as `ctx.cache`) that is **shared read-only** by all scenarios and
threads, e.g. a sparse connectivity matrix. It must be deterministic: two calls with the
same context give equal results (checked by the contract suite). Default: `nothing`.
"""
prepare(::Submodel, ::SubmodelContext) = nothing

"""
    log_specs(sm::Submodel, ctx::SubmodelContext)::Vector{LogSpec}

Output logs the submodel wants. Their names must be unique within the submodel (logs are
grouped by [`submodel_name`](@ref)). Default: none.
"""
log_specs(::Submodel, ::SubmodelContext)::Vector{LogSpec} = LogSpec[]

"""
    alloc_logs(specs::AbstractVector{LogSpec})::NamedTuple

Zero-filled `Float64` buffers, one per spec, keyed by `LogSpec.name`.
"""
function alloc_logs(specs::AbstractVector{LogSpec})::NamedTuple
    return NamedTuple{Tuple(s.name for s in specs)}(Tuple(zeros(s.size...) for s in specs))
end

"""
    init_state(sm::Submodel, ctx::SubmodelContext, params::NamedTuple, rng::AbstractRNG)

Called once per scenario. Returns the mutable per-scenario state handed to
[`step!`](@ref) and [`record!`](@ref). Return a concretely typed value. `params` holds the
submodel's declared parameters by name. `rng` is `stream_rng(ctx.streams, 0)`: a random
stream dedicated to this submodel in this scenario, keyed by the scenario rng_seed and the
[`submodel_name`](@ref), so it does not change when other submodels are attached. Its
sequence is seeded from the address `(0, 0, 0)` of `ctx.streams`, so if you also draw with
`unit_uniform(ctx.streams, 0, ...)` in `init_state`, use a location or other index of at least
1 as the second index. For draws during the run use `ctx.streams` in [`step!`](@ref) (see
[`SubmodelStreams`](@ref)). Default: `nothing`.
"""
init_state(::Submodel, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) = nothing

"""
    step!(sm::Submodel, phase::Phase, state, ctx::SubmodelContext, view::CoralStepView,
          tstep::Int, year::Int)::Nothing

Advance the submodel for one timestep at `phase` (only called for phases in
[`phases`](@ref)). May mutate `state`, and `cover(view)` as the phase's contract allows
(decrease only at [`AfterDisturbances`](@ref)); must not mutate anything else, including
`ctx`. The order in which submodels are stepped within a phase is up to the host and
can affect results: do not rely on it. Default: no-op.

Random numbers: draw from `ctx.streams` (for example `unit_uniform(ctx.streams, tstep, loc)`)
instead of a generator of your own or a shared sequential one. Draws keyed by `tstep` and what
they are for do not depend on the order of hooks, threads or other submodels, so scenarios
can be compared pairwise.
"""
function step!(
    ::Submodel, ::Phase, state, ::SubmodelContext, ::CoralStepView, tstep::Int, year::Int
)::Nothing
    return nothing
end

"""
    record!(sm::Submodel, bufs::NamedTuple, state, tstep::Int)::Nothing

Called once per timestep for every attached submodel, after all submodels' [`step!`](@ref)
calls at [`AfterDisturbances`](@ref) of that timestep (so: all steps, then all records,
each in the host's run order), whether or not the submodel lists any phase. Writes the
timestep's values into `bufs`, the buffers allocated for this submodel from
[`log_specs`](@ref).
Must not mutate coral cover. Default: no-op.
"""
record!(::Submodel, bufs::NamedTuple, state, tstep::Int)::Nothing = nothing

include("contract.jl")

function __init__()
    if isdefined(Base.Experimental, :register_error_hint)
        Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
            if exc.f === test_contract &&
                isnothing(Base.get_extension(ADRIAinterfaces, :ADRIAinterfacesTestExt))
                print(
                    io,
                    "\ntest_contract is provided by an extension: run `using Test` first."
                )
            end
        end
    end
    return nothing
end

end
