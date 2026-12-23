# Plumbing that lets the run loop call the hooks of ADRIAinterfaces on the submodels of a
# domain: the submodels attached to it (see `attach!`). With none attached, no submodel is
# stepped and the run is unchanged (no extra RNG draws).

using TOML: TOML
using ADRIAinterfaces: ADRIAinterfaces
using ADRIAinterfaces: Submodel, SubmodelContext, CoralStepView, AfterDisturbances, LogSpec
using ADRIAinterfaces: DomainInfo

"""
    AttachedSubmodel(model::Submodel, inputs)

A submodel attached to a domain together with the result of `load_inputs` for that domain.
Held in `domain.spec_store.submodels`, in attach order. `overrides` holds one provenance
record per parameter overridden at attach time (see [`attach!`](@ref)).
"""
struct AttachedSubmodel
    model::Submodel
    inputs::Any
    overrides::Vector{Dict{String,Any}}
end
AttachedSubmodel(model::Submodel, inputs)::AttachedSubmodel =
    AttachedSubmodel(model, inputs, Dict{String,Any}[])

"""
    attached_submodels(domain::Domain)::Vector{AttachedSubmodel}

Submodels attached to `domain`, in attach order (empty by default).
"""
attached_submodels(domain::Domain)::Vector{AttachedSubmodel} = domain.spec_store.submodels

"""
Names a submodel may not have: its name is the group its logs are stored and loaded under
(`rs.logs.<name>`). `core` is kept for the core logs.
"""
const RESERVED_SUBMODEL_NAMES = (:core,)

"""
    _reserved_submodel_names()::Tuple

`RESERVED_SUBMODEL_NAMES` and the names of the core log arrays (`CORE_LOG_NAMES`), which
share the log group with the submodel subgroups.
"""
_reserved_submodel_names()::Tuple = (RESERVED_SUBMODEL_NAMES..., Symbol.(CORE_LOG_NAMES)...)

"""
    _check_submodel_name(domain::Domain, model::Submodel)::Symbol

Name of `model` (`ADRIAinterfaces.submodel_name`), which names the group of its logs in the
result set. Throws an `ArgumentError` if the name is not a `Symbol`, is not a valid Julia
identifier, is reserved (`core` or the name of a core log, see
[`_reserved_submodel_names`](@ref)) or is already used by a submodel attached to `domain`.
Two instances of one model type share a name unless the type defines `submodel_name` per
instance, so such instances cannot be attached together otherwise.
"""
function _check_submodel_name(domain::Domain, model::Submodel)::Symbol
    name = ADRIAinterfaces.submodel_name(model)
    name isa Symbol || throw(
        ArgumentError(
            "`submodel_name` of a `$(typeof(model))` returned the $(typeof(name)) " *
            "`$(repr(name))`; it must return a Symbol"
        )
    )

    Base.isidentifier(name) || throw(
        ArgumentError(
            "Submodel name `$name` is not a valid identifier; it names the group of the " *
            "submodel's logs in the result set"
        )
    )
    reserved = _reserved_submodel_names()
    name in reserved && throw(
        ArgumentError(
            "Submodel name `$name` is reserved (reserved names: $(join(reserved, ", ")))"
        )
    )

    any(a -> ADRIAinterfaces.submodel_name(a.model) == name, attached_submodels(domain)) &&
        throw(
            ArgumentError(
                "A submodel named `$name` is already attached; attached submodels need " *
                "distinct names (define `submodel_name` for the instance)"
            )
        )

    return name
end

"""
    _domain_info(domain::Domain)::DomainInfo

What `load_inputs` may know about `domain`: its location ids (domain order) and timeframe.
"""
function _domain_info(domain::Domain)::DomainInfo
    return DomainInfo(
        String.(domain.loc_ids), Vector{Int}(domain.env_layer_md.timeframe)
    )
end

"""
Substrings of factor names that the core model selects factors by (`occursin` in
`run_model` and the sampling filters), so a submodel parameter may not contain them.
"""
const _CORE_FACTOR_PATTERNS = (
    "growth_acceleration", "mb_rate_scale", "linear_extension_scale", "iv_CAq_N"
)

"""
    _resolve_override(model::Symbol, spec::ParamSpec, override)::NamedTuple

Normalise and check one override of `spec` (parameter of submodel `model`) to
`(nominal, dist, dist_params)`: the value of the parameter table's `val`, the `ParamSpec`
`dist` symbol and the `dist_params` (`Vector{Float64}`). Accepted forms, see [`attach!`](@ref):
a number (constant), `[nominal, lo, hi]` (a vector or tuple; keeps the declared `dist`) and
a `Dict` with `:nominal`, `:dist` and `:dist_params`.

Throws a `DomainError` if the range is not inside the declared bounds (or a categorical
value is not a declared level), and an `ArgumentError` for any other invalid override.
"""
function _resolve_override(model::Symbol, spec::ParamSpec, override)::NamedTuple
    who = "Submodel `$model`, parameter `$(spec.name)`"
    blo, bhi = spec.bounds

    if spec.dist === :categorical
        override isa Real || throw(
            ArgumentError(
                "$who: a categorical or bool parameter takes a single declared level " *
                "as override, got $(repr(override))"
            )
        )
        v = Float64(override)
        v in spec.levels || throw(
            DomainError(
                v, "$who: override is not one of the declared levels $(spec.levels)"
            )
        )
        return (; nominal=v, dist=:categorical, dist_params=fill(v, length(spec.levels)))
    end

    dist::Symbol = spec.dist
    nominal::Float64 = spec.default
    params::Vector{Float64} = Float64[]
    if override isa Real
        nominal = Float64(override)
        _, n = _spec_dist(spec)
        params = fill(nominal, n)
        dist === :discrete_ordered && (params[3] = spec.dist_params[3])
    elseif override isa Union{AbstractVector,Tuple}
        (length(override) == 3 && all(x -> x isa Real, override)) || throw(
            ArgumentError(
                "$who: a vector override is [nominal, lo, hi], got $(repr(override))"
            )
        )
        nominal, lo, hi = Float64.(collect(override))
        params = if dist === :triang
            [lo, hi, nominal]
        elseif dist === :discrete_ordered
            [lo, hi, spec.dist_params[3]]
        else
            [lo, hi]
        end
    elseif override isa AbstractDict
        unknown = setdiff(Symbol.(keys(override)), (:nominal, :dist, :dist_params))
        isempty(unknown) || throw(
            ArgumentError(
                "$who: unknown override keys $(collect(unknown)); expected " *
                ":nominal, :dist and :dist_params"
            )
        )
        o = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in override)
        haskey(o, :dist_params) ||
            throw(ArgumentError("$who: a Dict override needs `:dist_params`"))
        dist = Symbol(get(o, :dist, spec.dist))
        allowed =
            spec.kind === :real ? (:uniform, :triang) :
            (:uniform, :discrete_uniform, :discrete_ordered)
        (dist === spec.dist || dist in allowed) || throw(
            ArgumentError(
                "$who: dist :$dist does not suit a :$(spec.kind) parameter " *
                "(allowed: $(join(allowed, ", ")))"
            )
        )
        raw = collect(o[:dist_params])
        nom = get(o, :nominal, spec.default)
        (all(x -> x isa Real, raw) && nom isa Real) || throw(
            ArgumentError("$who: `:nominal` and `:dist_params` must be numbers")
        )
        params = Float64.(raw)
        nominal = Float64(nom)
    else
        throw(
            ArgumentError(
                "$who: override must be a number, [nominal, lo, hi] or a Dict, got " *
                "$(repr(override))"
            )
        )
    end

    n = _NUMERIC_DISTS[dist][2]
    length(params) == n || throw(
        ArgumentError("$who: dist :$dist needs $n dist_params, got $(length(params))")
    )
    lo, hi = params[1], params[2]
    lo <= hi || throw(ArgumentError("$who: lower bound $lo exceeds upper bound $hi"))
    (blo <= lo && hi <= bhi) || throw(
        DomainError(
            (lo, hi),
            "$who: range ($lo, $hi) is outside the declared bounds ($blo, $bhi)"
        )
    )
    (blo <= nominal <= bhi) || throw(
        DomainError(
            nominal,
            "$who: nominal value $nominal is outside the declared bounds ($blo, $bhi)"
        )
    )
    lo <= nominal <= hi || throw(
        ArgumentError("$who: nominal value $nominal is outside the range ($lo, $hi)")
    )
    if spec.kind === :integer && dist !== :uniform
        all(isinteger, (nominal, lo, hi)) || throw(
            ArgumentError(
                "$who: nominal, lo and hi of an integer parameter must be whole numbers"
            )
        )
    end
    if dist === :triang
        (blo <= params[3] <= bhi) || throw(
            DomainError(
                params[3],
                "$who: mode $(params[3]) is outside the declared bounds ($blo, $bhi)"
            )
        )
        lo <= params[3] <= hi ||
            throw(ArgumentError("$who: mode $(params[3]) is outside the range ($lo, $hi)"))
    elseif dist === :discrete_ordered
        params[3] > 0 || throw(ArgumentError("$who: step must be positive"))
    end

    return (; nominal, dist, dist_params=params)
end

"""
    attach!(domain::Domain, model::Submodel; overrides=Dict{Symbol,Any}())::Domain

Attach `model` to `domain`, after the already attached submodels. This is the only way to
attach a submodel. Calls `ADRIAinterfaces.load_inputs(model, dpkg_path, info)` once, with the
domain's location ids and timeframe as `info` (see `_domain_info`), and registers the
parameters the model declares (`ADRIAinterfaces.parameters`) as rows of the domain's
parameter table, with the submodel's name as `component`. They appear in `model_spec`, are
sampled by `sample` and are copied with the domain (`copy`/`deepcopy`).

Parameters are constant at their declared default unless overridden. `overrides` maps
parameter names to one of:

- a number: constant at that value;
- `[nominal, lo, hi]`: the nominal value and sampling range, with the distribution the model
  declared (for `:triang` the mode is the nominal value);
- `Dict(:nominal => v, :dist => :triang, :dist_params => [lo, hi, mode])`: also sets the
  distribution (`:uniform`, `:triang`, `:discrete_uniform` or `:discrete_ordered`, which must
  suit the parameter).

An override replaces the value and `dist_params` of the row, and the range must be inside
the bounds the model declared (which stay available to `set_factor_bounds!`). A categorical
or bool parameter takes one of its declared levels only.

Nothing is changed if an error is thrown. The name of the model must be valid, unique and
not reserved (see `_check_submodel_name`); it may not be the name of a built-in
component either. Parameter names must not already be factors of the domain, be `RCP` or
`env_block`, or contain a substring the core model selects factors by (`growth_acceleration`,
`mb_rate_scale`, `linear_extension_scale`, `iv_CAq_N`). Throws an
`ArgumentError` for these and for an override naming a parameter the model does not
declare or otherwise invalid, and a `DomainError` for an override outside the declared
bounds. Errors of the model's own `load_inputs` (for example a malformed data package
input) pass through unchanged.

Attached parameters never enter the per-scenario random rng_seed (see `scenario_rng_seed`), and a
scenario table without the columns of an attached model is refused by `run_scenarios`.
"""
function attach!(
    domain::Domain, model::Submodel; overrides::AbstractDict=Dict{Symbol,Any}()
)::Domain
    Base.@nospecialize overrides
    name = _check_submodel_name(domain, model)
    string(name) in _component_name.(spec_components()) && throw(
        ArgumentError("Submodel name `$name` is the name of a built-in component")
    )

    store = domain.spec_store
    specs = ADRIAinterfaces.parameters(model)
    names = Symbol[s.name for s in specs]
    dups = [n for n in unique(names) if count(==(n), names) > 1]
    isempty(dups) || throw(
        ArgumentError("Submodel `$name` declares parameters with the same name: $dups")
    )
    reserved = [
        n for n in names if n in (:RCP, :env_block) ||
        any(pat -> occursin(pat, String(n)), _CORE_FACTOR_PATTERNS)
    ]
    isempty(reserved) || throw(
        ArgumentError(
            "Parameter name(s) $reserved of submodel `$name` are not allowed: they are " *
            "reserved or contain a pattern the core model selects factors by " *
            "($(join(_CORE_FACTOR_PATTERNS, ", ")))"
        )
    )
    clash = [n for n in names if haskey(store.row_of, n)]
    isempty(clash) || throw(
        ArgumentError(
            "Parameters of submodel `$name` clash with factors already in the domain: " *
            "$clash"
        )
    )

    rows = try
        spec_rows(specs)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("Submodel `$name`: " * err.msg))
    end

    unknown = [k for k in keys(overrides) if !(Symbol(k) in names)]
    isempty(unknown) || throw(
        ArgumentError(
            "Submodel `$name` has no parameter(s) $(Symbol.(unknown)) to override; its " *
            "parameters are $names"
        )
    )
    ovr = Dict{Symbol,Any}(Symbol(k) => v for (k, v) in overrides)
    length(ovr) == length(overrides) || throw(
        ArgumentError("Submodel `$name`: overrides name the same parameter more than once")
    )
    resolved = Dict{Symbol,NamedTuple}(
        s.name => _resolve_override(name, s, ovr[s.name]) for
        s in specs if haskey(ovr, s.name)
    )

    inputs = ADRIAinterfaces.load_inputs(
        model, String(domain.env_layer_md.dpkg_path), _domain_info(domain)
    )

    for (i, (fn, row)) in enumerate(rows)
        haskey(resolved, fn) || continue
        r = resolved[fn]
        dist_type = r.dist === :categorical ? row.dist : _NUMERIC_DISTS[r.dist][1]
        rows[i] =
            fn => merge(
                row, (; val=r.nominal, dist=dist_type, dist_params=r.dist_params)
            )
    end

    if !isempty(rows)
        first_new = nrow(store.tbl) + 1
        append!(store.tbl, _component_table(String(name), rows))
        for (k, (fn, _)) in enumerate(rows)
            store.row_of[fn] = first_new + k - 1
        end
    end

    records = Dict{String,Any}[
        Dict{String,Any}(
            "model" => String(name), "param" => String(fn), "nominal" => r.nominal,
            "dist" => String(r.dist), "dist_params" => r.dist_params
        ) for (fn, r) in resolved
    ]
    sort!(records; by=r -> r["param"])
    push!(store.submodels, AttachedSubmodel(model, inputs, records))
    return domain
end

"""Remove all submodels attached with [`attach!`](@ref), and their parameter rows."""
function _detach_submodels!(domain::Domain)::Domain
    store = domain.spec_store
    comps = String[String(ADRIAinterfaces.submodel_name(a.model)) for a in store.submodels]
    if !isempty(comps)
        deleteat!(store.tbl, findall(in(comps), store.tbl.component))
        empty!(store.row_of)
        merge!(
            store.row_of,
            Dict{Symbol,Int}(f => i for (i, f) in enumerate(store.tbl.fieldname))
        )
    end
    empty!(store.submodels)
    return domain
end

"""
    submodel_context(domain::Domain, model::Submodel)::SubmodelContext

The `SubmodelContext` of `model` (attached to `domain` with [`attach!`](@ref)) as the run
loop builds it before `prepare`: the domain's dimensions, timeframe, group names, habitable
areas and connectivity, the inputs the model loaded, and no cache. Use it to call
`ADRIAinterfaces.test_contract` on a model with a real domain. Throws an `ArgumentError` if
`model` is not attached to `domain`.
"""
function submodel_context(domain::Domain, model::Submodel)::SubmodelContext
    idx = findfirst(a -> a.model === model, attached_submodels(domain))
    isnothing(idx) && throw(
        ArgumentError(
            "The submodel `$(ADRIAinterfaces.submodel_name(model))` is not attached to " *
            "this domain"
        )
    )

    return _submodel_context(domain, attached_submodels(domain)[idx])
end

# Context for submodel `a`, before `prepare` (cache is `nothing`).
function _submodel_context(domain::Domain, a::AttachedSubmodel)
    return SubmodelContext(
        domain.coral_growth.n_locs,
        domain.coral_growth.n_groups,
        domain.coral_growth.n_sizes,
        length(domain.env_layer_md.timeframe),
        Vector{Int}(domain.env_layer_md.timeframe),
        functional_group_names(),
        loc_k_area(domain),
        Float64.(location_k(domain)),
        domain.conn.data,
        a.inputs,
        nothing
    )
end

"""
    _validate_submodels(domain::Domain, scens::DataFrame)::Nothing

Call `validate` of each attached submodel (once per run, before any scenario runs). Throws an `ArgumentError` naming the submodel if `scens` lacks a parameter
column of an attached submodel.
"""
function _validate_submodels(domain::Domain, scens::DataFrame)::Nothing
    cols = Set(names(scens))
    for a in attached_submodels(domain)
        missing_cols = [
            String(p.name) for
            p in ADRIAinterfaces.parameters(a.model) if !(String(p.name) in cols)
        ]
        isempty(missing_cols) || throw(
            ArgumentError(
                "The scenario table lacks parameter column(s) of the attached submodel " *
                "`$(ADRIAinterfaces.submodel_name(a.model))`: $missing_cols. Sample the " *
                "scenarios from the domain after attaching the submodel."
            )
        )
    end

    for a in attached_submodels(domain)
        ADRIAinterfaces.validate(a.model, a.inputs, scens)
    end
    return nothing
end

"""
    _prepare_submodels(domain::Domain)::Vector{Any}

Call `prepare` of each attached submodel (once per run). The caches are shared, read-only,
by all scenarios and threads.
"""
function _prepare_submodels(domain::Domain)::Vector{Any}
    return Any[
        ADRIAinterfaces.prepare(a.model, _submodel_context(domain, a)) for
        a in attached_submodels(domain)
    ]
end

"""
    _submodel_rng_seed_excluded(domain::Domain)::Vector{String}

Factors left out of the `rng_seed`: all parameters of the attached submodels, so attaching
a model never changes the `rng_seed` of a scenario.
"""
function _submodel_rng_seed_excluded(domain::Domain)::Vector{String}
    return String[
        string(p.name) for a in attached_submodels(domain) for
        p in ADRIAinterfaces.parameters(a.model)
    ]
end

"""
    _rng_seed_factors(domain::Domain)::Vector{String}

Factors that enter the scenario rng_seed: those of the environmental and ecological components
(`RNG_SEED_FACTOR_COMPONENTS`), without `RCP` and the parameters of attached submodels.
Intervention and decision factors are left out so that a counterfactual and its
interventions share a rng_seed.
"""
function _rng_seed_factors(domain::Domain)::Vector{String}
    spec = model_spec(domain)
    names = String.(spec.fieldname[spec.component .∈ Ref(RNG_SEED_FACTOR_COMPONENTS)])
    return setdiff(names, ["RCP"], _submodel_rng_seed_excluded(domain))
end

"""
    _submodel_params(model::Submodel, param_set::YAXArray, factor_names)::NamedTuple

Scenario's values of the parameters a submodel declares. Every declared parameter is
registered as a scenario factor by `attach!`, so a missing one means the `param_set` was not
built for this domain, and an `ArgumentError` is thrown rather than silently using the
declared default.
"""
function _submodel_params(model::Submodel, param_set::YAXArray, factor_names)::NamedTuple
    specs = ADRIAinterfaces.parameters(model)
    names = Tuple(s.name for s in specs)

    missing_names = [string(s.name) for s in specs if !(string(s.name) in factor_names)]
    if !isempty(missing_names)
        throw(
            ArgumentError(
                "Scenario has no factor for parameter(s) $(join(missing_names, ", ")) of " *
                "submodel `$(ADRIAinterfaces.submodel_name(model))`; was the scenario " *
                "set built before the submodel was attached?"
            )
        )
    end

    vals = Tuple(Float64(param_set[At(string(s.name))]) for s in specs)
    return NamedTuple{names}(vals)
end

# Per-scenario state of one attached submodel. Concretely typed, so that a tuple of slots
# is stepped without dynamic dispatch.
struct _SubmodelSlot{M<:Submodel,C,S,B<:NamedTuple}
    model::M
    ctx::C
    state::S
    bufs::B
end

"""
    _init_submodels(domain, param_set, factor_names, caches, rng_seed)::Tuple

Per scenario: for each attached submodel, build its context (with its keyed random streams,
keyed by the scenario `rng_seed` and the submodel name), allocate its logs and call
`init_state`. Returns a tuple of slots (empty when no submodel is attached).
"""
function _init_submodels(
    domain::Domain, param_set::YAXArray, factor_names, caches::Vector{Any}, rng_seed::UInt64
)::Tuple
    subs = attached_submodels(domain)
    slots = []
    for (i, a) in enumerate(subs)
        params = _submodel_params(a.model, param_set, factor_names)
        streams = ADRIAinterfaces.SubmodelStreams(
            rng_seed, ADRIAinterfaces.submodel_name(a.model)
        )
        ctx = ADRIAinterfaces.with_streams(
            ADRIAinterfaces.with_cache(_submodel_context(domain, a), caches[i]), streams
        )
        specs = ADRIAinterfaces.log_specs(a.model, ctx)
        _check_unique_log_names(ADRIAinterfaces.submodel_name(a.model), specs)
        bufs = ADRIAinterfaces.alloc_logs(specs)
        state = ADRIAinterfaces.init_state(a.model, ctx, params, stream_rng(streams, 0))
        push!(slots, _SubmodelSlot(a.model, ctx, state, bufs))
    end

    return Tuple(slots)
end

"""
    _check_unique_log_names(submodel::Symbol, specs::AbstractVector{LogSpec})::Nothing

Throw an `ArgumentError` if `specs` declares a log name twice. Log names need only be
unique within a submodel: logs are grouped by submodel name.
"""
function _check_unique_log_names(submodel::Symbol, specs::AbstractVector{LogSpec})::Nothing
    names = [s.name for s in specs]
    length(unique(names)) == length(names) || throw(
        ArgumentError("Submodel `$submodel` declares logs with the same name: $names")
    )

    return nothing
end

"""
    _submodel_logs(slots::Tuple)::NamedTuple

Logs of the attached submodels of a run that have any, grouped by submodel name:
`(name = (log = buffer, ...), ...)`, in attach order. Returned by `run_model` as
`submodel_logs`; these are the logs written to the result store (see
`_submodel_log_results`).
"""
function _submodel_logs(slots::Tuple)::NamedTuple
    logging = filter(s -> !isempty(s.bufs), collect(Any, slots))
    isempty(logging) && return (;)

    names = Tuple(ADRIAinterfaces.submodel_name(s.model) for s in logging)
    return NamedTuple{names}(Tuple(s.bufs for s in logging))
end

"""
    _step_submodels!(slots, phase, view, tstep, year)::Nothing

Phase hook position: after core disturbances (bleaching, cyclones), before survival is
propagated. Submodels step in attach order, then record.

Function barrier: `slots` is only known as an abstract `Tuple` in `run_model`, so each call
to these hooks is a dynamic dispatch. The callee is compiled for the concrete slot types
(once per submodel combination) and is type-stable inside, and the time loop is not
recompiled per combination. The dispatch boxes some arguments (tens of bytes per step).
`@noinline` is not what makes the barrier; it keeps the calls out-of-line, as does the
`@noinline` on `_check_decrease_only`, which keeps its error path out of `run_model`.
"""
@noinline function _step_submodels!(
    slots::Tuple, phase::ADRIAinterfaces.Phase, view::CoralStepView, tstep::Int, year::Int
)::Nothing
    foreach(slots) do s
        if ADRIAinterfaces.has_phase(s.model, phase)
            ADRIAinterfaces.step!(s.model, phase, s.state, s.ctx, view, tstep, year)
        end
    end
    return nothing
end

@noinline function _record_submodels!(slots::Tuple, tstep::Int)::Nothing
    foreach(s -> ADRIAinterfaces.record!(s.model, s.bufs, s.state, tstep), slots)
    return nothing
end

"""
    _check_decrease_only(before, after, tstep)

Enforce the submodel contract that cover may only decrease: per cell, `after <= before`
(exact), where `before` is the cover snapshot taken just before the submodel phase.
Only called when a submodel is attached. The comparison is exact on purpose,
so a submodel that rescales cover must not round a value up by even one ulp. NaN and
negative values also fail.

Caveat: if the host ever handed over a negative value (it currently does not), this check
fails whatever the submodel does, since clamping it up to `0.0` is an increase and leaving
it is negative. COTSMod's `clamp!(C_cover_t, 0.0, 1.0)` would then raise here, rather than
silently repair the value.
"""
@noinline function _check_decrease_only(
    before::AbstractArray{Float64,3}, after::AbstractArray{Float64,3}, tstep::Int
)::Nothing
    # Fast path: branch-free reduction (vectorises); same condition as the loop below
    ok = true
    @inbounds @simd for i in eachindex(before, after)
        a = after[i]
        ok &= (a <= before[i]) & !(a < 0.0)
    end
    ok && return nothing

    # Slow path, only on a violation: find the first offending cell and report it
    @inbounds for i in eachindex(before, after)
        if !(after[i] <= before[i]) || after[i] < 0.0
            throw(
                AssertionError(
                    "Submodel increased (or invalidated) coral cover at timestep $(tstep) (cell " *
                    "$(Tuple(CartesianIndices(before)[i]))): $(before[i]) -> $(after[i]). " *
                    "Submodels may only reduce cover."
                )
            )
        end
    end
    return nothing
end

"""
    _manifest_field(name::AbstractString, field::AbstractString)::Union{String,Nothing}

Value of `field` in the entry of package `name` in the active environment's manifest, or
`nothing` when the package or the field is not recorded there or the manifest cannot be
read. Uses only `TOML`, already a dependency.
"""
function _manifest_field(name::AbstractString, field::AbstractString)::Union{String,Nothing}
    try
        manifest = Base.project_file_manifest_path(Base.active_project())
        isnothing(manifest) && return nothing
        entries = get(TOML.parsefile(manifest), "deps", Dict())
        haskey(entries, name) || return nothing
        val = get(first(entries[name]), field, nothing)
        return isnothing(val) ? nothing : String(val)
    catch
        return nothing
    end
end

"""
    _pkg_revision(name::AbstractString)::Union{String,Nothing}

Revision of package `name` that was asked for, as recorded in the active environment's
manifest (`repo-rev`): a commit SHA, or a branch or tag name if that is what was added (so
it does not pin the code by itself; see `_pkg_tree_hash`). `nothing` when it is
not recorded (registered or path packages) or the manifest cannot be read.
"""
_pkg_revision(name::AbstractString)::Union{String,Nothing} =
    _manifest_field(name, "repo-rev")

"""
    _pkg_tree_hash(name::AbstractString)::Union{String,Nothing}

Git tree hash of the installed source of package `name` (`git-tree-sha1` in the active
environment's manifest), which identifies the code exactly; `nothing` when it is not
recorded (path or `dev`ed packages) or the manifest cannot be read.
"""
_pkg_tree_hash(name::AbstractString)::Union{String,Nothing} =
    _manifest_field(name, "git-tree-sha1")

"""
    _package_module(mod::Module)::Module

The package that `mod` belongs to: the parent package if `mod` is a package extension,
otherwise the root module of `mod`.
"""
function _package_module(mod::Module)::Module
    root = Base.moduleroot(mod)
    for pkg in Base.loaded_modules_array()
        pkg !== root && Base.get_extension(pkg, nameof(root)) === root && return pkg
    end
    return root
end

"""
    _model_provenance(model::Submodel)::Dict{String,Any}

Provenance of one attached submodel: its name, its type as `<module>.<TypeName>` (without
type parameters, so it does not depend on what the session imported), the module that
defines the type and the version of the package it belongs to (`nothing` when the module is
not a package, e.g. `Main`). A model living in a package extension reports the package the
extension belongs to (see `_package_module`). `revision` and `tree_hash` are the manifest
`repo-rev` and `git-tree-sha1` of that package, if any.
"""
function _model_provenance(model::Submodel)::Dict{String,Any}
    T = typeof(model)
    mod = parentmodule(T)
    pkg_mod = _package_module(mod)
    ver = pkgversion(pkg_mod)
    pkg = string(nameof(pkg_mod))
    return Dict{String,Any}(
        "name" => string(ADRIAinterfaces.submodel_name(model)),
        "type" => string(mod) * "." * string(nameof(T)),
        "module" => string(mod),
        "version" => isnothing(ver) ? nothing : string(ver),
        "revision" => isnothing(ver) ? nothing : _pkg_revision(pkg),
        "tree_hash" => isnothing(ver) ? nothing : _pkg_tree_hash(pkg)
    )
end

"""
    _provenance_record(domain::Domain)::Dict{String,Any}

What produced a run, written to the result store: ADRIA (with a leading `v`, like the
`ADRIA_VERSION` attr; other versions are plain), Julia and submodel interface versions;
`models`, the attached submodels in attach order (a submodel in a package reports that
package's version, revision and tree hash); and `overrides`, one record per parameter overridden in `attach!`
(`model`, `param`, `nominal`, `dist`, `dist_params`), in attach order (the values the
scenarios took are in `inputs`).
Deterministic for a given run apart from the versions.
"""
function _provenance_record(domain::Domain)::Dict{String,Any}
    models = Dict{String,Any}[
        _model_provenance(a.model) for a in attached_submodels(domain)
    ]

    return Dict{String,Any}(
        "adria_version" => "v" * string(pkgversion(@__MODULE__)),
        "julia_version" => string(VERSION),
        "interface_version" => string(ADRIAinterfaces.interface_version()),
        "models" => models,
        "overrides" =>
            Dict{String,Any}[o for a in attached_submodels(domain) for o in a.overrides]
    )
end
