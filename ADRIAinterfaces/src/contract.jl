# Contract checks for submodels. Test-free: `contract_results` returns plain results, and
# the `test_contract` wrapper (extension `ADRIAinterfacesTestExt`, loaded with `Test`) turns
# them into `@test`s. Included from ADRIAinterfaces.jl.

"""
    ContractResult(id, passed, message)

Outcome of one contract check made by [`contract_results`](@ref): the check `id`, whether it
`passed`, and a `message` (the reason when it failed; a note, for example a warning, when it
passed). A check that could not run because an earlier one failed is reported as failed,
with a message starting with `skipped:`.
"""
struct ContractResult
    id::Symbol
    passed::Bool
    message::String
end

"""
    test_contract(sm::Submodel; ctx::SubmodelContext, kwargs...)::Nothing

Check that `sm` follows the submodel contract, as `@test`s inside a testset named after the
submodel. Needs `Test` to be loaded (`using Test`): the method is provided by the extension
`ADRIAinterfacesTestExt`. The keywords are those of [`contract_results`](@ref), which holds
the list of checks.

# Example

```julia
using Test, ADRIAinterfaces

@testset "my model follows the contract" begin
    ctx = SubmodelContext(...)   # as built by the host, from your own inputs
    test_contract(MyModel(); ctx)
end
```
"""
function test_contract end

"""
    contract_results(
        sm::Submodel; ctx::SubmodelContext, params=nothing, scenarios=nothing,
        ntsteps::Int=10, seed::Integer=1, cover=nothing, dhw=nothing,
        allocations::Bool=false
    )::Vector{ContractResult}

Run the contract checks on `sm` and return one [`ContractResult`](@ref) per check, without
needing `Test`. Exceptions thrown by hooks are caught and reported as failures, and a check
that cannot run because an earlier one failed is reported as failed (`skipped: ...`).

`ctx` is a [`SubmodelContext`](@ref) as the host would build it for `sm`: `inputs` from
your own [`load_inputs`](@ref) (the `cache` is ignored: the suite calls [`prepare`](@ref)
itself, and sets the keyed streams from `seed` and [`submodel_name`](@ref) as the host
does). `ctx.tf` must be at least 2. `params` are the values passed to
[`init_state`](@ref) (default: the declared defaults), `scenarios` the scenario table given
to [`validate`](@ref) (skipped when `nothing`), and `cover` (shape
`n_groups x n_sizes x n_locs`, fractions of habitable area) and `dhw` (per location) the
coral state the hooks see. The hooks are stepped over timesteps `2:min(tf, 1 + ntsteps)`.

Checks, by `id`:

- `:setup`: reported only when it fails: the context and the optional arguments must be
  usable (`ctx.tf >= 2`, and `cover` and `dhw` of the right size).
- `:name`: `submodel_name` returns a `Symbol` that is a valid identifier and not `:core`.
  Other name rules (the names of core logs, duplicates among attached models) are the
  host's: test them by attaching the model with ADRIA's `attach!`.
- `:parameters`: unique names. A name not starting with the submodel name and `_` passes
  with a note, because the host does not require it.
- `:log_specs`: unique names, no negative sizes. Called with the prepared context and,
  as the host does when it sets up the result store, with no cache: both must give the
  same specs.
- `:phases`: a tuple of distinct [`Phase`](@ref)s.
- `:validate`: returns `nothing` and leaves `scenarios` unchanged.
- `:prepare`: gives equal results on two calls (see [`prepare`](@ref)) and leaves
  `ctx.inputs` unchanged.
- `:init_state`: the state is a concrete type, and the hook is inferred. This is stricter
  than the host, which accepts any runtime type, but keeps `step!` type stable.
- `:step_inference`: each listed phase has a `step!` method of the model's own, and
  `step!` and `record!` are inferred to return `nothing`.
- `:decrease_only`: no `step!` raises cover in any cell (exact comparison), and cover
  stays finite and non-negative.
- `:immutable_context`: the run leaves `ctx.inputs`, `ctx.cache`, `ctx.connectivity`,
  `ctx.habitable_area`, `ctx.habitable_fraction`, `ctx.timeframe`, `ctx.group_names` and
  the `dhw` vector unchanged.
- `:reproducible`: two runs with the same `seed` give the same logs and cover. A
  different seed giving the same logs passes with a note.
- `:global_rng`: logs do not depend on the global random number generator (a model that
  calls `rand()` without a stream fails).
- `:allocations`: only with `allocations=true`. `step!` (at the first and last timestep)
  and `record!` allocate nothing after warm-up.
"""
function contract_results(
    sm::Submodel;
    ctx::SubmodelContext,
    params::Union{Nothing,NamedTuple}=nothing,
    scenarios=nothing,
    ntsteps::Int=10,
    seed::Integer=1,
    cover::Union{Nothing,AbstractArray{Float64,3}}=nothing,
    dhw::Union{Nothing,AbstractVector{Float64}}=nothing,
    allocations::Bool=false
)::Vector{ContractResult}
    out = ContractResult[]
    check(id::Symbol, f) = push!(out, _guard(id, f))

    # Report the checks that cannot run after `from` as failed, not as absent
    function stop(from::Symbol, why::String)::Vector{ContractResult}
        for id in _CHECK_ORDER[findfirst(==(from), _CHECK_ORDER):end]
            id === :validate && isnothing(scenarios) && continue
            id === :allocations && !allocations && continue
            push!(out, ContractResult(id, false, "skipped: $why"))
        end
        return out
    end

    named = _guard_value(() -> submodel_name(sm))
    nres = _guard(:name, () -> _check_name(named))
    push!(out, nres)
    nres.passed || return stop(:parameters, "the name check failed")
    name::Symbol = named

    setup = _guard_value(() -> _setup(sm, ctx, params, cover, dhw, ntsteps))
    if setup isa String
        push!(out, ContractResult(:setup, false, setup))
        return stop(:parameters, "the setup failed")
    end
    (; p, cov0, dhw0, ts, frozen) = setup
    ctx0 = with_streams(with_cache(ctx, nothing), SubmodelStreams(UInt64(0), UInt64(0)))

    check(:parameters, () -> _check_parameters(sm, name))
    check(:phases, () -> _check_phases(sm))
    isnothing(scenarios) || check(:validate, () -> _check_validate(sm, ctx, scenarios))

    cache = nothing
    cache_before = nothing
    prepared = _guard(
        :prepare,
        function ()
            inputs_pre = deepcopy(ctx.inputs)
            c1 = prepare(sm, ctx0)
            c2 = prepare(sm, ctx0)
            _same(c1, c2) || return "prepare returned different values on two calls"
            _same(inputs_pre, ctx.inputs) || return "prepare changed ctx.inputs"
            cache = c1
            cache_before = deepcopy(c1)
            return nothing
        end
    )
    push!(out, prepared)
    prepared.passed || return stop(:log_specs, "prepare failed")

    function runctx(s::Integer)::SubmodelContext
        return with_streams(with_cache(ctx, cache), SubmodelStreams(s, name))
    end
    rc = _guard_value(() -> runctx(seed))
    if rc isa String
        push!(out, ContractResult(:setup, false, rc))
        return stop(:log_specs, "the run context could not be built")
    end

    check(:log_specs, () -> _check_log_specs(sm, rc, ctx0))
    check(:init_state, () -> _check_init_inference(sm, rc, p))
    check(:step_inference, () -> _check_step_inference(sm, rc, p, cov0, dhw0))

    run = _guard_value(() -> _run_once(sm, rc, p, cov0, dhw0, ts))
    if run isa String
        push!(out, ContractResult(:decrease_only, false, "the run threw: " * run))
        return stop(:immutable_context, "the run threw")
    end

    push!(
        out, ContractResult(
            :decrease_only, isempty(run.decrease), join(run.decrease, "; ")
        )
    )
    check(
        :immutable_context,
        function ()
            changed = String[]
            for k in keys(frozen)
                _same(getfield(frozen, k), getfield(ctx, k)) ||
                    push!(changed, "ctx.$k")
            end
            _same(cache_before, cache) || push!(changed, "ctx.cache")
            _same(dhw0, run.dhw) || push!(changed, "the dhw vector")
            return isempty(changed) ? nothing : "the run changed " * join(changed, ", ")
        end
    )

    check(
        :reproducible,
        function ()
            again = _run_once(sm, runctx(seed), p, cov0, dhw0, ts)
            _same(run.logs, again.logs) && _same(run.cover, again.cover) ||
                return "two runs with the same seed gave different logs or cover"
            other = _run_once(sm, runctx(UInt64(seed) + 1), p, cov0, dhw0, ts)
            return if _same(run.logs, other.logs) && _same(run.cover, other.cover)
                (
                    :note,
                    "a different seed gave the same results (it may be deterministic)"
                )
            else
                nothing
            end
        end
    )

    check(
        :global_rng,
        function ()
            saved = copy(Random.default_rng())
            try
                Random.seed!(1)
                a = _run_once(sm, runctx(seed), p, cov0, dhw0, ts)
                Random.seed!(2)
                b = _run_once(sm, runctx(seed), p, cov0, dhw0, ts)
                return _same(a.logs, b.logs) && _same(a.cover, b.cover) ? nothing :
                       "results depend on the global random number generator: draw from " *
                       "ctx.streams instead"
            finally
                copy!(Random.default_rng(), saved)
            end
        end
    )

    allocations && check(:allocations, () -> _check_allocations(sm, rc, p, cov0, dhw0, ts))

    return out
end

"""
Order in which the checks of `contract_results` run (after `:name` and `:setup`).
"""
const _CHECK_ORDER = (
    :parameters, :phases, :validate, :prepare, :log_specs, :init_state, :step_inference,
    :decrease_only, :immutable_context, :reproducible, :global_rng, :allocations
)

# --- Helpers -----------------------------------------------------------------------------

"""
    _guard(id, f)::ContractResult

Run the check `f`, which returns `nothing` (pass), a message (fail) or `(:note, message)`
(pass with a note), and turn an exception into a failure.
"""
function _guard(id::Symbol, f)::ContractResult
    try
        r = f()
        r isa ContractResult && return r
        r isa Tuple && return ContractResult(id, true, String(last(r)))
        return isnothing(r) ? ContractResult(id, true, "") :
               ContractResult(id, false, String(r))
    catch e
        return ContractResult(id, false, "threw " * sprint(showerror, e))
    end
end

"""
    _guard_value(f)

Result of `f()`, or the text of the exception it threw.
"""
function _guard_value(f)
    try
        return f()
    catch e
        return sprint(showerror, e)
    end
end

"""
    _safe(f, default)

Result of `f()`, or `default` if it throws.
"""
function _safe(f, default)
    try
        return f()
    catch
        return default
    end
end

"""
    _same(a, b)::Bool

Structural equality: arrays, dicts and the fields of structs are compared recursively and
numbers by `isequal`, with pairs already being compared remembered so that cyclic
structures end. Used instead of `==`, which most state and input types do not define.
Locks and dictionaries keyed by mutable objects can compare unequal to their own copy.
"""
_same(a, b)::Bool = _same(a, b, Set{Tuple{UInt,UInt}}())

_same(a::Number, b::Number, ::Set)::Bool = isequal(a, b)
_same(a::AbstractString, b::AbstractString, ::Set)::Bool = a == b
function _same(a::AbstractArray, b::AbstractArray, seen::Set)::Bool
    size(a) == size(b) || return false
    _seen!(seen, a, b) && return true
    return all(_same(x, y, seen) for (x, y) in zip(a, b))
end
function _same(a::AbstractDict, b::AbstractDict, seen::Set)::Bool
    length(a) == length(b) || return false
    _seen!(seen, a, b) && return true
    return all(haskey(b, k) && _same(v, b[k], seen) for (k, v) in a)
end
function _same(a::T, b::T, seen::Set)::Bool where {T}
    nfields = fieldcount(T)
    (a === b || isequal(a, b)) && return true
    nfields == 0 && return false
    _seen!(seen, a, b) && return true
    return all(
        isdefined(a, i) == isdefined(b, i) &&
        (!isdefined(a, i) || _same(getfield(a, i), getfield(b, i), seen))
        for i in 1:nfields
    )
end
_same(a, b, ::Set)::Bool = false

"""
    _seen!(seen, a, b)::Bool

Whether the pair `(a, b)` of mutable objects is already being compared; records it if not.
"""
function _seen!(seen::Set, a, b)::Bool
    ismutable(a) || return false
    key = (UInt(objectid(a)), UInt(objectid(b)))
    key in seen && return true
    push!(seen, key)
    return false
end

"""
    _default_params(sm::Submodel)::NamedTuple

The declared defaults of the parameters of `sm`, by name, as the host passes them.
"""
function _default_params(sm::Submodel)::NamedTuple
    specs = parameters(sm)
    return NamedTuple{Tuple(s.name for s in specs)}(Tuple(s.default for s in specs))
end

"""
    _default_cover(ctx, cover)::Array{Float64,3}

`cover` if given, otherwise a deterministic cover that is positive in most cells, empty in
one (when there is more than one cell per location), and sums to 0.5 per location.
"""
function _default_cover(ctx::SubmodelContext, cover)::Array{Float64,3}
    isnothing(cover) || return Array{Float64,3}(cover)
    c = zeros(ctx.n_groups, ctx.n_sizes, ctx.n_locs)
    for l in 1:ctx.n_locs, s in 1:ctx.n_sizes, g in 1:ctx.n_groups
        c[g, s, l] = 1.0 + mod(g + 2s + 3l, 3)
    end
    ctx.n_groups * ctx.n_sizes > 1 && ctx.n_locs >= 1 &&
        (c[ctx.n_groups, ctx.n_sizes, 1] = 0.0)
    for l in 1:ctx.n_locs
        c[:, :, l] .*= 0.5 / sum(@view(c[:, :, l]))
    end
    return c
end

"""
    _default_dhw(ctx)::Vector{Float64}

Degree heating weeks rising from 0 to 8 across the locations.
"""
function _default_dhw(ctx::SubmodelContext)::Vector{Float64}
    return collect(range(0.0, 8.0; length=max(ctx.n_locs, 2)))[1:(ctx.n_locs)]
end

"""
    _setup(sm, ctx, params, cover, dhw, ntsteps)

Defaults for the optional arguments of `contract_results`, with their shapes checked, and a
copy of the parts of `ctx` the run must not change, taken before any hook is called.
"""
function _setup(
    sm::Submodel, ctx::SubmodelContext, params, cover, dhw, ntsteps::Int
)::NamedTuple
    ctx.tf >= 2 || throw(ArgumentError("ctx.tf must be at least 2, got $(ctx.tf)"))
    ntsteps >= 1 || throw(ArgumentError("ntsteps must be at least 1, got $ntsteps"))
    length(ctx.timeframe) >= ctx.tf ||
        throw(DimensionMismatch("ctx.timeframe is shorter than ctx.tf"))

    p::NamedTuple = something(params, _safe(() -> _default_params(sm), (;)))
    cov0 = _default_cover(ctx, cover)
    size(cov0) == (ctx.n_groups, ctx.n_sizes, ctx.n_locs) || throw(
        DimensionMismatch(
            "cover has size $(size(cov0)), expected " *
            "$((ctx.n_groups, ctx.n_sizes, ctx.n_locs))"
        )
    )
    dhw0 = isnothing(dhw) ? _default_dhw(ctx) : collect(Float64, dhw)
    length(dhw0) == ctx.n_locs ||
        throw(DimensionMismatch("dhw has length $(length(dhw0)), expected $(ctx.n_locs)"))

    frozen = deepcopy(
        (;
        inputs=ctx.inputs,
        connectivity=ctx.connectivity,
        habitable_area=ctx.habitable_area,
        habitable_fraction=ctx.habitable_fraction,
        timeframe=ctx.timeframe,
        group_names=ctx.group_names
    )
    )

    return (; p, cov0, dhw0, ts=2:min(ctx.tf, 1 + ntsteps), frozen)
end

# --- Individual checks -------------------------------------------------------------------

const _Verdict = Union{Nothing,String,Tuple{Symbol,String}}

function _check_name(name)::_Verdict
    name isa Symbol || return "submodel_name must return a Symbol, got $(repr(name))"
    Base.isidentifier(name) || return "the name :$name is not a valid identifier"
    name === :core && return "the name :core is reserved"
    return nothing
end

function _check_parameters(sm::Submodel, name::Symbol)::_Verdict
    specs = parameters(sm)
    names = [s.name for s in specs]
    allunique(names) || return "parameter names are not unique: $names"
    stray = [n for n in names if !startswith(String(n), "$(name)_")]
    isempty(stray) && return nothing
    return (:note, "parameters not prefixed with \"$(name)_\": $stray")
end

function _check_log_specs(
    sm::Submodel, ctx::SubmodelContext, ctx_store::SubmodelContext
)::_Verdict
    specs = log_specs(sm, ctx)
    names = [s.name for s in specs]
    allunique(names) || return "log names are not unique: $names"
    all(s -> all(>=(0), s.size), specs) || return "a log has a negative size"
    store = try
        log_specs(sm, ctx_store)
    catch err
        return "log_specs failed without a cache, as when the host sets up results: " *
               sprint(showerror, err)
    end
    _same(specs, store) ||
        return "log_specs gave different specs with and without a cache"
    return nothing
end

function _check_phases(sm::Submodel)::_Verdict
    ph = phases(sm)
    ph isa Tuple || return "phases must return a Tuple, got $(typeof(ph))"
    all(p -> p isa Phase, ph) || return "phases must hold Phase instances, got $ph"
    allunique(typeof.(ph)) || return "a phase is listed twice: $ph"
    return nothing
end

function _check_validate(sm::Submodel, ctx::SubmodelContext, scenarios)::_Verdict
    before = deepcopy(scenarios)
    inputs_pre = deepcopy(ctx.inputs)
    r = validate(sm, ctx.inputs, scenarios)
    isnothing(r) || return "validate must return nothing"
    _same(inputs_pre, ctx.inputs) || return "validate changed the inputs"
    _same(before, scenarios) || return "validate changed the scenario table"
    return nothing
end

function _step_args(sm::Submodel, ph::Phase, state, ctx, view)::Type
    return Tuple{typeof(sm),typeof(ph),typeof(state),typeof(ctx),typeof(view),Int,Int}
end

function _check_init_inference(
    sm::Submodel, ctx::SubmodelContext, params::NamedTuple
)::_Verdict
    rng = stream_rng(ctx.streams, 0)
    rt = Base.return_types(
        init_state, Tuple{typeof(sm),typeof(ctx),typeof(params),typeof(rng)}
    )
    (length(rt) == 1 && isconcretetype(only(rt))) ||
        return "init_state is not inferred to a concrete type (got $rt): keep the state " *
               "concretely typed"
    state = init_state(sm, ctx, params, rng)
    isconcretetype(typeof(state)) ||
        return "the state type $(typeof(state)) is not concrete"
    return nothing
end

function _check_step_inference(
    sm::Submodel, ctx::SubmodelContext, params::NamedTuple, cov0, dhw0
)::_Verdict
    state = init_state(sm, ctx, params, stream_rng(ctx.streams, 0))
    view = CoralStepView(copy(cov0), copy(dhw0), ctx.habitable_area)
    msgs = String[]
    for ph in phases(sm)
        sig = _step_args(sm, ph, state, ctx, view)
        meth = Base.which(step!, sig)
        Base.unwrap_unionall(meth.sig).parameters[2] === Submodel &&
            push!(msgs, "$(typeof(ph)) is listed in phases but step! has no method for it")
        rt = Base.return_types(step!, sig)
        (length(rt) == 1 && rt[1] === Nothing) ||
            push!(
                msgs, "step! for $(typeof(ph)) is not inferred to return Nothing (got $rt)"
            )
    end
    bufs = alloc_logs(log_specs(sm, ctx))
    rt = Base.return_types(record!, Tuple{typeof(sm),typeof(bufs),typeof(state),Int})
    (length(rt) == 1 && rt[1] === Nothing) ||
        push!(msgs, "record! is not inferred to return Nothing (got $rt)")
    return isempty(msgs) ? nothing : join(msgs, "; ")
end

"""
    _run_once(sm, ctx, params, cover0, dhw0, ts)

One scenario as the host runs it: allocate logs, `init_state` with the stream rng, then for
each timestep every phase `step!` and `record!`. Returns the logs, final cover and state,
the `dhw` vector the hooks saw, and the violations found (cover that rose, or became
non-finite or negative).
"""
function _run_once(
    sm::Submodel, ctx::SubmodelContext, params::NamedTuple, cover0, dhw0, ts
)::NamedTuple
    bufs = alloc_logs(log_specs(sm, ctx))
    state = init_state(sm, ctx, params, stream_rng(ctx.streams, 0))
    cov = copy(cover0)
    dhw = copy(dhw0)
    view = CoralStepView(cov, dhw, ctx.habitable_area)
    decrease = String[]

    for t in ts
        before = copy(cov)
        for ph in phases(sm)
            step!(sm, ph, state, ctx, view, t, ctx.timeframe[t])
        end
        any(cov .> before) && push!(decrease, "cover increased at timestep $t")
        all(isfinite, cov) || push!(decrease, "cover is not finite at timestep $t")
        any(<(0.0), cov) && push!(decrease, "cover is negative at timestep $t")

        record!(sm, bufs, state, t)
    end

    return (; logs=bufs, cover=cov, state, dhw, decrease=unique(decrease))
end

function _step_allocation(sm, ph, state, ctx, view, t::Int, y::Int)::Int
    return @allocated step!(sm, ph, state, ctx, view, t, y)
end

function _record_allocation(sm, bufs, state, t::Int)::Int
    return @allocated record!(sm, bufs, state, t)
end

function _check_allocations(
    sm::Submodel, ctx::SubmodelContext, params::NamedTuple, cov0, dhw0, ts
)::_Verdict
    bufs = alloc_logs(log_specs(sm, ctx))
    state = init_state(sm, ctx, params, stream_rng(ctx.streams, 0))
    view = CoralStepView(copy(cov0), copy(dhw0), ctx.habitable_area)
    msgs = String[]

    for t in unique((first(ts), last(ts)))
        y = ctx.timeframe[t]
        for ph in phases(sm)
            _step_allocation(sm, ph, state, ctx, view, t, y)   # warm up
            n = _step_allocation(sm, ph, state, ctx, view, t, y)
            n == 0 ||
                push!(msgs, "step! for $(typeof(ph)) allocated $n bytes at timestep $t")
        end
    end
    t = first(ts)
    _record_allocation(sm, bufs, state, t)
    n = _record_allocation(sm, bufs, state, t)
    n == 0 || push!(msgs, "record! allocated $n bytes")

    return isempty(msgs) ? nothing : join(msgs, "; ")
end
