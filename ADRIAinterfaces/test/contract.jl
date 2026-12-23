# Tests of the contract suite itself: well-behaved mocks pass, and each broken mock fails
# exactly the check that targets its fault.

module ContractMocks

using ADRIAinterfaces
using Random
import ADRIAinterfaces:
    phases, step!, record!, init_state, log_specs, parameters, validate, submodel_name,
    prepare

export StreamShrink, GlobalRandMock, AllocMock, NonConcreteMock
export NoStepMock, ScenarioMutator, DupLogMock, ParamClashMock, CoreNamed, ThrowingMock
export ParamShrink, UnseededMock, NondetPrepare, InputsMutator, ConnMutator
export NonNothingStep, NaNMock, DupPhases, NameThrows, ValidateMutator
export CacheLogs, NegSize, CacheMutator, RegexInputs

"""Shrinks cover by a keyed random fraction and logs the mean cover."""
struct StreamShrink <: Submodel end
phases(::StreamShrink) = (AfterDisturbances(),)
submodel_name(::StreamShrink) = :stream_shrink
parameters(::StreamShrink) = [ParamSpec(:stream_shrink_rate, 0.1, (0.0, 0.5))]
function log_specs(::StreamShrink, ctx::SubmodelContext)
    return [LogSpec(:mean_cover, [:timesteps], [ctx.tf])]
end
init_state(::StreamShrink, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) = Ref(0.0)
function step!(
    ::StreamShrink, ::AfterDisturbances, state::Base.RefValue{Float64},
    ctx::SubmodelContext, view::CoralStepView, tstep::Int, year::Int
)::Nothing
    c = cover(view)
    for l in axes(c, 3)
        f = 1.0 - 0.1 * unit_uniform(ctx.streams, tstep, l)
        for s in axes(c, 2), g in axes(c, 1)
            c[g, s, l] *= f
        end
    end
    state[] = sum(c) / length(c)
    return nothing
end
function record!(
    ::StreamShrink, bufs::NamedTuple, state::Base.RefValue{Float64}, t::Int
)::Nothing
    bufs.mean_cover[t] = state[]
    return nothing
end

"""Draws from the global generator instead of its stream."""
struct GlobalRandMock <: Submodel end
phases(::GlobalRandMock) = (AfterDisturbances(),)
submodel_name(::GlobalRandMock) = :global_rand
log_specs(::GlobalRandMock, ctx::SubmodelContext) = [LogSpec(:x, [:timesteps], [ctx.tf])]
init_state(::GlobalRandMock, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) = Ref(0.0)
function step!(
    ::GlobalRandMock, ::AfterDisturbances, state::Base.RefValue{Float64},
    ::SubmodelContext, ::CoralStepView, tstep::Int, year::Int
)::Nothing
    state[] = rand()
    return nothing
end
function record!(
    ::GlobalRandMock, bufs::NamedTuple, state::Base.RefValue{Float64}, t::Int
)::Nothing
    bufs.x[t] = state[]
    return nothing
end

"""Allocates in `step!`, keeping the result in its state so it cannot be optimised away."""
struct AllocMock <: Submodel end
mutable struct AllocState
    v::Vector{Float64}
end
phases(::AllocMock) = (AfterDisturbances(),)
submodel_name(::AllocMock) = :alloc_mock
init_state(::AllocMock, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) =
    AllocState(Float64[])
function step!(
    ::AllocMock, ::AfterDisturbances, state::AllocState, ::SubmodelContext,
    ::CoralStepView, tstep::Int, year::Int
)::Nothing
    state.v = zeros(100)
    return nothing
end

"""The state type depends on a runtime value, so it cannot be inferred."""
struct NonConcreteMock <: Submodel end
submodel_name(::NonConcreteMock) = :non_concrete
init_state(::NonConcreteMock, ::SubmodelContext, ::NamedTuple, rng::AbstractRNG) =
    rand(rng) < 2 ? 1 : "a"

"""Lists a phase it does not implement."""
struct NoStepMock <: Submodel end
phases(::NoStepMock) = (AfterDisturbances(),)
submodel_name(::NoStepMock) = :no_step

"""Changes the scenario table in `validate`."""
struct ScenarioMutator <: Submodel end
submodel_name(::ScenarioMutator) = :scenario_mutator
function validate(::ScenarioMutator, inputs, scenarios)::Nothing
    push!(scenarios, 1)
    return nothing
end

"""Two logs with the same name."""
struct DupLogMock <: Submodel end
submodel_name(::DupLogMock) = :dup_log
function log_specs(::DupLogMock, ctx::SubmodelContext)
    return [LogSpec(:a, [:t], [ctx.tf]), LogSpec(:a, [:t], [ctx.tf])]
end

"""Parameters with a repeated name and without the model's prefix."""
struct ParamClashMock <: Submodel end
submodel_name(::ParamClashMock) = :param_clash
parameters(::ParamClashMock) =
    [ParamSpec(:rate, 0.5, (0.0, 1.0)), ParamSpec(:rate, 0.5, (0.0, 1.0))]

"""Uses the reserved name."""
struct CoreNamed <: Submodel end
submodel_name(::CoreNamed) = :core

"""Throws from `init_state`."""
struct ThrowingMock <: Submodel end
submodel_name(::ThrowingMock) = :throwing
init_state(::ThrowingMock, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) =
    throw(ArgumentError("broken"))

"""Parametric in the type of its fraction, with a method for `ParamShrink{T}`."""
struct ParamShrink{T<:Real} <: Submodel
    frac::T
end
phases(::ParamShrink) = (AfterDisturbances(),)
submodel_name(::ParamShrink) = :param_shrink
function step!(
    sm::ParamShrink{T}, ::AfterDisturbances, ::Nothing, ::SubmodelContext,
    view::CoralStepView, tstep::Int, year::Int
)::Nothing where {T}
    cover(view) .*= (1.0 - Float64(sm.frac))
    return nothing
end

"""Draws from a generator it seeds from entropy."""
struct UnseededMock <: Submodel end
phases(::UnseededMock) = (AfterDisturbances(),)
submodel_name(::UnseededMock) = :unseeded
log_specs(::UnseededMock, ctx::SubmodelContext) = [LogSpec(:x, [:timesteps], [ctx.tf])]
init_state(::UnseededMock, ::SubmodelContext, ::NamedTuple, ::AbstractRNG) = Ref(0.0)
function step!(
    ::UnseededMock, ::AfterDisturbances, state::Base.RefValue{Float64},
    ::SubmodelContext, ::CoralStepView, tstep::Int, year::Int
)::Nothing
    state[] = rand(Random.Xoshiro())
    return nothing
end
function record!(
    ::UnseededMock, bufs::NamedTuple, state::Base.RefValue{Float64}, t::Int
)::Nothing
    bufs.x[t] = state[]
    return nothing
end

"""A cache that differs on every call."""
struct NondetPrepare <: Submodel end
submodel_name(::NondetPrepare) = :nondet_prepare
prepare(::NondetPrepare, ::SubmodelContext) = rand()

"""Writes to `ctx.inputs` in `step!`."""
struct InputsMutator <: Submodel end
phases(::InputsMutator) = (AfterDisturbances(),)
submodel_name(::InputsMutator) = :inputs_mutator
function step!(
    ::InputsMutator, ::AfterDisturbances, ::Nothing, ctx::SubmodelContext,
    ::CoralStepView, tstep::Int, year::Int
)::Nothing
    ctx.inputs[1] += 1.0
    return nothing
end

"""Writes to the connectivity matrix shared with the host."""
struct ConnMutator <: Submodel end
phases(::ConnMutator) = (AfterDisturbances(),)
submodel_name(::ConnMutator) = :conn_mutator
function step!(
    ::ConnMutator, ::AfterDisturbances, ::Nothing, ctx::SubmodelContext,
    ::CoralStepView, tstep::Int, year::Int
)::Nothing
    ctx.connectivity[1, 1] += 1.0
    return nothing
end

"""`step!` returns a value instead of `nothing`."""
struct NonNothingStep <: Submodel end
phases(::NonNothingStep) = (AfterDisturbances(),)
submodel_name(::NonNothingStep) = :non_nothing
function step!(
    ::NonNothingStep, ::AfterDisturbances, ::Nothing, ::SubmodelContext,
    ::CoralStepView, tstep::Int, year::Int
)
    return 1
end

"""Sets a cover cell to NaN."""
struct NaNMock <: Submodel end
phases(::NaNMock) = (AfterDisturbances(),)
submodel_name(::NaNMock) = :nan_mock
function step!(
    ::NaNMock, ::AfterDisturbances, ::Nothing, ::SubmodelContext, view::CoralStepView,
    tstep::Int, year::Int
)::Nothing
    cover(view)[1] = NaN
    return nothing
end

"""Lists the same phase twice."""
struct DupPhases <: Submodel end
phases(::DupPhases) = (AfterDisturbances(), AfterDisturbances())
submodel_name(::DupPhases) = :dup_phases
function step!(
    ::DupPhases, ::AfterDisturbances, ::Nothing, ::SubmodelContext, ::CoralStepView,
    tstep::Int, year::Int
)::Nothing
    return nothing
end

"""Writes to `inputs` in `validate`."""
struct ValidateMutator <: Submodel end
submodel_name(::ValidateMutator) = :validate_mutator
function validate(::ValidateMutator, inputs, scenarios)::Nothing
    inputs[1] += 1.0
    return nothing
end

"""`submodel_name` throws."""
struct NameThrows <: Submodel end
submodel_name(::NameThrows) = throw(ArgumentError("no name"))

"""Sizes a log from the cache, which the host does not have when it sets up results."""
struct CacheLogs <: Submodel end
submodel_name(::CacheLogs) = :cache_logs
prepare(::CacheLogs, ::SubmodelContext) = (; k=3)
function log_specs(::CacheLogs, ctx::SubmodelContext)
    return [LogSpec(:x, [:timesteps], [ctx.cache.k])]
end

"""A log with a negative size."""
struct NegSize <: Submodel end
submodel_name(::NegSize) = :neg_size
log_specs(::NegSize, ::SubmodelContext) = [LogSpec(:x, [:timesteps], [-1])]

"""Writes to its cache in `step!`."""
struct CacheMutator <: Submodel end
phases(::CacheMutator) = (AfterDisturbances(),)
submodel_name(::CacheMutator) = :cache_mutator
prepare(::CacheMutator, ::SubmodelContext) = [0.0]
function step!(
    ::CacheMutator, ::AfterDisturbances, ::Nothing, ctx::SubmodelContext,
    ::CoralStepView, tstep::Int, year::Int
)::Nothing
    ctx.cache[1] += 1.0
    return nothing
end

"""Holds a regular expression in `prepare`, which must compare equal to itself."""
struct RegexInputs <: Submodel end
submodel_name(::RegexInputs) = :regex_inputs
prepare(::RegexInputs, ::SubmodelContext) = (; pattern=r"a+")

end # module

using .ContractMocks

function _failed(rs)
    return Set(r.id for r in rs if !r.passed && !startswith(r.message, "skipped:"))
end

_passed(rs, id::Symbol) = any(r -> r.id === id && r.passed, rs)

@testset "contract suite" begin
    ctx = make_ctx(; n_locs=4, tf=8)
    cr(sm; kw...) = contract_results(sm; ctx, kw...)

    @testset "well-behaved models pass" begin
        for sm in (NoOpMock(), ShrinkMock(0.2), StreamShrink(), ConnMock())
            rs = cr(sm; allocations=true)
            @test isempty(_failed(rs))
            @test any(r -> r.id === :decrease_only && r.passed, rs)
        end
        @test_nowarn test_contract(StreamShrink(); ctx, allocations=true)
        @test _passed(cr(ShrinkMock(0.2); scenarios=[1, 2]), :validate)
    end

    @testset "a model that ignores the seed passes with a note" begin
        r = only(filter(r -> r.id === :reproducible, cr(ShrinkMock(0.2))))
        @test r.passed && occursin("different seed", r.message)
        r = only(filter(r -> r.id === :reproducible, cr(StreamShrink())))
        @test r.passed && isempty(r.message)
    end

    @testset "each fault fails exactly its check" begin
        ids(sm; kw...) = _failed(cr(sm; kw...))
        @test ids(GrowMock(1.1)) == Set([:decrease_only])
        @test ids(FillMock(0.01)) == Set([:decrease_only])
        @test ids(NaNMock()) == Set([:decrease_only])
        @test ids(GlobalRandMock()) == Set([:reproducible, :global_rng])
        @test ids(UnseededMock()) == Set([:reproducible, :global_rng])
        @test ids(AllocMock(); allocations=true) == Set([:allocations])
        @test isempty(ids(AllocMock()))
        @test ids(NonConcreteMock()) == Set([:init_state])
        @test ids(NoStepMock()) == Set([:step_inference])
        @test ids(NonNothingStep()) == Set([:step_inference])
        @test ids(ScenarioMutator(); scenarios=[1, 2]) == Set([:validate])
        @test :log_specs in ids(DupLogMock())
        @test ids(ParamClashMock()) == Set([:parameters])
        @test ids(CoreNamed()) == Set([:name])
        @test ids(NameThrows()) == Set([:name])
        @test ids(NondetPrepare()) == Set([:prepare])
        @test ids(DupPhases()) == Set([:phases])
        @test ids(CacheLogs()) == Set([:log_specs])
        @test :log_specs in ids(NegSize())
        @test :immutable_context in ids(CacheMutator())
        @test isempty(ids(RegexInputs()))
        @test :init_state in ids(ThrowingMock())

        ictx = make_ctx(; n_locs=4, tf=8, inputs=[1.0])
        @test _failed(contract_results(InputsMutator(); ctx=ictx)) ==
            Set([:immutable_context])
        @test _failed(
            contract_results(
                ValidateMutator(); ctx=make_ctx(; tf=8, inputs=[1.0]), scenarios=[1]
            )
        ) == Set([:validate, :immutable_context])
        @test _failed(contract_results(ConnMutator(); ctx=make_ctx(; tf=8))) ==
            Set([:immutable_context])
    end

    @testset "failures say what they prevented" begin
        rs = cr(NameThrows())
        @test only(filter(r -> r.id === :name, rs)).message != ""
        @test any(r -> r.id === :prepare && startswith(r.message, "skipped:"), rs)
        @test !any(r -> r.id === :allocations, rs)
        rs = cr(NameThrows(); allocations=true)
        @test any(r -> r.id === :allocations && startswith(r.message, "skipped:"), rs)

        rs = cr(NondetPrepare())
        @test any(r -> r.id === :init_state && startswith(r.message, "skipped:"), rs)

        rs = cr(ThrowingMock())
        d = only(filter(r -> r.id === :decrease_only, rs))
        @test !d.passed && occursin("broken", d.message)
    end

    @testset "parametric models and one-cell domains pass" begin
        @test isempty(_failed(cr(ParamShrink(0.1))))
        @test isempty(_failed(cr(ParamShrink(1 // 10))))
        one = SubmodelContext(
            3, 1, 1, 6, collect(2000:2005), [:a], fill(10.0, 3), fill(0.5, 3),
            [Float64(i == j) for i in 1:3, j in 1:3], nothing, nothing
        )
        @test isempty(_failed(contract_results(ShrinkMock(0.1); ctx=one)))
    end

    @testset "unusable arguments are reported, not thrown" begin
        short = make_ctx(; tf=1)
        rs = contract_results(StreamShrink(); ctx=short)
        @test _failed(rs) == Set([:setup]) &&
            any(r -> startswith(r.message, "skipped:"), rs)
        @test :setup in _failed(cr(StreamShrink(); cover=zeros(1, 1, 1)))
        @test :setup in _failed(cr(StreamShrink(); dhw=zeros(1)))
        @test :setup in _failed(cr(StreamShrink(); seed=-1))
    end

    @testset "the extension hint is only shown while the extension is not loaded" begin
        e = try
            test_contract(1)
        catch err
            err
        end
        @test e isa MethodError
        @test !occursin("run `using Test`", sprint(showerror, e))
    end
end
