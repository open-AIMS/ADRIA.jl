# Tests of the contract suite itself: well-behaved mocks pass, and each broken mock fails
# exactly the check that targets its fault.

module ContractMocks

using ADRIAinterfaces
using Random
import ADRIAinterfaces:
    phases, step!, record!, init_state, log_specs, parameters, validate, submodel_name

export StreamShrink, GlobalRandMock, AllocMock, NonConcreteMock
export NoStepMock, ScenarioMutator, DupLogMock, ParamClashMock, CoreNamed, ThrowingMock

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

end # module

using .ContractMocks

function _failed(rs)
    return Set(r.id for r in rs if !r.passed)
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

    @testset "each fault fails its check" begin
        @test :decrease_only in _failed(cr(GrowMock(1.1)))
        @test :decrease_only in _failed(cr(FillMock(0.01)))
        @test :global_rng in _failed(cr(GlobalRandMock()))
        @test :allocations in _failed(cr(AllocMock(); allocations=true))
        @test !(:allocations in _failed(cr(AllocMock())))
        @test :init_state in _failed(cr(NonConcreteMock()))
        @test :step_inference in _failed(cr(NoStepMock()))
        @test :validate in _failed(cr(ScenarioMutator(); scenarios=[1, 2]))
        @test :log_specs in _failed(cr(DupLogMock()))
        @test :parameters in _failed(cr(ParamClashMock()))
        @test :name in _failed(cr(CoreNamed()))
        @test :init_state in _failed(cr(ThrowingMock()))
    end

    @testset "a missing prefix is a note, not a failure" begin
        specs_ok = only(filter(r -> r.id === :parameters, cr(ShrinkMock(0.1))))
        @test specs_ok.passed
    end

    @testset "the suite leaves the global random generator alone" begin
        Random.seed!(7)
        a = rand()
        Random.seed!(7)
        cr(StreamShrink())
        @test rand() == a
    end
end
