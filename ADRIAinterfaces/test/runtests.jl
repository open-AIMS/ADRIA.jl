using Test
using Random
using ADRIAinterfaces
import ADRIAinterfaces: step!
include("MockSubmodels.jl")
using .MockSubmodels

function make_ctx(;
    n_locs=4, tf=5, inputs=nothing, cache=nothing,
    conn=[Float64(i == j) for i in 1:n_locs, j in 1:n_locs]
)
    return SubmodelContext(
        n_locs, 2, 3, tf, collect(2000:(2000 + tf - 1)), [:a, :b],
        fill(10.0, n_locs), fill(0.5, n_locs), conn, inputs, cache
    )
end

include("contract.jl")

@testset "ADRIAinterfaces" begin
    @testset "Aqua" begin
        using Aqua
        Aqua.test_all(ADRIAinterfaces)
    end

    @testset "interface version" begin
        project = Base.parsed_toml(joinpath(pkgdir(ADRIAinterfaces), "Project.toml"))
        @test ADRIAinterfaces.interface_version() == VersionNumber(project["version"])
    end

    @testset "no-op defaults" begin
        sm = NoOpMock()
        ctx = make_ctx()
        @test submodel_name(sm) === :NoOpMock
        @test phases(sm) == ()
        @test !has_phase(sm, AfterDisturbances())
        @test parameters(sm) == ParamSpec[]
        @test load_inputs(sm, "somewhere") === nothing
        @test load_inputs(sm, "somewhere", DomainInfo(["a"], [2000])) === nothing
        # The three-argument method falls back to a model's two-argument method
        @test load_inputs(ShrinkMock(0.1), "p", DomainInfo(["a"], [2000])) == (; path="p")
        @test validate(sm, nothing, nothing) === nothing
        @test prepare(sm, ctx) === nothing
        @test log_specs(sm, ctx) == LogSpec[]
        @test init_state(sm, ctx, (;), Xoshiro(1)) === nothing

        cov = fill(1.0, 2, 3, 4)
        v = CoralStepView(cov, zeros(4), fill(10.0, 4))
        @test step!(sm, AfterDisturbances(), nothing, ctx, v, 2, 2001) === nothing
        @test cov == fill(1.0, 2, 3, 4)   # default step! leaves cover untouched
        @test record!(sm, (;), nothing, 2) === nothing
    end

    @testset "types" begin
        p = ParamSpec(:m_rate, 0.5, (0, 1))
        @test p.bounds === (0.0, 1.0) && p.dist === :uniform && p.dist_params == [0.0, 1.0]
        @test_throws ArgumentError ParamSpec(:m_rate, 2.0, (0.0, 1.0))
        @test_throws ArgumentError ParamSpec(:m_rate, 0.5, (1.0, 0.0))

        # Additive fields: defaults keep the old behaviour, kind and ptype derive from each other
        @test p.label == "m_rate" && p.kind === :real && p.ptype == "real" && p.constant
        @test ParamSpec(:m, 1, (0, 2); ptype="integer").kind === :integer
        b = ParamSpec(:m_on, 0, (0, 1); kind=:bool)
        @test b.ptype == "categorical" && b.levels == [0.0, 1.0] && b.dist === :categorical
        c = ParamSpec(:m_mode, 2, (0, 2); kind=:categorical, levels=[0, 1, 2], label="Mode")
        @test c.label == "Mode" && c.levels == [0.0, 1.0, 2.0]
        @test_throws ArgumentError ParamSpec(:m_mode, 0, (0, 2); kind=:categorical)
        @test_throws ArgumentError ParamSpec(
            :m_mode, 5, (0, 9); kind=:categorical, levels=[0, 1]
        )
        @test_throws ArgumentError ParamSpec(:m_x, 0, (0, 1); kind=:other)
        @test_throws ArgumentError ParamSpec(:m_x, 0, (0, 1); kind=:real, ptype="integer")
        @test_throws ArgumentError ParamSpec(:m_x, 0.5, (0, 1); kind=:bool)

        s = LogSpec(:l, [:timesteps, :locations], [5, 4]; units="u")
        @test s.size == [5, 4] && s.units == "u" && isempty(s.labels)
        @test_throws ArgumentError LogSpec(:l, [:timesteps], [5, 4])

        bufs = alloc_logs([s, LogSpec(:m, [:timesteps], [5])])
        @test keys(bufs) == (:l, :m)
        @test size(bufs.l) == (5, 4) && all(iszero, bufs.m)
        @test alloc_logs(LogSpec[]) == (;)

        ctx = make_ctx(; inputs=(; x=1))
        ctx2 = with_cache(ctx, [1.0])
        @test ctx2.cache == [1.0] && ctx2.inputs === ctx.inputs
        @test ctx2 isa
            SubmodelContext{@NamedTuple{x::Int},Vector{Float64},Matrix{Float64}}
        @test ctx2.connectivity === ctx.connectivity   # shared, not copied
        @test size(ctx.connectivity) == (ctx.n_locs, ctx.n_locs)

        cov = zeros(2, 3, 4)
        v = CoralStepView(cov, zeros(4), fill(10.0, 4))
        @test cover(v) === cov && length(dhw(v)) == 4 && habitable_area(v)[1] == 10.0
        @test v isa CoralStepView{Array{Float64,3},Vector{Float64}}
    end

    @testset "mock contract" begin
        sm = ShrinkMock(0.25)
        @test has_phase(sm, AfterDisturbances())
        ctx = make_ctx(; inputs=load_inputs(sm, "p"))
        ctx = with_cache(ctx, prepare(sm, ctx))
        @test ctx.cache.n_locs == 4
        bufs = alloc_logs(log_specs(sm, ctx))
        state = init_state(sm, ctx, (;), Xoshiro(1))

        cov = fill(2.0, 2, 3, 4)
        v = CoralStepView(cov, zeros(4), fill(10.0, 4))
        step!(sm, AfterDisturbances(), state, ctx, v, 2, 2001)
        record!(sm, bufs, state, 2)
        @test all(==(1.5), cov)
        @test bufs.mock_calls[2] == 1 && bufs.mock_cover[2] == 2
    end

    @testset "keyed random streams" begin
        id(name::Symbol) = ADRIAinterfaces.submodel_stream_id(name)

        # Golden values: a change here changes every submodel draw for a given seed, and they
        # must be the same on every Julia version
        @test id(:cots) == 0x62b934f33cffc628
        @test ADRIAinterfaces.philox_words(UInt64(0), UInt64(0), 0, 0, 0) == (
            0x16554d9eca36314c, 0xdb20fe9d672d0fdc, 0xd7e772cee186176b, 0x7e68b68aec7ba23b
        )
        s = SubmodelStreams(UInt64(42), :cots)
        @test unit_uniform(s, 1, 2, 3) == 0.8848592661885831
        @test unit_uniform(s, 0) == 0.24760024099071487
        @test rand(stream_rng(s, 0), UInt64) == 0x0c08e9b4bac1b76b

        @testset "core stream ids" begin
            core(name::Symbol) = ADRIAinterfaces.core_stream_id(name)

            # Golden values: a change here changes every core draw for a given seed
            @test core(:recruitment) == 0x6772c149302fb5c0
            @test core(:selection) == 0x5b8c366ceefaedb4

            # Same name, different salt: a core stream never equals a submodel stream
            for n in (:recruitment, :selection, :cots)
                @test core(n) != id(n)
            end
            @test core(:recruitment) != core(:selection)
        end

        @testset "stream ids depend on the name only" begin
            @test id(:cots) == id(:cots)
            @test length(unique(id.([:cots, :COTS, :other, :a, :b]))) == 5
            @test id(:cots) != ADRIAinterfaces.core_stream_id(:cots)
            @test SubmodelStreams(UInt64(1), :cots).stream == id(:cots)

            # Any integer seed type works; a negative seed or index is rejected
            @test SubmodelStreams(42, :cots) == SubmodelStreams(UInt64(42), :cots)
            @test_throws DomainError SubmodelStreams(-1, :cots)
            @test_throws DomainError unit_uniform(s, -1)
            @test_throws DomainError stream_rng(s, 0, -1)
        end

        @testset "draws are keyed, not sequential" begin
            # The same address always gives the same number, whatever was drawn before
            u = unit_uniform(s, 4, 1, 9)
            unit_uniform(s, 5, 1, 9)
            rand(stream_rng(s, 4), 100)
            @test unit_uniform(s, 4, 1, 9) == u

            # Any index, the seed or the submodel changes the draw
            others = [
                unit_uniform(s, 5, 1, 9), unit_uniform(s, 4, 2, 9),
                unit_uniform(s, 4, 1, 8),
                unit_uniform(SubmodelStreams(UInt64(43), :cots), 4, 1, 9),
                unit_uniform(SubmodelStreams(UInt64(42), :other), 4, 1, 9)
            ]
            @test all(!=(u), others)

            @test all(0.0 < unit_uniform(s, t, l) < 1.0 for t in 1:50, l in 1:50)
            @test rand(stream_rng(s, 3, 2), 5) == rand(stream_rng(s, 3, 2), 5)
            @test rand(stream_rng(s, 3, 2), 5) != rand(stream_rng(s, 3, 3), 5)
        end

        @testset "context carries and keeps the streams" begin
            ctx = make_ctx()
            @test ctx.streams == SubmodelStreams(UInt64(0), UInt64(0))
            ctx2 = with_streams(ctx, s)
            @test ctx2.streams === s
            @test with_cache(ctx2, [1.0]).streams === s
            @test ctx2.n_locs == ctx.n_locs && ctx2.cache === ctx.cache
            @test typeof(ctx2) == typeof(ctx)
            @test ctx2.inputs === ctx.inputs && ctx2.connectivity === ctx.connectivity
            @test with_cache(ctx2, [1.0]).connectivity === ctx.connectivity
        end

        @testset "keyed draws do not depend on evaluation order" begin
            ctx = with_streams(make_ctx(), s)
            u1 = [unit_uniform(ctx.streams, t, l) for t in 1:5, l in 1:4]
            u2 = [unit_uniform(ctx.streams, t, l) for l in 1:4, t in 1:5]
            @test u1 == permutedims(u2)
        end
    end

    @testset "type stability and allocations" begin
        s = SubmodelStreams(UInt64(42), :cots)
        @inferred unit_uniform(s, 3, 2)
        @inferred stream_rng(s, 3, 2)
        unit_uniform(s, 3, 2)
        @test (@allocated unit_uniform(s, 3, 2)) == 0

        sm = ShrinkMock(0.01)
        ctx = make_ctx()
        bufs = alloc_logs(log_specs(sm, ctx))
        state = init_state(sm, ctx, (;), Xoshiro(1))
        cov = fill(1.0, 2, 3, 4)
        v = CoralStepView(cov, zeros(4), fill(10.0, 4))

        @inferred step!(sm, AfterDisturbances(), state, ctx, v, 2, 2001)
        @inferred record!(sm, bufs, state, 2)
        @inferred init_state(sm, ctx, (;), Xoshiro(1))
        @inferred has_phase(sm, AfterDisturbances())
        @inferred cover(v)

        # The connectivity matrix is reachable through the context, type-stable and free
        cm = ConnMock()
        cctx = make_ctx(; conn=reshape(collect(1.0:16.0), 4, 4))
        cstate = init_state(cm, cctx, (;), Xoshiro(1))
        @inferred step!(cm, AfterDisturbances(), cstate, cctx, v, 2, 2001)
        get_conn(c) = c.connectivity
        @inferred get_conn(cctx)
        run_conn(cm, cstate, cctx, v) =
            step!(cm, AfterDisturbances(), cstate, cctx, v, 2, 2001)
        run_conn(cm, cstate, cctx, v)
        @test (@allocated run_conn(cm, cstate, cctx, v)) == 0
        @test cstate.total == 3 * sum(1.0:16.0)   # three step! calls above

        # Wrap in functions so the measurement does not include global-scope overhead.
        run_step(sm, state, ctx, v) = step!(sm, AfterDisturbances(), state, ctx, v, 2, 2001)
        run_rec(sm, bufs, state) = record!(sm, bufs, state, 2)
        run_step(sm, state, ctx, v);
        run_rec(sm, bufs, state)  # compile
        @test (@allocated run_step(sm, state, ctx, v)) == 0
        @test (@allocated run_rec(sm, bufs, state)) == 0

        # Defaults are free too
        n = NoOpMock()
        run_noop(n, ctx, v) = step!(n, AfterDisturbances(), nothing, ctx, v, 2, 2001)
        run_noop(n, ctx, v)
        @test (@allocated run_noop(n, ctx, v)) == 0
    end
end
