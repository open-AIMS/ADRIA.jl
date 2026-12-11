using Test
using ADRIA
using ADRIA: ADRIAinterfaces, DataFrames
using Random

# Mock submodels are shared with the ADRIAinterfaces package's own tests
@isdefined(MockSubmodels) || include(
    joinpath(pkgdir(ADRIA), "..", "ADRIAinterfaces", "test", "MockSubmodels.jl")
)
using .MockSubmodels
@isdefined(with_temp_output_dir) || include(joinpath(@__DIR__, "output_sandbox.jl"))

if !@isdefined(TEST_DOMAIN_PATH)
    const TEST_DOMAIN_PATH = joinpath(pkgdir(ADRIA), "test", "data", "Test_domain")
end

# Mocks for the submodel name and log checks

"""
Submodel that does nothing, named by its `name` field.
"""
struct NamedMock <: ADRIAinterfaces.Submodel
    name::Symbol
end

ADRIAinterfaces.submodel_name(m::NamedMock) = m.name

"""
Submodel whose `submodel_name` returns a `String` instead of a `Symbol`.
"""
struct StringNamedMock <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::StringNamedMock) = "named"

"""
Submodel that declares two logs with the same name.
"""
struct DupLogMock <: ADRIAinterfaces.Submodel end

function ADRIAinterfaces.log_specs(::DupLogMock, ctx::ADRIAinterfaces.SubmodelContext)
    return [
        ADRIAinterfaces.LogSpec(:same, [:timesteps], [ctx.tf]),
        ADRIAinterfaces.LogSpec(:same, [:timesteps], [ctx.tf])
    ]
end

"""
Submodel with one parameter of each kind: a constant real, a triangular real (sampled unless
overridden), an integer and a categorical.
"""
struct ParamMock <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::ParamMock) = :param_mock
function ADRIAinterfaces.parameters(::ParamMock)
    return [
        ADRIAinterfaces.ParamSpec(:pm_real, 0.5, (0.0, 1.0)),
        ADRIAinterfaces.ParamSpec(
            :pm_tri, 0.3, (0.0, 1.0); dist=:triang, dist_params=[0.0, 1.0, 0.3],
            constant=false
        ),
        ADRIAinterfaces.ParamSpec(
            :pm_int, 2.0, (0.0, 10.0); ptype="integer", dist=:discrete_uniform,
            dist_params=[0.0, 10.0]
        ),
        ADRIAinterfaces.ParamSpec(
            :pm_cat, 1.0, (0.0, 2.0); kind=:categorical, levels=[0.0, 1.0, 2.0]
        )
    ]
end

"""
Submodel declaring a parameter named `pname`, which may clash with an existing factor.
"""
struct ClashMock <: ADRIAinterfaces.Submodel
    pname::Symbol
end

ADRIAinterfaces.submodel_name(::ClashMock) = :clash_mock
function ADRIAinterfaces.parameters(m::ClashMock)
    return [ADRIAinterfaces.ParamSpec(m.pname, 0.5, (0.0, 1.0))]
end

"""
Submodel with one `:discrete_ordered` integer parameter (`do_step`, 0 to 5 in steps of 1).
"""
struct OrderedMock <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::OrderedMock) = :ordered_mock
function ADRIAinterfaces.parameters(::OrderedMock)
    return [
        ADRIAinterfaces.ParamSpec(
            :do_step, 1.0, (0.0, 5.0); ptype="integer", dist=:discrete_ordered,
            dist_params=[0.0, 5.0, 1.0]
        )
    ]
end

"""
Submodel whose `load_inputs` throws.
"""
struct ThrowMock <: ADRIAinterfaces.Submodel end

ADRIAinterfaces.submodel_name(::ThrowMock) = :throw_mock
function ADRIAinterfaces.parameters(::ThrowMock)
    return [ADRIAinterfaces.ParamSpec(:th_p, 0.5, (0.0, 1.0))]
end
ADRIAinterfaces.load_inputs(::ThrowMock, ::AbstractString) = error("no inputs")

"""
Submodel that records the `pm_real` value it is given by each scenario that initialises it.
"""
struct ProbeMock <: ADRIAinterfaces.Submodel
    seen::Vector{Float64}
end

ADRIAinterfaces.submodel_name(::ProbeMock) = :probe_mock
ADRIAinterfaces.parameters(::ProbeMock) =
    [ADRIAinterfaces.ParamSpec(:pm_real, 0.5, (0.0, 1.0))]
function ADRIAinterfaces.active(m::ProbeMock, params::NamedTuple)
    push!(m.seen, params.pm_real)
    return false
end

"""
    _rel_cover(res)

Relative cover (timesteps x locations) of a run_model/run_scenario result as the result
store holds it: values below `ENV["ADRIA_THRESHOLD"]` set to zero, then converted to
Float32 (as in `_collect_scenario_results`), so it can be compared exactly with
`rs.outcomes`.
"""
function _rel_cover(res)
    x = ADRIA.relative_cover(res.raw)
    vals = copy(hasproperty(x, :data) ? x.data : x)
    vals[vals .< parse(Float32, ENV["ADRIA_THRESHOLD"])] .= 0.0
    return Float32.(vals)
end

"""
    _hook_phase_loop!(slots_ref, before, view, tf)

The submodel phase of the run loop (snapshot, step, decrease-only check, record) over
timesteps 2:tf, as `run_model` calls it. `slots_ref[]` is read inside, so with a
`Ref{Tuple}` the slots are only known as an abstract `Tuple` (as in `run_model`), with a
concretely typed `Ref` they are known exactly.
"""
function _hook_phase_loop!(slots_ref, before, view, tf)
    for tstep in 2:tf
        slots = slots_ref[]
        copyto!(before, ADRIAinterfaces.cover(view))
        ADRIA._step_submodels!(
            slots, ADRIAinterfaces.AfterDisturbances(), view, tstep, 2000 + tstep
        )
        ADRIA._check_decrease_only(before, ADRIAinterfaces.cover(view), tstep)
        ADRIA._record_submodels!(slots, tstep)
    end
    return nothing
end

@testset "Submodel hooks in the run loop" begin
    dom = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
    scens = ADRIA.sample(dom, 4)
    row = scens[2, :]
    # Scenarios for domains with ShrinkMock attached: its parameter `mock_on` is a column
    scens_m = DataFrames.hcat(scens, DataFrames.DataFrame(; mock_on=ones(size(scens, 1))))
    row_m = scens_m[2, :]
    tf = length(dom.env_layer_md.timeframe)

    @testset "no submodels attached by default" begin
        @test isempty(ADRIA.attached_submodels(dom))
    end

    base = ADRIA.run_scenario(dom, row)
    @test base.submodel_logs == (;)

    @testset "COTS runs as a submodel through the hooks" begin
        # Implicit and first, without being attached; active only with cots_on = 1
        subs = ADRIA._run_submodels(dom)
        @test subs[1].model isa ADRIA.CotsSubmodel && length(subs) == 1
        @test isempty(ADRIA.attached_submodels(dom))

        on = scens[2:2, :]
        on.cots_on .= 1.0
        res = ADRIA.run_scenario(dom, on[1, :])
        @test keys(res.submodel_logs) == (:cots,)
        @test size(res.submodel_logs.cots.pop) == (tf, 3, dom.coral_growth.n_locs)
        @test size(res.submodel_logs.cots.condition) == (tf, dom.coral_growth.n_locs)
        @test any(!=(0.0), res.submodel_logs.cots.pop)

        # A COTS-off scenario has no active submodel; the COTS cache is not prepared
        @test isempty(
            ADRIA._init_submodels(
                dom, ADRIA.DataCube(Vector(row); factors=names(row)), names(row),
                ADRIA._prepare_submodels(dom, DataFrames.DataFrame(row)), Random.Xoshiro(1)
            )
        )
        @test isnothing(ADRIA._prepare_submodels(dom, DataFrames.DataFrame(row))[1])
        @test !isnothing(ADRIA._prepare_submodels(dom, on)[1])

        # The shared cache reaches the scenario's COTS state
        ps = ADRIA.DataCube(Vector(on[1, :]); factors=names(on))
        caches = ADRIA._prepare_submodels(dom, on)
        cslots = ADRIA._init_submodels(dom, ps, names(on), caches, Random.Xoshiro(1))
        @test length(cslots) == 1 && cslots[1].state.conn === caches[1]

        # The habitable fraction from the context reaches the COTS state
        pc = copy(on)
        pc.cots_per_capita_consumption .= 1.0
        pcs = ADRIA._init_submodels(
            dom, ADRIA.DataCube(Vector(pc[1, :]); factors=names(pc)), names(pc),
            ADRIA._prepare_submodels(dom, pc), Random.Xoshiro(1)
        )
        @test pcs[1].state.habitable_fraction == Float64.(ADRIA.location_k(dom))

        # COTS on without a prepared cache is an error, not a silent skip
        @test_throws "COTS cache not prepared" ADRIA._init_submodels(
            dom, ps, names(on), ADRIA._prepare_submodels(dom, DataFrames.DataFrame(row)),
            Random.Xoshiro(1)
        )
    end

    @testset "logs of COTS and an attached submodel, COTS first" begin
        d3 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d3, ShrinkMock(0.1))
        on = scens_m[2:2, :]
        on.cots_on .= 1.0
        res = ADRIA.run_scenario(d3, on[1, :])
        @test keys(res.submodel_logs) == (:cots, :shrink_mock)
        @test any(!=(0.0), res.submodel_logs.cots.pop)
    end

    @testset "submodel names are checked at attach time" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, NamedMock(:one))
        ADRIA.attach!(d2, NamedMock(:two))  # same type, distinct names
        @test length(ADRIA.attached_submodels(d2)) == 2
        @test_throws "already attached" ADRIA.attach!(d2, NamedMock(:one))
        @test_throws "reserved" ADRIA.attach!(d2, NamedMock(:core))
        @test_throws "reserved" ADRIA.attach!(d2, NamedMock(:cots))
        @test_throws "reserved" ADRIA.attach!(d2, NamedMock(:coral_cover_log))
        @test_throws "must return a Symbol" ADRIA.attach!(d2, StringNamedMock())
        @test_throws ArgumentError ADRIA.attach!(d2, NamedMock(Symbol("a b")))
        @test length(ADRIA.attached_submodels(d2)) == 2  # nothing was attached
    end

    @testset "log names must be unique within a submodel" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, DupLogMock())
        @test_throws "same name" ADRIA.run_scenario(d2, row)
    end

    @testset "attached submodels are copied with the domain's spec store" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, NoOpMock())
        @test length(ADRIA.attached_submodels(d2)) == 1
        @test length(ADRIA.attached_submodels(deepcopy(d2))) == 1
        @test length(copy(d2.spec_store).submodels) == 1
        @test isempty(ADRIA.attached_submodels(dom))
    end

    @testset "provenance record lists attached submodels in order" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        calls = Any[]
        ADRIA.attach!(d2, RecordingMock(:b, calls))
        ADRIA.attach!(d2, NoOpMock())
        rec = ADRIA._provenance_record(d2, scens)
        @test [m["name"] for m in rec["models"]] == ["b", "NoOpMock"]
        @test all(m["module"] == "Main.MockSubmodels" for m in rec["models"])
        @test [m["type"] for m in rec["models"]] ==
            ["Main.MockSubmodels.RecordingMock", "Main.MockSubmodels.NoOpMock"]
        @test all(isnothing(m["version"]) for m in rec["models"])  # not a package
        @test rec["interface_version"] == string(ADRIAinterfaces.SUBMODEL_INTERFACE_VERSION)
        @test rec["adria_version"] == "v" * string(pkgversion(ADRIA))
        @test rec["julia_version"] == string(VERSION)
        @test isempty(rec["overrides"])

        # COTS is listed (after attached submodels) only when a scenario has it on
        @test !any(m["name"] == "COTS" for m in rec["models"])
        on = copy(scens)
        on.cots_on[1] = 1
        rec_on = ADRIA._provenance_record(d2, on)
        @test [m["name"] for m in rec_on["models"]] ==
            ["b", "NoOpMock", "COTS"]
        @test rec_on == ADRIA._provenance_record(d2, on)  # deterministic

        cots = rec_on["models"][end]
        @test cots["module"] == "COTSMod"
        @test cots["version"] == string(pkgversion(ADRIA.COTSMod))

        # Revision and tree hash are those the active manifest records for COTSMod
        manifest = Base.project_file_manifest_path(Base.active_project())
        entry = only(ADRIA.TOML.parsefile(manifest)["deps"]["COTSMod"])
        @test cots["revision"] == get(entry, "repo-rev", nothing)
        @test cots["tree_hash"] == get(entry, "git-tree-sha1", nothing)
        @test !isnothing(cots["tree_hash"])  # COTSMod is installed from git, not dev'ed
    end

    @testset "package revision and tree hash are read from the active manifest" begin
        dir = mktempdir()
        write(joinpath(dir, "Project.toml"), "")
        write(
            joinpath(dir, "Manifest.toml"),
            """
            manifest_format = "2.0"

            [[deps.FromGit]]
            git-tree-sha1 = "474a1ccc0cea802731c176a659cc0eb1b54f9aea"
            repo-rev = "main"
            repo-url = "https://example.invalid/FromGit.jl"
            uuid = "00000000-0000-0000-0000-000000000001"
            version = "0.1.0"

            [[deps.Registered]]
            git-tree-sha1 = "0123456789abcdef0123456789abcdef01234567"
            uuid = "00000000-0000-0000-0000-000000000002"
            version = "1.0.0"
            """
        )

        old = Base.ACTIVE_PROJECT[]
        try
            Base.ACTIVE_PROJECT[] = joinpath(dir, "Project.toml")
            @test ADRIA._pkg_revision("FromGit") == "main"  # a branch name, not a SHA
            @test ADRIA._pkg_tree_hash("FromGit") ==
                "474a1ccc0cea802731c176a659cc0eb1b54f9aea"
            @test isnothing(ADRIA._pkg_revision("Registered"))
            @test ADRIA._pkg_tree_hash("Registered") ==
                "0123456789abcdef0123456789abcdef01234567"
            @test isnothing(ADRIA._pkg_revision("NotInManifest"))
            @test isnothing(ADRIA._pkg_tree_hash("NotInManifest"))
        finally
            Base.ACTIVE_PROJECT[] = old
        end
    end

    @testset "a model type in a submodule of a package resolves to the package" begin
        # Fake package `FakeModelPkg` with an empty submodule `Models`, loaded from a path
        # but recorded in the manifest with a revision and tree hash as if from git
        dir = mktempdir()
        pkg_dir = joinpath(dir, "FakeModelPkg")
        mkpath(joinpath(pkg_dir, "src"))
        uuid = "00000000-0000-0000-0000-0000000000f1"
        write(
            joinpath(pkg_dir, "Project.toml"),
            "name = \"FakeModelPkg\"\nuuid = \"$uuid\"\nversion = \"0.3.1\"\n"
        )
        write(
            joinpath(pkg_dir, "src", "FakeModelPkg.jl"),
            "__precompile__(false)\nmodule FakeModelPkg\nmodule Models end\nend\n"
        )
        write(joinpath(dir, "Project.toml"), "[deps]\nFakeModelPkg = \"$uuid\"\n")
        write(
            joinpath(dir, "Manifest.toml"),
            """
            manifest_format = "2.0"

            [[deps.FakeModelPkg]]
            git-tree-sha1 = "1111111111111111111111111111111111111111"
            path = "$(escape_string(pkg_dir))"
            repo-rev = "v0.3.1"
            uuid = "$uuid"
            version = "0.3.1"
            """
        )

        # The package is found through the temporary environment, pushed onto LOAD_PATH
        # (not through "@", which need not be in LOAD_PATH); the active project is set to
        # it as well because the manifest lookup reads the active environment's manifest
        old = Base.ACTIVE_PROJECT[]
        env = joinpath(dir, "Project.toml")
        try
            push!(LOAD_PATH, env)
            Base.ACTIVE_PROJECT[] = env
            fake = Base.require(Main, :FakeModelPkg)

            # The model type lives in the submodule, not the package's root module
            models = Base.invokelatest(getproperty, fake, :Models)
            Core.eval(models, :(struct FakeModel <: $(ADRIAinterfaces.Submodel) end))
            model = Base.invokelatest(() -> models.FakeModel())
            prov = ADRIA._model_provenance(model)
            @test prov["module"] == "FakeModelPkg.Models"
            @test prov["type"] == "FakeModelPkg.Models.FakeModel"
            @test prov["version"] == "0.3.1"
            @test prov["revision"] == "v0.3.1"
            @test prov["tree_hash"] == "1111111111111111111111111111111111111111"
        finally
            filter!(!=(env), LOAD_PATH)
            Base.ACTIVE_PROJECT[] = old
        end
    end

    @testset "attached submodels are written to the store and read back" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, NoOpMock())
        rs = with_temp_output_dir(() -> ADRIA.run_scenarios(d2, scens[1:2, :], "45"))
        models = ADRIA.provenance(rs)[1]["models"]
        @test [m["name"] for m in models] == ["NoOpMock"]
        @test models[1]["type"] == "Main.MockSubmodels.NoOpMock"
    end

    @testset "COTS provenance is written to the store and read back" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, NoOpMock())
        on = scens[1:1, :]
        on.cots_on .= 1
        rs = with_temp_output_dir(() -> ADRIA.run_scenarios(d2, on, "45"))
        prov = only(ADRIA.provenance(rs))
        @test prov == ADRIA._provenance_record(d2, on)
        @test prov["models"][end]["name"] == "COTS"

        # Null fields of a model that is not a package reload as `nothing`
        mock = prov["models"][1]
        @test mock["name"] == "NoOpMock"
        @test isnothing(mock["version"]) && isnothing(mock["revision"]) &&
            isnothing(mock["tree_hash"])
    end

    @testset "a submodel that does nothing leaves the run bit-identical" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, NoOpMock())
        res = ADRIA.run_scenario(d2, row)
        @test isequal(res.raw, base.raw)
        @test res.submodel_logs == (;)
    end

    @testset "hooks are called in order, once per timestep" begin
        calls = Tuple{Symbol,Symbol,Int}[]
        a = RecordingMock(:a, calls)
        b = RecordingMock(:b, calls)
        off = RecordingMock(:off, calls; on=false)
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        for m in (a, off, b)
            ADRIA.attach!(d2, m)
        end
        res = ADRIA.run_scenario(d2, row)

        # Attach, then (direct call) validate and prepare in-line, then per-scenario init
        # for the active submodels only, then steps in attach order followed by records
        @test calls[1:3] == [(:a, :load_inputs, 0), (:off, :load_inputs, 0),
            (:b, :load_inputs, 0)]
        @test calls[4:9] == [(:a, :validate, 0), (:off, :validate, 0), (:b, :validate, 0),
            (:a, :prepare, 0), (:off, :prepare, 0), (:b, :prepare, 0)]
        @test calls[10:11] == [(:a, :init_state, 0), (:b, :init_state, 0)]
        per_step = calls[12:end]
        @test length(per_step) == 4 * (tf - 1)
        for (k, t) in enumerate(2:tf)
            @test per_step[(4 * (k - 1) + 1):(4 * k)] ==
                [(:a, :step!, t), (:b, :step!, t), (:a, :record!, t), (:b, :record!, t)]
        end
        @test !any(c -> c[1] == :off && c[2] in (:init_state, :step!, :record!), calls)

        # Observers do not change the run, and see the cover of the run itself
        @test isequal(res.raw, base.raw)
        @test length(a.seen) == tf - 1 && a.seen == b.seen
        @test all(>=(0.0), a.seen)
    end

    @testset "a submodel reducing cover: decrease-only contract" begin
        frac = 0.2
        seen_calls = Tuple{Symbol,Symbol,Int}[]
        obs = RecordingMock(:obs, seen_calls)
        obs0 = RecordingMock(:obs0, seen_calls)

        # frac = 0: multiplies by 1.0, identical to no submodel
        d0 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d0, ShrinkMock(0.0))
        r0 = ADRIA.run_scenario(d0, row_m)
        @test isequal(r0.raw, base.raw)

        d1 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d1, ShrinkMock(frac))
        ADRIA.attach!(d1, obs)
        r1 = ADRIA.run_scenario(d1, row_m)
        @test all(isfinite, r1.raw)
        @test all(>=(0.0), r1.raw)
        # Cover never exceeds the unreduced run's at the first step (same starting cover)
        @test sum(r1.raw[2, :, :, :]) < sum(base.raw[2, :, :, :])
        @test sum(r1.raw[2, :, :, :]) ≈ (1 - frac) * sum(base.raw[2, :, :, :]) rtol = 1e-6
        # The reduction reaches the next step: its cover reflects it
        @test sum(r1.raw[3, :, :, :]) < sum(base.raw[3, :, :, :])
        # The observer after the reducer saw the reduced cover (and the reducer ran first)
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, obs0)
        ADRIA.run_scenario(d2, row)
        @test obs.seen[1] ≈ (1 - frac) * obs0.seen[1] rtol = 1e-6

        # Logs of the reducer are returned among the results
        @test keys(r1.submodel_logs) == (:shrink_mock,)  # the observer logs nothing
        @test keys(r1.submodel_logs.shrink_mock) == (:mock_cover, :mock_calls)
        @test r1.submodel_logs.shrink_mock.mock_calls[2:tf] == collect(1.0:(tf - 1))
        @test r1.submodel_logs.shrink_mock.mock_cover[2:tf] == collect(2.0:tf)
    end

    @testset "a submodel that adds cover trips the survival assertion" begin
        d1 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d1, GrowMock(1.5))
        @test_throws AssertionError ADRIA.run_scenario(d1, row)
    end

    @testset "an increase that the survival ratio cannot see is caught per cell" begin
        # Cells holding no cover: survival stays 1 whatever is added, so only the
        # per-cell snapshot check can catch it
        d1 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d1, FillMock(1e-6))
        err = try
            ADRIA.run_scenario(d1, row)
            nothing
        catch e
            e
        end
        @test err isa AssertionError
        @test occursin("increased (or invalidated) coral cover", err.msg)

        # An increase that only offsets a disturbance loss (survival 0.9 <= 1 would pass)
        before = fill(0.5, 1, 1, 1)
        @test ADRIA._check_decrease_only(before, fill(0.5, 1, 1, 1), 2) === nothing
        @test ADRIA._check_decrease_only(before, fill(0.4, 1, 1, 1), 2) === nothing
        @test_throws AssertionError ADRIA._check_decrease_only(
            before, fill(0.5 + 1e-12, 1, 1, 1), 2
        )
        @test_throws AssertionError ADRIA._check_decrease_only(
            before, fill(NaN, 1, 1, 1), 2
        )
        @test_throws AssertionError ADRIA._check_decrease_only(
            before, fill(-0.1, 1, 1, 1), 2
        )
    end

    @testset "run_scenario equals the matching slice of run_scenarios" begin
        d1 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d1, ShrinkMock(0.1))
        rs = with_temp_output_dir(() -> ADRIA.run_scenarios(d1, scens_m, "45"))
        single = ADRIA.run_scenario(d1, scens_m[3, :])
        @test _rel_cover(single) == rs.outcomes[:relative_cover][scenarios = 3].data

        # and the reduction is visible against the run without the submodel (scenario 2)
        @test sum(rs.outcomes[:relative_cover][scenarios = 2].data) <
            sum(_rel_cover(base))
    end

    @testset "the context carries the domain's connectivity matrix" begin
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        m = ConnMock()
        ADRIA.attach!(d2, m)
        a = only(ADRIA.attached_submodels(d2))
        ctx = ADRIA._submodel_context(d2, a)
        @test ctx isa ADRIAinterfaces.SubmodelContext
        @test ctx.connectivity === d2.conn.data
        @test size(ctx.connectivity) == (ctx.n_locs, ctx.n_locs)
        @test eltype(ctx.connectivity) === Float64
        @test isconcretetype(typeof(ctx))

        # Reachable from the hooks (inference/allocation: see the ADRIAinterfaces tests)
        st = ADRIAinterfaces.init_state(m, ctx, (;), Random.Xoshiro(1))
        @test st.conn === d2.conn.data
        @inferred ADRIAinterfaces.init_state(m, ctx, (;), Random.Xoshiro(1))
        cov = zeros(ctx.n_groups, ctx.n_sizes, ctx.n_locs)
        v = ADRIAinterfaces.CoralStepView(cov, zeros(ctx.n_locs), ctx.habitable_area)
        step_conn(m, st, ctx, v) = ADRIAinterfaces.step!(
            m, ADRIAinterfaces.AfterDisturbances(), st, ctx, v, 2, 2001
        )
        step_conn(m, st, ctx, v)
        @test (@allocated step_conn(m, st, ctx, v)) == 0
        @test st.total == 2 * sum(d2.conn.data)

        # Attached and run: the run is unchanged
        res = ADRIA.run_scenario(d2, row)
        @test isequal(res.raw, base.raw)
    end

    @testset "a guided reactive scenario runs with a submodel attached" begin
        # Reactive strategies use run_model locals (cover losses etc.) next to the hook
        # phase; a name clash there broke attached runs once
        sc = ADRIA.sample_guided(dom, 4)
        sc.mock_on .= 1.0
        for f in ("iv_CAq_strategy", "iv_Fog_strategy", "iv_LvM_strategy")
            sc[!, f] .= 2.0
        end
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, ShrinkMock(0.1))
        res = ADRIA.run_scenario(d2, sc[2, :])
        @test all(isfinite, res.raw)
        @test res.submodel_logs.shrink_mock.mock_calls[tf] == tf - 1
    end

    @testset "the submodel phase allocates nothing per step after warm-up" begin
        # The hook calls of the time loop on their own, with slots built as `run_model`
        # builds them for a seeded scenario row. Concrete slot types: no allocation at
        # all. Abstract `Tuple` (as in `run_model`): the dynamic dispatch boxes a few
        # arguments, a small bounded amount per step (48 B on Julia 1.12)
        old_rng = copy(Random.default_rng())
        Random.seed!(7)
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, ShrinkMock(0.1))
        srow = ADRIA.sample(d2, 4)[2, :]
        copy!(Random.default_rng(), old_rng)

        ps = ADRIA.DataCube(Vector(srow); factors=names(srow))
        caches = ADRIA._prepare_submodels(d2)
        slots = ADRIA._init_submodels(
            d2, ps, collect(ps.factors.val), caches, Random.Xoshiro(1)
        )
        @test length(slots) == 1 && isconcretetype(typeof(slots))

        cg = d2.coral_growth
        cov = rand(Random.Xoshiro(2), cg.n_groups, cg.n_sizes, cg.n_locs)
        before = similar(cov)
        view = ADRIAinterfaces.CoralStepView(cov, zeros(cg.n_locs), ADRIA.loc_k_area(d2))

        concrete = Ref(slots)
        abstract = Ref{Tuple}(slots)
        _hook_phase_loop!(concrete, before, view, tf)  # warm-up (compile)
        _hook_phase_loop!(abstract, before, view, tf)
        @test (@allocated _hook_phase_loop!(concrete, before, view, tf)) == 0
        @test (@allocated _hook_phase_loop!(abstract, before, view, tf)) <= 256 * (tf - 1)

        # The hooks really ran: every step reduced the cover and was recorded
        @test slots[1].state.nsteps == 4 * (tf - 1)
        @test slots[1].bufs.mock_calls[tf] == 4 * (tf - 1)
    end

    @testset "attaching a submodel adds little allocation to a run" begin
        # Loose whole-run guard (the per-step check is the test above). Difference, not an
        # absolute value: a run allocates a lot regardless. ShrinkMock so that `step!` and
        # `record!` really run; the extra (slots, logs, per-cell snapshot, in-line
        # validate/prepare) must stay a small fraction of the run's allocation
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d2, ShrinkMock(0.0))  # runs, leaves cover unchanged
        ADRIA.run_scenario(d2, row_m)  # compile
        detached = @allocated ADRIA.run_scenario(dom, row)
        attached = @allocated ADRIA.run_scenario(d2, row_m)
        @test attached - detached < 0.02 * detached
    end

    @testset "attach! registers the parameters of a submodel" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ms0 = ADRIA.model_spec(d)
        n0 = DataFrames.nrow(ms0)
        @test ADRIA.attach!(d, ParamMock()) === d

        ms = ADRIA.model_spec(d)
        @test isequal(ms[1:n0, :], ms0)  # built-in rows unchanged, in place
        new = ms[(n0 + 1):end, :]
        @test new.fieldname == [:pm_real, :pm_tri, :pm_int, :pm_cat]
        @test all(==("param_mock"), new.component)
        @test new.val == [0.5, 0.3, 2.0, 1.0]
        @test new.is_constant == [true, false, true, true]  # constant unless declared sampled
        @test d.spec_store.row_of[:pm_cat] == n0 + 4
        @test DataFrames.nrow(ADRIA.component_params(d, "param_mock")) == 4
        @test ADRIA.param_table(d)[1, "pm_int"] == 2.0

        # Independent of the original domain, and removable
        d2 = deepcopy(d)
        ADRIA._detach_submodels!(d2)
        @test isequal(ADRIA.model_spec(d2), ms0)
        @test isequal(ADRIA.model_spec(d), ms)
        @test length(ADRIA.attached_submodels(d)) == 1
    end

    @testset "attach! overrides set the value, distribution and range" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(
            d, ParamMock();
            overrides=Dict(
                :pm_real => 0.8,
                :pm_tri => [0.5, 0.1, 0.9],
                :pm_int => (4.0, 1.0, 6.0),
                :pm_cat => 2.0
            )
        )
        ms = ADRIA.model_spec(d)
        row_of(f) = ms[ms.fieldname .== f, :][1, :]
        @test row_of(:pm_real).val == 0.8 && row_of(:pm_real).is_constant
        @test row_of(:pm_tri).val == 0.5
        @test collect(row_of(:pm_tri).dist_params) == [0.1, 0.9, 0.5]  # (lo, hi, mode)
        @test row_of(:pm_tri).dist == ADRIA.TriangularDist
        @test collect(row_of(:pm_int).dist_params) == [1.0, 6.0]
        @test row_of(:pm_int).val == 4.0
        @test row_of(:pm_cat).val == 2.0 && row_of(:pm_cat).is_constant
        # The declared range stays available to `set_factor_bounds!`
        @test collect(row_of(:pm_tri).default_dist_params) == [0.0, 1.0, 0.3]

        # Full form: also the distribution
        d2 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(
            d2, ParamMock();
            overrides=Dict(
                :pm_real => Dict(
                    :nominal => 0.5, :dist => :triang, :dist_params => [0.2, 0.8, 0.6]
                )
            )
        )
        r = ADRIA.model_spec(d2)
        r = r[r.fieldname .== :pm_real, :][1, :]
        @test r.dist == ADRIA.TriangularDist && collect(r.dist_params) == [0.2, 0.8, 0.6]
        @test r.val == 0.5 && !r.is_constant

        # Overrides are recorded in the provenance
        rec = ADRIA._provenance_record(d, scens)
        @test [o["param"] for o in rec["overrides"]] ==
            ["pm_cat", "pm_int", "pm_real", "pm_tri"]
        tri = only(filter(o -> o["param"] == "pm_tri", rec["overrides"]))
        @test tri["model"] == "param_mock" && tri["nominal"] == 0.5
        @test tri["dist"] == "triang"
        @test tri["dist_params"] == [0.1, 0.9, 0.5]
    end

    @testset "attach! errors leave the domain untouched" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ms0 = ADRIA.model_spec(d)
        function fails(exc, msg, args...; kw...)
            @test_throws exc ADRIA.attach!(d, args...; kw...)
            err = try
                ADRIA.attach!(d, args...; kw...)
                nothing
            catch e
                e
            end
            @test occursin(msg, sprint(showerror, err))
            @test isempty(ADRIA.attached_submodels(d))
            @test isequal(ADRIA.model_spec(d), ms0)
            @test !haskey(d.spec_store.row_of, :pm_real)
        end

        fails(ArgumentError, "no parameter", ParamMock(); overrides=Dict(:nope => 1.0))
        fails(DomainError, "outside the declared bounds", ParamMock();
            overrides=Dict(:pm_real => 2.0))
        fails(DomainError, "outside the declared bounds", ParamMock();
            overrides=Dict(:pm_tri => [0.5, -0.1, 0.6]))
        fails(DomainError, "declared levels", ParamMock(); overrides=Dict(:pm_cat => 5.0))
        fails(ArgumentError, "outside the range", ParamMock();
            overrides=Dict(:pm_tri => [0.95, 0.1, 0.9]))
        fails(ArgumentError, "exceeds upper bound", ParamMock();
            overrides=Dict(:pm_tri => [0.5, 0.7, 0.2]))
        fails(ArgumentError, "[nominal, lo, hi]", ParamMock();
            overrides=Dict(:pm_tri => [0.5, 0.7]))
        fails(ArgumentError, "single declared level", ParamMock();
            overrides=Dict(:pm_cat => [1.0, 0.0, 2.0]))
        fails(ArgumentError, "does not suit", ParamMock();
            overrides=Dict(
                :pm_real =>
                    Dict(:dist => :discrete_ordered, :dist_params => [0.0, 1.0, 0.1])
            ))
        fails(ArgumentError, "needs 3 dist_params", ParamMock();
            overrides=Dict(
                :pm_real => Dict(:dist => :triang, :dist_params => [0.0, 1.0])
            ))
        fails(ArgumentError, "needs `:dist_params`", ParamMock();
            overrides=Dict(:pm_real => Dict(:nominal => 0.4)))
        fails(ArgumentError, "unknown override keys", ParamMock();
            overrides=Dict(:pm_real => Dict(:dist_params => [0.0, 1.0], :x => 1)))
        fails(ArgumentError, "clash with factors", ClashMock(ms0.fieldname[1]))
        fails(ArgumentError, "built-in component", NamedMock(:Coral))

        ADRIA.attach!(d, ParamMock())
        @test_throws "already attached" ADRIA.attach!(d, ParamMock())
        @test_throws ArgumentError ADRIA.attach!(d, ParamMock())
        @test length(ADRIA.attached_submodels(d)) == 1
        @test_throws "clash with factors" ADRIA.attach!(d, ClashMock(:pm_real))
    end

    @testset "attach! checks overrides and names more closely" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ms0 = ADRIA.model_spec(d)
        untouched() =
            isempty(ADRIA.attached_submodels(d)) &&
            isequal(ADRIA.model_spec(d), ms0)

        # A scalar override of a discrete_ordered parameter keeps the declared step, also at 0
        ADRIA.attach!(d, OrderedMock(); overrides=Dict(:do_step => 0.0))
        r = ADRIA.model_spec(d)
        r = r[r.fieldname .== :do_step, :][1, :]
        @test r.val == 0.0 && collect(r.dist_params) == [0.0, 0.0, 1.0]
        ADRIA._detach_submodels!(d)
        @test untouched()

        # String keys work, a parameter named twice does not
        ADRIA.attach!(d, ParamMock(); overrides=Dict("pm_real" => 0.9))
        @test ADRIA.model_spec(d)[end - 3, :val] == 0.9
        ADRIA._detach_submodels!(d)
        @test_throws "more than once" ADRIA.attach!(
            d, ParamMock(); overrides=Dict(:pm_real => 0.1, "pm_real" => 0.2)
        )
        @test untouched()

        # A nominal or mode outside the declared bounds is a DomainError
        @test_throws DomainError ADRIA.attach!(
            d, ParamMock(); overrides=Dict(:pm_tri => [2.0, 0.0, 1.0])
        )
        @test_throws DomainError ADRIA.attach!(
            d, ParamMock();
            overrides=Dict(
                :pm_tri => Dict(:dist_params => [0.0, 1.0, 1.5], :nominal => 0.5)
            )
        )
        # Non-numeric values and non-whole numbers for an integer parameter
        @test_throws ArgumentError ADRIA.attach!(
            d, ParamMock();
            overrides=Dict(:pm_real => Dict(:dist_params => ["a", "b"]))
        )
        @test_throws "whole numbers" ADRIA.attach!(
            d, ParamMock(); overrides=Dict(:pm_int => [4.5, 1.0, 6.0])
        )
        @test untouched()

        # Names the core model selects factors by, and RCP
        for bad in (:mb_rate_scale_adj, :my_iv_CAq_N, :RCP, :env_block)
            @test_throws "not allowed" ADRIA.attach!(d, ClashMock(bad))
        end

        # `load_inputs` failing leaves the domain untouched
        @test_throws ErrorException ADRIA.attach!(d, ThrowMock())
        @test untouched()

        # Two attached models are detached together, and the table and row index agree
        ADRIA.attach!(d, ParamMock())
        ADRIA.attach!(d, OrderedMock())
        d2 = copy(d.spec_store)
        ADRIA._detach_submodels!(d)
        @test untouched()
        @test length(d2.submodels) == 2 &&
            DataFrames.nrow(d2.tbl) == DataFrames.nrow(ms0) + 5
        @test all(d2.tbl.fieldname[i] == f for (f, i) in d2.row_of)
    end

    @testset "attached parameters never enter the random seed" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d, ParamMock())
        seed_of(r, excl) = withenv("ADRIA_RNG_SEED" => "false") do
            ps = ADRIA.DataCube(Vector(r); factors=names(r))
            return rand(ADRIA.set_random_seed(ps; excluded=excl))
        end
        pm = DataFrames.hcat(
            scens,
            DataFrames.DataFrame(;
                pm_real=fill(0.5, size(scens, 1)), pm_tri=fill(0.3, size(scens, 1)),
                pm_int=fill(2.0, size(scens, 1)), pm_cat=fill(1.0, size(scens, 1))
            )
        )
        pm2 = copy(pm)
        pm2.pm_tri .= 0.9
        pm2.pm_real .= 0.2
        pm2.pm_int .= 7.0
        excl = ADRIA._submodel_seed_excluded(d)
        @test Set(excl) == Set(["pm_real", "pm_tri", "pm_int", "pm_cat"])
        base_seed = seed_of(row, String[])
        @test seed_of(pm[2, :], excl) == base_seed
        @test seed_of(pm2[2, :], excl) == base_seed
        @test seed_of(pm2[2, :], String[]) != base_seed  # they would, were they not excluded
    end

    @testset "a scenario table without the columns of an attached model is refused" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d, ParamMock())
        @test_throws "`param_mock`" with_temp_output_dir(
            () -> ADRIA.run_scenarios(d, scens, "45")
        )
        err = try
            ADRIA.run_scenario(d, row)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("param_mock", err.msg) && occursin("pm_tri", err.msg)

        # Sampled from the domain after attaching, the table has them
        @test all(
            c -> c in names(ADRIA.sample(d, 4)), ["pm_real", "pm_tri", "pm_int", "pm_cat"]
        )
    end

    @testset "sampling an attached model: constant unless widened, other columns unchanged" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        ADRIA.attach!(d, ParamMock(); overrides=Dict(:pm_tri => 0.3))
        Random.seed!(1)
        s0 = ADRIA.sample(dom, 8)
        Random.seed!(1)
        s1 = ADRIA.sample(d, 8)
        @test isequal(s1[:, names(s0)], s0)  # sampled dimensions and seeds do not change
        @test all(c -> allequal(s1[:, c]), ["pm_real", "pm_tri", "pm_int", "pm_cat"])
        @test s1.pm_real[1] == 0.5 && s1.pm_cat[1] == 1.0

        ADRIA.set_factor_bounds!(d, :pm_real, (0.2, 0.8))
        s2 = ADRIA.sample(d, 8)
        @test !allequal(s2.pm_real) && all(0.2 .<= s2.pm_real .<= 0.8)
        @test allequal(s2.pm_cat)
    end

    @testset "attached parameter values reach the submodel" begin
        d = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        probe = ProbeMock(Float64[])
        ADRIA.attach!(d, probe; overrides=Dict(:pm_real => 0.25))
        sc = ADRIA.sample(d, 4)
        @test all(==(0.25), sc.pm_real)
        ADRIA.run_scenario(d, sc[2, :])
        @test probe.seen == [0.25]
        sc.pm_real .= 0.75
        ADRIA.run_scenario(d, sc[2, :])
        @test probe.seen == [0.25, 0.75]
    end

    @testset "fixed-seed checksum of a short run (detached)" begin
        # Total of the raw cover array of scenario 2 of a seeded 4-scenario sample on
        # Test_domain RCP 45 (75 timesteps). A change here means simulation results
        # changed, which needs a deliberate decision; update the value only for an
        # intended result change.
        # Not exact on purpose: the last digits can differ across Julia versions (the previous
        # value differed in the last digit between 1.12.7 and 1.13.4); rtol 1e-10 is far above
        # that and far below any real result change. The regression harness (test/regression)
        # is the exact, same-version gate. Regenerated on 1.13.4 at main 47aa93686, whose
        # seeded sample and results had drifted (wave_stress removed, criteria caps added);
        # main and the COTS-on-hooks branch give the same value.
        old_rng = copy(Random.default_rng())
        Random.seed!(42)
        s42 = ADRIA.sample(dom, 4)
        copy!(Random.default_rng(), old_rng)
        res = ADRIA.run_scenario(dom, s42[2, :])
        @test size(res.raw) == (75, 5, 7, 10)
        @test isapprox(sum(res.raw), 161.62247448367725; rtol=1e-10)
    end
end
