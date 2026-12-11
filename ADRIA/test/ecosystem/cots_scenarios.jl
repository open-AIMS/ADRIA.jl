using Test
using ADRIA

if !@isdefined(TEST_DOMAIN_PATH)
    const TEST_DOMAIN_PATH = joinpath(pkgdir(ADRIA), "test", "data", "Test_domain")
end
@isdefined(with_temp_output_dir) || include(joinpath(@__DIR__, "..", "output_sandbox.jl"))
@isdefined(make_cots_test_package) ||
    include(joinpath(@__DIR__, "..", "io", "cots_test_package.jl"))

@testset "COTS submodel in scenario runs" begin
    dom = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
    dom_on = load_cots_domain(TEST_DOMAIN_PATH, "45")
    scens = ADRIA.sample(dom, 4)

    @testset "COTS factors exist only when COTS is attached" begin
        @test !("cots" in ADRIA.model_spec(dom).component)
        @test !any(startswith.(names(scens), "cots_"))
        ms = ADRIA.model_spec(dom_on)
        cots_rows = ms[ms.component .== "cots", :]
        @test !isempty(cots_rows)
        @test all(cots_rows.is_constant)  # never sampled by default
        @test !("cots_on" in cots_rows.fieldname)
        @test all(startswith.(string.(cots_rows.fieldname), "cots_"))
    end

    @testset "no COTS logs without COTS attached" begin
        rs_off = with_temp_output_dir(() -> ADRIA.run_scenarios(dom, scens[1:2, :], "45"))
        @test rs_off.logs == NamedTuple()

        # The deprecated accessors still work (`nothing` when absent) and warn; their values
        # cannot be read under --depwarn=error, where the warning is an error
        @test_deprecated r"rs\.logs\.cots\.pop" rs_off.cots_pop_log
        @test_deprecated r"rs\.logs\.cots\.condition" rs_off.cots_condition_log
        if Base.JLOptions().depwarn != 2
            @test isnothing(rs_off.cots_pop_log) && isnothing(rs_off.cots_condition_log)
        end
    end

    # COTS runs in every scenario; scenario 2 has juvenile predation on
    scens_on = with_cots_columns(scens, dom_on)
    scens_on.cots_juvenile_predation[2] = 1
    rs = with_temp_output_dir(() -> ADRIA.run_scenarios(dom_on, scens_on, "45"))

    @testset "COTS logs are written for every scenario" begin
        @test haskey(rs.logs, :cots)
        pop = rs.logs.cots.pop
        @test size(pop, :scenarios) == 4
        @test size(pop, :age_class) == 3
        @test any(pop[scenarios = 1].data .> 0.0)
        @test any(pop[scenarios = 2].data .> 0.0)
        @test all(isfinite, pop.data)
        @test all(isfinite, rs.logs.cots.condition.data)

        # The logs are submodel logs of the result set; the old properties are deprecated
        # aliases of them
        @test keys(rs.logs) == (:cots,)
        @test keys(rs.logs.cots) == (:condition, :pop)
        @test_deprecated rs.cots_pop_log
        @test_deprecated rs.cots_condition_log
        if Base.JLOptions().depwarn != 2
            @test rs.cots_pop_log === rs.logs.cots.pop
            @test rs.cots_condition_log === rs.logs.cots.condition
        end
    end

    @testset "result sets with COTS logs combine" begin
        combined = with_temp_output_dir(() -> ADRIA.combine_results(rs, rs))
        @test size(combined.logs.cots.pop, :scenarios) == 8
        @test size(combined.logs.cots.condition, :scenarios) == 8
        @test combined.logs.cots.pop[scenarios = 5].data ==
            rs.logs.cots.pop[scenarios = 1].data
    end

    @testset "result sets with and without COTS combine, with NaN logs for the latter" begin
        rs_off = with_temp_output_dir(() -> ADRIA.run_scenarios(dom, scens[1:2, :], "45"))
        combined = with_temp_output_dir(() -> ADRIA.combine_results(rs_off, rs))
        pop = combined.logs.cots.pop
        @test size(pop, :scenarios) == 6
        @test all(isnan, pop[scenarios = 1].data)
        @test all(isnan, pop[scenarios = 2].data)
        @test pop[scenarios = 3].data == rs.logs.cots.pop[scenarios = 1].data
    end

    @testset "COTS runs from the data package's inputs" begin
        pkg_path = make_cots_test_package(joinpath(mktempdir(), "Test_domain"))
        pkg_dom_off = ADRIA.load_domain(pkg_path, "45")
        pkg_dom = load_cots_domain(pkg_path, "45")
        # COTS with the package connectivity and starting state; with separated
        # recruitment, drawn annual matrices and outside outbreak supply
        pkg_scens = with_cots_columns(scens[[1, 1, 1, 1, 1], :], pkg_dom)
        pkg_scens.cots_separated_recruitment[2:5] .= 1
        pkg_scens.cots_larval_fecundity[2:5] .= 20.0
        pkg_scens.cots_larval_conn_mode[2] = 2
        pkg_scens.cots_larval_conn_seed[2] = 20260930
        pkg_scens.cots_external_outbreak_production[2] = 1000.0
        # Remaining dispersal paths, all with separated recruitment: the mean reef
        # connectivity (3), annual matrices in turn (4), and drawn matrices without
        # outside outbreak supply (5)
        pkg_scens.cots_larval_conn_mode[4] = 1
        pkg_scens.cots_larval_conn_mode[5] = 2
        pkg_scens.cots_larval_conn_seed[5] = 20260930
        pkg_rs = with_temp_output_dir(() -> ADRIA.run_scenarios(pkg_dom, pkg_scens, "45"))

        pop = pkg_rs.logs.cots.pop
        for i in 3:5
            @test any(pop[scenarios = i].data .> 0.0)
        end
        # Each dispersal path gives its own trajectory: non-separated (1), mean (3),
        # annual in turn (4), drawn (5), and drawn with outside outbreak supply (2)
        paths = [1, 3, 4, 5, 2]
        for (k, i) in enumerate(paths), j in paths[(k + 1):end]
            @test pop[scenarios = i].data != pop[scenarios = j].data
        end
        @test all(isfinite, pop.data)
        @test any(pop[scenarios = 2].data .> 0.0)
        @test pop[scenarios = 1].data != rs.logs.cots.pop[scenarios = 1].data

        # COTS inputs leave coral-only scenarios unchanged
        off_scen = scens[3:3, :]
        pkg_off = with_temp_output_dir(
            () -> ADRIA.run_scenarios(pkg_dom_off, off_scen, "45")
        )
        ref_off = with_temp_output_dir(() -> ADRIA.run_scenarios(dom, off_scen, "45"))
        for (name, cube) in pairs(pkg_off.outcomes)
            @test cube[scenarios = 1].data == ref_off.outcomes[name][scenarios = 1].data
        end
    end

    @testset "unsupported COTS settings fail before any scenario runs" begin
        bad = scens_on[1:2, :]
        # Separated recruitment needs annual reef connectivity, which Test_domain lacks
        bad.cots_separated_recruitment[2] = 1
        err = try
            ADRIA._validate_submodels(dom_on, bad)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("Scenario 2", err.msg)
        @test occursin("annual reef connectivity", err.msg)
        @test_throws ErrorException ADRIA.run_scenarios(dom_on, bad, "45")

        # Outside outbreak supply needs separated recruitment
        bad.cots_separated_recruitment[2] = 0
        bad.cots_external_outbreak_production[2] = 10.0
        @test_throws "needs separated recruitment" ADRIA._validate_submodels(dom_on, bad)

        bad.cots_external_outbreak_production[2] = 0.0
        @test isnothing(ADRIA._validate_submodels(dom_on, bad))

        # A scenario table without the COTS columns is refused, naming the submodel
        @test_throws "cots" ADRIA._validate_submodels(dom_on, scens[1:2, :])
    end

    # Last, as it changes the domain: a COTS factor can be opened up for sampling
    @testset "COTS factors can be opened up for sampling" begin
        ADRIA.set_factor_bounds!(
            dom_on; cots_juvenile_predation_capacity=(10.0, 40.0, 20.0)
        )
        ms2 = ADRIA.model_spec(dom_on)
        @test !only(ms2[ms2.fieldname .== :cots_juvenile_predation_capacity, :is_constant])
    end
end
