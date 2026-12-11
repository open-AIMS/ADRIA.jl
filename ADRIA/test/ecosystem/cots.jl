using Test
using ADRIA

@testset "COTS Submodel" begin
    cots_names = [s.name for s in ADRIA.COTS_PARAM_SPECS]

    @testset "COTS parameters" begin
        @test length(cots_names) == 42
        @test !(:cots_on in cots_names)
        @test allunique(cots_names)
        @test all(startswith("cots_"), string.(cots_names))
        by_name = Dict(s.name => s for s in ADRIA.COTS_PARAM_SPECS)

        # Mechanism switches are off by default, and every parameter is constant
        for mech in
            (:cots_adult_senescence, :cots_allee_stretched, :cots_juvenile_predation,
            :cots_per_capita_consumption, :cots_preferred_condition,
            :cots_preferred_prey_starvation)
            @test by_name[mech].default == 0
        end
        @test all(s -> s.constant, ADRIA.COTS_PARAM_SPECS)

        # Factors for the data package's COTS inputs are neutral by default
        @test by_name[:cots_separated_recruitment].default == 0
        @test by_name[:cots_larval_conn_mode].default == 0
        @test by_name[:cots_external_outbreak_production].default == 0.0
        @test by_name[:cots_initial_state_scale].default == 1.0
    end

    @testset "calibration files with COTS values are refused" begin
        YA = ADRIA.YAXArrays
        ds = YA.Dataset(;
            cots=YA.YAXArray(
                (ADRIA.DimensionalData.Dim{:cots_param}(["cots_bh_a"]),), [1.0]
            )
        )
        @test_throws "overrides" ADRIA._check_no_cots_calibration(ds)
        @test_throws ArgumentError ADRIA._check_no_cots_calibration(ds)
        @test isnothing(
            ADRIA._check_no_cots_calibration(
                YA.Dataset(;
                    other=YA.YAXArray((ADRIA.DimensionalData.Dim{:x}(1:2),), [1.0, 2.0])
                )
            )
        )
    end

    @testset "factors map onto COTSMod parameters" begin
        # Every mapped factor is declared, and every target is a COTSMod parameter
        @test all(in(cots_names), keys(ADRIA.COTS_PARAM_MAP))
        @test all(in(fieldnames(ADRIA.COTSMod.COTSParams)), values(ADRIA.COTS_PARAM_MAP))
        @test allunique(values(ADRIA.COTS_PARAM_MAP))
        names = string.(cots_names)
        vals = [Float64(s.default) for s in ADRIA.COTS_PARAM_SPECS]
        ps = ADRIA.DataCube(vals; factors=names)
        p0 = ADRIA.cots_runtime_params(ps)
        @test !p0.per_capita_consumption && !p0.juvenile_predation
        @test p0.senescence_age isa Int && p0.senescence_age == 6

        vals[findfirst(==("cots_per_capita_consumption"), names)] = 1.0
        vals[findfirst(==("cots_juvenile_predation_capacity"), names)] = 25.0
        p1 = ADRIA.cots_runtime_params(ADRIA.DataCube(vals; factors=names))
        @test p1.per_capita_consumption
        @test p1.juvenile_predation_capacity == 25.0
        @test !p1.separated_recruitment

        vals[findfirst(==("cots_separated_recruitment"), names)] = 1.0
        vals[findfirst(==("cots_larval_fecundity"), names)] = 37.9
        p2 = ADRIA.cots_runtime_params(ADRIA.DataCube(vals; factors=names))
        @test p2.separated_recruitment
        @test p2.larval_fecundity == 37.9
    end

    @testset "derived RNG seed ignores excluded (attached) parameters" begin
        base_names = ["guided", "eff_dhw_base", "RCP"]
        base_vals = [1.0, 0.63, 45.0]
        excluded = string.(cots_names)
        base = ADRIA.DataCube(base_vals; factors=base_names)
        with_cots = ADRIA.DataCube(
            vcat(base_vals, fill(7.5, length(excluded))); factors=vcat(base_names, excluded)
        )
        withenv("ADRIA_RNG_SEED" => nothing) do
            @test rand(ADRIA.set_random_seed(with_cots; excluded=excluded), 4) ==
                rand(ADRIA.set_random_seed(base), 4)
            @test rand(ADRIA.set_random_seed(with_cots), 4) !=
                rand(ADRIA.set_random_seed(base), 4)
        end
    end
end
