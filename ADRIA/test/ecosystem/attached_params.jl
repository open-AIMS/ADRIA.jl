using Test
using ADRIA

@testset "Parameters of attached submodels" begin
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

    @testset "derived RNG seed ignores excluded (attached) parameters" begin
        base_names = ["guided", "eff_dhw_base", "RCP"]
        base_vals = [1.0, 0.63, 45.0]
        excluded = ["attached_a", "attached_b"]
        base = ADRIA.DataCube(base_vals; factors=base_names)
        with_cots = ADRIA.DataCube(
            vcat(base_vals, fill(7.5, length(excluded))); factors=vcat(base_names, excluded)
        )
        withenv("ADRIA_RNG_SEED" => nothing) do
            rng_seed_names = setdiff(base_names, ["RCP"])
            @test ADRIA.scenario_rng_seed(with_cots, rng_seed_names) ==
                ADRIA.scenario_rng_seed(base, rng_seed_names)
            @test ADRIA.scenario_rng_seed(with_cots, vcat(rng_seed_names, excluded)) !=
                ADRIA.scenario_rng_seed(base, rng_seed_names)
        end
    end
end
