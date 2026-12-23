using Test
using ADRIA
using ADRIA: DataFrames
using ADRIA.Distributions
using Random

if !@isdefined(TEST_DOMAIN_PATH)
    const ADRIA_DIR = pkgdir(ADRIA)
    const TEST_DATA_DIR = joinpath(ADRIA_DIR, "test", "data")
    const TEST_DOMAIN_PATH = joinpath(TEST_DATA_DIR, "Test_domain")
end

@testset "Core random streams" begin
    @testset "philox words are deterministic and distinct" begin
        rng_seed = UInt64(12345)
        words(s, t, g, r) = ADRIA.philox_words(rng_seed, s, t, g, r)
        @test words(ADRIA.STREAM_RECRUITMENT, 3, 2, 17) ==
            words(ADRIA.STREAM_RECRUITMENT, 3, 2, 17)
        @test words(ADRIA.STREAM_RECRUITMENT, 3, 2, 17) !=
            ADRIA.philox_words(UInt64(12346), ADRIA.STREAM_RECRUITMENT, 3, 2, 17)

        # Pinned output (Philox4x64-10, all-zero key and counter): changing it changes every result
        @test ADRIA.philox_words(UInt64(0), UInt64(0), 0, 0, 0) == (
            0x16554d9eca36314c, 0xdb20fe9d672d0fdc, 0xd7e772cee186176b, 0x7e68b68aec7ba23b
        )

        keys = UInt64[]
        for s in (ADRIA.STREAM_RECRUITMENT, ADRIA.STREAM_SELECTION),
            t in 1:20, g in 1:5, r in 1:200

            push!(keys, first(words(s, t, g, r)))
        end
        @test length(unique(keys)) == length(keys)

        u = ADRIA.unit_open.(keys)
        @test all(0.0 .< u .< 1.0)
        @test 0.45 < mean(u) < 0.55

        @test ADRIA.unit_open(typemax(UInt64)) == 1 - 2.0^-53
        @test ADRIA.unit_open(typemin(UInt64)) == 2.0^-53
    end

    @testset "stream_rng sequences depend only on their index" begin
        rng_seed = UInt64(99)
        a = rand(ADRIA.stream_rng(rng_seed, ADRIA.STREAM_SELECTION, 4, 2, 1), 5)
        @test a == rand(ADRIA.stream_rng(rng_seed, ADRIA.STREAM_SELECTION, 4, 2, 1), 5)
        @test a != rand(ADRIA.stream_rng(rng_seed, ADRIA.STREAM_SELECTION, 4, 2, 2), 5)
        @test a != rand(ADRIA.stream_rng(rng_seed, ADRIA.STREAM_SELECTION, 5, 2, 1), 5)
        @test a != rand(
            ADRIA.stream_rng(
                rng_seed, ADRIA.ADRIAinterfaces.submodel_stream_id(:cots), 4, 2, 1
            ),
            5
        )
    end

    @testset "core stream ids come from their names" begin
        core = ADRIA.ADRIAinterfaces.core_stream_id
        @test ADRIA.STREAM_RECRUITMENT == core(:recruitment) == 0x6772c149302fb5c0
        @test ADRIA.STREAM_SELECTION == core(:selection) == 0x5b8c366ceefaedb4

        ids = [
            ADRIA.ADRIAinterfaces.submodel_stream_id(n) for
            n in (:cots, :recruitment, :selection, :a, :b, :shrink_mock, :other)
        ]
        @test all(!in((ADRIA.STREAM_RECRUITMENT, ADRIA.STREAM_SELECTION)), ids)
    end

    @testset "hashed uniforms give Poisson draws" begin
        # Sample moments of hashed draws match the Poisson
        for λ in (3.0, 80.0)
            x = [
                quantile(
                    Poisson(λ),
                    ADRIA.unit_open(
                        first(ADRIA.philox_words(UInt64(1), UInt64(1), 1, 1, r))
                    )
                ) for r in 1:100_000
            ]
            @test isapprox(mean(x), λ; rtol=0.02)
            @test isapprox(var(x), λ; rtol=0.05)
        end
    end

    @testset "recruitment draws are keyed by entry" begin
        rng_seed = UInt64(7)
        n_groups, n_locs = 5, 40
        rng = Random.Xoshiro(3)
        pool = rand(rng, n_groups, n_locs) .* 1e6
        area = rand(rng, n_locs) .* 1e4
        draw(p, a; t=2) = ADRIA.recruitment_rate(p, a; rng_seed=rng_seed, tstep=t)

        base = draw(pool, area)
        @test base == draw(pool, area)

        # Changing other entries leaves the draws of unchanged entries untouched
        pool2 = copy(pool)
        pool2[:, 1:20] .*= 1.37
        pool2[3, 25] = 0.0
        other = draw(pool2, area)
        same = trues(n_groups, n_locs)
        same[:, 1:20] .= false
        same[3, 25] = false
        @test other[same] == base[same]

        # A different timestep or rng_seed gives different draws
        @test draw(pool, area; t=3) != base
        @test ADRIA.recruitment_rate(pool, area; rng_seed=UInt64(8), tstep=2) != base

        # Draws are comonotone in the larval supply
        @test all(draw(pool .* 2.0, area) .>= base .- 1.0)
        @test all(draw(zero(pool), area) .== 0.0)
    end

    @testset "scenario rng_seed" begin
        names = ["RCP", "dhw_scenario", "coral_a", "iv_x", "guided", "attached"]
        shared = ["dhw_scenario", "coral_a"]
        cube(vals) = ADRIA.DataCube(vals; factors=names)
        cf = [45.0, 3.0, 0.25, 0.0, -1.0, 1.0]
        iv = [45.0, 3.0, 0.25, 12.5, 2.0, 9.0]

        withenv("ADRIA_RNG_SEED" => nothing) do
            s_cf = ADRIA.scenario_rng_seed(cube(cf), shared)
            @test s_cf isa UInt64
            @test ADRIA.scenario_rng_seed(cube(iv), shared) == s_cf

            rcp = copy(cf)
            rcp[1] = 85.0
            @test ADRIA.scenario_rng_seed(cube(rcp), shared) == s_cf

            for i in (2, 3)
                other = copy(cf)
                other[i] = nextfloat(other[i])
                @test ADRIA.scenario_rng_seed(cube(other), shared) != s_cf
            end

            # Sums differing by less than one no longer collide
            a = [45.0, 3.0, 0.25, 0.0, -1.0, 1.0]
            b = [45.0, 3.0, 0.50, 0.0, -1.0, 1.0]
            @test ADRIA.scenario_rng_seed(cube(a), shared) !=
                ADRIA.scenario_rng_seed(cube(b), shared)

            z = copy(cf)
            z[3] = 0.0
            nz = copy(z)
            nz[3] = -0.0
            @test ADRIA.scenario_rng_seed(cube(z), shared) ==
                ADRIA.scenario_rng_seed(cube(nz), shared)

            # The column order of the scenario table does not matter
            perm = [3, 6, 1, 5, 2, 4]
            permuted = ADRIA.DataCube(cf[perm]; factors=names[perm])
            @test ADRIA.scenario_rng_seed(permuted, shared) == s_cf
            @test ADRIA.scenario_rng_seed(permuted, reverse(shared)) == s_cf
        end

        @testset "ADRIA_RNG_SEED is mixed in as a base rng seed" begin
            s = withenv("ADRIA_RNG_SEED" => nothing) do
                ADRIA.scenario_rng_seed(cube(cf), shared)
            end
            s_false = withenv("ADRIA_RNG_SEED" => "false") do
                ADRIA.scenario_rng_seed(cube(cf), shared)
            end
            r1, r1b, r2 = [
                withenv("ADRIA_RNG_SEED" => v) do
                    ADRIA.scenario_rng_seed(cube(cf), shared)
                end for v in ("1", "1", "2")
            ]
            @test s_false == s
            @test r1 == r1b
            @test r1 != s && r2 != s && r1 != r2

            # Scenarios still differ from each other under a base rng seed
            other = copy(cf)
            other[2] = 4.0
            withenv("ADRIA_RNG_SEED" => "1") do
                @test ADRIA.scenario_rng_seed(cube(other), shared) != r1
                @test ADRIA.scenario_rng_seed(cube(iv), shared) == r1
            end
        end
    end

    @testset "rng_seed factors of a domain" begin
        dom = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        spec = ADRIA.model_spec(dom)
        sf = ADRIA._rng_seed_factors(dom)

        @test "RCP" ∉ sf
        @test "dhw_scenario" ∈ sf
        @test !isempty(sf)
        fields = String.(spec.fieldname)
        comps = Set(spec.component[fields .∈ Ref(sf)])
        @test comps ⊆ Set(ADRIA.RNG_SEED_FACTOR_COMPONENTS)

        # Everything outside the rng_seed factors is an intervention or decision factor
        rest = spec[fields .∉ Ref(sf), :]
        @test all(
            c ->
                c == "Intervention" || endswith(c, "CriteriaWeights") ||
                c == "decision.DepthThresholds",
            rest.component
        )

        scens = ADRIA.sample_unguided(dom, 4)
        cf_row = collect(Float64, scens[1, :])
        fnames = names(scens)
        iv_row = copy(cf_row)
        iv_row[fnames .∉ Ref(sf)] .+= 0.125
        cube(v) = ADRIA.DataCube(v; factors=fnames)
        withenv("ADRIA_RNG_SEED" => nothing) do
            @test ADRIA.scenario_rng_seed(cube(cf_row), sf) ==
                ADRIA.scenario_rng_seed(cube(iv_row), sf)
            # A change in any one rng_seed component changes the rng_seed
            for f in (
                "dhw_scenario", "heritability", "eff_dhw_base",
                "low_dhw_bleach_reduction", "growth_acceleration_cb_group_1_height"
            )
                i = findfirst(==(f), fnames)
                isnothing(i) && continue
                eco_row = copy(cf_row)
                eco_row[i] = nextfloat(eco_row[i] + 1.0)
                @test ADRIA.scenario_rng_seed(cube(eco_row), sf) !=
                    ADRIA.scenario_rng_seed(cube(cf_row), sf)
            end
        end
    end

    @testset "the same scenario run twice is identical" begin
        dom = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
        row = ADRIA.sample_unguided(dom, 4)[2, :]
        r1 = ADRIA.run_scenario(dom, row)
        r2 = ADRIA.run_scenario(dom, row)
        @test r1.raw == r2.raw
    end
end
