using Test
using ADRIA.decision:
    DecisionPreferences,
    decision_matrix,
    gbrmpa_zone_scores,
    select_locations

if !@isdefined(ADRIA_DOM_45)
    const ADRIA_DOM_45 = ADRIA.load_domain(TEST_DOMAIN_PATH, 45)
end

@testset "GBRMPA zone criterion" begin
    zones = Union{Missing,String}[
        "Marine National Park Zone",
        "Preservation Zone",
        "NA",
        "",
        missing,
        "Marine National Park Zone"
    ]

    @testset "Default scores" begin
        # Every zone scores 1, reefs without a zone (NA, empty, missing) score 0
        @test ADRIA.DEFAULT_ZONE_SCORES[:no_zone] == 0.0
        @test all(
            v == 1.0 for (k, v) in ADRIA.DEFAULT_ZONE_SCORES if k != :no_zone
        )
        @test Set(keys(ADRIA.DEFAULT_ZONE_SCORES)) ==
            Set([values(ADRIA.GBRMPA_ZONE_KEYS)..., :no_zone])
        @test ADRIA.SimConstants().zone_scores == ADRIA.DEFAULT_ZONE_SCORES

        # Instances do not share the scores
        @test ADRIA.SimConstants().zone_scores !== ADRIA.SimConstants().zone_scores

        @test gbrmpa_zone_scores(zones, ADRIA.DEFAULT_ZONE_SCORES) ==
            [1.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    end

    @testset "Zone keys" begin
        @test ADRIA.GBRMPA_ZONE_KEYS["Habitat Protection Zone"] ==
            :dark_blue_habitat_protection
        @test ADRIA.GBRMPA_ZONE_KEYS["General Use Zone"] == :light_blue_general_use
    end

    @testset "Graded scores" begin
        scores = Dict(
            :green_marine_national_park => 1.0, :pink_preservation => 0.4, :no_zone => 0.2
        )
        @test gbrmpa_zone_scores(zones, scores) == [1.0, 0.4, 0.2, 0.2, 0.2, 1.0]

        # Zones that are not listed score 0, reefs without a zone included
        @test gbrmpa_zone_scores(zones, Dict(:green_marine_national_park => 0.7)) ==
            [0.7, 0.0, 0.0, 0.0, 0.0, 0.7]
    end

    @testset "Unrecognised zone" begin
        result = @test_logs (:warn, r"Mystery Zone") gbrmpa_zone_scores(
            ["Mystery Zone", "Preservation Zone"], ADRIA.DEFAULT_ZONE_SCORES
        )
        @test result == [0.0, 1.0]
    end

    @testset "Set zone scores" begin
        dom = deepcopy(ADRIA_DOM_45)
        n_locs = length(dom.loc_ids)

        # Domains without the column ignore the scores, with a warning
        @test !hasproperty(dom.loc_data, :GBRMPA_zones)
        @test_logs (:warn, r"no `GBRMPA_zones`") ADRIA.set_gbrmpa_zone_scores!(
            dom, Dict(:green_marine_national_park => 0.5)
        )
        @test dom.sim_constants.zone_scores == ADRIA.DEFAULT_ZONE_SCORES

        dom.loc_data.GBRMPA_zones = [
            i % 2 == 0 ? "Marine National Park Zone" : "NA" for i in 1:n_locs
        ]

        # Only the listed zones change
        ADRIA.set_gbrmpa_zone_scores!(
            dom, Dict(:green_marine_national_park => 0.7, :no_zone => 0.1)
        )
        expected = copy(ADRIA.DEFAULT_ZONE_SCORES)
        expected[:green_marine_national_park] = 0.7
        expected[:no_zone] = 0.1
        @test dom.sim_constants.zone_scores == expected

        # The defaults are not modified by a domain
        @test ADRIA.DEFAULT_ZONE_SCORES[:green_marine_national_park] == 1.0

        # Scores outside [0, 1] and unknown keys are rejected and leave the scores untouched
        @test_throws ArgumentError ADRIA.set_gbrmpa_zone_scores!(
            dom, Dict(:green_marine_national_park => 1.2)
        )
        @test_throws ArgumentError ADRIA.set_gbrmpa_zone_scores!(
            dom, Dict(:green_marine_national_park => -0.1)
        )
        @test_throws ArgumentError ADRIA.set_gbrmpa_zone_scores!(
            dom, Dict(:green_zone => 0.5)
        )
        @test dom.sim_constants.zone_scores == expected

        # Passing the defaults restores them
        ADRIA.set_gbrmpa_zone_scores!(dom, ADRIA.DEFAULT_ZONE_SCORES)
        @test dom.sim_constants.zone_scores == ADRIA.DEFAULT_ZONE_SCORES
    end

    @testset "Criterion is defined for every intervention" begin
        factors = string.(ADRIA.model_spec(ADRIA_DOM_45).fieldname)
        for iv in ("CAq", "Fog", "LvM")
            @test "iv_$(iv)_gbrmpa_zone" in factors
        end
    end

    @testset "Selection prefers reefs in higher scoring zones" begin
        dom = deepcopy(ADRIA_DOM_45)
        n_locs = length(dom.loc_ids)
        min_locs = 5

        # First half of the reefs in a high scoring zone, second half in a low scoring one
        high_scoring = dom.loc_ids[1:(n_locs ÷ 2)]
        reef_zones = [
            i <= n_locs ÷ 2 ? "Marine National Park Zone" : "Conservation Park Zone" for
            i in 1:n_locs
        ]
        scores = Dict(:green_marine_national_park => 1.0, :yellow_conservation_park => 0.2)

        # Make the zone the only criterion that matters
        ADRIA.fix_factor!(dom; iv_CAq_gbrmpa_zone=1.0)

        sp = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
        dm = decision_matrix(
            dom.loc_ids,
            sp.names;
            depth=zeros(n_locs),
            in_connectivity=zeros(n_locs),
            out_connectivity=zeros(n_locs),
            heat_stress=zeros(n_locs),
            coral_cover=zeros(n_locs),
            cluster_diversity=zeros(n_locs),
            geographical_isolation=zeros(n_locs),
            gbrmpa_zone=gbrmpa_zone_scores(reef_zones, scores)
        )

        method = first(ADRIA.mcda_methods())
        result = select_locations(sp, dm, method, collect(1:n_locs), min_locs)

        @test !isempty(result)
        @test all(in(high_scoring), result)
    end

    @testset "Display of SimConstants" begin
        out = sprint(show, MIME("text/plain"), ADRIA.SimConstants())
        @test startswith(out, "SimConstants\n")
        for name in fieldnames(ADRIA.SimConstants)
            @test occursin("  $(name)", out)
        end
        @test occursin("zone_scores", out)
        @test occursin("pink_preservation", out)  # a value is printed, not only the names
    end
end
