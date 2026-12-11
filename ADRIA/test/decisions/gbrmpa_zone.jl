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
        "Green Zone", "Pink Zone", "NA", "", missing, "Green Zone"
    ]

    @testset "Default scores" begin
        # Every named zone scores 1, reefs without a zone (NA, empty, missing) score 0
        @test gbrmpa_zone_scores(zones, Dict{String,Float64}()) ==
            [1.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    end

    @testset "Graded scores" begin
        scores = Dict("Green Zone" => 1.0, "Pink Zone" => 0.4, "NA" => 0.2)
        @test gbrmpa_zone_scores(zones, scores) == [1.0, 0.4, 0.2, 0.2, 0.2, 1.0]

        # Zones that are not listed score 0, reefs without a zone included
        @test gbrmpa_zone_scores(zones, Dict("Green Zone" => 0.7)) ==
            [0.7, 0.0, 0.0, 0.0, 0.0, 0.7]
    end

    @testset "Set zone scores" begin
        dom = deepcopy(ADRIA_DOM_45)
        n_locs = length(dom.loc_ids)

        # Domains without the column ignore the scores, with a warning
        @test !hasproperty(dom.loc_data, :GBRMPA_zones)
        @test_logs (:warn, r"no `GBRMPA_zones`") ADRIA.set_zone_scores!(
            dom, Dict("Green Zone" => 1.0)
        )
        @test isempty(dom.sim_constants.zone_scores)

        dom.loc_data.GBRMPA_zones = [i % 2 == 0 ? "Green Zone" : "NA" for i in 1:n_locs]

        ADRIA.set_zone_scores!(dom, Dict("Green Zone" => 0.7, "NA" => 0.1))
        @test dom.sim_constants.zone_scores == Dict("Green Zone" => 0.7, "NA" => 0.1)

        # Scores outside [0, 1] are rejected and leave the scores untouched
        @test_throws ArgumentError ADRIA.set_zone_scores!(dom, Dict("Green Zone" => 1.2))
        @test_throws ArgumentError ADRIA.set_zone_scores!(dom, Dict("Green Zone" => -0.1))
        @test dom.sim_constants.zone_scores == Dict("Green Zone" => 0.7, "NA" => 0.1)

        # Zones that are not in the domain are reported
        @test_logs (:warn, r"Pink Zone") ADRIA.set_zone_scores!(
            dom, Dict("Pink Zone" => 0.5)
        )

        # An empty dictionary restores the default
        ADRIA.set_zone_scores!(dom, Dict{String,Float64}())
        @test isempty(dom.sim_constants.zone_scores)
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
        reef_zones = [i <= n_locs ÷ 2 ? "Green Zone" : "Yellow Zone" for i in 1:n_locs]
        scores = Dict("Green Zone" => 1.0, "Yellow Zone" => 0.2)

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
        @test occursin("Pink", out)  # a value is printed, not only the names
    end
end
