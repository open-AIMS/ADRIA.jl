using Test
using YAXArrays
using ADRIA.decision: decision_matrix, update_criteria_values!

if !@isdefined(ADRIA_DOM_45)
    const ADRIA_DOM_45 = ADRIA.load_domain(TEST_DOMAIN_PATH, 45)
end

@testset "Criteria caps in SimConstants" begin
    @testset "Defaults" begin
        sc = ADRIA.SimConstants()
        @test sc.criteria_value_caps == ADRIA.DEFAULT_CRITERIA_VALUE_CAPS
        @test sc.criteria_input_caps == ADRIA.DEFAULT_CRITERIA_INPUT_CAPS

        # Instances do not share the caps
        sc.criteria_value_caps[:coral_cover] = 0.5
        @test ADRIA.DEFAULT_CRITERIA_VALUE_CAPS[:coral_cover] == 0.8
    end

    @testset "Decision matrix uses the caps it is given" begin
        locs = ["a", "b", "c"]
        values = [0.1, 0.5, 0.9]

        dm = decision_matrix(locs, [:coral_cover]; coral_cover=values)
        @test dm.data[:, 1] == [0.1, 0.5, 0.8]

        caps = Dict(:coral_cover => 0.3)
        dm = decision_matrix(locs, [:coral_cover]; value_caps=caps, coral_cover=values)
        @test dm.data[:, 1] == [0.1, 0.3, 0.3]

        # Caps are kept by a subset and applied when it is updated
        sub = dm[location = At(["b", "c"])]
        update_criteria_values!(sub; coral_cover=[0.7, 0.2])
        @test sub.data[:, 1] == [0.3, 0.2]
    end

    @testset "Bounds follow the caps of the domain" begin
        dom = deepcopy(ADRIA_DOM_45)
        params = ADRIA.DataCube(
            zeros(3, 1); factors=["dhw_scenario", "eff_dhw_base", "eff_dhw_mix"],
            scenarios=[1]
        )

        @test ADRIA.decision._coral_cover_bounds(dom, params) == (0.0, 0.8)

        dom.sim_constants.criteria_value_caps[:coral_cover] = 0.3
        @test ADRIA.decision._coral_cover_bounds(dom, params) == (0.0, 0.3)

        # No DHW scenario: the bound is the cap
        dom.sim_constants.criteria_input_caps[:heat_stress] = 12.0
        @test ADRIA.decision._heat_stress_bounds(dom, params) == (0.0, 12.0)
    end

    @testset "Caps are shown" begin
        out = sprint(show, MIME("text/plain"), ADRIA.SimConstants())
        @test occursin("criteria_value_caps", out)
        @test occursin("heat_stress = 30.0", out)
    end
end
