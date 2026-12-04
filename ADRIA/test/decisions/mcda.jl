using Test
using ADRIA.Distributions
using ADRIA.decision.JMcDM

if !@isdefined(ADRIA_DIR)
    const ADRIA_DIR = pkgdir(ADRIA)
    const TEST_DOMAIN_PATH = joinpath(ADRIA_DIR, "test", "data", "Test_domain")
end

if !@isdefined(ADRIA_DOM_45)
    const ADRIA_DOM_45 = ADRIA.load_domain(TEST_DOMAIN_PATH, 45)
end

if get(ENV, "ADRIA_FULL_MCDA_VALIDATION", "false") == "true"
    using InteractiveUtils: subtypes
    @testset "Validate included MCDA methods" begin
        """
        Identifies MCDA methods that pass a simple test to inform whether they should be included
        in ADRIA.

        - A [10 ⋅ 5] decision matrix is set up (10 alternates/options, 5 criteria).
        - Only criteria 2 and 3 are considered, where Criteria 3 is given maximum weight.
          The others are given weights of zero.
        - The desired ranks 10 to 1 based on the values for Criteria 3
        - The desired ranks should be flipped when the directionality of optimization is reversed
          (e.g., minimize to maximize)
        - Each method is tested to ensure the known ranks are produced in both directions.

        MCDA methods that are included for use with ADRIA are those that pass the above.

        This validation accepts methods that were shown to produce nonsensical results
        when considering only a single criterion, but in practice such cases should not
        eventuate (see notes below).

        Notes:
            The MooraMethod only works if there are combinations of min and max directions.

        Listed below are methods which failed a separate simple test where only heat stress (DHW)
        is considered and the method selected the hottest locations (marked with "**")
        or produced a nonsensical selection (e.g., ranks following location order such as
        1, 2, 3, 4, 5; marked with "*^").

            - ** JMcDM.Topsis.TopsisMethod,
            - ** JMcDM.ARAS.ArasMethod,
            - *^ JMcDM.COCOSO.CocosoMethod,
            - ** JMcDM.CODAS.CodasMethod,
            - ** JMcDM.EDAS.EdasMethod,
            - ** JMcDM.GREY.GreyMethod,
            - ** JMcDM.MABAC.MabacMethod,
            - ** JMcDM.MARCOS.MarcosMethod,
            - *^ JMcDM.MOORA.MooraMethod,
            - ** JMcDM.SAW.SawMethod,
            - ** JMcDM.WASPAS.WaspasMethod,
            - ** JMcDM.WPM.WPMMethod

        Current identified methods (as of 2024-03-17) are:

        - CoCoSo
        - Mairca
        - Moora
        - PIV
        - VIKOR

        The PSI method passes the simple test based on heat stress mentioned above, but does not
        pass the assessment applied in this test.

        Moora and CoCoSo also fail the heat stress test but is included based on the assessment
        here as the conditions in which only a single criteria is examined should not occur in
        practice.
        """

        mcda_methods = subtypes(MCDMMethod)

        # Set up 10 alternates, 5 criteria
        dm = rand(10, 5)

        # Only two valid criteria (criteria 2 and 3)
        max_dir_result = collect(1:10)
        min_dir_result = reverse(max_dir_result)
        dm[:, 2] .= max_dir_result
        dm[:, 3] .= min_dir_result

        # Set weights (only really consider 3rd criteria, with some influence from 2nd)
        # Known ranks ordered by 10 to 1 (when minimizing)
        # i.e., Location 10 should be rank 1, and Location 1 should be rank 10
        weights = [0.0, 0.25, 1.0, 0.0, 0.0]
        weights = normalize(weights)

        # Define direction of interest for each criteria
        min_directions = [minimum, maximum, minimum, minimum, maximum]
        flip_directions = [maximum, minimum, maximum, maximum, minimum]

        # Results of:
        # - Scores are not all NaN
        # - Expected ranks when minimizing Criteria 3
        # - Expected ranks when maximizing Criteria 3
        test_results = zeros(length(mcda_methods), 3)

        for (i, method) in enumerate(mcda_methods)
            local res
            try
                res = mcdm(MCDMSetting(dm, weights, min_directions), method())
            catch err
                # @info "$(method) failed or not supported by JMcDM yet."
                continue
            end

            try
                res.scores
            catch err
                # @info "$(method) does not support a scoring approach"
                continue
            end

            # Test that results are not all NaN
            test_results[i, 1] = !all(isnan.(res.scores))
            test_results[i, 2] = all(
                sortperm(res.scores; rev=true) .== sortperm(min_dir_result; rev=true)
            )

            # Repeat, but switch desired direction
            try
                res = mcdm(MCDMSetting(dm, weights, flip_directions), method())
            catch
                # @info "$(method) requires at least one criteria to be minimized"
                continue
            end
            test_results[i, 3] = all(sortperm(res.scores) .== sortperm(max_dir_result))
        end

        valid_method_idx = map(x -> all(x .> 0.0), eachrow(test_results))
        valid_methods = mcda_methods[valid_method_idx]

        msg = """
        The number/order of valid MCDA methods has changed!
        Either JMcDM has updated to change the order, methods have been updated, or
        new methods have been added.

        If methods have been updated/added, these should be re-evaluated.
        """

        @test ADRIA.mcda_methods() == valid_methods || msg
    end
else
    @test_skip "MCDA method validation skipped (set ADRIA_FULL_MCDA_VALIDATION=true to run)"
end

@testset "Updating decision matrices" begin
    vals = rand(4, 3)
    dm = ADRIA.decision_matrix(
        [:loc1, :loc2, :loc3, :loc4],
        [:criteria_1, :criteria_2, :criteria_3],
        vals
    )

    new_vals = vals .+ 1.0
    ADRIA.update_criteria_values!(dm, new_vals)

    @test dm.data == new_vals || "Failed to update criteria values with matrix"

    new_vals = rand(4, 3)
    ADRIA.update_criteria_values!(
        dm;
        criteria_1=new_vals[:, 1],
        criteria_2=new_vals[:, 2],
        criteria_3=new_vals[:, 3]
    )

    @test dm.data == new_vals || "Failed to update criteria values by name"
end

# selection_criteria_map is implemented in ADRIAvizMakieExt and requires ADRIAviz to be loaded.
if hasmethod(
    ADRIA.viz.selection_criteria_map, (ADRIA.Domain, YAXArrays.YAXArray, Vector{Float64})
)
    @testset "Test decision matrix spatial plotting" begin
        mcda_funcs = ADRIA.decision.mcda_methods()

        N = 2^3
        scens = ADRIA.sample_selection(ADRIA_DOM_45, N)  # get scenario dataframe
        scen = scens[1, :]

        # Get coral aquaculture preferences
        CAq_pref = ADRIA.decision.DecisionPreferences(
            ADRIA.CAqCriteriaWeights, ADRIA_DOM_45, scen
        )

        # Calculate criteria vectors
        # Cover
        sum_cover = vec(sum(ADRIA_DOM_45.init_coral_cover; dims=1).data)

        # DHWS
        dhw_scens = ADRIA_DOM_45.dhw_scens[:, :, Int64(scen["dhw_scenario"])]
        plan_horizon = Int64(scen["plan_horizon"])
        projection_confidence = scen["projection_confidence"]
        decay = ADRIA.decision.build_decay(plan_horizon, projection_confidence)
        dhw_projection = ADRIA.decision.weighted_projection(
            dhw_scens, 1, plan_horizon, decay, 75
        )

        # Connectivity
        area_weighted_conn = ADRIA_DOM_45.conn.data .* ADRIA.loc_k_area(ADRIA_DOM_45)
        conn_cache = similar(area_weighted_conn)
        in_conn, out_conn, network = ADRIA.connectivity_strength(
            area_weighted_conn, sum_cover, conn_cache
        )

        # Create decision matrix
        CAq_decision_mat = ADRIA.decision.decision_matrix(
            ADRIA_DOM_45.loc_ids,
            CAq_pref.names;
            in_connectivity=in_conn,
            out_connectivity=out_conn,
            heat_stress=dhw_projection,
            coral_cover=sum_cover
        )

        # Get results from applying MCDA algorithm
        crit_agg = ADRIA.decision.criteria_aggregated_scores(
            CAq_pref, CAq_decision_mat, mcda_funcs[1]
        )

        # Don't plot constant criteria
        is_const = Bool[length(x) == 1 for x in unique.(eachcol(CAq_decision_mat.data))]

        @test all(.!isnan.(crit_agg.scores)) || "Criteria aggregate score contains NaNs."
        @test all(.!isnan.(CAq_decision_mat)) || "Decision matrix contains NaNs."
        @test all(CAq_decision_mat .>= 0.0) || "Decision matrix contains negative values."

        # Plot normalized scores and criteria as map
        decision_mat_fig = ADRIA.viz.selection_criteria_map(
            ADRIA_DOM_45, CAq_decision_mat[criteria = .!is_const],
            crit_agg.scores ./ maximum(crit_agg.scores)
        )
    end
end  # hasmethod guard

@testset "SPOTIS with anchors" begin
    crit_names = [:depth, :heat_stress]
    locs = [:loc1, :loc2, :loc3]
    anchors = Dict(:depth => (0.0, 10.0), :heat_stress => (0.0, 1.0))
    data = [10.0 0.0; 5.0 0.5; 0.0 1.0]
    dm = ADRIA.decision_matrix(locs, crit_names, data)
    dp = ADRIA.decision.DecisionPreferences(crit_names, [1.0, 1.0], [maximum, minimum])
    method = JMcDM.SPOTIS.SpotisMethod

    @testset "Registered, and the only method that uses anchors" begin
        @test method in ADRIA.decision.mcda_methods()
        @test "SPOTIS" in ADRIA.decision.mcda_method_names()
        @test ADRIA.decision.use_anchor(method)
        @test !ADRIA.decision.use_anchor(JMcDM.MOORA.MooraMethod)
        @test !ADRIA.decision.use_anchor(nothing)
    end

    @testset "Scores and ranks with anchors" begin
        res = ADRIA.decision.criteria_aggregated_scores(dp, dm, method; anchors=anchors)
        @test res.scores ≈ [0.0, 0.5, 1.0]
        @test res.bestIndex == 1
        @test ADRIA.decision.rank_by_index(dp, dm, method; anchors=anchors) == [1, 2, 3]
        @test ADRIA.decision.select_locations(dp, dm, method, 2; anchors=anchors) ==
            [:loc1, :loc2]

        direct = JMcDM.SPOTIS.spotis(
            data, dp.weights, dp.directions; lowerbounds=[0.0, 0.0], upperbounds=[10.0, 1.0]
        )
        @test res.scores ≈ direct.scores
    end

    @testset "Anchors make a location's score independent of the others" begin
        full = ADRIA.decision.criteria_aggregated_scores(
            dp, dm, method; anchors=anchors
        ).scores
        subset = ADRIA.decision.criteria_aggregated_scores(
            dp, dm[1:2, :], method; anchors=anchors
        ).scores
        @test subset ≈ full[1:2]

        # Without anchors SPOTIS scales by the minimum and maximum of the matrix
        unanchored =
            ADRIA.decision.criteria_aggregated_scores(dp, dm[1:2, :], method).scores
        @test !(unanchored ≈ full[1:2])
    end

    @testset "Other methods ignore the anchors" begin
        for m in (JMcDM.MAIRCA.MaircaMethod, JMcDM.MOORA.MooraMethod)
            @test ADRIA.decision.criteria_aggregated_scores(dp, dm, m; anchors=anchors).scores ≈
                ADRIA.decision.criteria_aggregated_scores(dp, dm, m).scores
        end
    end

    @testset "A misspelled keyword is an error, not silently ignored" begin
        for m in (method, JMcDM.MOORA.MooraMethod)
            @test_throws MethodError ADRIA.decision.criteria_aggregated_scores(
                dp, dm, m; anchor=anchors
            )
        end
    end

    @testset "Values outside the anchors are an error" begin
        for bad in ([11.0 0.0; 5.0 0.5; 0.0 1.0], [10.0 0.0; 5.0 0.5; -0.1 1.0],
            [10.0 0.0; 5.0 1.2; 0.0 1.0])
            bad_dm = ADRIA.decision_matrix(locs, crit_names, bad)
            @test_throws ArgumentError ADRIA.decision.criteria_aggregated_scores(
                dp, bad_dm, method; anchors=anchors
            )
        end

        # Values on the anchors, and floating point noise, are fine
        edge = [10.0 + 1e-12 0.0; 5.0 0.5; 0.0 1.0]
        edge_dm = ADRIA.decision_matrix(locs, crit_names, edge)
        @test ADRIA.decision.criteria_aggregated_scores(
            dp, edge_dm, method; anchors=anchors
        ) isa NamedTuple

        # Without anchors there is nothing to check against
        wide = ADRIA.decision_matrix(locs, crit_names, [50.0 0.0; 5.0 0.5; 0.0 1.0])
        @test ADRIA.decision.criteria_aggregated_scores(dp, wide, method) isa NamedTuple
    end

    @testset "A criterion without anchors is an error" begin
        @test_throws ArgumentError ADRIA.decision.criteria_aggregated_scores(
            dp, dm, method; anchors=Dict(:depth => (0.0, 10.0))
        )
    end
end

@testset "Saturation of criteria" begin
    @testset "Coral cover is capped in the decision matrix" begin
        dm = ADRIA.decision_matrix(
            [:loc1, :loc2], [:coral_cover, :depth]; coral_cover=[0.3, 0.9], depth=[1.0, 2.0]
        )
        @test dm.data[:, 1] ≈
            [0.3, ADRIA.decision.COVER_SATURATION]
        @test dm.data[:, 2] ≈ [1.0, 2.0]
    end

    @testset "Both ways of updating a decision matrix cap coral cover" begin
        cover = [0.3, 0.9]
        by_name = ADRIA.decision_matrix(
            [:loc1, :loc2], [:coral_cover, :depth]; coral_cover=cover, depth=[1.0, 2.0]
        )
        by_matrix = ADRIA.decision_matrix([:loc1, :loc2], [:coral_cover, :depth])
        ADRIA.update_criteria_values!(by_matrix, [0.3 1.0; 0.9 2.0])
        @test by_matrix.data == by_name.data
        @test by_matrix.data[:, 1] ≈ [0.3, ADRIA.decision.COVER_SATURATION]
    end

    @testset "DHW is capped before the projection" begin
        dhw = [10.0 45.0; 50.0 5.0; 20.0 31.0]
        decay = [1.0, 0.9, 0.8]
        capped = ADRIA.decision.weighted_projection(
            dhw, 1, 2, decay, 3; cap=ADRIA.decision.HEAT_SATURATION
        )
        expected = ADRIA.decision.weighted_projection(
            min.(dhw, ADRIA.decision.HEAT_SATURATION), 1, 2, decay, 3
        )
        @test capped ≈ expected
        @test ADRIA.decision.weighted_projection(dhw, 1, 2, decay, 3) != capped
    end

    @testset "The maximum of a projection is not exceeded" begin
        cap = ADRIA.decision.HEAT_SATURATION
        peak = ADRIA.decision.max_projection(cap)
        @test 0.0 < peak <= cap

        dhw = fill(cap, 30, 1)
        dhw[2:2:end] .= 0.0
        for confidence in (0.0, 0.5, 1.0), horizon in (0, 1, 5, 20), tstep in (1, 15, 30)
            decay = ADRIA.decision.build_decay(horizon, confidence)
            proj = ADRIA.decision.weighted_projection(
                dhw, tstep, horizon, decay, 30; cap=cap
            )
            @test all(proj .<= peak + 1e-9)
        end

        # A window of one timestep reaches it
        decay = ADRIA.decision.build_decay(0, 0.3)
        @test ADRIA.decision.weighted_projection(fill(cap, 5, 1), 1, 0, decay, 5)[1] ≈ peak
    end

    @testset "Anchors of the criteria" begin
        dom = ADRIA_DOM_45
        scens = ADRIA.sample_guided(dom, 2^2)
        cube = ADRIA.DataCube(
            Matrix(scens); scenarios=1:DataFrames.nrow(scens), factors=names(scens)
        )
        params = cube[1, :]

        for W in
            (ADRIA.CAqCriteriaWeights, ADRIA.FogCriteriaWeights, ADRIA.LvMCriteriaWeights)
            anchors = ADRIA.decision.criteria_anchors(W, dom, params)
            @test Set(keys(anchors)) == Set(ADRIA.decision.criterion_names(W))
            @test all(lo <= hi for (lo, hi) in values(anchors))

            # The upper anchors are the saturation values the criteria are capped at
            @test anchors[:heat_stress] ==
                (0.0, ADRIA.decision.max_projection(ADRIA.decision.HEAT_SATURATION))
            @test anchors[:coral_cover] == (0.0, ADRIA.decision.COVER_SATURATION)

            depth_min = Float64(scens[1, :depth_min])
            depth_offset = Float64(scens[1, :depth_offset])
            @test anchors[:depth] == (depth_min, depth_min + depth_offset)
            @test 0.0 < anchors[:in_connectivity][2] <= 1.0
        end
    end
end
