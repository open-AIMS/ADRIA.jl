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

        Current identified methods are:

        - CoCoSo
        - Mairca
        - Moora
        - PIV
        - VIKOR
        - SPOTIS (built with the bounds of the matrix)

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

        # SPOTIS needs the bounds of the criteria, here those of the matrix
        function instantiate(method)
            return if method === JMcDM.SPOTIS.SpotisMethod
                method(vec(minimum(dm; dims=1)), vec(maximum(dm; dims=1)))
            else
                method()
            end
        end

        for (i, method) in enumerate(mcda_methods)
            local res
            try
                res = mcdm(MCDMSetting(dm, weights, min_directions), instantiate(method))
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
                res = mcdm(MCDMSetting(dm, weights, flip_directions), instantiate(method))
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

@testset "Zero-weighted criteria are ignored" begin
    using Random
    dom = deepcopy(ADRIA_DOM_45)
    n_locs = length(dom.loc_ids)
    rng = Random.Xoshiro(42)
    others = (
        heat_stress=rand(rng, n_locs), in_connectivity=rand(rng, n_locs),
        out_connectivity=rand(rng, n_locs), depth=rand(rng, n_locs)
    )
    cover = rand(rng, n_locs)

    # Some methods (e.g. COCOSO) are not invariant to a zero-weighted criterion, so it
    # must be dropped. Tests an exact zero, and the ~1e-17 that a fixed 0 becomes after
    # `gamma_to_dirichlet`.
    @testset "weight=$(w)" for w in (0.0, 1e-17)
        ADRIA.fix_factor!(dom; iv_CAq_coral_cover=w)
        sp = ADRIA.decision.DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
        dm_with = ADRIA.decision.decision_matrix(
            dom.loc_ids, sp.names; others..., coral_cover=cover
        )
        dm_without = ADRIA.decision.decision_matrix(dom.loc_ids, sp.names; others...)

        @testset "$(method)" for method in ADRIA.mcda_methods()
            @test ADRIA.decision.select_locations(
                sp, dm_with, method, dom.loc_ids, n_locs
            ) == ADRIA.decision.select_locations(
                sp, dm_without, method, dom.loc_ids, n_locs
            )
        end
    end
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
        dhw_projection = ADRIA.decision.weighted_projection(
            dhw_scens, 1, plan_horizon, size(dhw_scens, 1);
            cap=ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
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

@testset "SPOTIS with bounds" begin
    crit_names = [:depth, :heat_stress]
    locs = [:loc1, :loc2, :loc3]
    bounds = Dict(:depth => (0.0, 10.0), :heat_stress => (0.0, 1.0))
    data = [10.0 0.0; 5.0 0.5; 0.0 1.0]
    dm = ADRIA.decision_matrix(locs, crit_names, data)
    dp = ADRIA.decision.DecisionPreferences(crit_names, [1.0, 1.0], [maximum, minimum])
    method = JMcDM.SPOTIS.SpotisMethod

    @testset "Registered, and the only method that uses bounds" begin
        @test method in ADRIA.decision.mcda_methods()
        @test "SPOTIS" in ADRIA.decision.mcda_method_names()
        @test ADRIA.decision.use_bounds(method)
        @test !ADRIA.decision.use_bounds(JMcDM.MOORA.MooraMethod)
        @test !ADRIA.decision.use_bounds(nothing)
    end

    @testset "Scores and ranks with bounds" begin
        res = ADRIA.decision.criteria_aggregated_scores(dp, dm, method; bounds=bounds)
        @test res.scores ≈ [0.0, 0.5, 1.0]
        @test res.bestIndex == 1
        @test ADRIA.decision.rank_by_index(dp, dm, method; bounds=bounds) == [1, 2, 3]
        @test ADRIA.decision.select_locations(dp, dm, method, 2; bounds=bounds) ==
            [:loc1, :loc2]

        direct = JMcDM.SPOTIS.spotis(
            data, dp.weights, dp.directions; lowerbounds=[0.0, 0.0], upperbounds=[10.0, 1.0]
        )
        @test res.scores ≈ direct.scores
    end

    @testset "Bounds make a location's score independent of the others" begin
        full = ADRIA.decision.criteria_aggregated_scores(
            dp, dm, method; bounds=bounds
        ).scores
        subset = ADRIA.decision.criteria_aggregated_scores(
            dp, dm[1:2, :], method; bounds=bounds
        ).scores
        @test subset ≈ full[1:2]

        # Without bounds SPOTIS scales by the minimum and maximum of the matrix
        data_scaled =
            ADRIA.decision.criteria_aggregated_scores(dp, dm[1:2, :], method).scores
        @test !(data_scaled ≈ full[1:2])
    end

    @testset "Other methods ignore the bounds" begin
        for m in (JMcDM.MAIRCA.MaircaMethod, JMcDM.MOORA.MooraMethod)
            @test ADRIA.decision.criteria_aggregated_scores(dp, dm, m; bounds=bounds).scores ≈
                ADRIA.decision.criteria_aggregated_scores(dp, dm, m).scores
        end
    end

    @testset "A misspelled keyword is an error, not silently ignored" begin
        for m in (method, JMcDM.MOORA.MooraMethod)
            @test_throws MethodError ADRIA.decision.criteria_aggregated_scores(
                dp, dm, m; bound=bounds
            )
        end
    end

    @testset "Values outside the bounds are an error" begin
        for bad in ([11.0 0.0; 5.0 0.5; 0.0 1.0], [10.0 0.0; 5.0 0.5; -0.1 1.0],
            [10.0 0.0; 5.0 1.2; 0.0 1.0])
            bad_dm = ADRIA.decision_matrix(locs, crit_names, bad)
            @test_throws ArgumentError ADRIA.decision.criteria_aggregated_scores(
                dp, bad_dm, method; bounds=bounds
            )
        end

        # Values on the bounds, and floating point noise, are fine
        edge = [10.0 + 1e-12 0.0; 5.0 0.5; 0.0 1.0]
        edge_dm = ADRIA.decision_matrix(locs, crit_names, edge)
        @test ADRIA.decision.criteria_aggregated_scores(
            dp, edge_dm, method; bounds=bounds
        ) isa NamedTuple

        # Without bounds there is nothing to check against
        wide = ADRIA.decision_matrix(locs, crit_names, [50.0 0.0; 5.0 0.5; 0.0 1.0])
        @test ADRIA.decision.criteria_aggregated_scores(dp, wide, method) isa NamedTuple
    end

    @testset "A criterion without bounds is an error" begin
        @test_throws ArgumentError ADRIA.decision.criteria_aggregated_scores(
            dp, dm, method; bounds=Dict(:depth => (0.0, 10.0))
        )
    end
end

@testset "Saturation of criteria" begin
    @testset "Coral cover is capped in the decision matrix" begin
        dm = ADRIA.decision_matrix(
            [:loc1, :loc2], [:coral_cover, :depth]; coral_cover=[0.3, 0.9], depth=[1.0, 2.0]
        )
        @test dm.data[:, 1] ≈
            [0.3, ADRIA.DEFAULT_CRITERIA_VALUE_CAPS[:coral_cover]]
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
        @test by_matrix.data[:, 1] ≈ [0.3, ADRIA.DEFAULT_CRITERIA_VALUE_CAPS[:coral_cover]]
    end

    @testset "DHW is capped before the projection" begin
        dhw = [10.0 45.0; 50.0 5.0; 20.0 31.0]
        capped = ADRIA.decision.weighted_projection(
            dhw, 1, 2, 3; cap=ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
        )
        expected = ADRIA.decision.weighted_projection(
            min.(dhw, ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]), 1, 2, 3
        )
        @test capped ≈ expected
        @test ADRIA.decision.weighted_projection(dhw, 1, 2, 3) != capped
    end

    @testset "The projection never exceeds the cap" begin
        cap = ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
        for horizon in (0, 1, 5, 20), tstep in (1, 15, 30)
            dhw = [60.0 * ((7i + 13j) % 100) / 100 for i = 1:30, j = 1:8]
            proj = ADRIA.decision.weighted_projection(dhw, tstep, horizon, 30; cap=cap)
            @test all(0.0 .<= proj .<= cap + 1e-9)
        end

        # DHW at the cap in every year reaches it
        @test ADRIA.decision.weighted_projection(fill(cap, 6, 1), 1, 5, 6; cap=cap)[1] ≈ cap
    end

    @testset "Bounds of the criteria" begin
        dom = ADRIA_DOM_45
        scens = ADRIA.sample_guided(dom, 2^2)
        cube = ADRIA.DataCube(
            Matrix(scens); scenarios=1:DataFrames.nrow(scens), factors=names(scens)
        )
        params = cube[1, :]

        for W in
            (ADRIA.CAqCriteriaWeights, ADRIA.FogCriteriaWeights, ADRIA.LvMCriteriaWeights)
            bounds = ADRIA.decision.criteria_bounds(W, dom, params)
            @test Set(keys(bounds)) == Set(ADRIA.decision.criterion_names(W))
            @test all(lo <= hi for (lo, hi) in values(bounds))

            # The upper bounds do not exceed the caps of the criteria
            @test bounds[:heat_stress][1] == 0.0
            @test 0.0 < bounds[:heat_stress][2] <=
                ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
            @test bounds[:coral_cover] ==
                (0.0, ADRIA.DEFAULT_CRITERIA_VALUE_CAPS[:coral_cover])

            depth_min = Float64(scens[1, :depth_min])
            depth_offset = Float64(scens[1, :depth_offset])
            @test bounds[:depth] == (depth_min, depth_min + depth_offset)
            @test bounds[:in_connectivity][2] > 0.0
        end
    end

    @testset "Bounds shared by the scenarios of a run" begin
        dom = ADRIA_DOM_45
        scens = ADRIA.sample_guided(dom, 2^2)
        scens.mcda_method .= Float64(ADRIA.decision.mcda_method_encoding("SPOTIS"))
        scens.depth_min .= [2.0, 5.0, 3.0, 4.0]
        scens.depth_offset .= [10.0, 5.0, 20.0, 1.0]
        cube = ADRIA.DataCube(
            Matrix(scens); scenarios=1:DataFrames.nrow(scens), factors=names(scens)
        )

        shared = ADRIA.decision.run_criteria_bounds(dom, cube)
        @test shared.CAq[:depth] == (2.0, 23.0)
        @test shared.Fog[:depth] == shared.CAq[:depth]

        # The heat stress bound is the highest depth-adjusted DHW of the scenarios used, with
        # the weakest attenuation of the scenarios, up to the cap
        cap = ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
        dhw_ids = unique(Int64.(scens.dhw_scenario))
        depth = Float64.(dom.loc_data.depth_med)
        highest = maximum(
            (
                maximum(
                    ADRIA.effective_dhw_at_depth.(
                        vec(maximum(Float64.(collect(dom.dhw_scens[:, :, i])); dims=1)),
                        depth, Float64(minimum(scens.eff_dhw_base)),
                        Float64(minimum(scens.eff_dhw_mix))
                    )
                ) for i in dhw_ids if i > 0
            );
            init=0.0
        )
        @test shared.CAq[:heat_stress] == (0.0, min(highest, cap))

        # Every projection of every scenario is within the bound
        for r in eachrow(scens)
            proj = ADRIA.decision.weighted_projection(
                dom.dhw_scens[:, :, Int64(r.dhw_scenario)], 1, Int64(r.plan_horizon),
                size(dom.dhw_scens, 1);
                cap=cap, depth=depth, eff_dhw_base=r.eff_dhw_base, eff_dhw_mix=r.eff_dhw_mix
            )
            @test maximum(proj) <= shared.CAq[:heat_stress][2] + 1e-9
        end

        # Scenarios that do not use the bounds do not count
        scens.mcda_method[1:2] .= Float64(ADRIA.decision.mcda_method_encoding("MOORA"))
        cube = ADRIA.DataCube(
            Matrix(scens); scenarios=1:DataFrames.nrow(scens), factors=names(scens)
        )
        @test ADRIA.decision.run_criteria_bounds(dom, cube).CAq[:depth] == (3.0, 23.0)

        scens.mcda_method .= Float64(ADRIA.decision.mcda_method_encoding("MOORA"))
        cube = ADRIA.DataCube(
            Matrix(scens); scenarios=1:DataFrames.nrow(scens), factors=names(scens)
        )
        @test isnothing(ADRIA.decision.run_criteria_bounds(dom, cube))
    end

    @testset "Heat stress bound of the depth-adjusted DHW" begin
        # Peaks below the cap, so the bound is set by the data and not by the cap
        dhw = zeros(4, 2, 2)
        dhw[3, :, 1] .= [12.0, 20.0]
        dhw[2, :, 2] .= [18.0, 6.0]
        depth = [6.0, 15.0]
        dom = (
            dhw_scens=dhw, loc_data=(depth_med=depth,), sim_constants=ADRIA.SimConstants()
        )
        scens = [1.0 0.2 3.0; 2.0 0.5 10.0]
        params = ADRIA.DataCube(
            scens; scenarios=1:2, factors=["dhw_scenario", "eff_dhw_base", "eff_dhw_mix"]
        )
        hi = ADRIA.decision._heat_stress_bounds(dom, params)[2]

        # Highest DHW of each location with the weakest attenuation of the scenarios
        peak = vec(maximum(dhw; dims=(1, 3)))
        @test hi ≈ maximum(ADRIA.effective_dhw_at_depth.(peak, depth, 0.2, 3.0))
        @test hi < maximum(dhw)

        # Projections at each timestep with no look-ahead reach the peaks: none exceeds the
        # bound, while some exceed a bound built with the strongest attenuation
        cap = ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
        projs = [
            maximum(
                ADRIA.decision.weighted_projection(
                    dhw[:, :, Int64(s[1])], t, 0, 4;
                    cap=cap, depth=depth, eff_dhw_base=s[2], eff_dhw_mix=s[3]
                )
            ) for s in eachrow(scens), t in 1:4
        ]
        @test all(projs .<= hi + 1e-9)
        strongest = maximum(ADRIA.effective_dhw_at_depth.(peak, depth, 0.5, 10.0))
        @test any(projs .> strongest)
    end
end

@testset "Weighted projection of environmental data" begin
    @testset "Depth adjustment of the DHW" begin
        cap = ADRIA.DEFAULT_CRITERIA_INPUT_CAPS[:heat_stress]
        dhw = [4.0 4.0 4.0; 8.0 8.0 8.0; 12.0 12.0 12.0]
        depth = [1.0, 2.0, 20.0]
        κ, mix = 0.63, 0.7
        project(; kw...) = ADRIA.decision.weighted_projection(dhw, 1, 2, 3; kw...)

        # No depth, or no attenuation, leaves the projection as it is
        raw = project()
        @test project(; depth=depth, eff_dhw_base=0.0, eff_dhw_mix=mix) ≈ raw
        @test project(; depth=depth, eff_dhw_base=κ, eff_dhw_mix=0.0) ≈ raw

        # Locations 2 m deep or less are not attenuated, deeper ones are
        adj = project(; depth=depth, eff_dhw_base=κ, eff_dhw_mix=mix)
        @test adj[1:2] ≈ raw[1:2]
        @test adj[3] < raw[3]

        # The adjustment is per timestep, before the projection
        expected = ADRIA.decision.weighted_projection(
            ADRIA.effective_dhw_at_depth.(dhw, depth', κ, mix), 1, 2, 3
        )
        @test adj ≈ expected

        # The cap applies to the adjusted values: a surface DHW above the cap that is
        # attenuated below it is not set to the cap, one that stays above it is
        high = fill(40.0, 2, 1)
        project_high(m) = ADRIA.decision.weighted_projection(
            high, 1, 1, 2; cap=cap, depth=[20.0], eff_dhw_base=κ, eff_dhw_mix=m
        )[1]
        @test ADRIA.effective_dhw_at_depth(40.0, 20.0, κ, 5.0) < cap
        @test project_high(5.0) ≈ ADRIA.effective_dhw_at_depth(40.0, 20.0, κ, 5.0)
        @test ADRIA.effective_dhw_at_depth(40.0, 20.0, κ, mix) > cap
        @test project_high(mix) ≈ cap
        @test ADRIA.decision.weighted_projection(high, 1, 1, 2; cap=cap)[1] ≈ cap

        # Never above the projection of the surface DHW, and never NaN
        @test all(adj .<= raw .+ 1e-12)
        zeros_proj = ADRIA.decision.weighted_projection(
            zeros(3, 3), 1, 2, 3; cap=cap, depth=depth, eff_dhw_base=κ, eff_dhw_mix=mix
        )
        @test all(zeros_proj .== 0.0)
    end

    @testset "The projection is a weighted root mean square" begin
        # Weights fall linearly with the lead time: 3/6, 2/6, 1/6 for a window of 3
        values = reshape([4.0, 2.0, 6.0], 3, 1)
        weights = [3.0, 2.0, 1.0] ./ 6.0
        @test ADRIA.decision.weighted_projection(values, 1, 2, 3)[1] ≈
            sqrt(sum(weights .* values[:, 1] .^ 2))

        # The window is cut at the last timestep, and a window of one timestep is the value
        @test ADRIA.decision.weighted_projection(values, 3, 2, 3)[1] ≈ 6.0
        @test ADRIA.decision.weighted_projection(values, 1, 0, 3)[1] ≈ 4.0
        @test ADRIA.decision.weighted_projection(values, 2, 5, 3)[1] ≈
            sqrt((2 / 3) * 2.0^2 + (1 / 3) * 6.0^2)

        # A constant series gives that constant
        @test ADRIA.decision.weighted_projection(fill(7.5, 6, 1), 1, 5, 6)[1] ≈ 7.5
    end

    @testset "The projection stays within the data and rises with it" begin
        for horizon in (0, 1, 5, 20), tstep in (1, 15, 30)
            dhw = [60.0 * ((7i + 13j) % 100) / 100 for i = 1:30, j = 1:8]
            proj = ADRIA.decision.weighted_projection(dhw, tstep, horizon, 30)
            window = tstep:min(tstep + horizon, 30)
            @test all(minimum(dhw[window, :]; dims=1)' .- 1e-9 .<= proj)
            @test all(proj .<= maximum(dhw[window, :]; dims=1)' .+ 1e-9)

            # Raising any value of the window never lowers the projection
            higher = copy(dhw)
            higher[min(tstep + horizon, 30), :] .+= 5.0
            @test all(
                ADRIA.decision.weighted_projection(higher, tstep, horizon, 30) .>=
                proj .- 1e-9
            )
        end

        # A series at the cap in every year is not less stressed than one with gaps
        steady = fill(30.0, 6, 1)
        gaps = copy(steady)
        gaps[4, 1] = 0.0
        @test ADRIA.decision.weighted_projection(steady, 1, 5, 6)[1] >
            ADRIA.decision.weighted_projection(gaps, 1, 5, 6)[1]
    end
end

@testset "SPOTIS in guided runs" begin
    dom = deepcopy(ADRIA_DOM_45)
    n_locs = length(dom.loc_ids)
    ADRIA.fix_factor!(
        dom;
        mcda_method=Float64(ADRIA.decision.mcda_method_encoding("SPOTIS")),
        iv_CAq_N_TA=500_000.0,
        iv_CAq_N_CA=500_000.0,
        iv_CAq_N_CNA=500_000.0,
        iv_CAq_N_SM=500_000.0,
        iv_CAq_N_LM=500_000.0,
        iv_CAq_year_start=1.0,
        iv_CAq_years=75.0,
        iv_CAq_deployment_freq=1.0,
        iv_CAq_strategy=Float64(ADRIA.DECISION_STRATEGY[:periodic])
    )
    scens = ADRIA.sample_guided(dom, 2)
    @test all(scens.mcda_method .== ADRIA.decision.mcda_method_encoding("SPOTIS"))

    # Both calls raise an ArgumentError if a criterion falls outside its bounds
    @testset "rank_locations selects locations" begin
        ranks = ADRIA.decision.rank_locations(dom, 100, scens)
        @test size(ranks, 1) == n_locs
        @test any(ranks.data .> 0)
    end

    @testset "run_scenarios completes and selects locations" begin
        rs = with_temp_output_dir(() -> ADRIA.run_scenarios(dom, scens, "45"))
        @test any(collect(rs.ranks[intervention = At(:caq)]) .> 0)
    end
end
