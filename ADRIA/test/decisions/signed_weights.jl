using Test
using Random
using ADRIA.DataFrames: DataFrame
using ADRIA.decision.JMcDM
using ADRIA.decision:
    DecisionPreferences, decision_matrix, select_locations, weight_direction

if !@isdefined(ADRIA_DIR)
    const ADRIA_DIR = pkgdir(ADRIA)
    const TEST_DOMAIN_PATH = joinpath(ADRIA_DIR, "test", "data", "Test_domain")
end

if !@isdefined(ADRIA_DOM_45)
    const ADRIA_DOM_45 = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")
end

@testset "Signed criteria weights" begin
    @testset "weight_direction" begin
        @test weight_direction(0.3) === maximum
        @test weight_direction(-0.3) === minimum
        @test weight_direction(0.0) === maximum  # no effect: weight is 0
    end

    @testset "Defaults carry the sign of the default direction; every range is [-1, 1]" begin
        for W in
            (ADRIA.CAqCriteriaWeights, ADRIA.FogCriteriaWeights, ADRIA.LvMCriteriaWeights)
            w = W()
            for f in fieldnames(W)
                p = getfield(w, f)
                lo, hi = p.dist_params[1], p.dist_params[2]
                # Every criterion can be scanned in either direction
                @test (lo, hi) == (-1.0, 1.0)
                @test lo <= p.val <= hi
                if p.direction === minimum
                    @test p.val <= 0.0
                else
                    @test p.val >= 0.0
                end
            end
        end

        caq = ADRIA.CAqCriteriaWeights()
        @test caq.iv_CAq_heat_stress.val == -0.9
        @test collect(caq.iv_CAq_heat_stress.dist_params) == [-1.0, 1.0]
        @test caq.iv_CAq_coral_cover.val == -0.7
        @test caq.iv_CAq_juvenile_share.val == -0.5
        @test caq.iv_CAq_geographical_isolation.val == -0.8
        @test caq.iv_CAq_depth.val == 1.0  # maximum: unchanged
    end

    @testset "Default preferences keep the catalog directions and magnitudes" begin
        dom = deepcopy(ADRIA_DOM_45)
        sp = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
        spec = ADRIA.component_params(dom, ADRIA.CAqCriteriaWeights)
        @test sp.directions == spec.direction
        @test all(sp.weights .>= 0.0)
        @test sp.weights ≈ abs.(spec.val)
    end

    @testset "Sign of the weight sets the direction" begin
        dom = deepcopy(ADRIA_DOM_45)
        w = ADRIA.component_params(dom, ADRIA.CAqCriteriaWeights)
        ADRIA.fix_factor!(dom; Dict(Symbol(f) => 0.0 for f in w.fieldname)...)

        n_locs = length(dom.loc_ids)
        # `depth` is the criterion of interest. `in_connectivity` (weak, fixed) keeps COCOSO
        # from degenerate scores when a location is worst on every weighted criterion.
        depth = collect(range(0.0, 1.0; length=n_locs))
        in_conn = mod.((1:n_locs) .* 0.618, 1.0)

        non_moora = filter(m -> m != JMcDM.MooraMethod, ADRIA.mcda_methods())
        @testset "$(method)" for method in non_moora
            ADRIA.fix_factor!(dom; iv_CAq_depth=0.9, iv_CAq_in_connectivity=0.1)
            pos = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
            dm = decision_matrix(
                dom.loc_ids, pos.names; depth=depth, in_connectivity=in_conn
            )
            top_high = select_locations(pos, dm, method, dom.loc_ids, 3)

            ADRIA.fix_factor!(dom; iv_CAq_depth=-0.9, iv_CAq_in_connectivity=0.1)
            neg = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
            top_low = select_locations(neg, dm, method, dom.loc_ids, 3)

            @test pos.weights[findfirst(==(:depth), pos.names)] ==
                neg.weights[findfirst(==(:depth), neg.names)]
            @test neg.directions[findfirst(==(:depth), neg.names)] === minimum
            @test top_high == reverse(dom.loc_ids)[1:3] ||
                "Positive weight did not prefer high values"
            @test top_low == dom.loc_ids[1:3] ||
                "Negative weight did not prefer low values"
        end
    end

    @testset "Sampled weights: sign sets the direction, magnitude sets the weight" begin
        dom = deepcopy(ADRIA_DOM_45)
        # One criterion that only prefers lower values, one only higher (against the
        # catalog direction), and one that can go either way.
        ADRIA.set_factor_bounds!(
            dom;
            iv_CAq_depth=(-1.0, -0.2),
            iv_CAq_coral_cover=(0.2, 1.0),
            iv_CAq_juvenile_share=(-1.0, 1.0)
        )

        scens = ADRIA.sample_guided(dom, 2^6)
        names_ = ADRIA.decision.criterion_names(ADRIA.CAqCriteriaWeights)
        fields = ADRIA.decision.criterion_fields(ADRIA.CAqCriteriaWeights)

        # Signs survive the Dirichlet transform
        # (a dependency rule may zero a criterion's weight in rows where CAq is inactive)
        @test all(scens.iv_CAq_depth .<= 0.0) && any(scens.iv_CAq_depth .< 0.0)
        @test all(scens.iv_CAq_coral_cover .>= 0.0) && any(scens.iv_CAq_coral_cover .> 0.0)
        @test any(scens.iv_CAq_juvenile_share .< 0.0)
        @test any(scens.iv_CAq_juvenile_share .> 0.0)

        n_checked = 0
        for r in eachrow(scens)
            prefs = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom, r)
            for (name, field) in zip(names_, fields)
                raw = Float64(r[field])
                i = findfirst(==(name), prefs.names)
                @test prefs.weights[i] ≈ abs(raw)
                if raw != 0.0
                    @test prefs.directions[i] === (raw < 0.0 ? minimum : maximum)
                    n_checked += 1
                end
            end

            if r.iv_CAq_depth != 0.0
                @test prefs.directions[findfirst(==(:depth), prefs.names)] === minimum
            end
            if r.iv_CAq_coral_cover != 0.0
                @test prefs.directions[findfirst(==(:coral_cover), prefs.names)] ===
                    maximum
            end
        end
        @test n_checked > 0
    end

    @testset "mcda_normalize keeps signs of weights" begin
        df = DataFrame(a=[0.2, -0.6, 0.3], b=[-0.6, -0.2, 0.3], c=[0.2, 0.2, 0.4])
        out = ADRIA.decision.mcda_normalize(df)
        M = Matrix(out)
        @test all(sum(abs, M; dims=2) .≈ 1.0)
        @test sign.(M) == sign.(Matrix(df))  # row 1 sums to -0.2, but signs are unchanged
        @test M[3, :] ≈ [0.3, 0.3, 0.4] ./ 1.0
    end

    @testset "gamma_to_dirichlet keeps signs" begin
        p = [0.5 -0.5 0.0; -0.9 0.9 0.2]
        out = ADRIA.gamma_to_dirichlet(p)
        @test sign.(out) == sign.(p)
        @test sum(abs, out) ≈ 1.0
        # Magnitudes match the transform of the magnitudes
        @test abs.(out) ≈ ADRIA.gamma_to_dirichlet(abs.(p))
        @test out[1, 3] == 0.0
    end

    @testset "run_scenarios completes with sampled mixed-sign weights" begin
        dom = deepcopy(ADRIA_DOM_45)
        ADRIA.fix_factor!(
            dom;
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
        ADRIA.set_factor_bounds!(
            dom;
            iv_CAq_depth=(-1.0, -0.2),
            iv_CAq_coral_cover=(0.2, 1.0),
            iv_CAq_juvenile_share=(-1.0, 1.0),
            mcda_method=("SPOTIS", "VIKOR")
        )
        scens = ADRIA.sample_guided(dom, 8)
        @test any(scens.iv_CAq_juvenile_share .< 0.0) &&
            any(scens.iv_CAq_juvenile_share .> 0.0)

        rs = with_temp_output_dir(() -> ADRIA.run_scenarios(dom, scens, "45"))
        ranks = collect(rs.ranks[intervention = At(:caq)])
        @test any(ranks .> 0)
        @test !any(isnan, ranks)
        @test !any(isnan, collect(rs.coral_cover_log))
        @test any(collect(rs.iv_CAq_log) .> 0)
    end
end
