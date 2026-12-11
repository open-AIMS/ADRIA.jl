using Test
using Random
using ADRIA.decision.JMcDM
using ADRIA.decision:
    DecisionPreferences,
    decision_matrix,
    select_locations,
    juvenile_abundance

if !@isdefined(ADRIA_DIR)
    const ADRIA_DIR = pkgdir(ADRIA)
    const TEST_DOMAIN_PATH = joinpath(ADRIA_DIR, "test", "data", "Test_domain")
end

if !@isdefined(ADRIA_DOM_45)
    const ADRIA_DOM_45 = ADRIA.load_domain(TEST_DOMAIN_PATH, 45)
end

@testset "Juvenile abundance criterion" begin
    n_groups, n_sizes = 5, 7

    # Cover of shape [groups ⋅ sizes ⋅ locations], relative to habitable area.
    # Each location gets juvenile cover `juv` and adult (non-juvenile) cover `adu`, where
    # juveniles are the size classes ADRIA defines as such (`ADRIA.juvenile_size_classes`).
    is_juv = ADRIA.juvenile_size_classes(n_sizes)
    function make_cover(juv::Vector{Float64}, adu::Vector{Float64})
        C = zeros(n_groups, n_sizes, length(juv))
        for l in eachindex(juv)
            C[:, is_juv, l] .= juv[l] / (n_groups * count(is_juv))
            C[:, .!is_juv, l] .= adu[l] / (n_groups * count(.!is_juv))
        end
        return C
    end

    @testset "Catalog defaults" begin
        @test ADRIA.decision.CRITERIA_CATALOG[:juvenile_abundance].direction == minimum
        @test :iv_CAq_juvenile_abundance in
            propertynames(ADRIA.sample_guided(ADRIA_DOM_45, 2))
    end

    @testset "Rank transform and ties" begin
        juv = [0.20, 0.01, 0.05, 0.05, 0.0, 0.0]
        scores = juvenile_abundance(make_cover(juv, fill(0.3, 6)))

        # Ranked by juvenile cover, scaled to (0, 1), ties (including zeros) share a rank
        @test scores ≈ [5.5, 2.5, 4.0, 4.0, 1.0, 1.0] ./ 6
        @test all(0.0 .< scores .< 1.0)
        @test sum(scores) / length(scores) ≈ 0.5
    end

    @testset "Independent of adult cover" begin
        juv = [0.01, 0.02, 0.03, 0.04]
        s_low = juvenile_abundance(make_cover(juv, fill(0.05, 4)))
        s_high = juvenile_abundance(make_cover(juv, [0.9, 0.1, 0.5, 0.3]))
        @test s_low == s_high
    end

    @testset "Sparse locations rank by juvenile abundance, not share" begin
        # Location 1: sparse, J=0.01, A=0.04 (20% share, but only 1% juvenile cover).
        # Location 2: dense adult stand, J=0.02, A=0.50 (under 4% share).
        # Location 3: J=0.10, A=0.20.
        scores = juvenile_abundance(
            make_cover([0.01, 0.02, 0.10], [0.04, 0.50, 0.20])
        )
        @test scores[1] < scores[2] < scores[3]
    end

    @testset "Fewer than two candidates is neutral" begin
        @test juvenile_abundance(make_cover([0.1], [0.2])) == [0.5]
        @test isempty(juvenile_abundance(zeros(n_groups, n_sizes, 0)))
        # All locations tied
        @test allequal(juvenile_abundance(make_cover(fill(0.0, 4), fill(0.3, 4))))
    end

    @testset "Prefers low juvenile abundance by default" begin
        dom = deepcopy(ADRIA_DOM_45)
        n_locs = length(dom.loc_ids)

        # Juvenile abundance dominates; a weakly weighted, near-constant second criterion
        # avoids a location being worst on every criterion, which makes COCOSO scores
        # degenerate (NaN/Inf).
        w = ADRIA.component_params(dom, ADRIA.CAqCriteriaWeights)
        ADRIA.fix_factor!(dom; Dict(Symbol(f) => 0.0 for f in w.fieldname)...)
        ADRIA.fix_factor!(dom; iv_CAq_juvenile_abundance=0.9, iv_CAq_depth=0.1)
        sp = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)

        juv = collect(range(0.01, 0.2; length=n_locs))
        dm = decision_matrix(
            dom.loc_ids,
            sp.names;
            juvenile_abundance=juvenile_abundance(make_cover(juv, fill(0.3, n_locs))),
            depth=0.5 .+ 0.01 .* mod.((1:n_locs) .* 0.618, 1.0)
        )

        @testset "$(method)" for method in ADRIA.mcda_methods()
            selected = select_locations(sp, dm, method, dom.loc_ids, 3)
            @test selected == dom.loc_ids[1:3] ||
                "Locations with the lowest juvenile abundance were not preferred"
        end
    end

    @testset "Zero weight disables the criterion" begin
        dom = deepcopy(ADRIA_DOM_45)
        n_locs = length(dom.loc_ids)
        rng = Random.Xoshiro(42)
        others = (
            heat_stress=rand(rng, n_locs), in_connectivity=rand(rng, n_locs),
            out_connectivity=rand(rng, n_locs), depth=rand(rng, n_locs),
            coral_cover=rand(rng, n_locs)
        )
        juv = rand(rng, n_locs)

        # Exact zero, and the ~1e-17 that a fixed 0 becomes after `gamma_to_dirichlet`
        @testset "weight=$(w)" for w in (0.0, 1e-17)
            ADRIA.fix_factor!(dom; iv_CAq_juvenile_abundance=w)
            sp = DecisionPreferences(ADRIA.CAqCriteriaWeights, dom)
            dm_with = decision_matrix(
                dom.loc_ids, sp.names; others..., juvenile_abundance=juv
            )
            dm_without = decision_matrix(dom.loc_ids, sp.names; others...)

            @testset "$(method)" for method in ADRIA.mcda_methods()
                @test select_locations(sp, dm_with, method, dom.loc_ids, n_locs) ==
                    select_locations(sp, dm_without, method, dom.loc_ids, n_locs)
            end
        end
    end
end
