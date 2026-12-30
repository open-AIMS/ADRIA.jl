using Test
using SparseArrays
using ADRIA

@testset "Settler heat tolerance inheritance" begin
    # Size classes: only class 2 reproduces. Locations 1-3 are sources and location 4 is
    # the sink that receives their larvae.
    n_locs = 4
    sink = 4
    k_area = [1.0, 2.0, 1.0, 1.0]
    default_tp = sparse([1, 2, 3], [sink, sink, sink], [0.5, 0.3, 0.2], n_locs, n_locs)
    initial_tolerance = 1.5

    # Run `settler_DHW_tolerance!` on hand-built inputs and return the sink's size class 1
    # tolerance per group. `cover` and `tolerance` hold one row per group, one column per
    # source. `h² = 1` makes the breeders' mean equal the current mean, so the source
    # tolerances are inherited as given.
    function inherited(
        cover,
        tolerance=[2.0 4.0 6.0];
        fecundity=10.0,
        tp=default_tp,
        sink_settlers=1.0,
        ceil=100.0,
        apply_allee_effect=false,
        kwargs...
    )
        n_groups = size(cover, 1)
        fec = zeros(n_groups, 2)
        fec[:, 2] .= fecundity
        C_cover_t = zeros(n_groups, 2, n_locs)
        C_cover_t[:, 2, 1:3] .= cover
        c_mean_t = zeros(n_groups, 2, n_locs)
        c_mean_t[:, 2, 1:3] .= tolerance
        c_mean_t[:, 1, sink] .= initial_tolerance
        tol_ceil = fill(100.0, n_groups, 2, n_locs)
        tol_ceil[:, 1, sink] .= ceil
        settlers = zeros(n_groups, n_locs)
        settlers[:, sink] .= sink_settlers
        ADRIA.settler_DHW_tolerance!(
            copy(c_mean_t), c_mean_t, C_cover_t, k_area, tp, settlers, fec, 1.0, tol_ceil;
            apply_allee_effect=apply_allee_effect, kwargs...
        )
        return c_mean_t[:, 1, sink]
    end

    @testset "sources with no cover are excluded, not averaged in as zero" begin
        # Source 3 has no cover, so only sources 1 and 2 contribute
        no_cover_src3 = only(inherited([0.2 0.1 0.0]))
        @test no_cover_src3 ≈ (1.0 * 2.0 + 0.6 * 4.0) / 1.6
        # The previous connectivity-only weighting would have averaged in 0 at weight 0.2
        @test no_cover_src3 > 0.5 * 2.0 + 0.3 * 4.0
    end

    @testset "weights are connectivity x larval output" begin
        # weight_i = tp_i * cover_i * fecundity * k_area_i = (1.0, 0.6, 0.2 * 0.3 * 10 * 1)
        @test only(inherited([0.2 0.1 0.3])) ≈ (1.0 * 2.0 + 0.6 * 4.0 + 0.6 * 6.0) / 2.2
    end

    @testset "no larval output reaching the sink leaves tolerance unchanged" begin
        @test only(inherited([0.0 0.0 0.0])) == initial_tolerance
    end

    @testset "tolerance ceiling still applies" begin
        @test only(inherited([0.2 0.1 0.0]; ceil=2.5)) == 2.5
    end

    @testset "sink without settlers is untouched" begin
        @test only(inherited([0.2 0.1 0.3]; sink_settlers=0.0)) == initial_tolerance
    end

    @testset "groups are independent" begin
        # Group 1 as above; group 2 has different cover, tolerances and fecundity
        # group 2 weights: src2 = 0.3 * 0.1 * 20 * 2 = 1.2, src3 = 0.2 * 0.1 * 20 * 1 = 0.4
        two_groups = inherited(
            [0.2 0.1 0.0; 0.0 0.1 0.1], [2.0 4.0 6.0; 3.0 5.0 7.0];
            fecundity=[10.0, 20.0]
        )
        @test two_groups[1] ≈ (1.0 * 2.0 + 0.6 * 4.0) / 1.6
        @test two_groups[2] ≈ (1.2 * 5.0 + 0.4 * 7.0) / 1.6
    end

    @testset "zero connectivity entries carry no weight" begin
        # Source 2 has cover but its stored connectivity to the sink is zero
        zero_tp = sparse([1, 2, 3], [sink, sink, sink], [0.5, 0.0, 0.5], n_locs, n_locs)
        @test only(inherited([0.2 0.1 0.3]; tp=zero_tp)) ≈
            (1.0 * 2.0 + 0.5 * 0.3 * 10 * 6.0) / (1.0 + 1.5)
        # A sink whose sources all have zero connectivity keeps its tolerance
        no_tp = sparse([1], [sink], [0.0], n_locs, n_locs)
        @test only(inherited([0.2 0.1 0.3]; tp=no_tp)) == initial_tolerance
    end

    @testset "Allee effect scales the larval output of low-cover sources" begin
        # Allee coefficient as a cubic in log10(total cover at the source)
        allee(c) = (x=log10(max(c, 1e-4)); 0.999 + 0.0169x + 0.00197x^2 + 0.0125x^3)
        # Sources 1 and 2 hold 0.2 and 0.1 cover (in the one reproductive size class)
        a1, a2 = allee(0.2), allee(0.1)
        @test a2 < a1 < 1.0
        # Without Allee the weights are (1.0, 0.6); with it each is scaled by its own factor
        expected = (1.0 * a1 * 2.0 + 0.6 * a2 * 4.0) / (1.0 * a1 + 0.6 * a2)
        with_allee = only(inherited([0.2 0.1 0.0]; apply_allee_effect=true))
        @test with_allee ≈ expected
        @test with_allee < only(inherited([0.2 0.1 0.0]))
    end

    @testset "explicit loop-invariant arguments match the defaults" begin
        cover = [0.2 0.1 0.3]
        explicit = inherited(
            cover; fecund_idx_per_group=[[2]], sink_loc_ids=collect(1:n_locs)
        )
        @test explicit == inherited(cover)
    end
end
