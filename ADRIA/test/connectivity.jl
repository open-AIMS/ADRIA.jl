using ADRIA, ADRIA.DataFrames, ADRIA.CSV
import ADRIA.GDF as GDF
using Test

if !@isdefined(TEST_DOMAIN_PATH)
    const ADRIA_DIR = pkgdir(ADRIA)
    const TEST_DATA_DIR = joinpath(ADRIA_DIR, "test", "data")
    const TEST_DOMAIN_PATH = joinpath(TEST_DATA_DIR, "Test_domain")
end

@testset "Connectivity loading" begin
    loc_data = GDF.read(
        joinpath(TEST_DOMAIN_PATH, "spatial", "Test_domain.gpkg")
    )
    sort!(loc_data, [:reef_siteid])

    unique_loc_ids = loc_data.reef_siteid
    conn_files = joinpath(TEST_DOMAIN_PATH, "connectivity")
    conn_data = CSV.read(
        joinpath(conn_files, "example_conn.csv"),
        DataFrame;
        comment="#",
        drop=[1],
        types=Float64
    )

    conn_details = ADRIA.location_connectivity(conn_files, unique_loc_ids)

    conn = conn_details.conn
    d1, d2 = axes(conn)
    @test all(d1.dim.val.data .== d2.dim.val.data) ||
        "Site order does not match between rows/columns."
    @test all(d2.dim.val.data .== loc_data.reef_siteid) ||
        "Sites do not match expected order!"
end

@testset "Connectivity strength is deterministic" begin
    conn = ADRIA.SparseArrays.sprand(MersenneTwister(1), 200, 200, 0.1)
    out_1 = ADRIA.connectivity_strength(Matrix(conn)).out_conn
    out_2 = ADRIA.connectivity_strength(Matrix(conn)).out_conn

    @test out_1 == out_2
end

@testset "Outgoing connectivity is scaled to a maximum of 1" begin
    conn = Matrix(ADRIA.SparseArrays.sprand(MersenneTwister(1), 200, 200, 0.1))
    out = ADRIA.connectivity_strength(conn).out_conn
    raw_centrality = ADRIA.deterministic_eigenvector_centrality(
        ADRIA.SimpleWeightedDiGraph(conn)
    )

    @test maximum(out) ≈ 1.0
    @test all(0.0 .<= out .<= 1.0)
    @test sortperm(out) == sortperm(raw_centrality)
    @test out ≈ raw_centrality ./ maximum(raw_centrality)
end

@testset "Sparse connectivity strength" begin
    rng = MersenneTwister(2)
    n = 120
    area_weighted = ADRIA.SparseArrays.sprand(rng, n, n, 0.1)
    # A different callable than the default in-degree method takes the generic path
    generic_in(g) = ADRIA.custom_indegree_centrality(g)

    covers = Dict(
        "random" => rand(rng, n),
        "partly zero" => [rand(rng, n ÷ 2); zeros(n - n ÷ 2)],
        "all zero" => zeros(n),
        "Float32" => Float32.(rand(rng, n))
    )

    @testset "Matches the generic path exactly ($name)" for (name, cover) in covers
        generic = ADRIA.connectivity_strength(
            area_weighted, cover, copy(area_weighted); in_method=generic_in
        )
        fast = ADRIA.connectivity_strength(area_weighted, cover, copy(area_weighted))

        @test isequal(fast.in_conn, generic.in_conn)
        @test isequal(fast.out_conn, generic.out_conn)
        @test isnothing(fast.network)
        # `isequal` treats NaN as equal to NaN, so rule out NaN agreeing vacuously
        @test !any(isnan, fast.in_conn)
        @test !any(isnan, fast.out_conn)
    end

    @testset "Rejects a cover of the wrong length" begin
        @test_throws DimensionMismatch ADRIA.connectivity_strength(
            area_weighted, rand(rng, n - 1), copy(area_weighted)
        )
    end

    @testset "Scales the cache in place and leaves the input alone" begin
        cover = rand(rng, n)
        input = copy(area_weighted)
        cache = copy(area_weighted)
        ADRIA.connectivity_strength(input, cover, cache)

        @test input == area_weighted
        expected = area_weighted .* cover
        @test cache ≈ expected ./ maximum(expected)
    end

    @testset "Skipping the outgoing connectivity" begin
        cover = rand(rng, n)
        full = ADRIA.connectivity_strength(area_weighted, cover, copy(area_weighted))
        skipped = ADRIA.connectivity_strength(
            area_weighted, cover, copy(area_weighted); need_out_conn=false
        )

        @test skipped.in_conn == full.in_conn
        @test skipped.out_conn == zeros(n)
    end

    @testset "Other inputs take the generic path" begin
        cover = rand(rng, n)
        dense = Matrix(area_weighted)

        @test !ADRIA._same_sparsity(dense, zeros(n, n))
        @test !ADRIA._same_sparsity(
            area_weighted, ADRIA.SparseArrays.sprand(rng, n, n, 0.2)
        )
        @test ADRIA._same_sparsity(area_weighted, copy(area_weighted))

        from_dense = ADRIA.connectivity_strength(dense, cover, zeros(n, n))
        from_sparse = ADRIA.connectivity_strength(
            area_weighted, cover, copy(area_weighted)
        )
        @test from_dense.in_conn == from_sparse.in_conn
        @test from_dense.out_conn ≈ from_sparse.out_conn
        # `need_out_conn` only applies to the sparse path, the generic path always computes it
        @test ADRIA.connectivity_strength(
            dense, cover, zeros(n, n); need_out_conn=false
        ).out_conn == from_dense.out_conn
    end
end
