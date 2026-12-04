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
