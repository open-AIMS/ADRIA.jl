"""
location_connectivity(file_loc::String, unique_loc_ids::Vector{String};
                  con_cutoff::Float64=1e-6, agg_func::Function=mean, swap::Bool=false)::NamedTuple

Create transitional probability matrix indicating connectivity between
sites, level of centrality, and the strongest predecessor for each site.

NOTE: Transposes transitional probability matrix if `swap == true`
      If multiple files are read in, this assumes all file rows/cols
      follow the same order as the first file read in.

# Examples
```julia
    location_connectivity("MooreTPmean.csv", site_order)
    location_connectivity("MooreTPmean.csv", site_order; con_cutoff=0.02, agg_func=mean, swap=true)
```

# Arguments
- `file_path` : Path to data file (or datasets) to load
               If a folder, searches subfolders as well
- `loc_ids` : Unique site ids in their expected order
- `conn_cutoff` : Percent thresholds of max for weak connections in
                 network (defined by user or defaults in `SimConstants`)
- `agg_func` : Summary statistic to take (defaults to `mean`)
- `swap` : Whether to transpose data (defaults to `false`)

# Returns
NamedTuple:
- `conn` : Matrix, containing the connectivity for all locations.
           Accounts for larvae which do not settle, so rows are not required to sum to 1
- `truncated` : ID of locations removed
- `loc_ids` : ID of locations kept
"""
function location_connectivity(
    file_path::String,
    loc_ids::Vector{String};
    conn_cutoff::Float64=1e-6,
    agg_func::Function=mean,
    swap::Bool=false
)::NamedTuple
    if !isdir(file_path) && !isfile(file_path)
        error("Could not find location: $(file_path)")
    end

    local conn_loc_ids::Vector{String}
    local extracted_conn::Matrix{Float64}
    if isfile(file_path)
        conn_file1 = CSV.read(
            file_path,
            DataFrame;
            comment="#",
            missingstring="NA",
            transpose=swap,
            types=Float64,
            drop=[1]
        )
        conn_loc_ids = names(conn_file1)
        extracted_conn = Matrix{Float64}(conn_file1)
    elseif isdir(file_path)
        conn_fns = readdir(file_path)
        conn_fns = String[fn for fn in conn_fns if endswith(fn, ".csv")]

        # Assume years are always in the second position
        years::Vector{String} = unique(getindex.(split.(conn_fns, "_"), 2))

        # Organize files by their connectivity years
        year_conn_fns = NamedTuple{Tuple(Symbol.("year_" .* years))}(
            [filter(x -> occursin(yr, x), joinpath.(file_path, conn_fns)) for yr in years]
        )

        # Read column names once from the first file, before any loop
        conn_loc_ids = String.(
            Tables.columnnames(
                CSV.File(
                    joinpath(file_path, conn_fns[1]);
                    comment="#",
                    missingstring="NA",
                    transpose=swap,
                    types=Float64,
                    drop=[1]
                )
            )
        )

        # Create store for each year; capture column names from the first file read
        tmp_store::Vector{Matrix{Float64}} = Vector{Matrix{Float64}}(undef, length(years))
        for (yr_ix, yr) in enumerate(years)
            assoc_files = getfield(year_conn_fns, Symbol.("year_" * yr))
            conn_data = Vector{Matrix{Float64}}(undef, length(assoc_files))

            Threads.@threads for ix in eachindex(assoc_files)
                f = CSV.File(
                    assoc_files[ix];
                    comment="#",
                    missingstring="NA",
                    transpose=swap,
                    types=Float64,
                    drop=[1]
                )
                conn_data[ix] = Tables.matrix(f)
            end

            tmp_store[yr_ix] = agg_func(conn_data)
        end

        # Mean across all years
        extracted_conn = agg_func(tmp_store)
    end

    # Identify locations that are not found in either conn_loc_ids or loc_ids
    # Get IDs that are in conn_loc_ids but not in loc_ids
    invalid_ids::Vector{String} = setdiff(conn_loc_ids, loc_ids)

    # Add locations that in loc_ids, but not in conn_loc_ids
    append!(invalid_ids, setdiff(loc_ids, conn_loc_ids))

    # Identify indices of IDs that do not appear in `invalid_ids`
    valid_ids::Vector{String} = setdiff(loc_ids, invalid_ids)
    valid_idx = findall(x -> x in loc_ids, valid_ids)

    # Align IDs
    loc_ids::Vector{String} = coalesce(loc_ids[valid_idx])
    loc_order = [findfirst(c_id .== conn_loc_ids) for c_id in loc_ids]

    if length(invalid_ids) > 0
        if length(invalid_ids) >= length(conn_loc_ids)
            error("All sites appear to be missing from data set. Aborting.")
        end

        @warn "The following sites (n=$(length(invalid_ids))) were not found in `loc_ids` and were removed:\n$(invalid_ids)"
    end

    # Reorder all data into expected form
    extracted_conn = extracted_conn[loc_order, loc_order]
    if conn_cutoff > 0.0
        extracted_conn[extracted_conn .< conn_cutoff] .= 0.0
    end

    conn = DataCube(extracted_conn; Source=loc_ids, Sink=loc_ids)

    # Check the backing matrix, not the YAXArray: the first YAXArrays broadcast in a
    # process costs ~16 s of JIT compilation, and the matrix check is equivalent.
    @assert all(0.0 .<= extracted_conn .<= 1.0) "Connectivity data not scaled between 0 - 1"

    return (conn=conn, truncated=invalid_ids, loc_ids=loc_ids)
end
function location_connectivity(
    file_loc::String,
    unique_loc_ids::Vector{Union{Missing,String}};
    con_cutoff::Float64=1e-6,
    agg_func::Function=mean,
    swap::Bool=false
)::NamedTuple

    # Remove any row marked as missing
    if any(ismissing.(unique_loc_ids))
        @warn "Removing entries marked as `missing` from provided list of sites."
        unique_loc_ids::Vector{String} = String.(
            unique_loc_ids[.!ismissing.(unique_loc_ids)]
        )
    else
        unique_loc_ids = String.(unique_loc_ids)
    end

    return location_connectivity(
        file_loc, unique_loc_ids; con_cutoff=con_cutoff, agg_func=agg_func, swap=swap
    )
end

function custom_indegree_centrality(conn_matrix::AbstractMatrix)
    # Count non-zero elements in each column (incoming connections)
    # This works for both dense and sparse matrices efficiently.
    indegrees = Float64.(vec(sum(.!iszero.(conn_matrix); dims=1)))

    n = size(conn_matrix, 1)
    # Avoid division by zero if N=1
    if n > 1
        # Normalization factor for degree centrality is usually N-1
        # (the maximum number of possible connections from other nodes)
        indegrees ./= (n - 1)
    end

    return indegrees
end

# Overload for Graphs.SimpleWeightedDiGraph
function custom_indegree_centrality(g::SimpleWeightedDiGraph)
    # Extract the sparse adjacency matrix from the graph
    adj_matrix = Graphs.adjacency_matrix(g)
    # Call the matrix version of the function
    return custom_indegree_centrality(adj_matrix)
end

"""
    deterministic_eigenvector_centrality(g)::Vector{Float64}

Eigenvector centrality as in `Graphs.eigenvector_centrality`, but starting the iteration
from a fixed vector. Without it, ArnoldiMethod starts from a random vector drawn from the
global RNG, so results vary between calls by ~1e-13, which can flip near-tied location
rankings.
"""
function deterministic_eigenvector_centrality(g)::Vector{Float64}
    A = Graphs.adjacency_matrix(g)
    _, Q = Graphs.LinAlg.eigs(
        A; which=Graphs.LinAlg.LM(), nev=1, v1=ones(eltype(A), size(A, 1))
    )
    return abs.(vec(Q))
end

"""
    connectivity_strength(conn::AbstractArray)::NamedTuple

Determine in/out degree centralities for all nodes.

# Arguments
- `conn` : Base connectivity matrix to create Directed Graph from
- `in_method` : Centrality method used to determine incoming connectivity
- `out_method` : Centrality method used to determine outgoing connectivity

# Returns
NamedTuple:
- `in_conn` : Incoming connectivity of each location, the number of non-zero links into it
    divided by the number of other locations
- `out_conn` : Outgoing connectivity of each location, scaled so that the maximum is 1
- `network` : Generated graph network
"""
function connectivity_strength(
    conn::AbstractMatrix{<:Union{Float32,Float64}};
    in_method=custom_indegree_centrality,
    out_method=deterministic_eigenvector_centrality
)::NamedTuple
    g = SimpleWeightedDiGraph(conn)

    # Measure centrality based on number of incoming connections
    # Note: Graphs.indegree_centrality is unweighted.
    # If a weighted metric is desired, use `custom_indegree_centrality`.
    C1 = in_method(g)

    # eigenvector_centrality uses an iterative QR algorithm that may not converge for
    # degenerate/near-zero matrices (e.g. when coral cover collapses). Fall back to
    # indegree centrality in that case.
    C2 = try
        out_method(g)
    catch
        custom_indegree_centrality(g)
    end

    # The eigenvector has unit norm, so its entries are about 1/sqrt(n_locs). Scaling by the
    # maximum puts `out_conn` in [0, 1], with 1 at the strongest location, so that its
    # criterion bounds are (0, 1).
    max_C2 = maximum(C2)
    if max_C2 > 0.0
        C2 = C2 ./ max_C2
    end

    return (in_conn=C1, out_conn=C2, network=g)
end

_same_sparsity(::AbstractMatrix, ::AbstractMatrix) = false
function _same_sparsity(a::SparseMatrixCSC, b::SparseMatrixCSC)
    return size(a) == size(b) && a.colptr == b.colptr && a.rowval == b.rowval
end

"""
    _sparse_connectivity_strength!(area_weighted_conn, cover, conn_cache)::NamedTuple

Same result as the generic method of `connectivity_strength` with the default centrality
methods, for sparse matrices sharing one sparsity pattern (`conn_cache` is a `copy` of
`area_weighted_conn`). The stored values are scaled in place, and the in-degree and
eigenvector centralities are taken from `conn_cache` directly, without building a graph.
With `need_out_conn=false` the eigenvector solve is skipped and `out_conn` is all zeros.
"""
function _sparse_connectivity_strength!(
    area_weighted_conn::SparseMatrixCSC,
    cover::Vector{<:Union{Float32,Float64}},
    conn_cache::SparseMatrixCSC{Float64};
    need_out_conn::Bool=true
)::NamedTuple
    src = nonzeros(area_weighted_conn)
    dst = nonzeros(conn_cache)
    rows = rowvals(area_weighted_conn)
    size(area_weighted_conn, 1) == length(cover) || throw(
        DimensionMismatch(
            "cover has length $(length(cover)), expected $(size(area_weighted_conn, 1))"
        )
    )
    # An implicit zero never raises the maximum above zero, so the stored values suffice
    max_conn = 0.0
    @inbounds for k in 1:nnz(area_weighted_conn)
        v = src[k] * cover[rows[k]]
        dst[k] = v
        max_conn = max(max_conn, v)
    end
    if max_conn > 0.0
        dst ./= max_conn
    end

    n = size(conn_cache, 1)
    colptr = conn_cache.colptr
    C1 = zeros(Float64, size(conn_cache, 2))
    @inbounds for j in eachindex(C1)
        c = 0
        for k in colptr[j]:(colptr[j + 1] - 1)
            c += !iszero(dst[k])
        end
        C1[j] = c
    end
    n > 1 && (C1 ./= (n - 1))

    if !need_out_conn
        # Nothing reads `out_conn` (its criterion weight is zero in every intervention), and
        # the eigenvector solve is the costliest part of the step
        return (in_conn=C1, out_conn=zeros(Float64, n), network=nothing)
    end

    C2 = try
        _, Q = Graphs.LinAlg.eigs(
            conn_cache; which=Graphs.LinAlg.LM(), nev=1, v1=ones(Float64, n)
        )
        abs.(vec(Q))
    catch
        copy(C1)
    end

    max_C2 = maximum(C2)
    if max_C2 > 0.0
        C2 = C2 ./ max_C2
    end

    return (in_conn=C1, out_conn=C2, network=nothing)
end

"""
    connectivity_strength(area_weighted_conn::AbstractMatrix{<:Union{Float32,Float64}}, cover::Vector{<:Union{Float32,Float64}}, conn_cache::AbstractMatrix{Float64}; in_method, out_method, need_out_conn=true)::NamedTuple

Determine in/out degree centralities for all nodes.

# Arguments
- `area_weighted_conn` : Transfer probability matrix weighted by location `k` area
- `cover` : Total relative coral cover at location
- `conn_cache` : Cache matrix of same size as TP_base to hold intermediate values
- `in_method` : Centrality method used to determine incoming connectivity
- `out_method` : Centrality method used to determine outgoing connectivity
- `need_out_conn` : If `false`, the eigenvector solve is skipped on the sparse fast path and
    `out_conn` is all zeros

# Returns
NamedTuple:
- `in_conn` : Incoming connectivity of each location, the number of non-zero links into it
    divided by the number of other locations
- `out_conn` : Outgoing connectivity of each location, scaled so that the maximum is 1
    (all zeros if `need_out_conn=false` on the sparse fast path)
- `network` : Generated graph network, or `nothing` when the sparse fast path is taken (the
    default centrality methods with `area_weighted_conn` and `conn_cache` sharing one
    sparsity pattern), as no graph is built there
"""
function connectivity_strength(
    area_weighted_conn::AbstractMatrix{<:Union{Float32,Float64}},
    cover::Vector{<:Union{Float32,Float64}},
    conn_cache::AbstractMatrix{Float64};
    in_method=custom_indegree_centrality,
    out_method=deterministic_eigenvector_centrality,
    need_out_conn::Bool=true
)::NamedTuple
    if in_method === custom_indegree_centrality &&
        out_method === deterministic_eigenvector_centrality &&
        _same_sparsity(area_weighted_conn, conn_cache)
        return _sparse_connectivity_strength!(
            area_weighted_conn, cover, conn_cache; need_out_conn
        )
    end

    # Accounts for cases where there is no coral cover
    conn_cache .= (area_weighted_conn .* cover)
    max_conn = maximum(conn_cache)
    if max_conn > 0.0
        conn_cache .= conn_cache ./ max_conn
    end

    return connectivity_strength(conn_cache; in_method, out_method)
end

"""
    strongest_source(g, indegree)::Vector{Int64}

For each node in the graph, identify the neighboring node with the strongest edge weight.
In other words, find the strongest source node.

# Arguments
- `g` : Graph network to assess
- `indegree` : vector of indegree connections for each node/vertex (taken from indegree_centrality)

# Returns
Vector of node ids indicating the strongest source for each node.
"""
function strongest_source(g, indegree)::Vector{Int64}
    # For each node, find strongly connected predecessor (by number of connections)
    strong_src = zeros(Int64, size(indegree)...)
    for v_id in vertices(g)
        incoming = inneighbors(g, v_id)

        if length(incoming) > 0
            # For each incoming connection, find the one with most "in"
            # connections themselves
            in_conns = Int64[length(inneighbors(g, in_id)) for in_id in incoming]

            # Find index of predecessor with most connections
            # (use `first` to get the first match in case of a tie)
            most_conns = maximum(in_conns)
            idx = first(findall(in_conns .== most_conns))
            strong_src[v_id] = incoming[idx]
        else
            strong_src[v_id] = 0
        end
    end

    return strong_src
end

function _spectral_radius(C::SparseMatrixCSC{Float64,Int64})::Float64
    n = size(C, 1)
    if n <= 200
        return maximum(abs, eigvals(Matrix(C)))
    end

    return try
        vals, _ = Graphs.LinAlg.eigs(
            C; which=Graphs.LinAlg.LM(), nev=1, v1=ones(n)
        )
        abs(first(vals))
    catch
        @warn "out_spread: the eigen-solver failed, using the row/column sum bound of the spectral radius"
        min(maximum(sum(C; dims=1)), maximum(sum(C; dims=2)))
    end
end

"""
    _katz_score(C::SparseMatrixCSC{Float64,Int64}, alpha::Float64; tol=1e-12, max_iter=10_000)::Vector{Float64}

Katz centrality of `C` minus its baseline of 1, i.e. the solution `s` of `s = α C (1 + s)`,
found by fixed-point iteration. Each step is a sparse matrix-vector product, which is much
cheaper than factorising `I - α C` when `C` is large.

# Arguments
- `C` : Transfer matrix without self links.
- `alpha` : Attenuation factor, below `1 / ρ(C)` so that the iteration converges.
- `tol` : Relative change of the score at which the iteration stops.
- `max_iter` : Maximum number of iterations.

# Returns
Katz score of each location, before normalisation.
"""
function _katz_score(
    C::SparseMatrixCSC{Float64,Int64}, alpha::Float64; tol::Float64=1e-12,
    max_iter::Int=10_000
)::Vector{Float64}
    n = size(C, 1)
    score = zeros(n)
    next = zeros(n)
    x = ones(n)
    for _ in 1:max_iter
        mul!(next, C, x)
        next .*= alpha

        change = maximum(abs, next .- score)
        score, next = next, score
        x .= 1.0 .+ score
        change <= tol * maximum(score) && return score
    end

    @warn "out_spread: Katz iteration did not converge in $max_iter iterations, `attenuation_fraction` may be too close to 1"
    return score
end

"""
    out_spread(conn::AbstractMatrix{<:Real}; attenuation_fraction::Float64=0.5)::Vector{Float64}

How much each location spreads larvae through the connectivity network: Katz centrality of
the raw transfer matrix without self links, `x = 1 + α C x` with
`α = f / ρ(C)` (`f` is `attenuation_fraction`), minus the baseline of 1 and divided by
its maximum.

Unlike `out_conn` of [`connectivity_strength`](@ref), the score does not depend on coral cover
or area, so it is the same in every timestep and scenario. Walks of `k` links count `f^k` as
much as a single link, so with the default only the first few links matter, and locations that
only send larvae to themselves score 0.

# Arguments
- `conn` : Transfer matrix, where `conn[i, j]` is the larval transfer from source `i` to sink `j`.
- `attenuation_fraction` : Fraction `f` of the largest valid attenuation factor that is used,
    so that `α = f / ρ(C)`, where `ρ(C)` is the spectral radius of `conn` without self
    links. The Katz series only converges for `α < 1 / ρ(C)`, so `f` must be in (0, 1).
    It sets how far the score looks along the network: `0.5` (default) is dominated by the
    first 2 links, and values near 1 approach eigenvector centrality.

# Returns
Score in [0, 1] for each location. All zeros if no location sends larvae to another location.
"""
function out_spread(
    conn::AbstractMatrix{<:Real}; attenuation_fraction::Float64=0.5
)::Vector{Float64}
    n = size(conn, 1)
    C = sparse(Float64.(conn))
    C = dropzeros!(C - spdiagm(0 => diag(C)))
    nnz(C) == 0 && return zeros(n)

    # The row/column sum bound is used if the matrix is nilpotent (no cycles, spectral radius 0)
    # or the eigen-solver fails; any attenuation factor is valid in the nilpotent case.
    bound = min(maximum(sum(C; dims=1)), maximum(sum(C; dims=2)))
    rho = _spectral_radius(C)
    scale = rho > 1e-8 * bound ? rho : bound

    alpha = attenuation_fraction / scale
    score = _katz_score(C, alpha)

    return score ./ maximum(score)
end

"""
    location_out_spread(domain)::Vector{Float64}

[`out_spread`](@ref) of each location of `domain`. Uses the value stored in `domain.loc_data`
when the domain was loaded with it, and computes it otherwise.

# Arguments
- `domain` : `Domain` holding the connectivity data.

# Returns
Score in [0, 1] for each location, in the order of `domain.loc_ids`.
"""
function location_out_spread(domain)::Vector{Float64}
    if hasproperty(domain.loc_data, :out_spread)
        return domain.loc_data.out_spread
    end

    return out_spread(domain.conn.data)
end
