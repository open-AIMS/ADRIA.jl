abstract type Domain end

# The parameter store used to be a `ModelParameters.Model` in the `model` field of a Domain.
# Fail with a pointer to the replacement rather than a bare missing-field error.
@inline function Base.getproperty(d::Domain, name::Symbol)
    if name === :model && !hasfield(typeof(d), :model)
        error(
            "`Domain.model` no longer exists: the parameters of a domain are held in a " *
            "table. Use `model_spec(dom)`, `component_params(dom, Component)` and " *
            "`update!(dom, spec)` / `update_params!(dom, row)` instead."
        )
    end
    return getfield(d, name)
end

"""
    EnvLayer{S, TF}

Store environmental data layers used for scenario
"""
mutable struct EnvLayer{S<:AbstractString,TF}
    dpkg_path::S
    loc_data_fn::S
    const loc_id_col::S
    const cluster_id_col::S
    init_coral_cov_fn::S
    connectivity_fn::S
    DHW_fn::S
    wave_fn::S
    const timeframe::TF
end

function unique_loc_ids(d::Domain)::Vector{String}
    return d.loc_data[:, d.loc_id_col]
end

"""
    distance_matrix(coords::Vector{Tuple{Float64,Float64}})::Matrix{Float64}
    distance_matrix(dom::Domain)::Matrix{Float64}

Calculate the pairwise distance matrix for a set of location coordinates.

# Arguments
- `coords`: Vector of coordinate tuples (longitude, latitude)

# Returns
Matrix of pairwise distances between locations
"""
function distance_matrix(coords::Vector{Tuple{Float64,Float64}})::Matrix{Float64}
    coord_matrix = reduce(hcat, collect.(coords))  # 2 × n_locs matrix (lon, lat rows)
    return Distances.pairwise(Distances.Haversine(), coord_matrix; dims=2)
end

"""
    distance_matrix(dom::Domain)::Matrix{Float64}

Convenience method to extract distance matrix.

# Arguments
- `dom`: Domain holding geospatial location data.

# Returns
Matrix of pairwise distances between locations
"""
function distance_matrix(dom::Domain)::Matrix{Float64}
    return distance_matrix(centroids(dom))
end
function distance_matrix(loc_data::DataFrame)::Matrix{Float64}
    return distance_matrix(centroids(loc_data))
end

"""
    has_MCB_scenarios(dhw::AbstractArray)::Bool

Check if the DHW dataset represents prescribed MCB scenarios.

Prescribed MCB datasets are 5D YAXArrays with the following dimension ordering:
1. timesteps
2. locations
3. scenarios
4. mcb_durations (yearly duration of MCB deployment in days)
5. albedo (reflectiveness levels)

Standard (non-prescribed) DHW datasets are 3D:
1. timesteps
2. locations
3. scenarios
"""
function has_MCB_scenarios(dhw::AbstractArray)::Bool
    return ndims(dhw) == 5
end

"""
    mean_distance(dist_matrix::Matrix{Float64})::Vector{Float64}

Calculate the mean pairwise distance between each location and all other locations to
give an indication of spatial spread.

# See also
- `nearest_neighbor_distances()`
"""
function mean_distance(dist_matrix::Matrix{Float64})::Vector{Float64}
    n_locs = size(dist_matrix, 1)
    mean_distances = vec(sum(dist_matrix; dims=2) ./ (n_locs - 1))

    return mean_distances
end

"""
    nearest_neighbor_distances(dist_matrix::Matrix{Float64}, n_neighbors::Int64)::Vector{Float64}

Calculate the mean distance to the n closest neighbors for each location.

# Arguments
- `dist_matrix`: Pairwise distance matrix between locations
- `n_neighbors`: Number of closest neighbors to consider

# Returns
Vector of mean distances (in meters) to nearest `n_neighbors` for each location.
"""
function nearest_neighbor_distances(
    dist_matrix::Matrix{Float64},
    n_neighbors::Int
)::Vector{Float64}
    n_locs = size(dist_matrix, 1)
    effective_n = min(n_neighbors, n_locs - 1)
    mean_distances = zeros(n_locs)
    buf = Vector{Float64}(undef, n_locs - 1)
    for i = 1:n_locs
        k = 0
        for j = 1:n_locs
            j == i && continue
            k += 1
            buf[k] = dist_matrix[i, j]
        end
        if effective_n >= n_locs - 1
            mean_distances[i] = mean(buf)
        else
            partialsort!(buf, effective_n)
            mean_distances[i] = mean(@view buf[1:effective_n])
        end
    end
    return mean_distances
end

"""
    nearest_neighbor_distances(dom::Domain, n_neighbors::Int64)::Vector{Float64}

Calculate the mean distance to the `n_neighbors` closest neighbors for each location.

# Arguments
- `dist_matrix`: Pairwise distance matrix between locations
- `n_neighbors`: Number of closest neighbors to consider

# Returns
Vector of mean distances (in m) to nearest neighbors for each location
"""
function nearest_neighbor_distances(dom::Domain, n_neighbors::Int64)::Vector{Float64}
    dist_matrix = distance_matrix(dom)
    return nearest_neighbor_distances(dist_matrix, n_neighbors)
end

"""
    farthest_point_ordering(coords::Vector{Tuple{Float64,Float64}})::Vector{Int64}

Order locations by Farthest Point Sampling (greedy max-min).

Starts from the location closest to the centroid of all coordinates, then repeatedly
selects the location whose minimum distance to the already selected set is the largest.
Every prefix of the returned ordering is therefore a well spread out subset of
locations, whatever its length.

# Arguments
- `coords` : Coordinates (longitude, latitude) of each location

# Returns
Location indices in Farthest Point Sampling order.
"""
function farthest_point_ordering(
    coords::Vector{Tuple{Float64,Float64}}
)::Vector{Int64}
    n_locs = length(coords)
    n_locs == 0 && return Int64[]

    centroid = (mean(first.(coords)), mean(last.(coords)))
    order = zeros(Int64, n_locs)
    order[1] = argmin([Distances.haversine(coord, centroid) for coord in coords])

    # Distance of each location to its closest selected location. Selected locations are
    # set to -Inf so they are never picked again, and `min` keeps them there.
    min_dist = [Distances.haversine(coord, coords[order[1]]) for coord in coords]
    min_dist[order[1]] = -Inf

    for i in 2:n_locs
        order[i] = argmax(min_dist)
        min_dist[order[i]] = -Inf
        i == n_locs && break

        for j in 1:n_locs
            min_dist[j] = min(min_dist[j], Distances.haversine(coords[j], coords[order[i]]))
        end
    end

    return order
end

"""
    param_table(d::Domain)::DataFrame

Get model fieldnames and their parameter values.
"""
function param_table(d::Domain)::DataFrame
    return param_table(d.spec_store)
end

"""
    model_spec(d::Domain)::DataFrame
    model_spec(d::Domain, filepath::String)::Nothing
    model_spec(d::Domain, param_set::DataFrame)
    model_spec(d::Domain, param_names::Vector{String})
    model_spec(d::Domain, param_names::Vector{Symbol})

Get model specification as DataFrame with lower and upper bounds.
If a filepath is provided, writes the specification out to file with ADRIA metadata.
If a `param_set` or a vector of `param_set` names is provided, filters params not present in
the `param_set`.
"""
function model_spec(d::Domain)::DataFrame
    return model_spec(d.spec_store)
end
function model_spec(d::Domain, filepath::String)::Nothing
    version = pkgversion(@__MODULE__)
    vers_id = "v$(version)"

    current_time = replace(string(now()), "T" => "_", ":" => "_", "." => "_")
    open(filepath, "w") do io
        return write(io, "# Generated with ADRIA.jl $(vers_id) on $(current_time)\n")
    end

    ms = model_spec(d)
    ms[!, :] .= replace(Matrix(ms), nothing => "")
    CSV.write(filepath, ms; header=true, append=true)

    return nothing
end
function model_spec(d::Domain, param_set::DataFrame)
    return model_spec(d, Symbol.(names(param_set)))
end
function model_spec(d::Domain, param_names::Vector{String})
    return model_spec(d, Symbol.(param_names))
end
function model_spec(d::Domain, param_names::Vector{Symbol})
    ms = model_spec(d)
    return ms[ms.fieldname .∈ Ref(param_names), :]
end

"""
    update_params!(d::Domain, params::DataFrameRow)::Nothing

Update given domain with new parameter values.

Values are matched to factors by name, so `params` may hold any subset of the factors (in any
order). A column named `RCP` is ignored. Any other column that is not a factor of the domain
is an error, and nothing is updated in that case.
"""
function update_params!(d::Domain, params::DataFrameRow)::Nothing
    update_params!(d.spec_store, params)

    return nothing
end

"""
    component_params(dom::Domain, component)::DataFrame
    component_params(dom::Domain, components::Vector{T})::DataFrame
    component_params(spec::DataFrame, component)::DataFrame
    component_params(spec::DataFrame, components::Vector{T})::DataFrame

Extract parameters for a specific model component.
"""
function component_params(dom::Domain, component)::DataFrame
    return component_params(dom.spec_store, component)
end
function component_params(dom::Domain, components::Vector{T})::DataFrame where {T}
    return component_params(dom.spec_store, components)
end
function component_params(spec::DataFrame, component)::DataFrame
    return spec[spec.component .== replace.(string(component), "ADRIA." => ""), :]
end
function component_params(spec::DataFrame, components::Vector{T})::DataFrame where {T}
    return spec[spec.component .∈ [replace.(string.(components), "ADRIA." => "")], :]
end

"""
    _convert_abs_to_k(coral_cover::Union{YAXArray,Matrix{Float64}}, spatial::DataFrame)::Union{YAXArray,Matrix{Float64}}

Convert coral cover data from being relative to absolute location area to relative to
\$k\$ area.
"""
function _convert_abs_to_k(
    coral_cover::Union{YAXArray,Matrix{Float64}}, spatial::DataFrame
)::Union{YAXArray,Matrix{Float64}}
    # Initial coral cover is provided as values relative to location area.
    # Convert coral covers to be relative to k area, ignoring locations with 0 carrying
    # capacity (k area = 0.0).
    absolute_k_area = (spatial.k .* spatial.area)'  # max possible coral area in m^2
    valid_locs::BitVector = absolute_k_area' .> 0.0
    coral_cover[:, valid_locs] .= (
        (coral_cover[:, valid_locs] .* spatial.area[valid_locs]') ./
        absolute_k_area[valid_locs]'
    )

    # Ensure initial coral cover values are <= maximum carrying capacity
    @assert all(sum(coral_cover; dims=1) .<= 1.0)

    return coral_cover
end

"""
    loc_area(domain::Domain)::Vector{Float64}

Get location area for the given domain.
"""
function loc_area(domain::Domain)::Vector{Float64}
    return domain.loc_data.area
end

@deprecate site_k_area(dom) loc_k_area(dom)

"""
    loc_k_area(domain::Domain)::Vector{Float64}

Get maximum coral cover area for the given domain in absolute area.
"""
function loc_k_area(domain::Domain)::Vector{Float64}
    return location_k(domain) .* loc_area(domain)
end

"""
    n_locations(domain::Domain)::Int64

Returns the number of locations (sites/reefs/clusters) represented within the domain.
"""
function n_locations(domain::Domain)::Int64
    return size(domain.loc_data, 1)
end

"""
    relative_leftover_space(loc_cover::AbstractArray)::AbstractArray

Get proportion of leftover space, given site_k and proportional cover on each site, summed
over species.

# Arguments
- `loc_cover` : Proportion of coral cover relative to `k` (maximum carrying capacity).

# Returns
Leftover space ∈ [0, 1]
"""
function relative_leftover_space(
    loc_cover::AbstractArray
)::AbstractArray
    return max.(1.0 .- loc_cover, 0.0)
end

"""
    loc_coral_cover(C_cover_t::Array{Float64,3})::Vector{Float64}

Sum coral cover across all functional groups and size classes of a single timestep for each location.
"""
function loc_coral_cover(C_cover_t::AbstractArray{Float64,3})::Vector{Float64}
    return dropdims(sum(C_cover_t; dims=(1, 2)); dims=(1, 2))
end

"""
    loc_recruits_cover(recruits::Matrix{Float64})::Vector{Float64}

Absolute cover of recruits on each location.
"""
function loc_recruits_cover(recruits::Matrix{Float64})::Vector{Float64}
    return vec(sum(recruits; dims=1))
end

"""
    location_k(domain::Domain)::Vector{Float64}

Get maximum coral habitable area as a proportion of a location's area (\$k ∈ [0, 1]\$).
"""
function location_k(domain::Domain)
    return domain.loc_data.k
end

"""Extract the time steps represented in the data package."""
function timesteps(domain::Domain)
    return domain.env_layer_md.timeframe
end

"""
    update!(dom::Domain, spec::DataFrame)::Nothing

Update the parameter table of a Domain with new values specified in spec.
Assumes all `val` and `bounds` are to be updated.

`val` is coerced to `Float64` and each `dist_params` entry to `Vector{Float64}`.
Callers must not infer factor discreteness from the stored `val` type; use `ptype`.
Rows are matched to factors by `fieldname`, so `spec` may hold a subset of the factors.

Throws an error, leaving the table untouched, if `spec` holds an unknown factor or if the new
bounds would let a coral block skip a size class more than the current ones do (see
`_validate_growth_limits`).
"""
function update!(dom::Domain, spec::DataFrame)::Nothing
    update!(dom.spec_store, spec)

    return nothing
end

# Dummy interface to allow precompilation
function switch_RCPs!() end

"""
    set_CAq_target_locations!(
        domain::Domain,
        location_ids::Vector{@NamedTuple{weight::Float64, target_locs::Vector{String}}}
    )

Set the locations eligible for coral aquaculture interventions.

# Arguments
- `domain`: Domain to modify
- `location_ids`: Vector of named tuples with weights and target location IDs for coral aquaculture

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
# Only deploy coral aquaculture in marine park zones
ADRIA.set_CAq_target_locations!(
    dom,
    [(weight=1.0, target_locs=["reef_01", "reef_05", "reef_12"])]
)
```
"""
function set_CAq_target_locations!(
    domain::Domain,
    location_ids::Vector{@NamedTuple{weight::Float64,target_locs::Vector{String}}}
)::Nothing
    _validate_iv_locations(domain, vcat(getproperty.(location_ids, :target_locs)...))
    _validate_no_overlap(location_ids)
    domain.CAq_target_locations = location_ids
    return nothing
end

"""
    set_Fog_target_locations!(domain::Domain, location_ids::Vector{String})

Set the locations eligible for fogging interventions.

# Arguments
- `domain`: Domain to modify
- `location_ids`: Vector of location IDs to target for fogging

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
# Only fog high-value tourism reefs
ADRIA.set_Fog_target_locations!(dom, ["reef_03", "reef_07"])
```
"""
function set_Fog_target_locations!(domain::Domain, location_ids::Vector{String})::Nothing
    _validate_iv_locations(domain, location_ids)
    domain.Fog_target_locations = location_ids
    return nothing
end

"""
    set_Shd_target_locations!(domain::Domain, location_ids::Vector{String})

Set the locations eligible for shading interventions.

# Arguments
- `domain`: Domain to modify
- `location_ids`: Vector of location IDs to target for shading

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
# Only shade high-value tourism reefs
ADRIA.set_Shd_target_locations!(dom, ["reef_03", "reef_07"])
```
"""
function set_Shd_target_locations!(domain::Domain, location_ids::Vector{String})::Nothing
    _validate_iv_locations(domain, location_ids)
    domain.Shd_target_locations = location_ids
    return nothing
end

"""
    set_gbrmpa_zone_scores!(domain::Domain, zone_scores::AbstractDict{Symbol,<:Real})::Nothing

Set the score of GBRMPA zones, used by the `gbrmpa_zone` criterion. The scores are stored in
`domain.sim_constants.zone_scores`, so they are saved with the results of a run.

By default every zone scores 1.0 and reefs without a zone (`:no_zone`) score 0.0
(`ADRIA.DEFAULT_ZONE_SCORES`). Only the zones in `zone_scores` change, the others keep their
score. To restore the defaults, pass `ADRIA.DEFAULT_ZONE_SCORES`. If the domain has no
`GBRMPA_zones` column in `loc_data`, a warning is issued and nothing is set.

The valid keys are the values of `ADRIA.GBRMPA_ZONE_KEYS`, which name the colour and the
zone of the GBRMPA zoning plan, and `:no_zone`:
`:dark_blue_habitat_protection`, `:light_blue_general_use`, `:green_marine_national_park`,
`:pink_preservation`, `:yellow_conservation_park`, `:olive_green_buffer`,
`:orange_scientific_research`, `:orange_scientific_research_closed` and `:no_zone`.

# Arguments
- `domain` : Domain to modify
- `zone_scores` : Zone key => score in [0, 1]

# Throws
`ArgumentError` if a key is not a zone key or a score is outside [0, 1].

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
ADRIA.set_gbrmpa_zone_scores!(
    dom, Dict(:green_marine_national_park => 1.0, :dark_blue_habitat_protection => 0.6)
)
```
"""
function set_gbrmpa_zone_scores!(
    domain::Domain, zone_scores::AbstractDict{Symbol,<:Real}
)::Nothing
    if !hasproperty(domain.loc_data, :GBRMPA_zones)
        @warn "Domain has no `GBRMPA_zones` column in `loc_data`, zone scores are ignored"
        return nothing
    end

    invalid_keys = sort(setdiff(collect(keys(zone_scores)), keys(DEFAULT_ZONE_SCORES)))
    if !isempty(invalid_keys)
        throw(
            ArgumentError(
                "Unknown zone keys: $(join(invalid_keys, ", ")). Valid keys: " *
                join(sort(collect(keys(DEFAULT_ZONE_SCORES))), ", ")
            )
        )
    end

    out_of_range = sort([k for (k, v) in zone_scores if !(0.0 <= v <= 1.0)])
    if !isempty(out_of_range)
        throw(
            ArgumentError(
                "Zone scores must be in [0, 1], got other values for: " *
                join(out_of_range, ", ")
            )
        )
    end

    merge!(
        domain.sim_constants.zone_scores,
        Dict{Symbol,Float64}(k => Float64(v) for (k, v) in zone_scores)
    )

    return nothing
end

function _validate_iv_locations(domain::Domain, location_ids::Vector{String})::Nothing
    # Validate that all locations exist in domain
    invalid_locs = setdiff(location_ids, domain.loc_ids)
    if !isempty(invalid_locs)
        error("Invalid location IDs: $(join(invalid_locs, ", "))")
    end
    return nothing
end

function _validate_no_overlap(
    location_ids::Vector{@NamedTuple{weight::Float64,target_locs::Vector{String}}}
)::Nothing
    sets = getproperty.(location_ids, :target_locs)
    for i = 1:length(sets), j = (i + 1):length(sets)
        overlap = intersect(sets[i], sets[j])
        if !isempty(overlap)
            error(
                "Target location sets must be disjoint. " *
                "Sets $i and $j share $(length(overlap)) location(s): " *
                join(overlap, ", ")
            )
        end
    end
    return nothing
end

"""
    set_LvM_target_locations!(
        domain::Domain,
        location_ids::Vector{@NamedTuple{weight::Float64, target_locs::Vector{String}}}
    )

Set the locations eligible for larval methods interventions.

# Arguments
- `domain`: Domain to modify
- `location_ids`: Vector of named tuples with weights and target location IDs for larval methods

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
ADRIA.set_LvM_target_locations!(
    dom,
    [(weight=1.0, target_locs=["reef_03", "reef_07"])]
)
```
"""
function set_LvM_target_locations!(
    domain::Domain,
    location_ids::Vector{@NamedTuple{weight::Float64,target_locs::Vector{String}}}
)::Nothing
    _validate_iv_locations(domain, vcat(getproperty.(location_ids, :target_locs)...))
    _validate_no_overlap(location_ids)
    domain.LvM_target_locations = location_ids
    return nothing
end

"""
    set_depth_med!(
        domain::Domain,
        new_depth_med::Float64
    )::Nothing

Set `depth_med` of all reefs to `new_depth_med`.

# Arguments
- `domain`: Domain to modify
- `new_depth_med`: Depth to set as default across all reefs

# Example
```julia
dom = ADRIA.load_domain("path/to/domain")
ADRIA.set_depth_med!(dom, 7.0)
```
"""
function set_depth_med!(
    domain::Domain,
    new_depth_med::Float64
)::Nothing
    domain.loc_data.depth_med .= new_depth_med
    return nothing
end
