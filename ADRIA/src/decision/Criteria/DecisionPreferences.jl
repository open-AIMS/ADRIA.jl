using StatsBase
using YAXArrays
import YAXArrays.DD: At
using ADRIA: Factor, DiscreteOrderedUniformDist, component_params, juvenile_size_classes

abstract type DecisionPreference end

struct DecisionPreferences <: DecisionPreference
    names::Vector{Symbol}
    weights::Vector{Float64}
    directions::Vector{Function}
end

"""
    DecisionPreferences(W::Type{<:DecisionWeights}, dom)
    DecisionPreferences(W::Type{<:DecisionWeights}, dom, params::YAXArray)
    DecisionPreferences(W::Type{<:DecisionWeights}, dom, params::DataFrameRow)

Decision preferences of the intervention with criteria weights `W`, using the default weights
of the model spec of `dom`, or those of one scenario.

# Arguments
- `W` : Weights type defined with [`_define_criteria_weights!`](@ref), e.g. `CAqCriteriaWeights`.
- `dom` : Domain, which holds the model spec.
- `params` : Parameters of one scenario: a `YAXArray` with a `factors` dimension, or a row of a
    scenario table.

# Returns
`DecisionPreferences` with bare criterion names (e.g. `:heat_stress`), as used in the decision
matrix.
"""
function DecisionPreferences(W::Type{<:DecisionWeights}, dom, params::YAXArray)
    w::DataFrame = component_params(dom, W)
    return _signed_preferences(
        criterion_names(W), Float64.(Array(params[factors = At(string.(w.fieldname))]))
    )
end
function DecisionPreferences(W::Type{<:DecisionWeights}, dom, params::DataFrameRow)
    w::DataFrame = component_params(dom, W)
    return _signed_preferences(
        criterion_names(W), Float64.(collect(params[w.fieldname]))
    )
end
function DecisionPreferences(W::Type{<:DecisionWeights}, dom)
    w::DataFrame = component_params(dom, W)
    return _signed_preferences(criterion_names(W), Float64.(w.val))
end

"""
    weight_direction(w::Real)::Function

Direction of a criterion from the sign of its weight: `minimum` (prefers lower values) if `w`
is negative, otherwise `maximum` (prefers higher values). A weight of 0 has no effect
whichever direction it takes.
"""
weight_direction(w::Real)::Function = w < 0 ? minimum : maximum

"""
    _signed_preferences(names::Vector{Symbol}, signed_weights::Vector{Float64})::DecisionPreferences

Preferences from signed criteria weights. The magnitude of each weight is its importance and
its sign sets the direction of the criterion, see [`weight_direction`](@ref).
"""
function _signed_preferences(
    names::Vector{Symbol}, signed_weights::Vector{Float64}
)::DecisionPreferences
    return DecisionPreferences(
        names, abs.(signed_weights), Function[weight_direction(w) for w in signed_weights]
    )
end

"""
    decision_matrix(loc_names::Vector{T}, criteria_names::Vector{T}, criteria_vals::Matrix)::YAXArray where {T<:Union{String,Symbol}}
    decision_matrix(loc_names::Vector{T}, criteria_names::Vector{T2}; kwargs...)::YAXArray where {T<:Union{String,Symbol}}

Construct a decision matrix.

# Arguments
- `loc_names` : location names
- `criteria_names` : name of criteria being considered
- `criteria_vals` : values for each criteria
- `kwargs` : Preset criteria values by their names (with prefix removed)
"""
function decision_matrix(
    loc_names::Vector{T},
    criteria_names::Vector{T2},
    criteria_vals::Matrix;
    value_caps::AbstractDict{Symbol,<:Real}=DEFAULT_CRITERIA_VALUE_CAPS
)::YAXArray where {T<:Union{String,Symbol},T2<:Union{String,Symbol}}
    dm = DataCube(
        copy(criteria_vals);
        properties=Dict{Symbol,Any}(:value_caps => value_caps),
        location=loc_names,
        criteria=criteria_names
    )
    cap_criteria!(dm)

    return dm
end
function decision_matrix(
    loc_names::Vector{T},
    criteria_names::Vector{T2};
    value_caps::AbstractDict{Symbol,<:Real}=DEFAULT_CRITERIA_VALUE_CAPS,
    kwargs...
)::YAXArray where {T<:Union{String,Symbol},T2<:Union{String,Symbol}}
    mat = decision_matrix(
        loc_names,
        criteria_names,
        zeros(length(loc_names), length(criteria_names));
        value_caps=value_caps
    )

    if length(kwargs) > 0
        update_criteria_values!(mat; kwargs...)
    end

    return mat
end

"""
    cap_criteria!(dm::YAXArray)::Nothing

Cap the criteria of a decision matrix that have a cap in the `value_caps` of the matrix, set
when it is created (`SimConstants.criteria_value_caps`, by default
`DEFAULT_CRITERIA_VALUE_CAPS`). Every way of filling a decision matrix applies the same caps.

# Arguments
- `dm` : Decision matrix
"""
function cap_criteria!(dm::YAXArray)::Nothing
    value_caps = get(dm.properties, :value_caps, DEFAULT_CRITERIA_VALUE_CAPS)
    for (j, criteria_name) in enumerate(dm.criteria.val)
        cap = get(value_caps, Symbol(criteria_name), Inf)
        @views dm.data[:, j] .= min.(dm.data[:, j], cap)
    end

    return nothing
end

"""
    update_criteria_values!(dm::YAXArray, values::Matrix)::Nothing
    update_criteria_values!(dm::YAXArray; kwargs...)::Nothing

# Arguments
- `dm` : Decision matrix
- `values` : New criteria values to update decision matrix with, in the order of the criteria
    of `dm`
- `kwargs` : New values to assign for specified criteria

# Returns
Nothing
"""
function update_criteria_values!(dm::YAXArray, values::Matrix)::Nothing
    dm.data .= values

    cap_criteria!(dm)

    return nothing
end
function update_criteria_values!(dm::YAXArray; kwargs...)::Nothing
    criteria_names = dm.criteria.val
    for (criteria_name, value) in kwargs
        j = findfirst(==(criteria_name), criteria_names)
        isnothing(j) && throw(ArgumentError("`$criteria_name` is not a criterion of `dm`"))

        dm.data[:, j] .= value
    end

    cap_criteria!(dm)

    return nothing
end

"""
    filter_criteria(prefs::T, remove::Vector)::T where {T<:DecisionPreference}

Filter criteria marked to be removed according to vector of true/false.

# Arguments
- `prefs` : The DecisionPreference to update.
- `remove` : Boolean vector indicating which columns to remove
"""
function filter_criteria(prefs::T, remove::Vector)::T where {T<:DecisionPreference}
    return typeof(prefs)(
        prefs.names[.!remove],
        prefs.weights[.!remove],
        prefs.directions[.!remove]
    )
end

"""
    solve(
        dp::T, dm::YAXArray, method::DataType; bounds::OptionalBounds=nothing
    ) where {T<:DecisionPreference}
    solve(
        dp::T, dm::YAXArray, method::Function; bounds::OptionalBounds=nothing
    ) where {T<:DecisionPreference}
    solve(
        dp::T,
        dm::YAXArray,
        ::Type{JMcDM.SPOTIS.SpotisMethod};
        bounds::OptionalBounds=nothing
    ) where {T<:DecisionPreference}

# Arguments
- `dp` : DecisionPreference
- `dm` : the decision matrix to assess
- `method` : An MCDA method provided by the JMcDM package
- `bounds` : SPOTIS only. Criterion name => `(lo, hi)`, see [`criteria_bounds`](@ref). With
    them every criterion is scaled by fixed bounds, so a value means the same in every
    decision matrix. Without them SPOTIS scales each criterion by its minimum and maximum
    in `dm`. Must cover every criterion of `dm`, and the values of `dm` must be within them
    (see [`check_within_bounds`](@ref)). Ignored by the other methods, so the same call
    works for any method.

# Returns
JMcDM result type (to confirm)
"""
function solve(
    dp::T, dm::YAXArray, method::DataType; bounds::OptionalBounds=nothing
) where {T<:DecisionPreference}
    return mcdm(MCDMSetting(dm.data, dp.weights, dp.directions), method())
end
function solve(
    dp::T, dm::YAXArray, ::Type{JMcDM.MOORA.MooraMethod}; bounds::OptionalBounds=nothing
) where {T<:DecisionPreference}
    # `mcdm(..., MooraMethod())` ignores the method stored in `MooraMethod` and runs
    # JMcDM's default `:reference` form, so the ratio form is requested explicitly.
    return JMcDM.MOORA.moora(Matrix(dm.data), dp.weights, dp.directions; method=:ratio)
end
function solve(
    dp::T,
    dm::YAXArray,
    ::Type{JMcDM.SPOTIS.SpotisMethod};
    bounds::OptionalBounds=nothing
) where {T<:DecisionPreference}
    data = Matrix{Float64}(dm.data)
    if isnothing(bounds)
        return JMcDM.SPOTIS.spotis(data, dp.weights, dp.directions)
    end

    criteria = Vector{Symbol}(Symbol.(collect(dm.criteria.val)))
    missing_bounds = filter(c -> !haskey(bounds, c), criteria)
    if !isempty(missing_bounds)
        throw(ArgumentError("No bounds for the criteria $(missing_bounds)"))
    end

    lower = Float64[bounds[c][1] for c in criteria]
    upper = Float64[bounds[c][2] for c in criteria]
    check_within_bounds(data, criteria, lower, upper)

    return JMcDM.SPOTIS.spotis(
        data, dp.weights, dp.directions; lowerbounds=lower, upperbounds=upper
    )
end
function solve(
    dp::T, dm::YAXArray, method::Function; bounds::OptionalBounds=nothing
) where {T<:DecisionPreference}
    return method(dm.data, dp.weights, dp.directions)
end

"""
    rank_by_index(dp::T, dm::YAXArray, method::Union{Function,DataType})::Vector{Int64} where {T<:DecisionPreference}

Default index rank method, returns location indices in order of their rank.

Note: Ignores constant criteria values.

# Arguments
- `dp` : DecisionPreferences
- `dm` : The decision matrix to assess
- `method` : An MCDA method provided by the JMcDM package
- `bounds` : Passed to [`solve`](@ref); only SPOTIS uses them

# Returns
Index of locations ordered by their rank
"""
function rank_by_index(
    dp::T, dm::YAXArray, method::Union{Function,DataType}; bounds::OptionalBounds=nothing
)::Vector{Int64} where {T<:DecisionPreference}
    decision_results = criteria_aggregated_scores(dp, dm, method; bounds=bounds)
    is_maximal = decision_results.bestIndex == argmax(decision_results.scores)
    return sortperm(decision_results.scores; rev=is_maximal)
end

"""
Criteria weights below this are treated as zero and the criteria ignored.
"""
const ZERO_WEIGHT_TOL = 1e-9

"""
    criteria_aggregated_scores(dp::T, dm::YAXArray, method::Function)::NamedTuple where {T<:DecisionPreference}

Calculates raw aggreagted score for a set of locations, in order of the location indices.

Note: Ignores constant criteria values.

# Arguments
- `dp` : DecisionPreferences
- `dm` : The decision matrix to assess
- `method` : An MCDA method provided by the JMcDM package
- `bounds` : Passed to [`solve`](@ref); only SPOTIS uses them

# Returns
Returns raw aggreagted score for a set of locations
"""
function criteria_aggregated_scores(
    dp::T, dm::YAXArray, method::Union{Function,DataType}; bounds::OptionalBounds=nothing
)::NamedTuple where {T<:DecisionPreference}
    # Identify valid, non-constant, columns for use in MCDA.
    # Criteria with (near) zero weight are also excluded: some methods (e.g. COCOSO) are
    # not invariant to a zero-weighted criterion, so it must be removed to be ignored.
    # Sampled weights fixed to 0 arrive as ~1e-17 after `gamma_to_dirichlet`.
    is_const = Bool[length(x) == 1 for x in unique.(eachcol(dm.data))]
    is_const .|= dp.weights .< ZERO_WEIGHT_TOL

    # YAXArrays will throw error for all false boolean masks
    if all(is_const)
        throw(DomainError(is_const, "No Ranking Possible, all criteria are constant"))
    end

    # Recreate preferences, removing criteria that are constant for this scenario
    if any(is_const)
        dp = filter_criteria(dp, is_const)
    end

    # Assess decision matrix only using valid (non-constant) criteria
    res = solve(dp, dm[criteria = .!is_const], method; bounds=bounds)

    if all(isnan.(res.scores))
        # This may happen if there are constants in the decision matrix
        # or if the method fails for some reason...
        throw(DomainError(res.scores, "No ranking possible"))
    end
    return (scores=res.scores, bestIndex=res.bestIndex)
end

"""
    select_locations(dp::T, dm::YAXArray, method::Union{Function,DataType}, min_locs::Int64)::Vector{<:Union{String,Symbol,Int64}} where {T<:DecisionPreference}

Default location selection method.
Returns the selected location names ordered by their rank.

# Arguments
- `dp` : DecisionPreferences
- `dm` : The decision matrix to assess
- `method` : An MCDA method provided by the JMcDM package
- `min_locs` : Minimum number of locations to select
- `bounds` : Passed to [`solve`](@ref); only SPOTIS uses them

# Returns
Name of selected locations ordered by their rank
"""
function select_locations(
    dp::T,
    dm::YAXArray,
    method::Union{Function,DataType},
    min_locs::Int64;
    bounds::OptionalBounds=nothing
)::Vector{<:Union{String,Symbol,Int64}} where {T<:DecisionPreference}
    local rank_idx
    try
        rank_idx = rank_by_index(dp, dm, method; bounds=bounds)
    catch err
        if err isa DomainError
            # Return empty matrix to signify no ranks
            return String[]
        end

        rethrow(err)
    end

    min_locs = min(min_locs, length(dm.location[rank_idx]))
    return collect(dm.location[rank_idx][1:min_locs]).data
end

"""
    select_locations(
        dp::T,
        dm::YAXArray,
        method::Union{Function,DataType},
        considered_locs::Vector{<:Union{Int64,String,Symbol}},
        min_locs::Int64
    )::Vector{<:Union{String,Symbol,Int64}} where {T<:DecisionPreference}

Select locations as above, returning no locations if `considered_locs` is empty. The ranking
is of all locations in `dm`; `considered_locs` is not used to filter them.

# Example
```julia
caq_pref = DecisionPreferences(CAqCriteriaWeights, domain, param_set)
decision_mat = decision_matrix(domain.loc_ids, caq_pref.names, criteria_values)
mcda_method = mcda_methods()[1]  # Use first method from available MCDA methods
valid_locs = domain.loc_ids

selected_locs = select_locations(
    caq_pref,
    decision_mat,
    mcda_method,
    valid_locs,
    5  # Select at least 5 locations
)
```

# Arguments
- `dp` : DecisionPreferences
- `dm` : The decision matrix to assess
- `method` : An MCDA method provided by the JMcDM package
- `considered_locs` : Locations to consider for selection
- `min_locs` : Minimum number of locations to select
- `bounds` : Passed to [`solve`](@ref); only SPOTIS uses them

# Returns
Name of selected locations ordered by their rank
"""
function select_locations(
    dp::T,
    dm::YAXArray,
    method::Union{Function,DataType},
    considered_locs::Vector{<:Union{Int64,String,Symbol}},
    min_locs::Int64;
    bounds::OptionalBounds=nothing
)::Vector{<:Union{String,Symbol,Int64}} where {T<:DecisionPreference}
    if length(considered_locs) == 0
        return String[]
    end

    return select_locations(dp, dm, method, min_locs; bounds=bounds)
end

"""
    apply_threshold(criteria_name::Symbol, threshold::Tuple, dm::YAXArray}

Apply a threshold filter to a given decision matrix, filtering out locations that are
outside the given bounds.

# Arguments
- `criteria_name` : Criteria to apply thresholds to
- `threshold` : Lower and upper bounds of values to retain (inclusive)
- `dm` : The decision matrix to apply thresholds to

# Returns
A new YAXArray
"""
function apply_threshold(
    criteria_name::Union{Symbol,String}, threshold::Tuple, dm::YAXArray
)
    if criteria_name ∉ dm.criteria
        msg = "Criteria $(criteria_name) was not found when applying thresholds."
        msg *= "\nNo changes occurred."
        @warn msg
        return dm
    end

    target_criteria = dm.criteria .== criteria_name
    target_vals = dm.data[:, target_criteria]

    valid_locs = vec(threshold[1] .<= target_vals .<= (threshold[1] + threshold[2]))

    return dm[location = valid_locs]
end

"""
    cluster_diversity(cluster_ids::Vector{<:Union{Int64,String,Symbol}})::Vector{Float64}

Calculate how selecting each location would improve cluster diversity.
Higher scores indicate locations from underrepresented clusters.
"""
function cluster_diversity(
    cluster_ids::Vector{<:Union{Int64,String,Symbol}}
)::Vector{Float64}
    # Count unique clusters and their frequencies
    clusters = unique(cluster_ids)
    n_clusters = length(clusters)
    n_locations = length(cluster_ids)

    # Calculate the ideal count per cluster (perfect distribution)
    ideal_count = n_locations / n_clusters

    # Create a map of cluster to its count
    cluster_counts = countmap(cluster_ids)

    # Calculate diversity score for each unique cluster
    cluster_scores = Dict{eltype(clusters),Float64}()

    for cluster in clusters
        # Calculate how underrepresented this cluster is
        count_ratio = ideal_count / cluster_counts[cluster]

        # Scale so the maximum possible value is 1.0
        # A fully represented cluster gets 0.0
        # An underrepresented cluster gets a score based on its deficit
        if count_ratio > 1.0  # Underrepresented
            cluster_scores[cluster] = min(1.0, (count_ratio - 1.0) / (n_clusters - 1.0))
        else  # Overrepresented
            cluster_scores[cluster] = 0.0
        end
    end

    # Map cluster scores back to each location
    diversity_scores = zeros(n_locations)
    for i = 1:n_locations
        diversity_scores[i] = cluster_scores[cluster_ids[i]]
    end

    return diversity_scores
end

"""
Minimum total coral cover (relative to habitable area) for a location's juvenile share to
be considered informative. Locations below this are given a neutral criteria value.
"""
const JUVENILE_SHARE_MIN_COVER = 0.05

"""
    juvenile_share(C_cover_t::AbstractArray{<:Real,3}; min_cover::Float64=JUVENILE_SHARE_MIN_COVER)::Vector{Float64}

Rank-transformed juvenile share, J / (J + A), for each location, where J is cover in the
size classes that ADRIA counts as juvenile (`ADRIA.juvenile_size_classes`, i.e.
`ADRIA.JUVENILE_SIZE_CLASS`, the same definition as `relative_juveniles`) and A is cover in
the remaining size classes.

Raw shares cluster near 0, so they are replaced by their rank among the given locations,
scaled to (0, 1) with mean 0.5. Locations with total cover below `min_cover` carry no
meaningful signal and are assigned the neutral value 0.5. Ranks are relative to the
locations passed in, so pass only the candidate locations being assessed.

# Arguments
- `C_cover_t` : Coral cover relative to habitable area, of shape [groups ⋅ sizes ⋅ locations]
- `min_cover` : Minimum total cover for a location's share to be ranked

# Returns
Criteria values for each location, lower values indicating a smaller juvenile share.
"""
function juvenile_share(
    C_cover_t::AbstractArray{<:Real,3};
    min_cover::Float64=JUVENILE_SHARE_MIN_COVER
)::Vector{Float64}
    is_juvenile = juvenile_size_classes(size(C_cover_t, 2))
    juv_cover = vec(sum(@view(C_cover_t[:, is_juvenile, :]); dims=(1, 2)))
    total_cover = vec(sum(C_cover_t; dims=(1, 2)))

    scores = fill(0.5, length(total_cover))
    eligible = (total_cover .>= min_cover) .& (total_cover .> 0.0)
    n_eligible = count(eligible)
    if n_eligible > 1
        share = juv_cover[eligible] ./ total_cover[eligible]
        scores[eligible] .= (tiedrank(share) .- 0.5) ./ n_eligible
    end

    return scores
end

"""
    geographical_isolation(mean_distances::Vector{Float64})::Vector{Float64}

Score how isolated each location is: its mean distance to its nearest neighbors (see
`nearest_neighbor_distances()`) divided by the largest of them. Higher scores indicate
locations that are more distant from their neighbors, whether or not other isolated
locations are selected too. The score of a location does not depend on the other
candidates, see [`geographical_spread`](@ref) for a score that does.

# Arguments
- `mean_distances` : Mean distance of each location to its nearest neighbors

# Returns
Scores in [0, 1], where 1 is the most isolated location. All zero if no location has a
distance above zero.
"""
function geographical_isolation(mean_distances::Vector{Float64})::Vector{Float64}
    # Normalize to [0,1]
    max_dist = maximum(mean_distances)
    if max_dist > 0
        return mean_distances ./ max_dist
    end

    return zeros(length(mean_distances))
end

"""
    geographical_spread(coords::Vector{Tuple{Float64,Float64}})::Vector{Float64}

Score locations such that any prefix of the resulting ranking is geographically well
spread out.

Locations are ordered by Farthest Point Sampling and assigned decaying scores. The
highest scoring location is the one closest to the centroid of all locations, and each
subsequent location is the one that is farthest away from all higher scoring locations.
Selecting the `n` highest scoring locations therefore maximizes geographic coverage,
whatever the value of `n`.

Scores decay with the logarithm of the rank. As the criteria are normalized per column
by the MCDA methods, it is the slope of the decay around the selection boundary that
determines how much influence this criterion holds relative to the others. A logarithmic
decay has a slope proportional to `1 / rank`, which helps to discriminate between candidate
locations when deploying to a small fraction of the domain.

The scores are relative to the locations given, so they must be computed for the candidate
locations only. The ordering is computed once and does not react to the locations an MCDA
method ends up selecting, so it biases the selection towards spread rather than
guaranteeing it.

# Arguments
- `coords` : Coordinates (longitude, latitude) of each candidate location

# Returns
Scores in [0, 1], where 1 is the location closest to the centroid and 0 the last in the
ordering.

# See also
- `farthest_point_ordering()`
"""
function geographical_spread(coords::Vector{Tuple{Float64,Float64}})::Vector{Float64}
    n_locs = length(coords)
    n_locs <= 1 && return ones(n_locs)

    spread_scores = zeros(n_locs)
    for (rank, loc_idx) in enumerate(farthest_point_ordering(coords))
        spread_scores[loc_idx] = 1.0 - log(rank) / log(n_locs)
    end

    return spread_scores
end

"""
Labels of `GBRMPA_zones` that mean a reef has no zone (besides `missing`).
"""
const NO_ZONE_LABELS = ("NA", "")

"""
    gbrmpa_zone_scores(
        zones::AbstractVector, zone_scores::AbstractDict{Symbol,<:Real}
    )::Vector{Float64}

Score of each reef from its GBRMPA zone, for the `gbrmpa_zone` criterion.

A reef without a zone (`missing`, `"NA"` or `""`) takes the score of `$(NO_ZONE_KEY)`. A
zone that is not in `GBRMPA_ZONE_KEYS` scores 0, with a warning (once).

# Arguments
- `zones` : GBRMPA zone of each reef
- `zone_scores` : Zone key => score in [0, 1], see `ADRIA.GBRMPA_ZONE_KEYS` and
    `ADRIA.set_gbrmpa_zone_scores!`

# Returns
Scores in [0, 1].
"""
function gbrmpa_zone_scores(
    zones::AbstractVector, zone_scores::AbstractDict{Symbol,<:Real}
)::Vector{Float64}
    unrecognised = Set{String}()
    scores = Vector{Float64}(undef, length(zones))
    for (i, zone) in enumerate(zones)
        if ismissing(zone) || zone in NO_ZONE_LABELS
            key = NO_ZONE_KEY
        else
            key = get(GBRMPA_ZONE_KEYS, string(zone), nothing)
            if isnothing(key)
                push!(unrecognised, string(zone))
                scores[i] = 0.0
                continue
            end
        end

        scores[i] = get(zone_scores, key, 0.0)
    end

    if !isempty(unrecognised)
        @warn "GBRMPA zones without a key in `ADRIA.GBRMPA_ZONE_KEYS` score 0: \
            $(join(sort(collect(unrecognised)), ", "))" maxlog = 1
    end

    return scores
end

# """
#     _update_state(cluster_ids::Vector, num_locs::Int64, max_members::Int64)

# Update list of:
# - selected clusters
# - number of locations selected for each cluster
# - the indices of clusters which exceed the membership rule
# - IDs of the above
# - and potential suitable alternative locations

# # Arguments
# - `cluster_ids` : ID of clusters
# - `num_locs` : Number of locations to select
# - `max_members` : Maximum number of members per cluster
# """
# function _update_state(cluster_ids::Vector, num_locs::Int64, max_members::Int64)
#     selected_clusters = cluster_ids[1:min(num_locs, length(cluster_ids))]
#     cluster_frequency = countmap(selected_clusters)
#     rule_violators_idx = findall(values(cluster_frequency) .> max_members)
#     exceeded_clusters = collect(keys(cluster_frequency))[rule_violators_idx]
#     potential_alternatives = cluster_ids[cluster_ids .∉ Ref(exceeded_clusters)]

#     return selected_clusters,
#     cluster_frequency,
#     rule_violators_idx,
#     exceeded_clusters,
#     potential_alternatives
# end
