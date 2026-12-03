using YAXArrays
using DimensionalData

using ADRIA:
    Domain,
    sample,
    connectivity_strength,
    relative_leftover_space,
    loc_k_area,
    n_locations,
    to_coral_spec,
    colony_mean_area,
    switch_RCPs!,
    DataCube,
    copy_datacube

using ADRIA.Graphs

"""
    rank_locations(
        dom::Domain,
        n_corals::Int64,
        scenarios::DataFrame;
        rcp=nothing,
        min_iv_locs=nothing,
        target_CAq_locs=nothing,
        target_Fog_locs=nothing
    )::YAXArray

Determine location ranks for a given domain and intervention scenarios.
Locations are ranked by order of their determined deployment suitability according to
criteria weights. Values of 1 indicate highest rank.

Interventions are assessed separately such that coral aquaculture locations are not influenced by
fogging locations.

# Arguments
- `domain` : Domain dataset to assess
- `n_corals` : The total number of corals to deploy
- `scenarios` : Scenario specification
- `rcp` : RCP conditions to assess
- `min_iv_locs` : Minimum number of locations to intervene
- `target_CAq_locs` : Specify locations by their IDs to consider for coral aquaculture.
- `target_Fog_locs` : Specify locations by their IDs to consider for fogging.

# Returns
YAXArray[n_locations ⋅ [:caq, :fog] ⋅ n_scenarios], ranks from 1 to number of locations + 1
Values equal to number of locations + 1 indicate locations that unranked.
"""
function rank_locations(
    dom::Domain,
    n_corals::Int64,
    scenarios::DataFrame;
    rcp=nothing,
    min_iv_locs=nothing,
    target_CAq_locs=nothing,
    target_Fog_locs=nothing
)::YAXArray
    n_locs = n_locations(dom)
    k_area_locs = loc_k_area(dom)

    if isnothing(min_iv_locs)
        min_iv_locs = scenarios.min_iv_locations
    else
        min_iv_locs = fill(min_iv_locs, nrow(scenarios))
    end

    if !isnothing(rcp)
        dom = switch_RCPs!(dom, rcp)
    end

    # Set filtered locations as n_locs+1 for consistency with time dependent ranks
    ranks_store = DataCube(
        fill(0.0, n_locs, 2, nrow(scenarios));
        locations=dom.loc_ids,
        intervention=[:caq, :fog],
        scenarios=1:nrow(scenarios)
    )

    # Consider all locations
    target_CAq_loc_ids = dom.loc_ids
    target_Fog_loc_ids = dom.loc_ids

    # Overwrite if specific locations are specified
    if !isnothing(target_CAq_locs)
        target_CAq_loc_ids = target_CAq_locs
    end

    if !isnothing(target_Fog_locs)
        target_Fog_loc_ids = target_Fog_locs
    end

    # Sum of coral cover (relative to k area) at each location and scenario
    sum_cover = vec(sum(dom.init_coral_cover; dims=1).data)

    leftover_space_scens = relative_leftover_space(sum_cover) .* k_area_locs'

    area_weighted_conn = dom.conn.data .* loc_k_area(dom)
    conn_cache = similar(area_weighted_conn)

    in_conn, out_conn, network = connectivity_strength(
        area_weighted_conn, sum_cover, conn_cache
    )
    out_spread_scores = location_out_spread(dom)
    # strong_pred = strongest_source(g, network)

    scens = DataCube(
        Matrix(scenarios);
        scenarios=1:nrow(scenarios),
        factors=names(scenarios)
    )

    CAq_pref = DecisionPreferences(CAqCriteriaWeights, dom, scens[1, :])
    Fog_pref = DecisionPreferences(FogCriteriaWeights, dom, scens[1, :])
    LvM_pref = DecisionPreferences(LvMCriteriaWeights, dom, scens[1, :])

    loc_data = dom.loc_data
    coral_habitable_locs = loc_data.k .> 0.0
    for (scen_idx, scen) in enumerate(eachrow(scens))
        # Decisions should place more weight on environmental conditions
        # closer to the decision point. `projection_confidence` shapes how
        # aggressively that weighting decays with lead time.
        plan_horizon = Int64(scen[At("plan_horizon")])
        projection_confidence = scen[At("projection_confidence")]
        decay = build_decay(plan_horizon, projection_confidence)

        min_depth = scen[factors = At("depth_min")].data[1]
        depth_offset = scen[factors = At("depth_offset")].data[1]

        depth_criteria = identify_within_depth_bounds(
            loc_data.depth_med, min_depth, depth_offset
        )
        valid_CAq_locs =
            coral_habitable_locs .& depth_criteria .&
            (dom.loc_ids .∈ Ref(target_CAq_loc_ids))
        considered_CAq_locs = findall(valid_CAq_locs)
        if count(valid_CAq_locs) == 0
            @warn "No valid coral aquaculture locations found for scenario $(scen_idx)"
        end

        valid_Fog_locs =
            coral_habitable_locs .& depth_criteria .&
            (dom.loc_ids .∈ Ref(target_Fog_loc_ids))
        if count(valid_Fog_locs) == 0
            @warn "No valid fogging locations found for scenario $(scen_idx)"
        end

        MCDA_approach = mcda_methods()[Int64(scen[factors = At("mcda_method")][1])]
        MCDA_anchors = if use_anchor(MCDA_approach)
            (
                CAq=criteria_anchors(CAqCriteriaWeights, dom, scen),
                Fog=criteria_anchors(FogCriteriaWeights, dom, scen)
            )
        else
            (CAq=nothing, Fog=nothing)
        end

        CAq_pref = DecisionPreferences(CAqCriteriaWeights, dom, scen)
        Fog_pref = DecisionPreferences(FogCriteriaWeights, dom, scen)
        LvM_pref = DecisionPreferences(LvMCriteriaWeights, dom, scen)

        # Determine environmental projections
        dhw_scen_idx = Int64(scen[factors = At("dhw_scenario")][1])
        if dhw_scen_idx > 0.0
            dhw_scens = dom.dhw_scens[:, :, dhw_scen_idx]
        else
            dhw_scens = copy(dom.dhw_scens[:, :, 1])
            dhw_scens .= 0.0
        end

        wave_scen_idx = Int64(scen[factors = At("wave_scenario")][1])
        if wave_scen_idx > 0.0
            wave_scens = dom.wave_scens[:, :, dhw_scen_idx]
        else
            wave_scens = copy(dom.wave_scens[:, :, 1])
            wave_scens .= 0.0
        end

        dhw_projection = weighted_projection(
            dhw_scens, 1, plan_horizon, decay, 75; cap=HEAT_SATURATION
        )
        wave_projection = weighted_projection(wave_scens, 1, plan_horizon, decay, 75)

        # Create shared decision matrix
        # Ignore locations that cannot support corals or are out of depth bounds
        # from consideration
        if count(valid_CAq_locs) > 0
            CAq_decision_mat = decision_matrix(
                dom.loc_ids[valid_CAq_locs],
                CAq_pref.names;
                depth=loc_data.depth_med[valid_CAq_locs],
                in_connectivity=in_conn[valid_CAq_locs],
                out_connectivity=out_conn[valid_CAq_locs],
                out_spread=out_spread_scores[valid_CAq_locs],
                heat_stress=dhw_projection[valid_CAq_locs],
                wave_stress=wave_projection[valid_CAq_locs],
                coral_cover=sum_cover[valid_CAq_locs]
            )

            # Ensure what to do with this because it is usually empty
            # CAq_zone = strong_pred[valid_locs]

            min_locs = min_iv_locs[scen_idx]
            selected_CAq_ranks = select_locations(
                CAq_pref,
                CAq_decision_mat,
                MCDA_approach,
                considered_CAq_locs,
                min_locs;
                anchors=MCDA_anchors.CAq
            )

            if !isempty(selected_CAq_ranks)
                ranks_store[
                    locations = At(selected_CAq_ranks),
                    intervention = At(:caq),
                    scenarios = scen_idx
                ] .= 1:length(selected_CAq_ranks)
            end
        end

        if count(valid_Fog_locs) > 0
            Fog_decision_mat = decision_matrix(
                dom.loc_ids[valid_Fog_locs],
                Fog_pref.names;
                depth=loc_data.depth_med[valid_Fog_locs],
                in_connectivity=in_conn[valid_Fog_locs],
                out_connectivity=out_conn[valid_Fog_locs],
                out_spread=out_spread_scores[valid_Fog_locs],
                heat_stress=dhw_projection[valid_Fog_locs],
                wave_stress=wave_projection[valid_Fog_locs],
                coral_cover=sum_cover[valid_Fog_locs]
            )
            selected_Fog_ranks = select_locations(
                Fog_pref, Fog_decision_mat, MCDA_approach, min_locs;
                anchors=MCDA_anchors.Fog
            )
            if !isempty(selected_Fog_ranks)
                ranks_store[
                    locations = At(selected_Fog_ranks),
                    intervention = At(:fog),
                    scenarios = scen_idx
                ] .= 1:length(selected_Fog_ranks)
            end
        end
    end

    return ranks_store
end

"""
    selection_score(ranks::YAXArray{T,3}; iv_type::Symbol)::YAXArray where {T<:Union{Int64, Float32, Float64}}
    selection_score(ranks::YAXArray{T,4}; iv_type::Symbol; keep_time=false)::YAXArray {T<:Union{Int64, Float32, Float64}}

Calculates score ∈ [0, 1] indicative of the relative desirability of each location.
The score reflects the location ranking and frequency of attaining a high rank.

Scores of 1 indicates the location was always selected.

# Example
```julia
ranks = ADRIA.decision.rank_locations(dom, n_corals, scens)
# ranks will be a 3-dimensional array of [locations ⋅ interventions ⋅ scenarios]

# Identify locations that were most desirable for coral aquaculture over all scenarios
CAq_scores = ADRIA.decision.selection_score(ranks, :caq)

# Identify locations that were most desirable for fogging over all scenarios
Fog_scores = ADRIA.decision.selection_score(ranks, :fog)

# Selection scores can be assessed for a subset of scenarios, including a specific scenario
ADRIA.decision.selection_score(ranks[scenarios=1:4], :caq)

# Analysis includes the time dimension by default where scenario runs are being assessed
# such that the score for each location is returned
rs = ADRIA.run_scenarios(dom, scens, "45")
# rs.ranks will be a 4-dimensional array of
# [timesteps ⋅ locations ⋅ interventions ⋅ scenarios]

ADRIA.decision.selection_score(rs.ranks, 1; keep_time=false)
# 216-element YAXArray{Float32,1} with dimensions:
#   Dim{:sites} Sampled{Int64} 1:216 ForwardOrdered Regular Points
# Total size: 864.0 bytes

# Change to true to keep the time dimension (to get the score per time step)
ADRIA.decision.selection_score(rs.ranks, 1; keep_time=true)
# 75×216 YAXArray{Float32,2} with dimensions:
#   Dim{:timesteps} Sampled{Int64} 1:75 ForwardOrdered Regular Points,
#   Dim{:sites} Sampled{Int64} 1:216 ForwardOrdered Regular Points
# Total size: 63.28 KB
```

# Arguments
- `ranks` : Rankings of locations from `rank_locations()`
- `iv_type` : The intervention type to assess

# Returns
Selection score
"""
function selection_score(
    ranks::YAXArray{T,3},
    iv_type::Union{Symbol,Int64}
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    # 1 is best rank, n_locs is worst rank, 0 are locations that were ignored
    # Determine the lowest rank for each scenario
    lowest_ranks = maximum([maximum(r)
                            for r in eachcol(ranks[intervention = At(iv_type)])])

    return _calc_selection_score(ranks, lowest_ranks, iv_type, (:scenarios,))
end
function selection_score(
    ranks::YAXArray{T,4},
    iv_type::Union{Symbol,Int64};
    keep_time=false
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    # [timesteps ⋅ locations ⋅ interventions ⋅ scenarios]
    # 1 is best rank, n_locs is worst rank, 0 values indicate locations that were ignored
    lowest_rank = maximum(ranks)

    # Determie dimensions to squash
    dims = keep_time ? (:scenarios,) : (:scenarios, :timesteps)

    selection_score = _calc_selection_score(ranks, lowest_rank, iv_type, dims)

    return selection_score
end

"""
    _calc_selection_score(ranks::YAXArray, lowest_rank::Union{Int64,Float64,Float32}, iv_type::Union{Symbol,Int64}, dims::Tuple)::YAXArray

Determine the selection score.
Note: If `timesteps` are to be squashed the scores are normalized against the maximum score.

# Arguments
- `ranks` : The recorded/logged rankings
- `lowest_rank` : The identified lowest rank
- `iv_type` : The intervention type to assess (`:caq` or `:fog`)
- `dims` : Dimensions to squash

# Returns
YAXArray
"""
function _calc_selection_score(
    ranks::YAXArray,
    lowest_rank::Union{Int64,Float64,Float32},
    iv_type::Union{Symbol,Int64},
    dims::Tuple
)::YAXArray
    # Subtract 1 from rank:
    # If the best rank is 1 and lowest is 3 (out of a single scenario):
    #     ([lowest rank] - [rank]) / [lowest rank]
    #     (3 - 1) / 3 = 0.6666
    # If we subtract 1 from the rank:
    #     (3 - 0) / 3 = 1.0
    #     (3 - 1) / 3 = 0.666
    #     (3 - 2) / 3 = 0.333
    # and unconsidered locations are given a score of 0.
    # Where the number of locations are > lowest considered rank,
    # the maximum of the rank and 0.0 is taken, so that unconsidered locations are still
    # given zero rank.
    # If, for example, there are 100 locations, and the lowest considered rank is 3:
    #     max((3 - 100) / 3, 0.0)
    #     # results in 0.0

    tsliced = mapslices(
        x -> any(x .> 0) ? lowest_rank .- (x .- 1.0) : 0.0,
        ranks[intervention = At(iv_type)];
        dims="timesteps"
    )
    selection_score = dropdims(
        sum(tsliced; dims=dims); dims=dims
    )

    times_ranked = size(ranks, :scenarios)

    # Determine number of decision years if timesteps are to be kept.
    # There's probably a better way of doing this but this works...
    if :timesteps in dims
        decisions = 0.0
        for s in axes(tsliced, :scenarios)
            for t in axes(tsliced, :timesteps)
                if any(tsliced[timesteps = At(t), scenarios = At(s)] .> 0.0)
                    decisions += 1.0
                end
            end
        end

        times_ranked = times_ranked * decisions
    end

    selection_score = max.(selection_score ./ (lowest_rank * times_ranked), 0.0)
    if :timesteps in dims
        selection_score ./= maximum(selection_score)
    end

    return selection_score
end

"""
    _times_selected(ranks::YAXArray{T}, iv_type::Union{Symbol,Int64}, squash::Union{Symbol,Tuple})::YAXArray where {T<:Union{Int64, Float32, Float64}}

Count of the number of times a location has been selected (regardless of rank).

# Arguments
- `ranks` :
- `iv_type` : Intervention type to assess
- `squash` : Dimensions to squash
"""
function _times_selected(
    ranks::YAXArray{T},
    iv_type::Union{Symbol,Int64},
    squash::Union{Symbol,Tuple}
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    s = copy(ranks[intervention = At(iv_type)])
    s[s .> 0.0] .= 1.0

    return dropdims(sum(s; dims=squash); dims=squash)
end

"""
    selection_frequency(ranks::YAXArray{Union{Int64, Float32, Float64}, 3}, iv_type::Union{Symbol,Int64})::YAXArray
    selection_frequency(ranks::YAXArray{Union{Int64, Float32, Float64}, 4}, iv_type::Union{Symbol,Int64})::YAXArray

Determine normalized frequency at which a location is selected for intervention, where
0 indicates the location is not selected at all, and 1 indicates the selection is
selected across all time and under all conditions modelled.

# Example
```julia
ranks = ADRIA.decision.rank_locations(dom, n_corals, scens)

# Identify locations that were selected for coral aquaculture over all scenarios
CAq_freq = ADRIA.decision.selection_frequency(ranks, :caq)

# Selection scores can be assessed for a subset of scenarios, including a specific scenario
ADRIA.decision.selection_frequency(ranks[scenarios=1:4], :caq)

# Assess selection frequency for scenario runs
# Note: indices have to be used for now
rs = ADRIA.run_scenarios(dom, 16, "45")
scen_CAq_freq = ADRIA.decision.selection_frequency(rs.ranks, 1)
```

# Arguments
- `ranks` : Ranks to assess
- `iv_type` : Intervention type to assess

# Return
Normalized selection frequency
"""
function selection_frequency(
    ranks::YAXArray{T,3},
    iv_type::Union{Symbol,Int64}
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    # 0 is unconsidered locations, values > 0 indicate some rank was assigned.
    n_selected = _times_selected(ranks, iv_type, :scenarios)

    return n_selected ./ maximum(n_selected)
end
function selection_frequency(
    ranks::YAXArray{T,4},
    iv_type::Union{Symbol,Int64}
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    # 0 is unconsidered locations, values > 0 indicate some rank was assigned.
    n_selected = _times_selected(ranks, iv_type, (:scenarios, :timesteps))

    return n_selected ./ maximum(n_selected)
end

"""
    ranks_to_frequencies(ranks::YAXArray)::YAXArray

Compute the frequency with which each location was assigned each rank, across
all non-location dimensions (e.g. timesteps and scenarios).

# Arguments
- `ranks` : YAXArray with a `locations` dimension. Values are integer ranks
            (0 = not selected). Typically the output of `ADRIA.metrics.CAq_ranks`
            or `rs.ranks[intervention=At(:caq)]`.

# Returns
`YAXArray[ranks=1:max_rank, locations=...]` where each value is the fraction of
observations (across all non-location dimensions) in which that location was
assigned that rank.

# Example
```julia
rank_freq = ADRIA.decision.ranks_to_frequencies(ADRIA.metrics.CAq_ranks(rs))
rank_fig = ADRIA.viz.ranks_to_frequencies(rs, rank_freq, 1)
```
"""
function ranks_to_frequencies(ranks::YAXArray)::YAXArray
    locs = collect(ranks.locations)
    n_locs = length(locs)
    ranks_arr = Int.(collect(ranks))

    ax_names = Symbol.(DimensionalData.name.(DimensionalData.dims(ranks)))
    loc_idx = findfirst(==(:locations), ax_names)
    other = [i for i = 1:ndims(ranks) if i != loc_idx]
    ranks_2d = reshape(permutedims(ranks_arr, [loc_idx; other...]), n_locs, :)

    n_obs = size(ranks_2d, 2)
    valid = ranks_2d[ranks_2d .> 0]
    isempty(valid) && return DataCube(zeros(Float64, 1, n_locs); ranks=[1], locations=locs)
    max_rank = Int(maximum(valid))

    freq_data = zeros(Float64, max_rank, n_locs)
    for r = 1:max_rank
        freq_data[r, :] .= count.(==(r), eachrow(ranks_2d)) ./ n_obs
    end

    return DataCube(freq_data; ranks=1:max_rank, locations=locs)
end

"""
    selection_ranks(ranks::YAXArray{T,4}, iv_type::Union{Symbol,Int64}; desc::Bool=true)::Vector{Int64} where {T<:Union{Int64, Float32, Float64}}

Return indices of locations ranked by their selection frequency (in descending order by
default).

# Examples

```julia
rs = ADRIA.run_scenarios(dom, scens, "45")

freq_rank = ADRIA.decision.selection_ranks(rs.ranks, :caq; desc=true)

# Get details of locations ordered by their selection frequency.
rs.loc_data[freq_rank, :]
```

# Arguments
- `ranks` : Rankings from `ADRIA.decision.selection_ranks()`
- `iv_type` : Intervention type (`:caq` or `:fog`)
- `desc` : Return ranks from most deployed to least (defaults to `true`)

# Returns
Location indices in order of their selection rankings
"""
function selection_ranks(
    ranks::YAXArray{T,4},
    iv_type::Union{Symbol,Int64};
    desc::Bool=true
)::Vector{Int64} where {T<:Union{Int64,Float32,Float64}}
    sel_freq::YAXArray{T,1} = selection_frequency(ranks, iv_type)
    ranked::Vector{Int64} = sortperm(sel_freq.data; rev=desc)

    return ranked
end

"""
    deployment_summary_stats(ranks::YAXArray{T,4}, iv_type::Union{Symbol,Int64})::YAXArray where {T<:Union{Int64, Float32, Float64}}

Extract summary statistics for the number of locations where deployments occurred for
each scenario.

# Note
Returns a YAXArray with dimensions `scenarios` and `stats`, where `scenarios` are the
scenario ids of interest (taken from `ranks`) and `stats` are:

- `lower_50`
- `mean`
- `median`
- `upper_50`
- `stdev`

where `[lower/upper]_50` refer to the lower and upper 50th percentile.

# Examples

```julia
rs = ADRIA.run_scenarios(dom, 128, "45")

deployment_summary = ADRIA.decision.deployment_summary_stats(rs.ranks, :caq)
```

# Arguments
- `ranks` : Rankings from `ADRIA.decision.selection_ranks()`
- `iv_type` : `:caq` or `:fog`

# Returns
Summary stats of the number of deployment locations for each scenario
"""
function deployment_summary_stats(
    ranks::YAXArray{T,4},
    iv_type::Union{Symbol,Int64}
)::YAXArray where {T<:Union{Int64,Float32,Float64}}
    iv_ranks = ranks[intervention = At(iv_type)]

    # Min, Mean, Median, Max, stdev
    summarized::YAXArray = DataCube(
        zeros(length(iv_ranks.scenarios), 5);
        scenarios=collect(iv_ranks.scenarios),
        stats=[:lower_50, :mean, :median, :upper_50, :stdev]
    )
    for (idx, scen_id) in enumerate(iv_ranks.scenarios)
        n_deploy = count.(eachrow(iv_ranks[:, :, scen_id] .> 0.0))
        summarized[idx, :] .= (
            quantile(n_deploy, 0.25),
            mean(n_deploy),
            median(n_deploy),
            quantile(n_deploy, 0.75),
            std(n_deploy)
        )
    end

    return summarized
end
