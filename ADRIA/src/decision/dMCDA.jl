const COUNTERFACTUAL_SCEN_ENCODING::Int64 = -1
const UNGUIDED_SCEN_ENCODING::Int64 = 0

# dummy functions to allow precompilation
function unguided_selection() end
function rank_sites!() end
function adria_topsis() end
function adria_vikor() end
function decision_matrix() end

"""
    mcda_methods()

List of MCDA methods found to be suitable for use with ADRIA.

See "Validate included MCDA methods" testset in `test/decisions/mcda.jl` for details.
"""
function mcda_methods()
    return [
        JMcDM.COCOSO.CocosoMethod,
        JMcDM.MAIRCA.MaircaMethod,
        JMcDM.MOORA.MooraMethod,
        JMcDM.PIV.PIVMethod,
        JMcDM.VIKOR.VikorMethod,
        JMcDM.SPOTIS.SpotisMethod
    ]
end

"""
    mcda_method_names()::Vector{String}

List of MCDA method names.
"""
function mcda_method_names()::Vector{String}
    return string.(nameof.(parentmodule.(mcda_methods())))
end

"""
    mcda_method_encoding(mcda_name::String)::Int64

Find the scenario encoding of the given mcda method.
Throws `ArgumentError` if method not found.
"""
function mcda_method_encoding(mcda_name::String)::Int64
    method_idx = findfirst(mcda_method_names() .== uppercase(mcda_name))
    if isnothing(method_idx)
        msg = "Given MCDA method $(mcda_name) is not in list of mcda methods.\n"
        msg *= "Possible MCDA methods are $(mcda_method_names())"
        throw(ArgumentError(msg))
    end
    return method_idx
end

"""
    decision_method_encoding(method_name::String)::Int64

Get the integer encoding for the type of intervention to be used in the scenario dataframe.
"""
function decision_method_encoding(method_name::String)::Int64
    method_name = uppercase(method_name)
    if method_name == "COUNTERFACTUAL"
        return COUNTERFACTUAL_SCEN_ENCODING
    elseif method_name == "UNGUIDED"
        return UNGUIDED_SCEN_ENCODING
    end

    return mcda_method_encoding(method_name)
end

"""
    mcda_normalize(x::Vector)::Vector
    mcda_normalize(x::Matrix)::Matrix
    mcda_normalize(x::DataFrame)::DataFrame

Normalize a vector (wse/wsh), decision matrix, or weights for a scenario set for the
purpose of MCDA. The rows of a weights `DataFrame` are scaled to sum to 1 in magnitude, keeping
the signs of the weights.
"""
function mcda_normalize(x::Vector)::Vector
    return x ./ sum(x)
end
function mcda_normalize(x::Matrix)::Matrix
    return x ./ sqrt.(sum(x .^ 2; dims=1))
end
function mcda_normalize(x::DataFrame)::DataFrame
    # Criteria weights are signed (the sign sets the direction of the criterion), so rows
    # are scaled so that their magnitudes sum to 1. Dividing by the signed sum would flip
    # the sign of every weight in a row with a negative sum, and blow up weights of rows
    # whose positive and negative weights nearly cancel.
    return x ./ sum(abs, Matrix(x); dims=2)
end

"""
    align_rankings!(rankings::Array, s_order::Matrix, col::Int64)::Nothing

Align a vector of site rankings to match the indicated order in `s_order`.
"""
function align_rankings!(rankings::Array, s_order::Matrix, col::Int64)::Nothing
    # Fill target ranking column
    for (i, loc_id) in enumerate(s_order[:, 1])
        rankings[rankings[:, 1] .== loc_id, col] .= i
    end

    return nothing
end

"""
    identify_within_depth_bounds(
        loc_depths::Vector{Float64},
        min_depth::T,
        offset::T
    )::BitVector where {T<:Union{Int64,Float64}}

Identify locations that are in the desired depth bounds.

# Returns
BitVector, of logical indices indicating locations which satisfy the depth criteria.
"""
function identify_within_depth_bounds(
    loc_depths::Vector{Float64},
    min_depth::Float64,
    offset::Float64
)::BitVector
    max_depth = (min_depth + offset)
    @assert min_depth <= max_depth "Minimum depth must be lower than maximum depth"

    # Default to using all locations if constant, otherwise apply bounds.
    depth_criteria::BitArray{1} = fill(true, length(loc_depths))
    if .!all(loc_depths .== loc_depths[1])
        depth_criteria = (loc_depths .>= min_depth) .& (loc_depths .<= max_depth)
    end

    return depth_criteria
end

"""
    weighted_projection(
        env_data::AbstractMatrix,
        tstep::Int64,
        plan_horizon::Int64,
        timeframe::Int64;
        cap::Real=Inf,
        depth::Union{Nothing,AbstractVector{<:Real}}=nothing,
        eff_dhw_base::Real=0.0,
        eff_dhw_mix::Real=0.0
    )::Vector{Float64}

Square root of the cumulative mean of the squared values `xᵢ²` of a window of `n` timesteps,
normalised: the cumulative mean is the mean of the running sums of `xᵢ²`, and dividing it by
`(n + 1) / 2`, its value for a series of ones, makes a constant window give that constant.

Projection of environmental data for each location in `env_data` over the window that starts
at `tstep` and looks ahead `plan_horizon` timesteps.

The projection is a weighted root mean square of the values of the window,

    sqrt( 2/(n (n + 1)) * Σᵢ wᵢ xᵢ² ),    wᵢ = (n - i + 1)

where `xᵢ` is the value at the `i`-th timestep of the window (`i = 1` is `tstep`) and `n` is
the number of timesteps of the window. The weights fall linearly with the lead time, so near
timesteps count more; after the factor `2/(n (n + 1))` they add up to 1. Squaring the values
makes a high value count more than several moderate ones. The projection never decreases when
a value of the window increases.

It is between the lowest and the highest value of the window (after `depth` and `cap`), so
it never exceeds `cap`. A window of one timestep gives its value.

If `depth` is given, each value is first converted to the effective DHW at the depth of its
location (see `ADRIA.effective_dhw_at_depth`), and the `cap` applies to the converted values.
The conversion is per timestep, before the projection, as it is not linear. For DHW and
factors of 0 or more it never increases a value, and it leaves it as is for a location 2 m
deep or less or if `eff_dhw_base` or `eff_dhw_mix` is 0.

# Arguments
- `env_data` : Environmental data (timesteps x locations)
- `tstep` : Current timestep
- `plan_horizon` : Number of timesteps to look ahead
- `timeframe` : Last timestep of the simulation, which cuts the window
- `cap` : Values above `cap` are set to `cap` before the projection, e.g. `SimConstants.criteria_input_caps[:heat_stress]`
    for DHW. No cap by default.
- `depth` : Median depth (m) of each location, to convert DHW to the effective DHW at that
    depth before the cap. No conversion by default.
- `eff_dhw_base` : Base attenuation coefficient (`κ_base`) of the conversion, used with `depth`
- `eff_dhw_mix` : Mixing scale of the conversion, used with `depth`

# Returns
Projection for each location.
"""
function weighted_projection(
    env_data::AbstractMatrix,
    tstep::Int64,
    plan_horizon::Int64,
    timeframe::Int64;
    cap::Real=Inf,
    depth::Union{Nothing,AbstractVector{<:Real}}=nothing,
    eff_dhw_base::Real=0.0,
    eff_dhw_mix::Real=0.0
)::Vector{Float64}
    window = tstep:min(tstep + plan_horizon, timeframe)
    n = length(window)

    # Materialize once as a plain Matrix (avoids YAXArrays broadcast dispatch)
    env_slice = Matrix{Float64}(env_data[window, :])
    if !isnothing(depth)
        env_slice .= effective_dhw_at_depth.(
            env_slice, convert(AbstractVector{Float64}, depth)', Float64(eff_dhw_base),
            Float64(eff_dhw_mix)
        )
    end

    weight_total = n * (n + 1) / 2
    projection = zeros(size(env_slice, 2))
    _accumulate_weighted_projection!(projection, env_slice, weight_total, Float64(cap))

    return sqrt.(projection)
end

"""
Accumulate the linearly weighted (earlier timesteps weigh more) sum of squared, capped
values of `env_slice` (rows: timesteps; columns: locations) into `projection`. Kept as its
own function with concrete argument types so the loop cannot be affected by the
inferability of the caller.
"""
function _accumulate_weighted_projection!(
    projection::Vector{Float64},
    env_slice::Matrix{Float64},
    weight_total::Float64,
    cap::Float64
)::Nothing
    n = size(env_slice, 1)
    @inbounds for i = 1:n
        weight = (n - i + 1) / weight_total
        for j in eachindex(projection)
            projection[j] += weight * min(env_slice[i, j], cap)^2
        end
    end

    return nothing
end

"""
    decision_frequency(
        start_year::Int64,
        timeframe::Int64,
        n_years::Int64,
        freq::Union{Float64,Int64}
    )::Vector{Bool}

# Arguments
- `start_year` : Year to begin deployments
- `timeframe` : Total length of simulation time
- `n_years` : Number of years to deploy for
- `freq` : Frequency (in years) of decision/deployments

# Returns
Vector of true/false indicating which years in simulation period to apply a decision.
"""
function decision_frequency(
    start_year::Int64, timeframe::Int64, n_years::Int64, freq::Union{Float64,Int64}
)::Vector{Bool}
    freq_timeframe = fill(false, timeframe)

    start_year = max(start_year, 2)
    if freq > 0
        max_consider = min(start_year + n_years - 1, timeframe)
        freq_timeframe[start_year:Int64(freq):max_consider] .= true
    else
        # Start at year 2 or the given specified start year
        freq_timeframe[start_year] = true
    end

    return freq_timeframe
end

"""
    unguided_selection(
        n_iv_locs::Int64,
        k_area::Vector{Float64},
        depth::Vector{Int64}
    )
    unguided_selection(
        n_iv_locs::Int64,
        k_area::Vector{Float64}
    )

Randomly select intervention locations, constraining to locations that are able to support
corals and are within the desired depth range.

If no depth range is provided, then simply selects from reefs with available space.

# Arguments
- `n_iv_locs` : Number of intervention locations to select
- `k_area` : Coral habitable available at each location (`k` value) in either relative or
             absolute units.
- `depth` : vector of location ids found to be within desired depth range
- `rng` : random number generator used for the selection

# Returns
Matrix, Name/IDs of selected locations, and their indices
"""
function unguided_selection(
    location_ids,
    n_iv_locs::Int64,
    k_area::Vector{Float64},
    depth::BitVector;
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Vector{<:Union{Symbol,String,Int64}}
    # Filter down to location ids to be considered
    candidate_locs = findall((k_area .> 0.0) .& depth)
    n_locs = length(candidate_locs)
    s_iv_locs = n_locs < n_iv_locs ? n_locs : n_iv_locs

    sel = StatsBase.sample(rng, candidate_locs, s_iv_locs; replace=false)

    return location_ids[sel]
end
function unguided_selection(
    location_ids,
    n_iv_locs::Int64,
    k_area::Vector{Float64};
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Vector{<:Union{Symbol,String,Int64}}
    # Filter down to location ids to be considered
    candidate_locs = findall(k_area .> 0.0)
    n_locs = length(candidate_locs)
    s_iv_locs = n_locs < n_iv_locs ? n_locs : n_iv_locs

    sel = StatsBase.sample(rng, candidate_locs, s_iv_locs; replace=false)

    return location_ids[sel]
end
