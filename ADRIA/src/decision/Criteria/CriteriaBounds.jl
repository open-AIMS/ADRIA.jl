# Criteria bounds: the fixed `(lo, hi)` limits of the values of each criterion, for a
# domain and the parameters of a scenario.
#
# They are only used by MCDA methods that scale each criterion by the same bounds in every
# decision matrix, so that a value means the same whatever the other locations are.
# Methods that use bounds (see `use_bounds`):
#   - SPOTIS (`JMcDM.SPOTIS.SpotisMethod`)
# All other methods (COCOSO, MAIRCA, MOORA, PIV, VIKOR) ignore them and scale each criterion
# by the values of the decision matrix they are given. To make another method use bounds,
# add it to `use_bounds` and handle the `bounds` keyword in its `solve` method.
#
# They are limits that values cannot exceed, not the range values usually take, so that
# a score never depends on the other locations. The cost is weight fidelity: a criterion that
# reaches only part of its bounds counts for less in SPOTIS than its weight says.

"""
Degree Heating Weeks (DHW) at which the heat stress criterion saturates. DHW above this value
are treated as equal before the projection, so one extreme value cannot stretch the scale of
the criterion. It is also the upper bound of `heat_stress`, so both change together.
"""
const HEAT_SATURATION::Float64 = 30.0

"""
Relative coral cover at which the coral cover criterion saturates; cover above it is treated
as equal in the decision matrix. It is also the upper bound of `coral_cover`, so both change
together. It is a reference maximum above the cover the model reaches: in the counterfactual
runs on the GBR domain the highest relative cover (of the habitable area) is 0.757, from an
initial maximum of 0.594, so 0.8 caps almost nothing. The historical LTMP manta-tow record is
not used to set it because its cover is not in the units of the model.
"""
const COVER_SATURATION::Float64 = 0.8

"""
Criteria whose values are capped when written to a decision matrix: criterion => cap.
`heat_stress` is capped on the DHW before its projection instead, see
[`weighted_projection`](@ref).
"""
const CRITERIA_CAPS = Dict{Symbol,Float64}(:coral_cover => COVER_SATURATION)

"""
Fixed `(lo, hi)` bounds per criterion name, see [`criteria_bounds`](@ref), or `nothing`.
"""
const OptionalBounds = Union{Nothing,AbstractDict{Symbol,<:Tuple{<:Real,<:Real}}}

"""
    _scenario_param(params::YAXArray, name::AbstractString)::Float64

Value of the factor `name` in the parameters of one scenario.
"""
function _scenario_param(params::YAXArray, name::AbstractString)::Float64
    return Float64(first(params[factors = At(name)]))
end

"""
    _unit_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of a criterion that is in [0, 1] by construction.
"""
_unit_bounds(dom, params::YAXArray)::Tuple{Float64,Float64} = (0.0, 1.0)

"""
    _heat_stress_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `heat_stress`, the projection of the DHW (see `weighted_projection`): none to
`HEAT_SATURATION`, the cap applied before the projection. The projection is a weighted
root mean square of the capped values of its window, so it never exceeds the cap.
"""
function _heat_stress_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    return (0.0, HEAT_SATURATION)
end

"""
    _coral_cover_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `coral_cover`: none to the highest value the criterion can take. The criterion is
the cover itself, capped at `COVER_SATURATION` in the decision matrix, so that is the bound.
"""
function _coral_cover_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    return (0.0, COVER_SATURATION)
end

"""
    _in_connectivity_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `in_connectivity`, the fraction of other locations with a non-zero link into a
location: none to the highest fraction in the connectivity data of the domain, in any year.
This bounds the values of any scenario, as cover can only remove links.
"""
function _in_connectivity_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    conn = dom.conn.data
    n_locs = size(conn, 1)
    n_locs > 1 || return (0.0, 0.0)

    # Each location can only receive links from the other `n_locs - 1` locations
    n_sources = n_locs - 1
    return (0.0, maximum(count(!iszero, conn; dims=1)) / n_sources)
end

"""
    _depth_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `depth`: the depth band of the scenario (`depth_min` to `depth_min + depth_offset`),
which holds all the candidate locations.
"""
function _depth_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    depth_min = _scenario_param(params, "depth_min")
    return (depth_min, depth_min + _scenario_param(params, "depth_offset"))
end

"""
    use_bounds(method)::Bool

Whether `method` scales the criteria with fixed bounds, so that they have to be passed to
[`solve`](@ref) as `bounds`. Only SPOTIS does; the other methods ignore them.

# Arguments
- `method` : MCDA method, as returned by [`mcda_methods`](@ref), or `nothing`
"""
use_bounds(::Type{JMcDM.SPOTIS.SpotisMethod})::Bool = true
use_bounds(method)::Bool = false

"""
    criteria_bounds(
        W::Type{<:DecisionWeights}, dom, params::YAXArray
    )::Dict{Symbol,Tuple{Float64,Float64}}

Bounds `(lo, hi)` of the criteria of an intervention, from the rule of each criterion in
`CRITERIA_CATALOG`. The bounds scale every criterion the same way in all decision matrices
of a scenario, see [`solve`](@ref).

# Arguments
- `W` : Weights type of the intervention, e.g. `CAqCriteriaWeights`
- `dom` : Domain
- `params` : Parameters of one scenario, a `YAXArray` with a `factors` dimension

# Returns
Criterion name => `(lo, hi)`, for every criterion of `W`.

# Throws
`ArgumentError` if a criterion of `W` has no bounds in `CRITERIA_CATALOG`.
"""
function criteria_bounds(
    W::Type{<:DecisionWeights}, dom, params::YAXArray
)::Dict{Symbol,Tuple{Float64,Float64}}
    bounds = Dict{Symbol,Tuple{Float64,Float64}}()
    for name in criterion_names(W)
        rule = CRITERIA_CATALOG[name].bounds
        if isnothing(rule)
            throw(ArgumentError("`$name` has no bounds in `CRITERIA_CATALOG`"))
        end

        lo, hi = rule(dom, params)
        bounds[name] = (Float64(lo), Float64(hi))
    end

    return bounds
end

"""
    check_within_bounds(
        data::AbstractMatrix{Float64},
        criteria::Vector{Symbol},
        lower::Vector{Float64},
        upper::Vector{Float64}
    )::Nothing

Check that every value of a decision matrix is within the bounds of its criterion. SPOTIS
measures the distance to the best bound, so a value beyond it would be penalised instead
of rewarded and the ranking would silently invert. A value outside its bounds is a fault of
the rule of the bounds or of the saturation of the criterion, so it is an error, not
clamped.
`NaN` values are ignored. A tolerance of `1e-9` of the span absorbs floating point error.

# Arguments
- `data` : Decision matrix values (locations x criteria)
- `criteria` : Name of each criterion (column)
- `lower` : Lower bound of each criterion
- `upper` : Upper bound of each criterion

# Throws
`ArgumentError` naming the first criterion with values outside its bounds.
"""
function check_within_bounds(
    data::AbstractMatrix{Float64},
    criteria::Vector{Symbol},
    lower::Vector{Float64},
    upper::Vector{Float64}
)::Nothing
    for (j, name) in enumerate(criteria)
        tol = 1e-9 * max(upper[j] - lower[j], 1.0)
        col = view(data, :, j)
        lo_val, hi_val = extrema(v for v in col if !isnan(v))
        if lo_val < lower[j] - tol || hi_val > upper[j] + tol
            throw(
                ArgumentError(
                    "Values of `$name` ($lo_val to $hi_val) are outside its bounds " *
                    "($(lower[j]), $(upper[j]))"
                )
            )
        end
    end

    return nothing
end
