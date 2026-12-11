# Criteria bounds: the fixed `(lo, hi)` limits of the values of each criterion, for a
# domain and the parameters of a scenario.
#
# They are only used by MCDA methods that scale each criterion by the same bounds in every
# decision matrix, so that a value means the same whatever the other locations are.
# Methods that use bounds (see `use_bounds`):
#   - SPOTIS (`JMcDM.SPOTIS.SpotisMethod`)
#
# All other methods (COCOSO, MAIRCA, MOORA, PIV, VIKOR) ignore them and scale each criterion
# by the values of the decision matrix they are given. To make another method use bounds,
# add it to `use_bounds` and handle the `bounds` keyword in its `solve` method.
#
# They are limits that values cannot exceed, not the range values usually take, so that
# a score never depends on the other locations. The cost is weight fidelity: a criterion that
# reaches only part of its bounds counts for less in SPOTIS than its weight says.

"""
Caps on the values of the criteria in a decision matrix: criterion => cap. Values above the
cap are treated as equal. The cap is also the upper bound of the criterion, so both change
together.

- `coral_cover` : a reference maximum above the cover the model reaches: in the
counterfactual runs on the GBR domain the highest relative cover (of the habitable area) is
0.757, from an initial maximum of 0.594, so 0.8 caps almost nothing. The historical LTMP
manta-tow record is not used to set it because its cover is not in the units of the model.
"""
const CRITERIA_VALUE_CAPS = (coral_cover=0.8,)

"""
Caps on the inputs a criterion is computed from, applied before the computation:
criterion => cap.

- `heat_stress` : Depth-adjusted DHW (see `effective_dhw_at_depth`) above the cap are
treated as equal before the projection (see [`weighted_projection`](@ref)), so one extreme
value cannot stretch the scale of the criterion and the projection never exceeds the cap.
The cap is the highest upper bound `heat_stress` can have, see `_heat_stress_bounds`.
"""
const CRITERIA_INPUT_CAPS = (heat_stress=30.0,)

"""
Fixed `(lo, hi)` bounds per criterion name, see [`criteria_bounds`](@ref), or `nothing`.
"""
const OptionalBounds = Union{Nothing,AbstractDict{Symbol,<:Tuple{<:Real,<:Real}}}

"""
    _scenario_params(params::YAXArray, name::AbstractString)::Vector{Float64}

Values of the factor `name` in `params`: the parameters of one scenario, or of several
scenarios (a `scenarios` dimension besides `factors`).
"""
function _scenario_params(params::YAXArray, name::AbstractString)::Vector{Float64}
    return Float64.(vec(collect(params[factors = At(name)])))
end

"""
    _unit_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of a criterion that is in [0, 1] by construction.
"""
_unit_bounds(dom, params::YAXArray)::Tuple{Float64,Float64} = (0.0, 1.0)

"""
    _heat_stress_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `heat_stress`, the projection of the depth-adjusted DHW (see
`weighted_projection`): none to the highest depth-adjusted DHW of the scenarios, at most
`CRITERIA_INPUT_CAPS.heat_stress`.

`heat_stress` is not a DHW but a weighted root mean square of the effective DHW at the depth
of the location (see `effective_dhw_at_depth`) over a window, capped before the projection.
Such an average of values never exceeds the highest of them, so no projection exceeds the
highest capped effective DHW of the data. The bound is that DHW and not the cap itself,
because a bound far above the values the criterion takes (e.g. 30 when the DHW never exceeds
15) would compress it into part of the SPOTIS scale and lower its effective weight. It is
also not a general property of the criterion: it depends on this projection and on the DHW
data.

The effective DHW rises with the surface DHW and falls as `eff_dhw_base` or `eff_dhw_mix`
rises, so the highest value any scenario can have is that of the highest DHW of each
location with the lowest `eff_dhw_base` and `eff_dhw_mix` of `params`. This holds for every
scenario of `params`, whatever its own attenuation factors, assuming DHW and attenuation
factors of 0 or more, and that interventions during a run (e.g. shading) only lower the DHW.

The DHW data depend on the RCP of the domain, so these bounds are for the RCP the domain is
set to, and the bounds of a run are built once per RCP. The DHW considered are those of the
`dhw_scenario` of `params` (no DHW for `dhw_scenario` 0). With no DHW above 0 there is
nothing to scale, so the bound is the cap.
"""
function _heat_stress_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    cap = CRITERIA_INPUT_CAPS.heat_stress
    dhw_ids = filter(>(0), unique(Int64.(_scenario_params(params, "dhw_scenario"))))
    eff_dhw_base = minimum(_scenario_params(params, "eff_dhw_base"))
    eff_dhw_mix = minimum(_scenario_params(params, "eff_dhw_mix"))
    depth = Float64.(dom.loc_data.depth_med)

    highest = maximum(
        (
            maximum(
                effective_dhw_at_depth.(
                    vec(maximum(Float64.(collect(dom.dhw_scens[:, :, i])); dims=1)),
                    depth, eff_dhw_base, eff_dhw_mix
                )
            ) for i in dhw_ids
        );
        init=0.0
    )
    return (0.0, highest > 0.0 ? min(highest, cap) : cap)
end

"""
    _coral_cover_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `coral_cover`: none to the highest value the criterion can take. The criterion is
the cover itself, capped at `CRITERIA_VALUE_CAPS.coral_cover` in the decision matrix, so that is the bound.
"""
function _coral_cover_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    return (0.0, CRITERIA_VALUE_CAPS.coral_cover)
end

"""
    _in_connectivity_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `in_connectivity`, the number of non-zero links into a location (a link from the
location to itself counts) divided by `n_locs - 1`: none to the highest value in the
connectivity data of the domain. This bounds the values of any scenario, as cover can only
remove links, and it can be above 1 if a location receives links from every location and
from itself.
"""
function _in_connectivity_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    conn = dom.conn.data
    n_locs = size(conn, 1)
    n_locs > 1 || return (0.0, 0.0)

    # The normalisation of `custom_indegree_centrality`
    n_sources = n_locs - 1
    return (0.0, maximum(count(!iszero, conn; dims=1)) / n_sources)
end

"""
    _depth_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}

Bounds of `depth`: the depth band of the scenario (`depth_min` to `depth_min + depth_offset`),
which holds all the candidate locations. For several scenarios, the band that holds the
bands of all of them.
"""
function _depth_bounds(dom, params::YAXArray)::Tuple{Float64,Float64}
    depth_min = _scenario_params(params, "depth_min")
    depth_max = depth_min .+ _scenario_params(params, "depth_offset")
    return (minimum(depth_min), maximum(depth_max))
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
they are used for, see [`solve`](@ref).

# Arguments
- `W` : Weights type of the intervention, e.g. `CAqCriteriaWeights`
- `dom` : Domain
- `params` : Parameters of one scenario (a `YAXArray` with a `factors` dimension) or of
    several (also with a `scenarios` dimension). For several scenarios the bounds hold the
    values of all of them, so they are the same for every scenario of a run.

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
    run_criteria_bounds(dom, scens::YAXArray)

Bounds of the criteria of every intervention, built once for all the scenarios `scens`
(`scenarios` x `factors`) and shared by them. `dom` must be set to the RCP of `scens`, as
the heat stress bound depends on its DHW data: a run builds them once per RCP. Only the
guided scenarios whose method uses bounds (see [`use_bounds`](@ref)) count.

# Returns
`nothing` if no scenario needs bounds, else a `NamedTuple` `(CAq, Fog, LvM)` of
[`criteria_bounds`](@ref).
"""
function run_criteria_bounds(dom, scens::YAXArray)
    guided = vec(collect(scens[factors = At("guided")])) .> 0
    method_ids = vec(collect(scens[factors = At("mcda_method")]))
    needs_bounds = [
        g && use_bounds(mcda_methods()[Int64(m)]) for (g, m) in zip(guided, method_ids)
    ]
    any(needs_bounds) || return nothing

    used = scens[scenarios = findall(needs_bounds)]
    return (
        CAq=criteria_bounds(CAqCriteriaWeights, dom, used),
        Fog=criteria_bounds(FogCriteriaWeights, dom, used),
        LvM=criteria_bounds(LvMCriteriaWeights, dom, used)
    )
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
the rule of the bounds or of the cap of the criterion, so it is an error, not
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
