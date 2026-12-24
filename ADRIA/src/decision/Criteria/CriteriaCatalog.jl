"""
    Criterion

Specification of one decision criterion of an intervention: its bare `name` (e.g.
`:heat_stress`) and the factor spec of its weight. Build one with
[`Criterion`](@ref)`(name; kwargs...)`.
"""
struct Criterion
    name::Symbol
    spec::NamedTuple
end

"""
Definition of each known criterion: the label and description it has in every intervention,
and its default weight (`val`) and range (`dist_params`). An intervention only overrides `val`
(and `dist_params`, if it needs a narrower range).

Weights are signed. The sign sets the direction of the criterion (a positive weight prefers
higher values of the criterion, a negative weight prefers lower values, and 0 disables it) and
the magnitude is its importance. Every criterion has the range `(-1.0, 1.0)`, so a scan can
prefer either more or less of any criterion, not only more or none. `val` carries the default
direction: it is negative for a criterion that prefers lower values by default (e.g.,
`heat_stress`) and positive for one that prefers higher values (e.g., `depth`). The factor
built from a [`Criterion`](@ref) has a `direction` (`maximum` or `minimum`) that is derived from
the sign of `val`.

`bounds` is `nothing` or the function `(dom, params) -> (lo, hi)` that gives the fixed
bounds of the values of the criterion, for a domain and the parameters of a scenario. They
are used by methods that scale each criterion by the same bounds in every decision matrix
(see [`criteria_bounds`](@ref)).
"""
const CRITERIA_CATALOG = Dict{Symbol,NamedTuple}(
    :heat_stress => (
        val=-1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_heat_stress_bounds,
        name="Heat Stress",
        description="Importance of projected heat stress (DHW adjusted for depth) when selecting locations. Positive weights prefer locations with higher projected heat stress, negative weights prefer locations with lower projected heat stress."
    ),
    :in_connectivity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_in_connectivity_bounds,
        name="Incoming Connectivity",
        description="Importance of incoming connectivity (i.e., receiving larvae from other locations). Positive weights prefer locations with more incoming connectivity, negative weights prefer locations with less."
    ),
    :out_connectivity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Outgoing Connectivity",
        description="Importance of outgoing connectivity (i.e., providing larvae to other locations). Positive weights prefer locations with more outgoing connectivity, negative weights prefer locations with less."
    ),
    :out_spread => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Outgoing Spread",
        description="Importance of how far larvae spread from a location through the connectivity network, ignoring self links and coral cover. Positive weights prefer locations from which larvae spread further, negative weights prefer locations from which they spread less far."
    ),
    :depth => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_depth_bounds,
        name="Depth",
        description="Importance of the median depth (m) of a location. Positive weights prefer deeper locations, negative weights prefer shallower locations."
    ),
    :coral_cover => (
        val=-1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_coral_cover_bounds,
        name="Coral Cover",
        description="Importance of the current coral cover of a location. Positive weights prefer locations with higher coral cover (less available space), negative weights prefer locations with lower coral cover (more available space)."
    ),
    :juvenile_share => (
        val=-0.5,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Juvenile Share",
        description="Importance of the share of coral cover that is juvenile, J / (J + A), rank-transformed among candidate locations (locations below a minimum total cover are given a neutral value). Positive weights prefer locations with a higher juvenile share, negative weights prefer locations with a lower juvenile share."
    ),
    :cluster_diversity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Cluster Diversity",
        description="Importance of selecting locations from clusters that are under-represented. Positive weights prefer locations in more under-represented clusters, negative weights prefer locations in less under-represented clusters."
    ),
    :geographical_isolation => (
        val=-1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Geographical Isolation",
        description="Importance of how isolated a location is (its mean distance to its nearest neighbors, scaled so that 1 is the most isolated). Positive weights prefer more isolated locations, negative weights prefer less isolated locations."
    ),
    :geographical_spread => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="Geographical Spread",
        description="Importance of geographically spreading the selected locations: locations are ranked by Farthest Point Sampling, so the highest ranked ones cover the domain evenly. Positive weights prefer locations with a higher Farthest Point Sampling rank (a more even spread), negative weights prefer those with a lower rank."
    ),
    :gbrmpa_zone => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(-1.0, 1.0),
        bounds=_unit_bounds,
        name="GBRMPA Zone",
        description="Importance of the GBRMPA zone of a location, scored by zone (see `set_gbrmpa_zone_scores!`). Positive weights prefer locations in higher-scored zones, negative weights prefer locations in lower-scored zones."
    )
)

"""
    default_direction(val::Real, dist_params::Tuple)::Function

Preferred direction of a criterion by default, from the sign of its default weight `val`:
`minimum` (prefers lower values) if negative, otherwise `maximum`. A `val` of 0 has no effect
whichever direction it takes, so the direction is then that of the range `dist_params` (`maximum` if it is symmetric).
"""
function default_direction(val::Real, dist_params::Tuple)::Function
    val != 0 && return val < 0 ? minimum : maximum
    return dist_params[1] + dist_params[2] < 0 ? minimum : maximum
end

"""
    Criterion(name::Symbol; kwargs...)::Criterion

Criterion `name` as defined in `CRITERIA_CATALOG`, with `val` or `dist_params` (and any other
[`Factor`](@ref) keyword except `name`, `description` and `direction`) overridden by `kwargs`.
Its `direction` is derived from the sign of `val`, see [`default_direction`](@ref).

# Arguments
- `name` : Criterion to build. Must be a key of `CRITERIA_CATALOG`.
- `kwargs` : Overrides of the catalog spec, e.g. `val`, `dist_params`. These are signed, the
    sign being the preferred direction. `name` and `description` are not accepted, as they
    are set in the catalog, nor is `direction`, which is the sign of `val`.

# Returns
The `Criterion`, with its factor spec validated.

# Throws
`ArgumentError` if `name` is not in `CRITERIA_CATALOG`, or if `kwargs` contains `name`,
`description`.

# Example
```julia
Criterion(:heat_stress)  # catalog defaults
Criterion(:heat_stress; val=-0.9, dist_params=(-1.0, -0.8))  # prefers lower heat stress
```
"""
function Criterion(name::Symbol; kwargs...)::Criterion
    haskey(CRITERIA_CATALOG, name) || throw(
        ArgumentError("Unknown criterion `$name`. Define it in `CRITERIA_CATALOG` first.")
    )
    overrides = NamedTuple(kwargs)
    for k in (:name, :description, :direction)
        haskey(overrides, k) && throw(
            ArgumentError(
                "`$k` of `$name` is set in `CRITERIA_CATALOG`, not per intervention"
            )
        )
    end

    spec = merge(CRITERIA_CATALOG[name], overrides)
    spec = merge(spec, (direction=default_direction(spec.val, spec.dist_params),))
    _factor_spec(  # throws here, not later, if the factor spec is incomplete
        spec.val; (k => v for (k, v) in pairs(spec) if k ∉ (:val, :bounds))...
    )
    return Criterion(name, spec)
end
