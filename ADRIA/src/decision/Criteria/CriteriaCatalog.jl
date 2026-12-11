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
and its default weight (`val`), range (`dist_params`) and `direction`. An intervention only
overrides `val`, `dist_params` and `direction`.

`direction` is the function that picks the preferred value: `maximum` prefers higher values
of the criterion, `minimum` prefers lower ones.

`bounds` is `nothing` or the function `(dom, params) -> (lo, hi)` that gives the fixed
bounds of the values of the criterion, for a domain and the parameters of a scenario. They
are used by methods that scale each criterion by the same bounds in every decision matrix
(see [`criteria_bounds`](@ref)).
"""
const CRITERIA_CATALOG = Dict{Symbol,NamedTuple}(
    :heat_stress => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=minimum,
        bounds=_heat_stress_bounds,
        name="Heat Stress",
        description="Importance of heat stress when selecting locations."
    ),
    :in_connectivity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_in_connectivity_bounds,
        name="Incoming Connectivity",
        description="Importance of incoming connectivity (i.e., receiving larvae from other locations)."
    ),
    :out_connectivity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_unit_bounds,
        name="Outgoing Connectivity",
        description="Importance of outgoing connectivity (i.e., providing larvae to other locations)."
    ),
    :out_spread => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_unit_bounds,
        name="Outgoing Spread",
        description="Importance of how far larvae spread from a location through the connectivity network, ignoring self links and coral cover."
    ),
    :depth => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_depth_bounds,
        name="Depth",
        description="Importance of depth when selecting locations."
    ),
    :coral_cover => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=minimum,
        bounds=_coral_cover_bounds,
        name="Coral Cover",
        description="Importance of coral cover (lower cover means more available space)."
    ),
    :juvenile_abundance => (
        val=0.5,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=minimum,
        bounds=_unit_bounds,
        name="Juvenile Abundance",
        description="Importance of juvenile coral abundance (cover of juvenile size classes relative to habitable area), rank-transformed among candidate locations. By default locations with fewer juveniles are preferred (recovery is lagging) and those with more are avoided (natural recovery is under way). Use direction=maximum to prefer juvenile-rich locations instead."
    ),
    :cluster_diversity => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_unit_bounds,
        name="Cluster Diversity",
        description="Importance of selecting locations from clusters that are under-represented."
    ),
    :geographical_isolation => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=minimum,
        bounds=_unit_bounds,
        name="Geographical Isolation",
        description="Importance of how isolated a location is (its mean distance to its nearest neighbors)."
    ),
    :geographical_spread => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_unit_bounds,
        name="Geographical Spread",
        description="Importance of geographically spreading the selected locations: locations are ranked by Farthest Point Sampling, so the highest ranked ones cover the domain evenly."
    ),
    :gbrmpa_zone => (
        val=1.0,
        ptype="continuous",
        dist=Uniform,
        dist_params=(0.0, 1.0),
        direction=maximum,
        bounds=_unit_bounds,
        name="GBRMPA Zone",
        description="Importance of the GBRMPA zone of a location, scored by zone (see `set_gbrmpa_zone_scores!`)."
    )
)

"""
    Criterion(name::Symbol; kwargs...)::Criterion

Criterion `name` as defined in `CRITERIA_CATALOG`, with `val`, `dist_params` or `direction`
(and any other [`Factor`](@ref) keyword except `name` and `description`) overridden by
`kwargs`.

# Arguments
- `name` : Criterion to build. Must be a key of `CRITERIA_CATALOG`.
- `kwargs` : Overrides of the catalog spec, e.g. `val`, `dist_params`, `direction`.
    `name` and `description` are not accepted, as they are set in the catalog.

# Returns
The `Criterion`, with its factor spec validated.

# Throws
`ArgumentError` if `name` is not in `CRITERIA_CATALOG`, or if `kwargs` contains `name` or
`description`.

# Example
```julia
Criterion(:heat_stress)  # catalog defaults
Criterion(:heat_stress; val=0.9, dist_params=(0.8, 1.0))
```
"""
function Criterion(name::Symbol; kwargs...)::Criterion
    haskey(CRITERIA_CATALOG, name) || throw(
        ArgumentError("Unknown criterion `$name`. Define it in `CRITERIA_CATALOG` first.")
    )
    overrides = NamedTuple(kwargs)
    for k in (:name, :description)
        haskey(overrides, k) && throw(
            ArgumentError(
                "`$k` of `$name` is set in `CRITERIA_CATALOG`, not per intervention"
            )
        )
    end

    spec = merge(CRITERIA_CATALOG[name], overrides)
    _factor_spec(  # throws here, not later, if the factor spec is incomplete
        spec.val; (k => v for (k, v) in pairs(spec) if k ∉ (:val, :bounds))...
    )
    return Criterion(name, spec)
end
