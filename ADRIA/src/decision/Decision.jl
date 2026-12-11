module decision

using Random
using StatsBase
using YAXArrays
using ADRIA:
    component_params,
    DataCube,
    Domain,
    EcoModel,
    effective_dhw_at_depth,
    farthest_point_ordering,
    GBRMPA_ZONE_KEYS,
    n_locations,
    loc_area,
    loc_k_area,
    location_out_spread,
    NO_ZONE_KEY,
    timesteps

using ADRIA:
    DiscreteOrderedUniformDist,
    Factor,
    _factor_spec

using
    Combinatorics,
    DataFrames,
    JMcDM

include("dMCDA.jl")
include("Criteria/DecisionWeights.jl")
include("Criteria/DecisionPreferences.jl")
include("location_selection.jl")
include("strategies/strategies.jl")

export
    # Intervention preferences
    DecisionPreferences,
    # ShdPreferences,
    # Criteria definitions
    Criterion,
    criterion_names,
    criterion_fields,
    # Helper Methods
    decision_matrix,
    filter_criteria,
    update_criteria_values!,
    select_locations,
    unguided_selection,
    decision_frequency,
    weighted_projection,
    identify_within_depth_bounds,
    mcda_methods,
    criteria_bounds,
    CRITERIA_INPUT_CAPS,
    CRITERIA_VALUE_CAPS,
    run_criteria_bounds,
    use_bounds,
    # Strategies
    DECISION_STRATEGY,
    is_reactive,
    is_periodic,
    is_decision_year,
    build_CAq_strategy,
    build_Fog_strategy,
    build_LvM_strategy,
    build_state,
    filter_candidate_locations,
    PeriodicStrategy,
    ReactiveStrategy
end
