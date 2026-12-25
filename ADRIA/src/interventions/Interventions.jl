# "Coral Aquaculture", "Larval Methods", "Fogging", "Shading" and "Marine Cloud Brightening"
# Short names: "CAq", "LvM", "Fog", "Shd" and "MCB"
Base.@kwdef struct Intervention <: EcoModel
    # Intervention Factors
    # Bounds are defined as floats to maintain type stability
    guided::Param = Factor(
        0;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(-1.0, 0.0, 1.0),
        name="Guided",
        description="Intervention effort level: -1 no intervention (counterfactual), 0 unguided, 1 guided (MCDA-driven)."
    )
    mcda_method::Param = Factor(
        1;
        ptype="unordered categorical",
        dist=CategoricalDistribution,
        dist_params=(Tuple(1:Float64(length(decision.mcda_methods())))),
        name="MCDA Method",
        description="Which multi-criteria decision analysis method to use for location selection (only active when `guided` > 0)."
    )
    iv_CAq_N_TA::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 1_000_000.0, 50_000.0),  # increase in steps of 50K
        name="Coral Aquaculture Tabular Acropora",
        description="Number of Tabular Acropora to deploy via coral aquaculture per deployment event."
    )
    iv_CAq_N_CA::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 1_000_000.0, 50_000.0),  # increase in steps of 50K
        name="Coral Aquaculture Corymbose Acropora",
        description="Number of Corymbose Acropora to deploy via coral aquaculture per deployment event."
    )
    iv_CAq_N_CNA::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 1_000_000.0, 50_000.0),  # increase in steps of 50K
        name="Coral Aquaculture Corymbose non-Acropora",
        description="Number of Corymbose non-Acropora to deploy via coral aquaculture per deployment event."
    )
    iv_CAq_N_SM::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 1_000_000.0, 50_000.0),  # increase in steps of 50K
        name="Coral Aquaculture Small Massives",
        description="Number of small massives/encrusting to deploy via coral aquaculture per deployment event."
    )
    iv_CAq_N_LM::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 1_000_000.0, 50_000.0),  # increase in steps of 50K
        name="Coral Aquaculture Large Massives",
        description="Number of large massives/encrusting to deploy via coral aquaculture per deployment event."
    )
    iv_LvM_N_settlers::Param = Factor(
        0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 25_000_000.0, 1_000_000.0),  # increase in steps of 50K
        name="Larval methods settlers",
        description="Number of larval methods settlers added per deployment event."
    )
    iv_CAq_devices_per_m2::Param = Factor(
        0;
        ptype="unordered categorical",
        dist=CategoricalDistribution,
        dist_params=(3, 5, 6, 9),
        name="CAq_devices_per_m2",
        description="Number of coral aquaculture devices per m²."
    )
    min_iv_locations::Param = Factor(
        5;
        ptype="ordered discrete",
        dist=DiscreteUniform,
        dist_params=(5.0, 100.0),
        name="Minimum intervention locations",
        description="Minimum number of locations to perform intervention"
    )
    iv_LvM_min_iv_locations::Param = Factor(
        5;
        ptype="ordered discrete",
        dist=DiscreteUniform,
        dist_params=(1.0, 400.0),
        name="Larval methods minimum intervention locations",
        description="Minimum number of locations to perform the larval methods intervention"
    )
    iv_Fog::Param = Factor(
        0.0;
        ptype="continuous",
        dist=TriangularDist,
        dist_params=(0.0, 0.3, 0.0),
        name="Fogging",
        description="Assumed reduction in bleaching mortality."
    )
    iv_Shd::Param = Factor(
        0.0;
        ptype="continuous",
        dist=TriangularDist,
        dist_params=(0.0, 10.0, 0.0),
        name="Shading",
        description="Reduction in DHWs due to shading."
    )
    iv_CAq_a_adapt::Param = Factor(
        0.0;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 15.0, 0.5),  # increase in steps of 0.5 DHW enhancement
        name="Assisted Adaptation",
        description="Assisted adaptation in terms of DHW resistance."
    )
    iv_CAq_a_adapt_ref::Param = Factor(
        5.0;        # If iv_CAq_a_adapt_ref == 0 uses first year as c_mean reference for entire run
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 15.0, 1.0),
        name="Assisted adaptation reference",
        description="Distance from current year used as reference for assisted adaptation."
    )
    iv_CAq_years::Param = Factor(
        10;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(5.0, 75.0),
        name="Years for Coral Aquaculture",
        description="Number of years to deploy coral aquaculture for."
    )
    iv_Shd_years::Param = Factor(
        10;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(5.0, 75.0),
        name="Years with Shading",
        description="Number of years to apply shading for."
    )
    iv_Fog_years::Param = Factor(
        10;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(5.0, 75.0),
        name="Years with Fogging",
        description="Number of years to fog for."
    )
    plan_horizon::Param = Factor(
        5;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 20.0),
        name="Planning Horizon",
        description="How many years of projected data to take into account when selecting intervention locations (0 only accounts for current deployment year)."
    )
    iv_CAq_deployment_freq::Param = Factor(
        5;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Selection Frequency (Coral Aquaculture)",
        description="Frequency of coral aquaculture deployments (0 deploys once)."
    )
    iv_CAq_revisit_cadence::Param = Factor(
        0;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Revisit Cadence (Coral Aquaculture)",
        description="Minimum number of years before a location can be re-selected for coral aquaculture deployment (0 = no restriction)."
    )
    iv_Fog_deployment_freq::Param = Factor(
        5;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Selection Frequency (Fog)",
        description="Frequency of fogging deployments (0 deploys once)."
    )
    iv_Fog_revisit_cadence::Param = Factor(
        0;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Revisit Cadence (Fog)",
        description="Minimum number of years before a location can be re-selected for fog deployment (0 = no restriction)."
    )
    iv_Shd_deployment_freq::Param = Factor(
        1;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Deployment Frequency (Shading)",
        description="Frequency of shading deployments."
    )
    iv_LvM_deployment_freq::Param = Factor(
        1;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Deployment Frequency (Larval Methods)",
        description="Frequency of larval methods deployments."
    )
    iv_LvM_revisit_cadence::Param = Factor(
        0;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 15.0),
        name="Revisit Cadence (Larval Methods)",
        description="Minimum number of years before a location can be re-selected for larval methods deployment (0 = no restriction)."
    )
    iv_CAq_year_start::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 25.0),
        name="Coral Aquaculture Start Year",
        description="Start coral aquaculture deployments after this number of years has elapsed."
    )
    iv_Shd_year_start::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(2.0, 25.0),
        name="Shading Start Year",
        description="Start of shading deployments after this number of years has elapsed."
    )
    iv_Fog_year_start::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(2.0, 25.0),
        name="Fogging Start Year",
        description="Start of fogging deployments after this number of years has elapsed."
    )
    iv_LvM_year_start::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 25.0),
        name="Larval Methods Start Year",
        description="Start larval methods deployments after this number of years has elapsed."
    )
    iv_LvM_years::Param = Factor(
        10;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(5.0, 75.0),
        name="Years to deploy larval methods",
        description="Number of years to deploy larval methods."
    )
    iv_MCB_albedo::Param = Factor(
        0.0;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(0.0, 0.0),
        name="MCB Albedo",
        description="Albedo level to use from 5D DHW dataset."
    )
    iv_MCB_duration::Param = Factor(
        0.0;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(0.0, 0.0),
        name="MCB Duration",
        description="Duration level (yearly days) to use from 5D DHW dataset."
    )
    iv_MCB_deployment_freq::Param = Factor(
        1;
        ptype="ordered discrete",
        dist=DiscreteUniform,
        dist_params=(1.0, 50.0),
        name="MCB Deployment Frequency",
        description="Frequency of MCB deployment in years (e.g. 1 is every year, 2 is every 2nd year)."
    )

    # Intervention strategy parameters
    iv_CAq_strategy::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(1.0, 2.0),
        name="Coral Aquaculture Strategy Type",
        description="Deployment strategy: 1=Periodic (time-based), 2=Reactive (condition-based); 0 is off"
    )
    iv_Fog_strategy::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(1.0, 2.0),
        name="Fog Strategy Type",
        description="Deployment strategy: 1=Periodic (time-based), 2=Reactive (condition-based); 0 is off"
    )
    iv_LvM_strategy::Param = Factor(
        2;
        ptype="ordered categorical",
        dist=CategoricalDistribution,
        dist_params=(1.0, 2.0),
        name="Larval Methods Strategy Type",
        description="Deployment strategy: 1=Periodic (time-based), 2=Reactive (condition-based); 0 is off"
    )
    reactive_absolute_threshold::Param = Factor(
        0.95;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.2, 0.95, 0.05),
        name="Cover Absolute Threshold",
        description="Deploy when coral cover falls below this proportion (for reactive strategy)"
    )
    reactive_loss_threshold::Param = Factor(
        0.30;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.1, 0.50, 0.05),
        name="Cover Loss Threshold",
        description="Deploy when proportional cover loss exceeds this value (for reactive strategy)"
    )
    reactive_min_cover_remaining::Param = Factor(
        0.05;
        ptype="ordered discrete",
        dist=DiscreteOrderedUniformDist,
        dist_params=(0.0, 0.15, 0.025),
        name="Minimum Viable Cover",
        description="Do not deploy to locations with less than this cover proportion (for reactive strategy)"
    )
    reactive_response_delay::Param = Factor(
        1.0;
        ptype="ordered categorical",
        dist=DiscreteUniform,
        dist_params=(0.0, 5.0),
        name="Response Delay",
        description="Timesteps to wait after trigger before deployment (for reactive strategy)"
    )
end

function interventions()
    return [:caq, :fog, :lvm]
end

function year_start_factors(dom::Domain)::DataFrame
    ms = model_spec(dom)
    return ms[occursin.(Ref("year_start"), string.(ms.fieldname)), :]
end

"""
    _gbrmpa_zone_scores(
        domain::Domain, pref::decision.DecisionPreferences
    )::Vector{Float64}

Score of every location for the `gbrmpa_zone` criterion. Domains without a `GBRMPA_zones`
column (e.g. cluster-scale domains) score all zero, so the criterion is ignored, with a
warning (once) if it has a weight.

# Arguments
- `domain` : Domain with the zone of each location (`loc_data.GBRMPA_zones`) and the score of
    each zone (`sim_constants.zone_scores`)
- `pref` : Decision preferences of the intervention, to read the weight of `gbrmpa_zone`

# Returns
Score in [0, 1] of each location of `domain`.
"""
function _gbrmpa_zone_scores(
    domain::Domain, pref::decision.DecisionPreferences
)::Vector{Float64}
    if !hasproperty(domain.loc_data, :GBRMPA_zones)
        zone_weight = pref.weights[findfirst(==(:gbrmpa_zone), pref.names)]
        if zone_weight > decision.ZERO_WEIGHT_TOL
            @warn "Domain has no `GBRMPA_zones` column in `loc_data`, \
                the `gbrmpa_zone` criterion is ignored" maxlog = 1
        end

        return zeros(length(domain.loc_ids))
    end

    return decision.gbrmpa_zone_scores(
        domain.loc_data.GBRMPA_zones, domain.sim_constants.zone_scores
    )
end

function setup_guided_intervention(
    domain::Domain,
    param_set::YAXArray,
    depth_criteria::BitVector,
    weights_type::Type{<:decision.DecisionWeights},
    target_locs::Vector{String},
    is_intervention::Bool,
    build_strategy::Function;
    spread_cache::Union{Nothing,Dict{BitVector,Vector{Float64}}}=nothing
)
    # Remove locations that cannot support corals or are out of depth bounds
    # from consideration
    valid_locs_mask =
        (location_k(domain) .> 0.0) .& depth_criteria .& (domain.loc_ids .∈ [target_locs])

    pref = DecisionPreferences(weights_type, domain, param_set)

    # No locations meet the criteria (e.g. depth bounds exclude all candidates for this
    # scenario/year) - skip deployment rather than build an empty decision matrix
    if !any(valid_locs_mask)
        return pref, nothing, nothing
    end

    # Calculate cluster diversity, geographical isolation and geographical spread scores
    diversity_scores = decision.cluster_diversity(domain.loc_data.cluster_id)
    isolation_scores = decision.geographical_isolation(domain.loc_data.mean_to_neighbor)

    # Spread is ranked over the valid locations only. The ranking is quadratic in the
    # number of locations, so it is skipped when the criterion has no weight.
    spread_weight = pref.weights[findfirst(==(:geographical_spread), pref.names)]
    spread_scores = if spread_weight > 0.0
        # The scores depend only on the valid locations, which are often the same for all
        # interventions of a scenario, so they are computed once per scenario if a cache is given
        get!(
            () -> decision.geographical_spread(
                centroids(domain.loc_data[valid_locs_mask, :])
            ),
            isnothing(spread_cache) ? Dict{BitVector,Vector{Float64}}() : spread_cache,
            copy(valid_locs_mask)
        )
    else
        zeros(count(valid_locs_mask))
    end

    zone_scores = _gbrmpa_zone_scores(domain, pref)

    decision_mat = decision_matrix(
        domain.loc_ids[valid_locs_mask],
        pref.names;
        value_caps=domain.sim_constants.criteria_value_caps,
        depth=domain.loc_data.depth_med[valid_locs_mask],
        out_spread=location_out_spread(domain)[valid_locs_mask],
        cluster_diversity=diversity_scores[valid_locs_mask],
        geographical_isolation=isolation_scores[valid_locs_mask],
        geographical_spread=spread_scores,
        gbrmpa_zone=zone_scores[valid_locs_mask]
    )
    strategy =
        is_intervention ?
        build_strategy(
            param_set, domain, domain.loc_ids[valid_locs_mask]
        ) :
        nothing
    return pref, decision_mat, strategy
end
