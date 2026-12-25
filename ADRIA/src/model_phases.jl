"""
Stream of the random (unguided) site selection. The generator for one selection is
`stream_rng(rng_seed, STREAM_SELECTION, tstep, procedure, share)`, where `procedure` is one
of `SELECTION_FOG`, `SELECTION_LVM` or `SELECTION_CAQ` and `share` is the index of the
target-location share being filled (0 for fog, which has none).

Every draw is a pure function of `(rng_seed, stream, indices)`. The id is derived from the
name `:selection`, so renaming the stream, like changing the key layout, changes all
results.
"""
const STREAM_SELECTION = core_stream_id(:selection)

"Second index of `STREAM_SELECTION` for the fogging site selection."
const SELECTION_FOG = 1

"Second index of `STREAM_SELECTION` for the LvM site selection."
const SELECTION_LVM = 2

"Second index of `STREAM_SELECTION` for the coral aquaculture (CAq) site selection."
const SELECTION_CAQ = 3

"""
    _any_overgrown(C_cover_t, idxs, areas)::Bool

Whether the total cover (summed over groups and size classes) of any location in `idxs`
exceeds its habitable area in `areas` (aligned with `idxs`). Allocation-free.
"""
function _any_overgrown(C_cover_t, idxs, areas)::Bool
    @inbounds for (k, loc) in enumerate(idxs)
        total = 0.0
        for j in axes(C_cover_t, 2), i in axes(C_cover_t, 1)
            total += C_cover_t[i, j, loc]
        end
        # Summation order differs from `loc_coral_cover`, so only gate on a clear margin;
        # the caller repeats the exact check when this returns true
        total > areas[k] * (1.0 - 1e-9) && return true
    end

    return false
end

"""
    _grow_corals!(C_cover, C_cover_t, recruitment, gs, tstep)

Growth phase of a timestep: take the cover of `tstep - 1` into `C_cover_t` (absolute area),
add the recruits settled last step, set the cover-dependent growth constraints per location,
run CoralBlox for each habitable location, constrain cover that outgrows the habitable
area, and write the result back as relative cover into `C_cover_t` and `C_cover[tstep]`.
`gs` holds the per-scenario growth state built before the time loop (arrays are mutated
in place, nothing is rebound).
"""
function _grow_corals!(C_cover, C_cover_t, recruitment, gs, tstep::Int64)
    (;
        # Habitable locations and their areas
        habitable_locs, habitable_loc_idxs, habitable_loc_areas, habitable_loc_areas′,
        vec_abs_k,

        # Carrying capacity (maximum projected cover)
        habitable_max_projected_cover, cache_habitable_max_projected_cover,

        # Recruitment scratch space
        _recruitment_col_sum_2d, _recruitment_col_sum,

        # Growth-constraint masks and caches
        agg_cover_above_threshold_mask, growth_threshold_mask_cache, cover_threshold_mask,
        relative_habitable_cover_cache, growth_constraints, net_growth_rates,
        loc_cover_buffer,

        # Cover thresholds for the growth transition
        cover_transition_lb, cover_transition_ub,

        # Calibration groups (per-location masks and indices) and their scaled rates
        cb_calib_group_masks, n_cb_calib_groups, loc_cb_calib_group_idxs, biogrp_lin_ext,
        biogrp_survival, _le_cache,

        # Growth acceleration curve parameters
        growth_acc_height, growth_acc_midpoint, growth_acc_steepness,

        # Functional group definitions
        functional_groups
    ) = gs

    # Convert cover to absolute values to use within CoralBlox model
    @views C_cover_t[:, :, habitable_loc_idxs] .=
        C_cover[tstep - 1, :, :, habitable_loc_idxs] .* habitable_loc_areas′

    # To prevent overgrowth when adding recruitment to C_cover_t, set a threshold above
    # which recruits are either set to zero or rescaled.
    constrain_recruitment!(
        recruitment, agg_cover_above_threshold_mask, C_cover_t, habitable_loc_areas
    )

    # Settlers from t-1 grow into observable sizes.
    @views C_cover_t[:, 1, habitable_loc_idxs] .+= recruitment

    sum!(_recruitment_col_sum_2d, recruitment)
    habitable_max_projected_cover .=
        cache_habitable_max_projected_cover .+ _recruitment_col_sum

    # Reduce the whole (contiguous) array: summing a view with an index vector associates
    # the terms differently and changes results at the level of rounding error
    sum!(reshape(loc_cover_buffer, 1, 1, :), C_cover_t)
    @views relative_habitable_cover_cache[habitable_loc_idxs] .=
        loc_cover_buffer[habitable_loc_idxs] ./ vec_abs_k[habitable_loc_idxs]

    # Growth constrains need to be calculated seperately for differen growth rates
    growth_threshold_mask_cache .=
        relative_habitable_cover_cache .>= cover_transition_ub
    for idx = 1:n_cb_calib_groups
        cover_threshold_mask .=
            @view(cb_calib_group_masks[:, idx]) .&& growth_threshold_mask_cache

        # Only apply linear_extension_scale_factors to locations with high cover
        @views growth_constraints[cover_threshold_mask] .= linear_extension_scale_factors(
            C_cover_t[:, :, cover_threshold_mask],
            vec_abs_k[cover_threshold_mask],
            biogrp_lin_ext[:, :, idx],
            _le_cache,
            habitable_max_projected_cover[cover_threshold_mask]
        )
    end

    # When cover is between cover_transition_lb and cover_transition_ub use a weighted mean
    @. growth_threshold_mask_cache = (
        cover_transition_lb <= relative_habitable_cover_cache <
        cover_transition_ub
    )
    if any(growth_threshold_mask_cache)
        for idx = 1:n_cb_calib_groups
            cover_threshold_mask .=
                growth_threshold_mask_cache .&& @view(cb_calib_group_masks[:, idx])
            transition_scale =
                (
                    relative_habitable_cover_cache[cover_threshold_mask] .-
                    cover_transition_lb
                ) ./ (cover_transition_ub - cover_transition_lb)
            growth_constraints[cover_threshold_mask] .=
                (
                    transition_scale .*
                    linear_extension_scale_factors(
                        C_cover_t[:, :, cover_threshold_mask],
                        vec_abs_k[cover_threshold_mask],
                        biogrp_lin_ext[:, :, idx],
                        _le_cache,
                        habitable_max_projected_cover[cover_threshold_mask]
                    )
                ) .+
                (
                    (1 .- transition_scale) .*
                    growth_acceleration.(
                        growth_acc_height[idx],
                        growth_acc_midpoint[idx],
                        growth_acc_steepness[idx],
                        relative_habitable_cover_cache[cover_threshold_mask]
                    )
                )
        end
    end
    growth_threshold_mask_cache .=
        relative_habitable_cover_cache .< cover_transition_lb
    @views for idx = 1:n_cb_calib_groups
        cover_threshold_mask .=
            growth_threshold_mask_cache .&& cb_calib_group_masks[:, idx]
        growth_constraints[cover_threshold_mask] .= growth_acceleration.(
            growth_acc_height[idx],
            growth_acc_midpoint[idx],
            growth_acc_steepness[idx],
            relative_habitable_cover_cache[cover_threshold_mask]
        )
    end

    @inbounds for i in habitable_loc_idxs
        cb_idx::Int64 = loc_cb_calib_group_idxs[i]
        net_growth_rates[:, :, i] .=
            @view(biogrp_lin_ext[:, :, cb_idx]) .*
            growth_constraints[i]

        timestep!(
            functional_groups[i],
            @view(recruitment[:, i]),
            @view(net_growth_rates[:, :, i]),
            @view(biogrp_survival[:, :, cb_idx])
        )

        # Write to the cover matrix
        coral_cover(functional_groups[i], @view(C_cover_t[:, :, i]))
    end

    # Check if size classes are inappropriately out-growing habitable area
    if _any_overgrown(C_cover_t, habitable_loc_idxs, habitable_loc_areas)
        # Cheap gate passed: repeat the exact check before acting
        if any(loc_coral_cover(C_cover_t)[habitable_locs] .> habitable_loc_areas)
            @warn "Cover outgrowing habitable area at tstep $tstep. Constraining."
            outgrowing_locs_mask =
                loc_coral_cover(C_cover_t)[habitable_locs] .> habitable_loc_areas
            C_cover_t[:, :, outgrowing_locs_mask] .*=
                reshape(
                    vec_abs_k[outgrowing_locs_mask] ./
                    loc_coral_cover(C_cover_t)[outgrowing_locs_mask],
                    (1, 1, count(outgrowing_locs_mask))
                ) .* 0.999
        end
    end

    # Convert C_cover_t to relative values after CoralBlox was run
    @views C_cover_t[:, :, habitable_loc_idxs] .=
        C_cover_t[:, :, habitable_loc_idxs] ./ habitable_loc_areas′
    @views C_cover[tstep, :, :, habitable_loc_idxs] .= C_cover_t[:, :, habitable_loc_idxs]

    return nothing
end

"""
    _adapt_and_log!(
        C_cover, c_mean_t, net_growth_rates, c_mean_tol_ceil, dhw_tol_mean_log, cover_log,
        _permuted_buf, log_dhw_tols, log_cover, tstep, tf
    )

Natural adaptation of the thermal tolerance means `c_mean_t` (cover is not changed), then
the optional per-timestep tolerance and cover logs.
"""
function _adapt_and_log!(
    C_cover, c_mean_t, net_growth_rates, c_mean_tol_ceil, dhw_tol_mean_log, cover_log,
    _permuted_buf, log_dhw_tols::Bool, log_cover::Bool, tstep::Int64, tf::Int64
)
    # Natural adaptation (doesn't change C_cover_t)
    if tstep <= tf
        adjust_DHW_distribution!(
            @view(C_cover[tstep - 1, :, :, :]), c_mean_t, net_growth_rates,
            c_mean_tol_ceil
        )

        if log_dhw_tols
            # Log dhw tolerances if requested
            permutedims!(_permuted_buf, c_mean_t, (2, 1, 3))
            dhw_tol_mean_log[tstep, :, :] .= reshape(
                _permuted_buf, size(dhw_tol_mean_log)[2:3]
            )
        end

        if log_cover
            permutedims!(_permuted_buf, @view(C_cover[tstep, :, :, :]), (2, 1, 3))
            cover_log[tstep, :, :] .= reshape(_permuted_buf, size(cover_log)[2:3])
        end
    end

    return nothing
end

"""
    _reproduce!(recruitment, C_cover_t, c_mean_t, rs, rng_seed, tstep, apply_allee_effect)

Reproduction phase: snapshot the juvenile tolerance (before coral aquaculture changes it),
compute fecundity scope and its proportions per location, the leftover space, and the
settlers (`settler_cover`, the only random draws of this phase, keyed by `rng_seed` and
`tstep`) as the new `recruitment` (relative to the location area). `leftover_space_m²` is
reduced by the settlers. `rs` holds the per-scenario buffers and constants built before
the time loop.
"""
function _reproduce!(
    recruitment, C_cover_t, c_mean_t, rs, rng_seed::UInt64, tstep::Int64,
    apply_allee_effect::Bool
)
    (;
        # Locations and areas
        n_locs, habitable_loc_idxs, habitable_areas, vec_abs_k, _loc_coral_cover,

        # Fecundity and settlement
        fec_scope, fecundity_per_m², prop_fecundity, potential_settlers,
        basal_area_per_settler, conn, sim_params,

        # Space and recruitment scratch space
        leftover_space_m², _recruitment_col_sum_2d, _recruitment_col_sum,

        # Heat tolerance snapshot taken before coral aquaculture
        c_mean_pre_CAq
    ) = rs

    # Snapshot juvenile tolerance after natural adaptation, before coral aquaculture modifies it.
    # This is the correct baseline for a_adapt enhancement: using the post-coral-aquaculture state
    # here would cause the enhancement to compound each deployment year.
    c_mean_pre_CAq .= @view(c_mean_t[:, JUVENILE_SIZE_CLASS, :])

    # Reproduction
    # Calculates scope for coral fedundity for each size class and at each location
    fecundity_scope!(
        fec_scope, fecundity_per_m², C_cover_t, habitable_areas;
        apply_allee_effect=apply_allee_effect
    )

    @views for l = 1:n_locs
        s = sum(fec_scope[:, l])
        if s > 0.0
            prop_fecundity[:, l] .= fec_scope[:, l] ./ s
        else
            prop_fecundity[:, l] .= 0.0
        end
    end

    sum!(reshape(_loc_coral_cover, 1, 1, :), C_cover_t)
    leftover_space_m² .= max.(1.0 .- _loc_coral_cover, 0.0) .* vec_abs_k

    # Reset potential settlers to zero
    potential_settlers .= 0.0
    recruitment .= 0.0

    # habitable_areas_view = @view habitable_areas[:, habitable_locs]

    # Recruitment represents additional cover, relative to total location area
    # Recruitment/settlement occurs after the full moon in October/November
    @views recruitment[:, habitable_loc_idxs] .=
        settler_cover(
            fec_scope,
            conn,
            leftover_space_m²,
            sim_params.max_settler_density,
            sim_params.max_larval_density,
            basal_area_per_settler,
            potential_settlers;
            rng_seed=rng_seed,
            tstep=tstep
        )[
            :, habitable_loc_idxs
        ] ./ habitable_areas[:, habitable_loc_idxs]

    # Reset fecundity scope before next run
    fec_scope .= 0.0

    sum!(_recruitment_col_sum_2d, recruitment)
    leftover_space_m² .-= _recruitment_col_sum .* vec_abs_k

    return nothing
end

"""
    _apply_shading!(
        dhw_t, YShd, dhw_scen, Shd_locs_mask, Shd_decision_years, apply_Shd, Shd, tstep
    )

Take the DHW of `tstep` into `dhw_t` and, in shading years, reduce it at the shaded
locations (logged in `YShd`). This is the surface DHW used by everything that follows.
"""
function _apply_shading!(
    dhw_t, YShd, dhw_scen, Shd_locs_mask, Shd_decision_years, apply_Shd::Bool,
    Shd::Float64, tstep::Int64
)
    # Shading
    # Apply regional cooling effect before selecting locations for coral aquaculture
    dhw_t .= @view(dhw_scen[tstep, :])  # subset of DHW for given timestep
    if apply_Shd && Shd_decision_years[tstep]
        YShd[tstep, :] .= Shd

        # Apply reduction in DHW due to shading
        dhw_t[Shd_locs_mask] .= max.(0.0, dhw_t[Shd_locs_mask] .- Shd)
    end

    return nothing
end

"""
    _update_guided_state!(
        dhw_projection::Vector{Float64},
        current_loc_cover::Vector{Float64},
        dhw_p::AbstractMatrix{<:Real},
        dhw_scen::AbstractMatrix{<:Real},
        dhw_t::Vector{Float64},
        area_weighted_conn::AbstractMatrix{<:Union{Float32,Float64}},
        _loc_coral_cover::Vector{Float64},
        conn_cache::AbstractMatrix{Float64},
        C_cover_t::AbstractArray{<:Real,3},
        plan_horizon::Int64,
        tf::Int64,
        tstep::Int64,
        depth_med::AbstractVector{<:Real},
        eff_dhw_base::Float64,
        eff_dhw_mix::Float64,
        heat_stress_cap::Float64
    )::Tuple{Vector{Float64},Vector{Float64}}

Guided scenarios only. Update, in place, the projected DHW (with the shaded DHW of this
step, converted to the effective DHW at the depth of each location), and the current
location cover used by the location selection.

# Arguments
- `dhw_projection` : Projected DHW of each location. Overwritten.
- `current_loc_cover` : Total coral cover of each location. Overwritten.
- `dhw_p` : Scratch copy of the DHW (timesteps x locations), overwritten with `dhw_scen`
    and the DHW of this step.
- `dhw_scen` : DHW of the scenario (timesteps x locations).
- `dhw_t` : DHW of this timestep for each location, after shading.
- `area_weighted_conn` : Connectivity weighted by the area of the locations.
- `_loc_coral_cover` : Coral cover of each location, used to weight the connectivity.
- `conn_cache` : Cache for the connectivity calculation, same size as `area_weighted_conn`.
- `C_cover_t` : Coral cover (groups x sizes x locations).
- `plan_horizon` : Number of timesteps to look ahead when projecting the DHW.
- `tf` : Last timestep of the simulation, which cuts the projection window.
- `tstep` : Current timestep.
- `depth_med` : Median depth (m) of each location.
- `eff_dhw_base`, `eff_dhw_mix` : Factors of the depth attenuation of the DHW (see
    `effective_dhw_at_depth`).
- `heat_stress_cap` : Cap of the DHW before the projection, `SimConstants.criteria_input_caps[:heat_stress]`.
- `need_out_conn` : If `false`, the outgoing connectivity is not computed and is returned as zeros.

# Returns
The in and out connectivity strengths of the locations, for the decision matrices.
"""
function _update_guided_state!(
    dhw_projection::Vector{Float64},
    current_loc_cover::Vector{Float64},
    dhw_p::AbstractMatrix{<:Real},
    dhw_scen::AbstractMatrix{<:Real},
    dhw_t::Vector{Float64},
    area_weighted_conn::AbstractMatrix{<:Union{Float32,Float64}},
    _loc_coral_cover::Vector{Float64},
    conn_cache::AbstractMatrix{Float64},
    C_cover_t::AbstractArray{<:Real,3},
    plan_horizon::Int64,
    tf::Int64,
    tstep::Int64,
    depth_med::AbstractVector{<:Real},
    eff_dhw_base::Float64,
    eff_dhw_mix::Float64,
    heat_stress_cap::Float64,
    need_out_conn::Bool
)::Tuple{Vector{Float64},Vector{Float64}}
    # Use modified projected DHW (may have been affected by shading)
    # Only the planning window (`tstep:min(tstep + plan_horizon, tf)`) is read downstream
    plan_rows = tstep:min(tstep + plan_horizon, tf)
    @views dhw_p[plan_rows, :] .= dhw_scen[plan_rows, :]
    dhw_p[tstep, :] .= dhw_t
    dhw_projection .= weighted_projection(
        dhw_p, tstep, plan_horizon, tf;
        cap=heat_stress_cap,
        depth=depth_med, eff_dhw_base, eff_dhw_mix
    )

    # Determine connectivity strength weighting by area.
    # Accounts for strength of connectivity where there is low/no coral cover
    in_conn, out_conn, _ = connectivity_strength(
        area_weighted_conn, vec(_loc_coral_cover), conn_cache; need_out_conn
    )

    # Calculate current location cover
    sum!(reshape(current_loc_cover, 1, 1, :), C_cover_t)

    return in_conn, out_conn
end

"""
    _apply_fogging!(fog, ivs, in_conn, out_conn, dhw_t, tstep)

Fogging: select the fogging locations of this step (guided by the decision matrix, or
unguided at random from the selection stream of the scenario rng_seed) and reduce `dhw_t`
there. `fog` holds the fogging strategy and its scenario constants, `ivs` the state shared
by the intervention phases (both built before the time loop). In and out connectivity are
`nothing` unless the scenario is guided.
"""
function _apply_fogging!(fog, ivs, in_conn, out_conn, dhw_t, tstep::Int64)
    (;
        # Strategy and location selection
        Fog_strategy, Fog_pref, Fog_decision_mat, min_iv_locs,

        # Deployment settings and tracking
        fogging, last_Fog_deployment, Yfog
    ) = fog
    (;
        # Domain, run mode and scenario rng_seed
        domain, is_guided, MCDA_approach, MCDA_bounds, rng_seed,

        # Projections and current state
        current_loc_cover, dhw_projection, leftover_space_m²,

        # Intervention tracking
        recent_cover_losses, log_location_ranks
    ) = ivs

    # Fog location selection
    if !isnothing(Fog_strategy)
        state = if is_guided
            build_state(
                domain, Fog_strategy,
                (
                    current_cover=current_loc_cover,
                    recent_cover_losses=recent_cover_losses,
                    last_deployment=last_Fog_deployment
                )
            )
        else
            nothing
        end

        # Get candidate locations from strategy
        candidate_locs = filter_candidate_locations(Fog_strategy, tstep, state)
        candidate_loc_indices = findall(
            in.(domain.loc_ids, Ref(candidate_locs))
        )

        if !isempty(candidate_locs)
            if is_guided
                # Update decision matrix with current conditions
                update_criteria_values!(
                    Fog_decision_mat[location = At(candidate_locs)];
                    heat_stress=dhw_projection[candidate_loc_indices],
                    coral_cover=current_loc_cover[candidate_loc_indices],
                    in_connectivity=in_conn[candidate_loc_indices],
                    out_connectivity=out_conn[candidate_loc_indices]
                )

                # Build state for target locations only
                selected_Fog_ranks = select_locations(
                    Fog_pref,
                    Fog_decision_mat[location = At(candidate_locs)],
                    MCDA_approach,
                    min_iv_locs;
                    bounds=MCDA_bounds.Fog
                )
            else
                selected_Fog_ranks = unguided_selection(
                    candidate_locs,
                    min_iv_locs,
                    vec(leftover_space_m²[candidate_loc_indices]);
                    rng=stream_rng(rng_seed, STREAM_SELECTION, tstep, SELECTION_FOG, 0)
                )
            end
            if !isempty(selected_Fog_ranks)
                log_val = is_guided ? (1:length(selected_Fog_ranks)) : 1.0
                log_location_ranks[tstep, At(selected_Fog_ranks), At(:fog)] .=
                    log_val
                selected_Fog_loc_idx = findall(
                    in.(domain.loc_ids, Ref(selected_Fog_ranks))
                )
                last_Fog_deployment[selected_Fog_loc_idx] .= tstep

                # Fog selected locations
                Fog_locs = findall(log_location_ranks.locations .∈ [selected_Fog_ranks])
                Fog_locations!(@view(Yfog[tstep, :]), Fog_locs, dhw_t, fogging)
            end
        end
    end

    return nothing
end

"""
    _apply_larval_methods!(
        lvm, ivs, in_conn, out_conn, recruitment, prop_fecundity, C_cover_t, param_set,
        tstep
    )

Larval methods: for each target share, select the locations (guided, or unguided at
random from the selection stream of the scenario rng_seed) and add the settlers to
`recruitment`, reducing the leftover space. `lvm` holds the strategy and scenario
constants, `ivs` the state shared by the intervention phases (both built before the time
loop). In and out connectivity are `nothing` unless the scenario is guided.
"""
function _apply_larval_methods!(
    lvm, ivs, in_conn, out_conn, recruitment, prop_fecundity, C_cover_t, param_set,
    tstep::Int64
)
    (;
        # Strategy and location selection
        LvM_strategy, LvM_pref, LvM_decision_mat, LvM_min_iv_locs, depth_criteria,

        # Deployment settings and tracking
        iv_LvM_N_settlers, last_LvM_deployment, YLvM, LvM_is_periodic,

        # Colony sizes and areas
        colony_areas, _CAq_size_groups, vec_abs_k
    ) = lvm
    (;
        # Domain, run mode and scenario rng_seed
        domain, is_guided, MCDA_approach, MCDA_bounds, rng_seed,

        # Projections and current state
        current_loc_cover, dhw_projection, leftover_space_m²,

        # Intervention tracking
        recent_cover_losses, log_location_ranks
    ) = ivs

    # Larval methods intervention
    if !isnothing(LvM_strategy)
        state = if is_guided
            build_state(
                domain, LvM_strategy,
                (
                    current_cover=current_loc_cover,
                    recent_cover_losses=recent_cover_losses,
                    last_deployment=last_LvM_deployment
                )
            )
        else
            nothing
        end

        if is_decision_year(LvM_strategy, tstep)
            # Get candidate locations from strategy
            candidate_locs = filter_candidate_locations(LvM_strategy, tstep, state)

            # LvM_share is a @NamedTuple{weight::Float64, target_locs::Vector{String}}
            for (share_idx, LvM_share) in enumerate(domain.LvM_target_locations)
                share_candidate_locs = intersect(
                    candidate_locs, LvM_share.target_locs
                )
                if isempty(share_candidate_locs)
                    if LvM_is_periodic
                        @warn """
                            tstep $tstep: Deployment with PeriodicStrategy on
                            $(length(LvM_share.target_locs)) reefs with weight
                            $(LvM_share.weight) skipped because no candidate reefs
                            were found.
                        """
                    end
                    continue
                end

                share_candidate_loc_idx = findall(
                    in.(domain.loc_ids, Ref(share_candidate_locs))
                )

                if is_guided
                    # Update decision matrix with current conditions
                    update_criteria_values!(
                        LvM_decision_mat[location = At(share_candidate_locs)];
                        heat_stress=dhw_projection[share_candidate_loc_idx],
                        coral_cover=current_loc_cover[share_candidate_loc_idx],
                        juvenile_share=decision.juvenile_share(
                            @view(C_cover_t[:, :, share_candidate_loc_idx])
                        ),
                        in_connectivity=in_conn[share_candidate_loc_idx],
                        out_connectivity=out_conn[share_candidate_loc_idx]
                    )

                    selected_LvM_ranks = select_locations(
                        LvM_pref,
                        LvM_decision_mat[location = At(share_candidate_locs)],
                        MCDA_approach,
                        LvM_min_iv_locs;
                        bounds=MCDA_bounds.LvM
                    )
                else
                    # Unguided deployment, anywhere with available space > 0
                    selected_LvM_ranks = unguided_selection(
                        share_candidate_locs,
                        LvM_min_iv_locs,
                        vec(leftover_space_m²[share_candidate_loc_idx]),
                        depth_criteria[share_candidate_loc_idx];
                        rng=stream_rng(
                            rng_seed, STREAM_SELECTION, tstep, SELECTION_LVM, share_idx
                        )
                    )
                end
                if !isempty(selected_LvM_ranks)
                    log_val = is_guided ? (1:length(selected_LvM_ranks)) : 1.0
                    log_location_ranks[tstep, At(selected_LvM_ranks), At(:lvm)] .=
                        log_val
                    selected_LvM_loc_idx = findall(
                        in.(domain.loc_ids, Ref(selected_LvM_ranks))
                    )
                    last_LvM_deployment[selected_LvM_loc_idx] .= tstep
                end

                # Check if locations are selected
                has_LvM_locs::Bool = !isempty(selected_LvM_ranks)

                # Apply Larval Methods (assumed to occur after spawning)
                if has_LvM_locs
                    LvM_loc_idx = findall(domain.loc_ids .∈ [selected_LvM_ranks])

                    @views available_space = leftover_space_m²[LvM_loc_idx]

                    locs_with_space = findall(available_space .> 0.0)

                    # If there are locations with space to select from, deploy what we can
                    if length(locs_with_space) > 0
                        LvM_loc_idx = LvM_loc_idx[locs_with_space]
                        available_space = available_space[locs_with_space]

                        @views LvM_proportional_increase, n_LvM_corals = distribute_LvM_corals(
                            vec_abs_k[LvM_loc_idx],
                            available_space,
                            iv_LvM_N_settlers * LvM_share.weight,
                            colony_areas[_CAq_size_groups],
                            prop_fecundity[:, LvM_loc_idx]
                        )

                        @views recruitment[:, LvM_loc_idx] .+=
                            LvM_proportional_increase
                        leftover_space_m²[LvM_loc_idx] .-=
                            vec(sum(Array(LvM_proportional_increase); dims=1)) .*
                            vec_abs_k[LvM_loc_idx]

                        # Log estimated number of corals moved
                        YLvM[tstep, :, LvM_loc_idx] .= n_LvM_corals
                    end
                end
            end
        end
    end

    return nothing
end

"""
    _apply_coral_aquaculture!(
        caq, ivs, in_conn, out_conn, recruitment, C_cover_t, c_mean_t, param_set, tstep
    )

Coral aquaculture: for each target share, select the locations (guided, or unguided at
random from the selection stream of the scenario rng_seed), add the deployed corals to
`recruitment`, reduce the leftover space (after larval methods) and mix the deployed
tolerance into `c_mean_t`.
`caq` holds the strategy and scenario constants, `ivs` the state shared by the
intervention phases (both built before the time loop). In and out connectivity are
`nothing` unless the scenario is guided.
"""
function _apply_coral_aquaculture!(
    caq, ivs, in_conn, out_conn, recruitment, C_cover_t, c_mean_t, param_set, tstep::Int64
)
    (;
        # Strategy and location selection
        CAq_strategy, CAq_pref, CAq_decision_mat, min_iv_locs, depth_criteria,

        # Deployment settings and tracking
        CAq_volume, CAq_devices_per_m2, iv_CAq_last_deployment, YCAq, CAq_is_periodic,

        # Colony sizes and areas
        colony_areas, _CAq_size_groups, vec_abs_k,

        # Heat tolerance of the outplanted corals
        c_mean_reference, c_std, a_adapt, c_mean_tol_ceil
    ) = caq
    (;
        # Domain, run mode and scenario rng_seed
        domain, is_guided, MCDA_approach, MCDA_bounds, rng_seed,

        # Projections and current state
        current_loc_cover, dhw_projection, leftover_space_m²,

        # Intervention tracking
        recent_cover_losses, log_location_ranks
    ) = ivs

    # Coral aquaculture location selection
    if !isnothing(CAq_strategy)
        state = if is_guided
            build_state(
                domain,
                CAq_strategy,
                (
                    current_cover=current_loc_cover,
                    recent_cover_losses=recent_cover_losses,
                    last_deployment=iv_CAq_last_deployment
                )
            )
        else
            nothing
        end

        if is_decision_year(CAq_strategy, tstep)
            # Get candidate locations from strategy
            candidate_locs = filter_candidate_locations(CAq_strategy, tstep, state)

            # CAq_share is a @NamedTuple{weight::Float64, target_locs::Vector{String}}
            for (share_idx, CAq_share) in enumerate(domain.CAq_target_locations)
                share_candidate_locs = intersect(
                    candidate_locs, CAq_share.target_locs
                )
                if isempty(share_candidate_locs)
                    if CAq_is_periodic
                        @warn """
                            tstep $tstep: Deployment with PeriodicStrategy on
                            $(length(CAq_share.target_locs)) reefs with weight
                            $(CAq_share.weight) skipped because no candidate reefs
                            were found.
                        """
                    end
                    continue
                end

                share_candidate_loc_idx = findall(
                    in.(domain.loc_ids, Ref(share_candidate_locs))
                )

                if is_guided
                    # Update decision matrix with current conditions
                    update_criteria_values!(
                        CAq_decision_mat[location = At(share_candidate_locs)];
                        heat_stress=dhw_projection[share_candidate_loc_idx],
                        coral_cover=current_loc_cover[share_candidate_loc_idx],
                        juvenile_share=decision.juvenile_share(
                            @view(C_cover_t[:, :, share_candidate_loc_idx])
                        ),
                        in_connectivity=in_conn[share_candidate_loc_idx],
                        out_connectivity=out_conn[share_candidate_loc_idx]
                    )

                    # Build state for target locations only
                    selected_CAq_ranks = select_locations(
                        CAq_pref,
                        CAq_decision_mat[location = At(share_candidate_locs)],
                        MCDA_approach,
                        min_iv_locs;
                        bounds=MCDA_bounds.CAq
                    )
                else
                    # Unguided deployment, coral-aquaculture/fog corals anywhere, so long as available space > 0
                    selected_CAq_ranks = unguided_selection(
                        share_candidate_locs,
                        min_iv_locs,
                        vec(leftover_space_m²[share_candidate_loc_idx]),
                        depth_criteria[share_candidate_loc_idx];
                        rng=stream_rng(
                            rng_seed, STREAM_SELECTION, tstep, SELECTION_CAQ, share_idx
                        )
                    )
                end
                if !isempty(selected_CAq_ranks)
                    log_val = is_guided ? (1:length(selected_CAq_ranks)) : 1.0
                    log_location_ranks[tstep, At(selected_CAq_ranks), At(:caq)] .=
                        log_val
                    selected_CAq_loc_idx = findall(
                        in.(domain.loc_ids, Ref(selected_CAq_ranks))
                    )
                    iv_CAq_last_deployment[selected_CAq_loc_idx] .= tstep
                end

                # Check if locations are selected (can reuse previous selection)
                has_CAq_locs::Bool = !isempty(selected_CAq_ranks)

                # Apply coral aquaculture (assumed to occur after spawning)
                if has_CAq_locs  # CAq_decision_years[tstep] &&
                    # Deploy coral aquaculture at selected locations
                    # Selected locations can fill up over time so avoid locations with no space´
                    CAq_loc_idx = findall(domain.loc_ids .∈ [selected_CAq_ranks])

                    available_space = leftover_space_m²[CAq_loc_idx]
                    locs_with_space = findall(available_space .> 0.0)

                    # If there are locations with space to select from, then deploy what we can
                    # Otherwise, do nothing.
                    if length(locs_with_space) > 0
                        # Calculate proportion for coral aquaculture based on current available space
                        CAq_loc_idx = CAq_loc_idx[locs_with_space]
                        available_space = available_space[locs_with_space]

                        proportional_increase, n_corals_CAq = distribute_CAq_corals(
                            vec_abs_k[CAq_loc_idx],
                            available_space,
                            CAq_volume .* CAq_share.weight,
                            colony_areas[_CAq_size_groups],
                            CAq_devices_per_m2
                        )

                        # Log estimated number of corals deployed via coral aquaculture
                        YCAq[tstep, :, CAq_loc_idx] .= n_corals_CAq'

                        # Add coral aquaculture to recruitment
                        recruitment[:, CAq_loc_idx] .+= proportional_increase
                        leftover_space_m²[CAq_loc_idx] .-=
                            vec(sum(Array(proportional_increase); dims=1)) .*
                            vec_abs_k[CAq_loc_idx]

                        update_tolerance_distribution!(
                            proportional_increase,
                            C_cover_t,
                            c_mean_t,
                            c_mean_reference[:, :, end],
                            c_std,
                            CAq_loc_idx,
                            _CAq_size_groups,
                            a_adapt,
                            c_mean_tol_ceil
                        )
                    end
                end
            end
        end
    end

    return nothing
end

"""
    _apply_disturbances!(
        ds, C_cover_t, ΔC_cover_t, c_mean_t, c_mean_t_1, dhw_t, eff_dhw_t, tstep
    )

Environmental disturbances of a timestep: snapshot cover (`ΔC_cover_t`) and tolerance
(`c_mean_t_1`) after all seeding and before any mortality, then bleaching mortality (on the
depth-attenuated DHW), the tolerance reference update and cyclone mortality.
`ds` holds the per-scenario constants and buffers built before the time loop.
"""
function _apply_disturbances!(
    ds, C_cover_t, ΔC_cover_t, c_mean_t, c_mean_t_1, dhw_t, eff_dhw_t, tstep::Int64
)
    (;
        # Location data and cyclone mortality
        loc_data, cyclone_mortality_scen,

        # DHW and bleaching
        eff_dhw_base, eff_dhw_mix, bleach_dhw, low_dhw_bleach_reduction,
        low_dhw_bleach_threshold,

        # Heat tolerance
        c_std, c_mean_tol_ceil, c_mean_reference, c_mean_pre_CAq, a_adapt_ref
    ) = ds

    # Apply disturbances

    # ΔC_cover_t should only hold changes in cover due to env. disturbances
    ΔC_cover_t .= C_cover_t

    # Store current c_mean before bleaching. This will be used in the next timestep to
    # update the settler's DHW tolerance dists.
    c_mean_t_1 .= c_mean_t

    # Bleaching mortality
    # Calculate and apply bleaching mortality
    # Bleaching typically occurs in the warmer months (November - February)
    # but mortality may occur within this timeframe or some time after it.
    # An earlier attempt to account for the cooling effect of storms / high wave
    # activity involves a linear reduction:
    #    `dhw_t .* (1.0 .- wave_scen[tstep, :])`
    # `wave_scen` is normalized to the maximum value found for the given wave scenario
    # so what causes 100% mortality can differ between runs.
    # Wave activity is said to also promote nutrient cycling, and improve growth.
    # Removed as I could not find any justification behind the implementation.
    eff_dhw_t .= effective_dhw_at_depth.(
        dhw_t, loc_data.depth_med, eff_dhw_base, eff_dhw_mix
    )
    bleaching_mortality!(
        C_cover_t,
        eff_dhw_t,
        c_std,
        c_mean_t,
        @view(bleach_dhw[(tstep - 1):tstep, :, :, :]),
        c_mean_tol_ceil;
        low_dhw_reduction=low_dhw_bleach_reduction,
        low_dhw_threshold=low_dhw_bleach_threshold
    )

    # Store current means to be used in future timesteps.
    # Use pre-coral-aquaculture snapshot so that a_adapt enhancement is not compounded
    # into the reference year-over-year.
    if a_adapt_ref > 0
        for k = size(c_mean_reference, 3):-1:2
            @views c_mean_reference[:, :, k] .= c_mean_reference[:, :, k - 1]
        end
    end
    c_mean_reference[:, :, 1] .= c_mean_pre_CAq

    # Coral deaths due to selected cyclone scenario
    # Peak cyclone period is January to March
    # TODO: Update cyclone data to hold data for relevant functional groups
    cyclone_mortality!(C_cover_t, cyclone_mortality_scen[tstep, :, :]')

    return nothing
end

"""
    _step_submodel_hooks!(slots, cover_before, C_cover_t, dhw_t, vec_abs_k, tstep, year)

Submodels attached to the domain, in attach order, at the
`AfterDisturbances` phase: they may only reduce `C_cover_t`, checked per cell against the
snapshot `cover_before` taken just before the phase. Only called when a submodel is attached.
`@noinline` keeps the hooks (specialised per submodel combination) out of the compiled time
loop.
"""
@noinline function _step_submodel_hooks!(
    slots::Tuple, cover_before, C_cover_t, dhw_t, vec_abs_k, tstep::Int64, year::Int64
)
    copyto!(cover_before, C_cover_t)
    _step_submodels!(
        slots, AfterDisturbances(), CoralStepView(C_cover_t, dhw_t, vec_abs_k), tstep, year
    )
    _check_decrease_only(cover_before, C_cover_t, tstep)
    _record_submodels!(slots, tstep)

    return nothing
end

"""
    _propagate_survival!(
        survival_rate_cache, ΔC_cover_t, C_cover_t, functional_groups, recruitment,
        habitable_areas, C_cover, n_locs, tstep
    )

Survival propagation: the survival ratio of this step's disturbances (`C_cover_t` over its
pre-disturbance snapshot `ΔC_cover_t`, must be <= 1) is applied to CoralBlox and to the
pending `recruitment` (size class 1), which is also converted to absolute area (m²) by
multiplying by `habitable_areas`. The cover is stored in `C_cover[tstep]`.
"""
function _propagate_survival!(
    survival_rate_cache, ΔC_cover_t, C_cover_t, functional_groups, recruitment,
    habitable_areas, C_cover, n_locs::Int64, tstep::Int64
)
    # Calculate survival_rate due to env. disturbances
    @inbounds for i in eachindex(survival_rate_cache)
        d = ΔC_cover_t[i]
        survival_rate_cache[i] = d == 0.0 ? 1.0 : C_cover_t[i] / d
    end
    @assert !any(>(1.0), survival_rate_cache) "Survival rate should be <= 1"

    for loc = 1:n_locs
        apply_mortality!(
            functional_groups[loc], @view(survival_rate_cache[:, :, loc])
        )
    end

    recruitment .*= (view(survival_rate_cache,:,1,:) .* habitable_areas)

    C_cover[tstep, :, :, :] .= C_cover_t

    return nothing
end

"""
    _track_cover_loss!(
        recent_cover_losses, Δcover_loss_proportion, ΔC_cover_t, C_cover_t, n_locs
    )

Proportional cover loss at each location due to this timestep's disturbances, pushed on the
rolling buffer used by reactive strategies. A copy of `Δcover_loss_proportion` is pushed,
as the buffer stores references and the scratch vector is overwritten every step.
"""
function _track_cover_loss!(
    recent_cover_losses, Δcover_loss_proportion, ΔC_cover_t, C_cover_t, n_locs::Int64
)
    # Calculate proportional cover loss at each location
    # due to disturbances this timestep
    Δcover_loss_proportion .= 0.0
    for loc = 1:n_locs
        cover_before = sum(@view(ΔC_cover_t[:, :, loc]))
        cover_after = sum(@view(C_cover_t[:, :, loc]))

        if cover_before > 0.0
            Δcover_loss_proportion[loc] = (cover_before - cover_after) / cover_before
        end
    end

    # Store in rolling buffer
    push!(recent_cover_losses, copy(Δcover_loss_proportion))

    return nothing
end
