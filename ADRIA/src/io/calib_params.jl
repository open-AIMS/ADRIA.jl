"""
    _coral_calib_overrides(nc_ds)::Dict{String,Float64}

Read calibrated coral parameter values from a NetCDF dataset (produced by CoralBlox
calibration) and return a Dict mapping Coral struct field names to their calibrated values.
Covers `linear_extension`, `mb_rate`, `dist_mean`, `dist_std`, `linear_extension_scale`,
and `mb_rate_scale`. Any field not present in the dataset falls back to the ADRIA default.

Variables are normally `(n_groups, n_sizes)`. A 1-D `(n_groups,)` variable is accepted and
broadcast across every size class: `dist_std` is calibrated per functional group, matching
ADRIA's own default of `repeat(<5 group values>; inner=n_sizes)`.
"""
function _coral_calib_overrides(nc_ds)::Dict{String,Float64}
    overrides = Dict{String,Float64}()
    fg_names = string.(functional_group_names())
    n_sizes = size(bin_widths(), 2)

    for (param_name, varname) in (
        ("linear_extension", "linear_extension"),
        ("mb_rate", "mb_rate"),
        ("dist_mean", "dist_mean"),
        ("dist_std", "dist_std")
    )
        # Older calibration outputs predate calibrated `dist_std` entirely
        Symbol(varname) in keys(nc_ds.cubes) || continue

        data = Array(nc_ds[varname])
        # Per-group (n_groups,) → broadcast to (n_groups, n_sizes). Files written before
        # dist_std became per-group carry the full matrix and are used as-is.
        vals = ndims(data) == 1 ? repeat(data, 1, n_sizes) : data

        for (fg_idx, fg) in enumerate(fg_names), sc = 1:size(vals, 2)
            overrides["$(fg)_$(fg_idx)_$(sc)_$(param_name)"] = vals[fg_idx, sc]
        end
    end

    le_scale_da = nc_ds["linear_extension_scale"]
    mb_scale_da = nc_ds["mb_rate_scale"]
    bg_ids = collect(DimensionalData.lookup(le_scale_da, :cb_calib_group))
    le_scale = Array(le_scale_da)
    mb_scale = Array(mb_scale_da)

    for (fg_idx, fg) in enumerate(fg_names), (bg_idx, bg) in enumerate(bg_ids)
        overrides["linear_extension_scale_cb_group_$(bg)_$(fg)"] = le_scale[fg_idx, bg_idx]
        overrides["mb_rate_scale_cb_group_$(bg)_$(fg)"] = mb_scale[fg_idx, bg_idx]
    end

    return overrides
end

"""
    _growth_accel_calib_overrides(nc_ds)::Dict{String,Float64}

Read calibrated growth acceleration parameter values from a NetCDF dataset and return a
Dict mapping GrowthAcceleration struct field names to their calibrated values.
"""
function _growth_accel_calib_overrides(nc_ds)::Dict{String,Float64}
    overrides = Dict{String,Float64}()
    ga_da = nc_ds["growth_acceleration"]  # (cb_calib_group=12, accel_param=3)
    bg_ids = collect(DimensionalData.lookup(ga_da, :cb_calib_group))
    ap_vals = collect(DimensionalData.lookup(ga_da, :accel_param))
    ga = Array(ga_da)

    for (bg_idx, bg) in enumerate(bg_ids), (ap_idx, ap) in enumerate(ap_vals)
        overrides["growth_acceleration_cb_group_$(bg)_$(ap)"] = ga[bg_idx, ap_idx]
    end

    return overrides
end

"""
    _depth_attenuation_calib_overrides(calib_dataset::Dataset)::Dict{String,Float64}

Read calibrated depth-attenuation values from a NetCDF dataset and return a Dict mapping
`DepthAttenuation` struct field names to their calibrated values.

Calibration outputs written before `depth_attenuation` entered the search space have no such
variable, in which case an empty Dict is returned and the ADRIA defaults stand. Values are
looked up by their `depth_atten_param` label rather than by position, so the two factors
cannot be silently transposed.

# Arguments
- `calib_dataset` : Calibration parameters NetCDF, opened with `open_dataset` (produced by
    CoralBlox calibration; see `load_calib_params`)
"""
function _depth_attenuation_calib_overrides(calib_dataset::Dataset)::Dict{String,Float64}
    overrides = Dict{String,Float64}()
    :depth_attenuation in keys(calib_dataset.cubes) || return overrides

    da = calib_dataset["depth_attenuation"]
    p_names = string.(collect(DimensionalData.lookup(da, :depth_atten_param)))
    vals = Array(da)

    for fn in string.(fieldnames(DepthAttenuation))
        idx = findfirst(==(fn), p_names)
        isnothing(idx) || (overrides[fn] = vals[idx])
    end

    return overrides
end

"""
    _low_dhw_bleaching_calib_overrides(calib_dataset::Dataset)::Dict{String,Float64}

Read calibrated low-DHW bleaching values from a NetCDF dataset and return a Dict mapping
`LowDHWBleaching` struct field names to their calibrated values.

Calibration outputs without a `low_dhw_bleaching` variable return an empty Dict, so the
ADRIA defaults (no reduction) stand. Values are looked up by their `low_dhw_bleach_param`
label rather than by position.
"""
function _low_dhw_bleaching_calib_overrides(calib_dataset::Dataset)::Dict{String,Float64}
    overrides = Dict{String,Float64}()
    :low_dhw_bleaching in keys(calib_dataset.cubes) || return overrides

    lb = calib_dataset["low_dhw_bleaching"]
    p_names = string.(collect(DimensionalData.lookup(lb, :low_dhw_bleach_param)))
    vals = Array(lb)

    for fn in string.(fieldnames(LowDHWBleaching))
        idx = findfirst(==(fn), p_names)
        isnothing(idx) || (overrides[fn] = vals[idx])
    end

    return overrides
end

"""
    _check_no_cots_calibration(calib_dataset::Dataset)::Nothing

Throw an `ArgumentError` if the calibration dataset holds a `cots` variable. COTS values are
no longer read from calibration files: set them with the `overrides` of `attach!`.
"""
function _check_no_cots_calibration(calib_dataset::Dataset)::Nothing
    :cots in keys(calib_dataset.cubes) && throw(
        ArgumentError(
            "The calibration file holds a `cots` variable, which is no longer read. " *
            "COTS is attached to a domain with `attach!` and its calibrated values are " *
            "given as `overrides`, e.g. `attach!(domain, submodel; overrides=Dict(...))`"
        )
    )
    return nothing
end

"""
    CalibOverrides

Calibrated factor values by component, each a Dict mapping factor (field) name to value.
Empty by default, in which case the ADRIA defaults stand. Applied to the rows of the
parameter table by `build_spec_store`. `calibrated` is true when read from a calibration
file; such domains use the default bounds, as the stored bounds and overrides of
`create_coral_struct` / `create_growth_acceleration_struct` only apply to uncalibrated ones.
"""
Base.@kwdef struct CalibOverrides
    coral::Dict{String,Float64} = Dict{String,Float64}()
    growth_accel::Dict{String,Float64} = Dict{String,Float64}()
    depth_atten::Dict{String,Float64} = Dict{String,Float64}()
    low_dhw::Dict{String,Float64} = Dict{String,Float64}()
    calibrated::Bool = false
end

"""
    load_calib_overrides(calib_params_fn::String)::CalibOverrides

Read the calibrated `Coral`, `GrowthAcceleration`, `DepthAttenuation` and `LowDHWBleaching`
factor values from a CoralBlox calibration NetCDF. Throws an `ArgumentError` if the file holds
a `cots` variable (see `_check_no_cots_calibration`). If `calib_params_fn` is empty
or not an existing file, no values are overridden (ADRIA defaults).
"""
function load_calib_overrides(calib_params_fn::String)::CalibOverrides
    if isempty(calib_params_fn) || !isfile(calib_params_fn)
        return CalibOverrides()
    end

    @info "Loading calibrated coral parameters from $(calib_params_fn)"
    nc_ds = _open_dataset(calib_params_fn)
    _check_no_cots_calibration(nc_ds)

    return CalibOverrides(;
        coral=_coral_calib_overrides(nc_ds),
        growth_accel=_growth_accel_calib_overrides(nc_ds),
        depth_atten=_depth_attenuation_calib_overrides(nc_ds),
        low_dhw=_low_dhw_bleaching_calib_overrides(nc_ds),
        calibrated=true
    )
end

"""
    load_calib_params(calib_params_fn::String)

Build the `Coral`, `GrowthAcceleration`, `DepthAttenuation` and `LowDHWBleaching`
component instances.

If `calib_params_fn` points to an existing CoralBlox calibration NetCDF, its parameter
values are applied as overrides; otherwise the ADRIA defaults are used.

Domains do not use these instances (their parameter table is built directly from
[`load_calib_overrides`](@ref)); this is for working with the component structs.

# Returns
NamedTuple with fields `coral`, `growth_accel`, `depth_atten` and `low_dhw`, holding
the `Coral`, `GrowthAcceleration`, `DepthAttenuation` and `LowDHWBleaching` instances.
"""
function load_calib_params(calib_params_fn::String)
    if isempty(calib_params_fn) || !isfile(calib_params_fn)
        return (
            coral=Coral(),
            growth_accel=GrowthAcceleration(),
            depth_atten=DepthAttenuation(),
            low_dhw=LowDHWBleaching()
        )
    end

    o = load_calib_overrides(calib_params_fn)
    return (
        coral=create_coral_instance(; overrides=o.coral),
        growth_accel=create_growth_acceleration_instance(; overrides=o.growth_accel),
        depth_atten=create_depth_attenuation_instance(; overrides=o.depth_atten),
        low_dhw=create_low_dhw_bleaching_instance(; overrides=o.low_dhw)
    )
end
