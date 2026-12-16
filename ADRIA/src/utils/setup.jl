"""
    setup()::Nothing

Initialize ADRIA configuration options from `config.toml`
or load defaults if not found.

Results are saved to `ENV["ADRIA_OUTPUT_DIR"]`. A `config.toml` in the current directory
always sets it from `output_dir`. Without one, a value already set (e.g. by the user) is
kept, and `./Outputs` is used only if it is unset.

Does nothing if setup has already run in this process, unless `force=true`.
"""
function setup(; force::Bool=false)::Nothing
    # Don't run setup unless force is true
    if !force
        if get(ENV, "ADRIA_HAS_SETUP", "false") == "true"
            return nothing
        end
    end

    preset_output_dir = get(ENV, "ADRIA_OUTPUT_DIR", nothing)
    try
        # Load in configuration settings
        config = TOML.parsefile(joinpath(pwd(), "config.toml"))
        config_operation = config["operation"]
        ENV["ADRIA_OUTPUT_DIR"] = config["results"]["output_dir"]
        if haskey(config_operation, "num_cores")
            @warn "config.toml: `num_cores` is deprecated and has no effect. Control parallelism by launching Julia with `--threads=N` (e.g. `julia --threads=auto`)."
        end
        ENV["ADRIA_THRESHOLD"] = config_operation["threshold"]
        ENV["ADRIA_DEBUG"] =
            haskey(config_operation, "debug") ? config_operation["debug"] : false

        ENV["ADRIA_LOG_DHW_TOLS"] =
            haskey(config_operation, "log_dhw_tols") ?
            config_operation["log_dhw_tols"] :
            false

        ENV["ADRIA_LOG_COVER"] =
            haskey(config_operation, "log_cover") ? config_operation["log_cover"] : false

        ENV["ADRIA_RNG_SEED"] =
            haskey(config_operation, "rng_seed") ? config_operation["rng_seed"] : false
    catch
        # Note: anything stored in ENV will be stored as String.
        # Keep an ADRIA_OUTPUT_DIR set before this call (e.g. by the user before the first
        # `run_scenarios`, which calls `setup()`); only default to `./Outputs` if unset.
        if isnothing(preset_output_dir)
            @warn "Could not find config.toml file.\nApplying default configuration and saving results to 'Outputs' in current directory."
            ENV["ADRIA_OUTPUT_DIR"] = "./Outputs"
        else
            @warn "Could not find config.toml file.\nApplying default configuration and saving results to ADRIA_OUTPUT_DIR ($(preset_output_dir))."
            ENV["ADRIA_OUTPUT_DIR"] = preset_output_dir
        end
        ENV["ADRIA_THRESHOLD"] = Float32(1e-8)
        ENV["ADRIA_DEBUG"] = false
        ENV["ADRIA_LOG_DHW_TOLS"] = false
        ENV["ADRIA_LOG_COVER"] = false
    end

    ENV["ADRIA_HAS_SETUP"] = true

    return nothing
end

"""Check to ensure setup has been run."""
function has_setup()::Bool
    try
        ENV["ADRIA_OUTPUT_DIR"]
    catch err
        if !isa(err, KeyError)
            rethrow(err)
        end

        return false
    end

    return true
end

"""Spin up workers if needed."""
function _setup_workers()::Nothing
    if nprocs() == 1 && (parse(Bool, ENV["ADRIA_DEBUG"]) == false)
        active_cores::Int64 = parse(Int64, ENV["ADRIA_NUM_CORES"])
        if active_cores <= 0
            active_cores = cpucores()
        end

        if active_cores > 1
            addprocs(active_cores; exeflags="--project=$(Base.active_project())")
        end
    end

    return nothing
end

"""Remove workers and free up memory."""
function _remove_workers()::Nothing
    if nworkers() > 1 || nprocs() > 1
        rmprocs(workers())
    end

    return nothing
end

function is_test_env()::Bool
    return get(ENV, "ADRIA_TEST", "false") == "true"
end

const RND_SEED_FACTOR_COMPONENTS = [
    "EnvironmentalLayer", "Coral", "GrowthAcceleration", "DepthAttenuation",
    "LowDHWBleaching"
]

"""
    scenario_rnd_seed(param_set::YAXArray, rnd_seed_factors::Vector{String})::UInt64

Random seed (`rnd_seed`) of the draws of a scenario: a hash of the exact values of the
factors in `rnd_seed_factors` (see `_rnd_seed_factors`), so scenarios that agree on those
factors (such as a counterfactual and an intervention scenario built on it) share all
paired random draws. Factors not in `rnd_seed_factors` (RCP, intervention and decision
factors, submodel parameters) do not affect it. Values are hashed in factor-name order, so
the column order of the scenario table does not matter.

If `ENV["ADRIA_RNG_SEED"]` is set to an integer (also via `rng_seed` in `config.toml`), it
is mixed into the hash as a replicate index: different values give different `rnd_seed`s
for every scenario, but scenarios still differ from each other. Unset or `"false"` means
no replicate. Before this scheme, a set value was used as the `rnd_seed` of every
scenario.

`cots_larval_conn_seed`, a parameter of the COTS submodel, seeds a separate generator used
only for its annual larval-connectivity draws.

# Arguments
- `param_set` : YAXArray of scenario parameter values for a single run.
- `rnd_seed_factors` : names of the factors that enter the rnd_seed.
"""
function scenario_rnd_seed(param_set::YAXArray, rnd_seed_factors::Vector{String})::UInt64
    names = collect(param_set.factors.val)
    keep = findall(in(Set(rnd_seed_factors)), names)
    sort!(keep; by=i -> names[i])
    env_rnd_seed = get(ENV, "ADRIA_RNG_SEED", "false")
    replicate = env_rnd_seed == "false" ? nothing : parse(Int64, env_rnd_seed)
    return factor_hash(Float64.(collect(param_set.data)[keep]); replicate=replicate)
end
