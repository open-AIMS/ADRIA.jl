# # Adding a model

# ADRIA can run other models alongside the coral model, for example a predator or a disease
# model. Such a model is a **submodel**: a type that implements some hooks of the small
# `ADRIAinterfaces` package. ADRIA calls the hooks at fixed points of every scenario run,
# builds the scenario parameters, result logs and provenance record of the model from its
# declarations, and stores its results with the rest of the result set. Nothing in ADRIA has
# to be edited to add a model.

# The crown-of-thorns starfish model (`COTSMod`) is built this way, and is the worked
# example throughout: see [Crown-of-thorns starfish (COTS)](@ref) for how it is used, and
# `ext/COTSModADRIAExt` in the COTSMod repository for how it is written.

# ## What a submodel is

# A package that provides a model depends only on `ADRIAinterfaces`, which holds the
# contracts and has no ADRIA types. The glue to ADRIA (reading the model's inputs from a
# domain data package, mapping ADRIA's functional groups onto the model's) lives in a small
# adapter, which for COTSMod is a package extension loaded when both `ADRIA` and `COTSMod`
# are loaded.

# The model is an immutable configuration. Anything that changes during a scenario lives in
# a **state** value returned by `init_state` and handed to every later hook.

# ## A minimal model

# This model reduces cover everywhere by a random fraction each timestep, and logs the mean
# cover it leaves behind. It has one scenario parameter.

# ```julia
# using ADRIA, ADRIAinterfaces
# using Random: AbstractRNG
# using ADRIAinterfaces:
#     AfterDisturbances, ParamSpec, LogSpec, CoralStepView, SubmodelContext
# import ADRIAinterfaces:
#     submodel_name, phases, parameters, log_specs, init_state, step!, record!
#
# struct Decay <: ADRIAinterfaces.Submodel end
#
# mutable struct DecayState
#     rate::Float64
#     mean_cover::Float64
# end
#
# submodel_name(::Decay) = :decay
# phases(::Decay) = (AfterDisturbances(),)
#
# function parameters(::Decay)
#     return [
#         ParamSpec(
#             :decay_rate, 0.02, (0.0, 0.1);
#             label="Decay rate", description="Largest fraction of cover lost per year"
#         )
#     ]
# end
#
# function log_specs(::Decay, ctx::SubmodelContext)
#     return [LogSpec(:mean_cover, [:timesteps], [ctx.tf]; units="fraction")]
# end
#
# function init_state(
#     ::Decay, ::SubmodelContext, params::NamedTuple, ::AbstractRNG
# )::DecayState
#     return DecayState(params.decay_rate, 0.0)
# end
#
# function step!(
#     ::Decay, ::AfterDisturbances, state::DecayState, ctx::SubmodelContext,
#     view::CoralStepView, tstep::Int, year::Int
# )::Nothing
#     c = ADRIAinterfaces.cover(view)
#     for loc in axes(c, 3)
#         keep = 1.0 - state.rate * ADRIAinterfaces.unit_uniform(ctx.streams, tstep, loc)
#         for s in axes(c, 2), g in axes(c, 1)
#             c[g, s, loc] *= keep
#         end
#     end
#     state.mean_cover = sum(c) / length(c)
#     return nothing
# end
#
# function record!(::Decay, bufs::NamedTuple, state::DecayState, tstep::Int)::Nothing
#     bufs.mean_cover[tstep] = state.mean_cover
#     return nothing
# end
# ```

# Annotate the arguments of each hook with the types above (`SubmodelContext`, `NamedTuple`,
# `AbstractRNG`, and so on). An untyped argument can make your method ambiguous with the
# no-op default, which is a `MethodError` when the hook is called.

# Attach it to a domain, sample scenarios from that domain and run them:

# ```julia
# dom = ADRIA.load_domain("path/to/domain", "45")
# ADRIA.attach!(dom, Decay())
# scens = ADRIA.sample(dom, 16)
# rs = ADRIA.run_scenarios(dom, scens, "45")
#
# rs.logs.decay.mean_cover    # timesteps x scenarios, as declared
# ```

# ## Declaring parameters

# `parameters(model)` returns a `ParamSpec` for each scenario parameter (factor). ADRIA
# turns the declarations into columns of the scenario table, grouped in a component named
# after the model, so they are sampled, stored and analysed like any other factor.
#
# - `ParamSpec(name, default, (lower, upper))` declares a real factor held at `default`.
#   Equal bounds declare a constant. A parameter is held at its default when sampling unless
#   it is widened with an override (see below), so attaching a model does not change a study
#   that does not use it.
# - `kind` is `:real`, `:integer`, `:bool` or `:categorical` (with `levels`). `dist` and
#   `dist_params` choose the sampling distribution (`:uniform`, `:triang`,
#   `:discrete_ordered`, `:discrete_uniform` or `:categorical`).
# - Names must be unique, must not clash with the factors of the domain, and by convention
#   are prefixed with the model's name (`cots_...`, `decay_...`).
#
# `init_state` receives the values of the scenario as a `NamedTuple` keyed by the declared
# names. The parameters of an attached model never enter the scenario `rng_seed`, so a
# counterfactual and its interventions still share a seed.

# Values and ranges are set when attaching, with `overrides`: a scalar holds the parameter
# at that value, `[nominal, lo, hi]` makes it a sampling range, and a `Dict` with
# `:nominal`, `:dist` and `:dist_params` sets the distribution too. Overrides are checked
# against the declared bounds, and are recorded in the provenance of the result set.

# ```julia
# ADRIA.attach!(dom, Decay(); overrides=Dict(:decay_rate => [0.02, 0.0, 0.1]))
# ```

# ## Declaring logs

# `log_specs(model, ctx)` returns a `LogSpec` for each output log: a name, the names of its
# axes, and its size (usually sized from `ctx.tf` and `ctx.n_locs`). For each scenario ADRIA
# allocates a zero-filled `Float64` array per spec and passes them to `record!` as a
# `NamedTuple` keyed by log name. Names only need to be unique within the model.

# ## The hooks and their order

# Every hook has a no-op default, so a model implements only what it needs.
#
# 1. `load_inputs(model, data_path, info)`: once, when the model is attached. Reads the
#    model's own input files from the domain data package and returns them. They become
#    `ctx.inputs` and must be treated as read-only.
# 2. `validate(model, inputs, scenarios)`: once per run, before any scenario runs. Throw an
#    error to reject a run, for example when a parameter needs an input the domain lacks.
# 3. `prepare(model, ctx)`: once per run. Returns a cache shared read-only by all scenarios
#    and threads (for example a sparse connectivity matrix), stored as `ctx.cache`. It must
#    be deterministic.
# 4. `init_state(model, ctx, params, rng)`: once per scenario. Returns the mutable state.
#    Return a concretely typed value so the hooks stay type-stable.
# 5. `step!(model, phase, state, ctx, view, tstep, year)`: every timestep, for each phase
#    the model lists in `phases(model)`.
# 6. `record!(model, bufs, state, tstep)`: every timestep after all the `step!` calls,
#    writes the timestep's values into the log buffers.

# The only phase today is `AfterDisturbances`: after the core model's bleaching and cyclone
# mortality, before survival is propagated to the coral groups. At this phase a model may
# **only reduce cover**. The `CoralStepView` gives `cover(view)`, an array of fractions of
# each location's habitable area (`n_groups x n_sizes x n_locs`) that a hook edits in place,
# `dhw(view)` and `habitable_area(view)`. ADRIA checks every cell after the phase and throws
# an error if any value rose. When several models are attached they run in attach order,
# each seeing the cover left by the one before, so do not depend on a position.

# ## Random numbers

# Draw random numbers from the keyed streams in `ctx.streams` rather than from a generator
# of your own or the global one. A draw is addressed by indices, for example
# `unit_uniform(ctx.streams, tstep, loc)`, and depends only on the scenario's `rng_seed`,
# the model's name and those indices. It does not depend on the order of hooks, on threads
# or on which other models are attached, so scenarios can be compared pairwise.
#
# - `init_state` is given `stream_rng(ctx.streams, 0)`, the generator for address `0`. If
#   you also draw keyed values in `init_state`, use an index of at least 1 as the location.
# - In `step!`, key draws by `tstep` first (`tstep` is `i`), then by whatever the draw is
#   for.
# - `rand()` without a stream makes results depend on the global generator and on the order
#   of work, and is caught by the contract suite.

# ## Results and provenance

# The logs of a model are stored with the result set, grouped by the model's name: the log
# `mean_cover` of the model `:decay` is `rs.logs.decay.mean_cover`, with a scenarios axis
# added last. Result sets from different runs can be combined; a log missing from one source
# is filled with `NaN`. The names `core` and those of the core logs are reserved.
#
# `ADRIA.provenance(rs)` records which models produced a result set: the model types, the
# package versions, the revision and tree hash of the package manifest, and the overrides
# given to `attach!`.

# ## Checking that a model follows the contract

# `ADRIAinterfaces` provides a suite that checks a model against the contract. It is loaded
# with `Test`, and run from your own tests against a context built from a real domain:

# ```julia
# using Test, ADRIA, ADRIAinterfaces
#
# @testset "Decay follows the contract" begin
#     dom = ADRIA.load_domain("path/to/domain", "45")
#     model = Decay()
#     ADRIA.attach!(dom, model)
#
#     ctx = ADRIA.submodel_context(dom, model)
#     ADRIAinterfaces.test_contract(model; ctx, scenarios=ADRIA.sample(dom, 8))
# end
# ```

# The suite builds the keyed streams and the cache the way ADRIA does, then checks:
#
# - the name (a valid identifier, not `:core`), unique parameter and log names, and that the
#   phases are distinct and each has a `step!` method of its own;
# - that `validate` and `prepare` do not change their arguments, that `prepare` gives equal
#   results on two calls, and that the run changes none of `ctx.inputs`, `ctx.cache`,
#   `ctx.connectivity`, the habitable areas, the timeframe, the group names or the `dhw`
#   vector;
# - that `init_state` returns a concrete type, and that `step!` and `record!` are inferred
#   to return `nothing`;
# - that cover only decreases (exactly, in every cell) and stays finite and non-negative;
# - that two runs with the same seed give identical logs and cover, and that the logs do not
#   depend on the global random number generator.
#
# A check that cannot run because an earlier one failed is reported as failed, with a
# message starting `skipped:`, so fix the first failure first.
#
# Pass `allocations=true` to also require that `step!` and `record!` allocate nothing after
# warm-up. This is optional because a model may allocate (COTS does) and still be correct,
# but an allocation-free step is what keeps large ensembles fast. Other keywords choose the
# `params`, `cover` and `dhw` the hooks see, the `seed`, and how many timesteps are run.
#
# `ADRIAinterfaces.contract_results` returns the same checks as plain values, without
# needing `Test`.

# The suite does not check what only ADRIA can know. Attach the model with `ADRIA.attach!`
# in your own tests too: it rejects invalid or clashing names (including the names of core
# logs), parameter names that clash with existing factors, and invalid overrides.

# ## Checklist

# - The model is a `Submodel` subtype with a `submodel_name` unique among the models of a
#   domain (define it per instance to attach two instances of one type).
# - Parameters are prefixed with the model's name and declared with sensible bounds.
# - State is concretely typed, and mutable data lives in the state, not the model.
# - Cover is only ever reduced.
# - Random numbers come from `ctx.streams`.
# - The contract suite passes, and `attach!`, `sample` and `run_scenarios` work on a real
#   domain.
