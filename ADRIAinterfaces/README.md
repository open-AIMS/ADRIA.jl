# ADRIAinterfaces

Contracts between the [ADRIA.jl](https://github.com/open-AIMS/ADRIA.jl) run loop and optional
submodels (models that run alongside the coral model).

This package contains the contracts: an abstract `Submodel`, `Phase` types, hook functions
with no-op defaults (`init_state`, `step!`, `record!`, `log_specs`, `validate`, `prepare`,
`load_inputs`, `parameters`), and small concrete types
(`ParamSpec`, `LogSpec`, `DomainInfo`, `SubmodelContext`, `CoralStepView`, `SubmodelStreams`),
plus the counter-based random streams (Philox4x64-10) that the host and submodels share. It has
no ADRIA types, no model code and no simulation loop, so model packages can depend on it
without depending on ADRIA.

ADRIA depends on this package and calls the hooks at fixed points of a scenario run. See the
docstrings of `ADRIAinterfaces` and of each hook for the call order and mutation rules.

## Implementing a submodel

```julia
using ADRIAinterfaces
import ADRIAinterfaces: phases, step!

struct MySubmodel <: Submodel end
phases(::MySubmodel) = (AfterDisturbances(),)

function step!(::MySubmodel, ::AfterDisturbances, state, ctx, view, tstep, year)
    cover(view) .*= 0.99   # decrease only
    return nothing
end
```

### Phases

A phase is a point in the yearly cycle of the core model at which submodels are stepped.
List the ones you take part in with `phases(sm)`; `step!` is called only for those. New
phases can be added without breaking this interface.

| Phase | When | What a submodel may do |
|---|---|---|
| `AfterDisturbances()` | each timestep, after the core model's disturbances (bleaching and cyclone mortality) and before survival is propagated to the coral groups | Reduce coral cover, never increase it. |

`AfterDisturbances` is currently the only phase.

### Arguments of `step!`

```julia
step!(sm, phase, state, ctx, view, tstep, year)::Nothing
```

| Argument | What it is |
|---|---|
| `sm` | Your submodel instance. Immutable configuration; dispatch on its type. |
| `phase` | The point in the yearly cycle being run. Currently only `AfterDisturbances()`: after the core model's bleaching and cyclone mortality, before survival is propagated to the coral groups. `step!` is called only for the phases listed in `phases(sm)`. |
| `state` | Whatever your `init_state` returned for this scenario. Mutable, yours alone, and the place for anything that changes during a run. |
| `ctx` | `SubmodelContext`, built once per scenario and **read-only**: `n_locs`, `n_groups`, `n_sizes`, `tf` (number of timesteps), `timeframe` (year of each timestep), `group_names` (map groups by name, not position), `habitable_area` (absolute, per location), `habitable_fraction` (of each location's area), `connectivity` (`n_locs x n_locs`, source locations in rows, sink locations in columns, not normalised to probabilities), `inputs` (what your `load_inputs` returned), `cache` (what your `prepare` returned; shared by all scenarios and threads) and `streams` (`SubmodelStreams`, your keyed random numbers; see Random numbers). |
| `view` | `CoralStepView`, your window on the coral model. Read it with `cover(view)`, `dhw(view)` and `habitable_area(view)`. |
| `tstep` | Index of the current timestep, `1:ctx.tf`. The run loop starts stepping at timestep 2. |
| `year` | Calendar year of this timestep, i.e. `ctx.timeframe[tstep]`. |

What `view` gives you:

- `cover(view)`: coral cover, `n_groups x n_sizes x n_locs`, as a **fraction of each
  location's habitable area** (multiply by `habitable_area(view)` for absolute area).
  It is mutable in place but **decrease only**: reduce any entry (down to zero), never
  increase one. ADRIA snapshots cover before the phase and raises an error if any cell is
  higher afterwards, even by one ulp. The reduction is then propagated to the coral groups.
- `dhw(view)`: degree heating weeks of this timestep, per location. Read-only.
- `habitable_area(view)`: habitable area per location, absolute. Read-only.

Do not mutate anything else, including `ctx`.

### Random numbers

`ctx.streams` (a `SubmodelStreams`) holds the submodel's keyed random numbers for the
scenario. Every draw is addressed by indices, normally the timestep first and then what the
draw is for (location, group, ...), so it does not depend on how many other draws were made,
on the order of hooks or threads, or on which other submodels are attached:

- `unit_uniform(ctx.streams, tstep, loc)`: a uniform number in (0, 1), identical on every
  Julia version. Use it to pick or rank items, for example the `n` smallest of one uniform per
  location to choose `n` locations at random.
- `stream_rng(ctx.streams, tstep, loc)`: a generator for that address. Raw `rand(rng)` floats
  are stable across Julia versions, but `randperm`, `shuffle` and some range samplers are not.

The streams are keyed by the scenario `rng_seed` and the `submodel_name`, so a counterfactual and
an intervention scenario with the same environment get the same draws, and attaching or
reordering other submodels does not change yours. `init_state` receives
`stream_rng(ctx.streams, 0)`, seeded from the address `(0, 0, 0)`, so in `init_state` draw
with `unit_uniform` only at addresses with a second index of at least 1 (for example a
location). In `step!` use `tstep` as the first index (never 0), and give each purpose its
own index (for example a fixed third index), or two draws will repeat each other. Do not draw from a
shared sequential generator (`Random.default_rng()` or one of your own) inside `step!`: one
extra draw would shift every later one.

### Order of submodels

Within a phase, submodels are stepped one after another, and each sees the cover left by
the ones before it (and the host's own disturbances). **The order submodels run in can
therefore change results**, for example when two submodels both reduce cover, or when one
reads cover that another has reduced. Do not assume your submodel runs first or last, or
that it runs at a fixed position relative to any other submodel, COTS included. Today
submodels run in the order they were attached, but this is an implementation detail of the
host. `record!` is called for every attached submodel after all `step!` calls of the
timestep, so it sees the cover after all submodels have stepped.

### Other hooks

All hooks have no-op defaults; implement the ones you need. In the order the host calls them:

| Hook | Called | Purpose |
|---|---|---|
| `load_inputs(sm, path[, info])` | once, when attached | Load static inputs from the domain data package. `info::DomainInfo` (location ids and timeframe) is optional: the three-argument method falls back to the two-argument one. |
| `validate(sm, inputs, scenarios)` | once per run | Throw an error to reject a scenario table. |
| `prepare(sm, ctx)` | once per run | Build a cache shared read-only by all scenarios and threads. |
| `log_specs(sm, ctx)` | per scenario | Declare output logs (`LogSpec`s). |
| `init_state(sm, ctx, params, rng)` | per scenario | Return the mutable per-scenario state. Return a concretely typed value. |
| `step!(...)` | each timestep, each phase in `phases(sm)` | See above. |
| `record!(sm, bufs, state, tstep)` | each timestep, after all `step!` calls | Write the timestep's values into the log buffers `bufs` (row 1 stays zero: stepping starts at timestep 2). Must not mutate coral cover. |

`parameters(sm)` (scenario factors, as `ParamSpec`s) and `submodel_name(sm)` are declarations rather than calls in the run loop. Each hook is
documented in its docstring.

## Installation

From within the ADRIA.jl monorepo:

```julia
using Pkg
Pkg.develop(path="ADRIAinterfaces")
```

## Tests

```
julia --project=ADRIAinterfaces -e 'using Pkg; Pkg.test()'
```

`test/MockSubmodels.jl` holds mock submodels that ADRIA's own tests reuse.
