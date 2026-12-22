# Crown-of-thorns starfish (COTS)

ADRIA can run a crown-of-thorns starfish (COTS, *Acanthaster* spp.) population at every
location, which grazes coral each year. The population model lives in the
[COTSMod.jl](https://github.com/open-AIMS/COTSMod.jl) package. ADRIA passes it the coral
cover, takes back the coral it ate, and logs the COTS state.

COTS is an ordinary submodel, provided by COTSMod through an ADRIA extension, that you
**attach** to a domain. A domain without it runs the
coral-only model, and results are identical to versions of ADRIA without COTS.

COTS runs through the same submodel hooks as any other submodel (`ADRIAinterfaces`): it
validates its settings, prepares its connectivity, steps after the year's disturbances and
declares its own logs. Its parameters are added to the domain's parameter table when it is
attached.

## Installing it

COTSMod is not in the General registry yet, and ADRIA reaches it only through COTSMod's
`COTSModADRIAExt` extension, which loads when COTSMod and ADRIA are both loaded. Add the
packages to your environment (ADRIAinterfaces is not registered yet either, and Julia only
follows its source URL from a dependency on 1.13 and later, so add it explicitly):

```julia
using Pkg
Pkg.add("ADRIA")
Pkg.add(url="https://github.com/open-AIMS/ADRIA.jl", subdir="ADRIAinterfaces")
Pkg.add(url="https://github.com/open-AIMS/COTSMod.jl")
```

Then load both: `using ADRIA, COTSMod`. If COTSMod is loaded without ADRIA,
`COTSMod.adria_model()` raises an `ArgumentError`.

## Attaching it

Attach the submodel to a fresh domain with `attach!`. It then runs in every scenario of that
domain. Like the coral components, all COTS factors are fixed by default in `sample()`; they
are columns of the scenario table, which must be sampled from the domain after attaching:

```julia
dom = ADRIA.load_domain("path/to/domain", "45")
ADRIA.attach!(dom, COTSMod.adria_model())
scens = ADRIA.sample(dom, 16)
rs = ADRIA.run_scenarios(dom, scens, "45")
```

Values and ranges are set with `overrides`: a scalar holds the factor at that value;
`[nominal, lo, hi]` makes it a sampling range around a nominal value; a `Dict` with
`:nominal`, `:dist` and `:dist_params` also sets the distribution. The overrides are recorded
in the result set's provenance.

```julia
ADRIA.attach!(
    dom, COTSMod.adria_model();
    overrides=Dict(:cots_juvenile_predation => 1.0, :cots_bh_a => [1.5, 1.0, 2.0])
)
```

COTS is on in every scenario of a domain it is attached to. To compare runs with and without
COTS, run a domain without it and one with it, and combine the result sets with
`ADRIA.combine_results`: the logs of the one without COTS are `NaN` in the combined set.

## What happens each year

COTS act after the year's bleaching and cyclone mortality:

1. Each location's COTS population advances one year. It recruits, matures, feeds and
   dies, with feeding and starvation set by the cover of fast-growing coral (the three
   *Acropora* groups) and slow-growing coral (the two massive groups).
2. The coral eaten is removed from that location's cover.
3. COTS larvae disperse between locations. By default they use the domain's connectivity:
   a data package may supply a dedicated COTS connectivity matrix in `cots_connectivity/`,
   otherwise the coral connectivity is used. With the optional reef-scale inputs (see
   [Optional data-package inputs](#optional-data-package-inputs)) larvae can instead
   disperse through annual reef-scale matrices (`cots_larval_conn_mode`), settle only
   through that dispersal (`cots_separated_recruitment`), and be supplemented by
   outbreaks outside the domain (`cots_external_outbreak_production`).

Populations start from COTSMod's default (a random 25% of locations hold 0.1 adults per
hectare) unless the data package supplies starting densities. The locations are the 25% with
the smallest keyed uniform of the COTS stream (see Random seeds), so they are reproducible and
the same on every Julia version.

## Factors

The `cots` component of the parameter table holds every COTS setting as a model factor, so
each one is recorded in the scenario table and the result set.

| Group | Factors |
| --- | --- |
| recruitment | `cots_bh_a`, `cots_bh_b`, `cots_ricker_a`, `cots_ricker_b`, `cots_allee_threshold`, `cots_fecundity_gate` |
| mortality and starvation | `cots_mortality_recruit`, `cots_mortality_juvenile`, `cots_mortality_adult`, `cots_starvation_max_fraction`, `cots_max_food_cover`, `cots_starvation_exponent`, `cots_condition_timescale` |
| feeding | `cots_consumption_rate_fast`, `cots_consumption_rate_slow`, `cots_handling_time`, `cots_consumption_exponent_fast`, `cots_consumption_exponent_slow` |
| immigration | `cots_immigration_base`, `cots_immigration_threshold`, `cots_immigration_exponent` |
| optional mechanisms (0 = off) | `cots_adult_senescence`, `cots_allee_stretched`, `cots_juvenile_predation`, `cots_per_capita_consumption`, `cots_preferred_condition`, `cots_preferred_prey_starvation` |
| reef-scale dispersal and inputs | `cots_separated_recruitment`, `cots_larval_fecundity`, `cots_larval_conn_mode`, `cots_external_outbreak_production`, `cots_initial_state_scale` |
| mechanism parameters | `cots_senescence_age`, `cots_senescence_mortality`, `cots_allee_exponent`, `cots_juvenile_predation_capacity`, `cots_consumption_m2_per_adult_year`, `cots_condition_saturation`, `cots_condition_memory_years`, `cots_starvation_preferred_threshold`, `cots_starvation_memory_years` |

Every factor name starts with `cots_`. The factors that are COTSMod parameters are mapped
to COTSMod's own parameter names by `COTS_PARAM_MAP` in the extension (for example, `cots_mortality_recruit`
is COTSMod's `m1`).

Densities and the Allee threshold are COTS per hectare. The factor bounds are broad
placeholders for sampling, not evidence-derived ranges.

### Calibrated values

Calibrated COTS values are given as `overrides` of `attach!`. A calibration NetCDF
(`calib_params_fn` in `load_domain`) that holds a `cots` variable is refused with an error that
points to `overrides`.

### Random seeds

ADRIA derives each scenario's rng_seed from a hash of its environmental and ecological factor
values, so a counterfactual and its interventions share a rng_seed. The parameters of attached
submodels are left out of the hash, so attaching COTS does not change a scenario's rng_seed.
`ADRIA_RNG_SEED`, when set, is mixed into the hash as a base rng seed.

Submodels draw random numbers from keyed streams (`ctx.streams` in ADRIAinterfaces) that follow
the scenario's rng_seed and the submodel's name, so they do not depend on the order in which
submodels are attached. Draws made with `unit_uniform`, as COTS's are, also do not depend on the
Julia version. COTS uses its stream to choose the locations that start with COTS and, in larval
connectivity mode 2, the annual matrix of each year. A counterfactual and its interventions
therefore share them, and replicates made with `ADRIA_RNG_SEED` also vary the connectivity
history.

The history is not a factor of its own. It is a fixed function of the rng_seed, which is a hash
of the environmental and ecological factors, so a variance-based sensitivity analysis attributes
its variation to those factors (mostly as interaction effects). To separate it, repeat the sample
with several `ADRIA_RNG_SEED` values.

## Outputs

When COTS is attached, the result set holds two extra logs, in the `cots` group of its
submodel logs (`rs.logs.cots`):

- `rs.logs.cots.pop`: COTS density by age class (recruits, juveniles, adults), with dimensions
  timesteps x age class x locations x scenarios, in COTS per hectare;
- `rs.logs.cots.condition`: COTS body condition, with dimensions timesteps x locations x
  scenarios.

Without COTS (and any other submodel with logs), the logs are not created and `rs.logs` is
empty. In a combined result set, scenarios from a source without COTS hold `NaN`.

The logs are stored in a Zarr subgroup of the `logs` group (`logs/cots/pop`,
`logs/cots/condition`): every subgroup of `logs` is a submodel and its arrays are that
submodel's logs. The names inside the group drop the model prefix; the mapping from the
`LogSpec` names of the COTS logs (`cots_pop_log`, `cots_condition_log`) is
`COTS_LOG_NAMES` in the extension. Stores written before logs were grouped, which hold flat
`cots_pop_log` and `cots_condition_log` arrays, load as `rs.logs.cots.pop` and
`rs.logs.cots.condition`.

`rs.cots_pop_log` and `rs.cots_condition_log` are deprecated aliases of these logs (`nothing`
when absent). They emit a deprecation warning (shown when Julia runs with
`--depwarn=yes`, as in the tests); use `rs.logs.cots.pop` and `rs.logs.cots.condition`, and
`haskey(rs.logs, :cots)` to check whether COTS ran (`propertynames(rs)` and
`hasproperty(rs, :cots_pop_log)` no longer list the deprecated names).

## Optional data-package inputs

A data package can carry extra COTS inputs. All are optional; without them COTS runs as
described above. Their layout and formats are in the docstring of `CotsInputs` in the COTSMod extension.

- `cots_connectivity/annual_forcing/`: reef-scale larval connectivity, one matrix per
  year, plus larval supply from outbreaks outside the domain. Needed by separated
  recruitment, the annual connectivity modes and external outbreak supply.
- `cots_initial_state.csv`: starting densities per location (scaled by
  `cots_initial_state_scale`).
- `cots_larval_survival.csv`: larval survival multipliers per location and year.
- `cots_settlement_modifier.csv`: settlement multipliers per location.

`cots_larval_conn_mode` selects the connectivity: 0 uses the mean matrix, 1 steps through
the annual matrices in turn, and 2 draws one each year using the scenario's random numbers.
Unsupported combinations (for example separated recruitment without annual connectivity)
are rejected before any scenario runs.

## Not yet included

COTS control (culling) is not yet part of ADRIA. It is being developed and calibrated in
[COTSMod-Calibration](https://github.com/open-AIMS/COTSMod-Calibration) for a fine-scale
Lizard Island domain.
