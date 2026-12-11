# Architectural overview

ADRIA consists of three overarching components:

1. a set of Multi-Criteria Decision Analysis methods used to emulate decision-makers
2. a coral ecosystem model (referred to as ADRIAmod)
3. a suite of analysis and assessment methods

Each component may be applied separately, or altogether to perform an end-to-end analysis.
This page documents the underlying architectural implementation of ADRIA, detailing how the above
components interact.

## General Structure

The primary purpose of ADRIA is to support reef restoration and adaptation through the development
of robust intervention strategies under deep uncertainty. Here, "robustness" refers to the ability
of an intervention strategy to meet desired outcomes under uncertain future conditions, which
themselves are unknown and may be unexpected. To do so, ADRIA adopts an Exploratory Scenario
Modelling framework to explore the range of possible futures and their outcomes.

Exploratory Scenario Modelling (ESM) itself leverages uncertainty and sensitivity analysis (UA/SA).
Uncertainty analysis quantifies the variability of uncertainties in a given system and its
expected range of outcomes. Sensitivity analysis examines the effect of a change in a model's
inputs to its outputs. Common workflows to such analyses involve a three-step process (as
discussed in Pianosi et al., 2016):

1. Input sampling
2. Model evaluation
3. Post-processing

When ADRIA is applied in its entirety, "input sampling" is analogous to scenario generation: all
model factors (the inputs) are collated and are sampled through a quasi-monte carlo process.
The Sobol' sampling method is adopted as the default, although any method provided by the
[QuasiMonteCarlo.jl](https://github.com/SciML/QuasiMonteCarlo.jl) package can be used.
Sample adjustment is required to map sampled values (which are continuous) to categorical or
whole number values (e.g., Baroni and Tarantola, 2014) as may be expected by some
factors. Values are also adjusted to avoid implausible factor combinations, such as active
intervention factors in the case of non-intervention scenarios.

Model evaluation is simply running the model with the generated scenario set.

Post-processing is the analysis and visualization step.

## Model Factors

Factors in ADRIA are defined across four sub-components:

1. Intervention
2. CriteriaWeights
3. EnvironmentalLayer
4. Coral

Each sub-component is represented by a struct with fields for each parameter. The `Intervention`
sub-component holds parameters that define a given adopted intervention strategy/option: how
many (and type of) corals are to be deployed via coral aquaculture, the length of any deployment, the start/end years,
and so on. When a 5D DHW dataset (containing MCB durations and albedo levels) is loaded, ADRIA
dynamically populates additional MCB-specific intervention factors (prefixed with `iv_MCB_`).
These factors are used in a "Temporal Splicing" approach, where the environmental conditions
switch between a baseline and a treated slice according to the specified intervention strategy.
See [Marine Cloud Brightening (MCB) Scenarios](@ref) for more details.
 The `CriteriaWeights` sub-component relates to the preferences for the Multi-Criteria
Decision Analysis methods, further detailed in [Dynamic Multi-Criteria Decision Analysis](@ref). For the ADRIA ecosystem model
(ADRIAmod), `EnviromentalLayer` relate to the environmental scenarios available for a given
simulation (a time series of DHW and Wave stress), itself determined on the loading of data
(see [Running scenarios](@ref)).

The `Coral` sub-component relates to ADRIAmod, currently representing six coral species:

1. Arborescent Acropora
2. Tabular Acropora
3. Corymbose Acropora
4. Corymbose non-Acropora
5. Small massives and encrusting
6. Large massives

ADRIAmod represents these across six size classes, with six parameter sets for each coral
species and size class. These six parameter sets are further detailed in [Model Factors](@ref),
however, it results in a large number of unique factors (6 groups x 6 size classes x 6 parameters: 216 factors).
Instead of specifying all coral factors by hand, ADRIA auto-generates the `Coral` and
`GrowthAcceleration` sub-components from a common template (`_build_coral_fields` and
`_build_growth_acceleration_fields`, which generate both the struct and the rows of the
parameter table).
Through discussion with expert stakeholders, factor bounds were set to +/- 10% of their
default values following a triangular distribution, the peak of which is the default value.

Each factor is declared with a `Factor`, a wrapper around the `Param` type of
[ModelParameters.jl](https://github.com/rafaqz/ModelParameters.jl). A `Factor` requires
ADRIA-specific metadata to be provided alongside the default value for a given model factor.
These include the assumed distribution of the factor, distribution factors (principally the
lower and upper bounds), and a human-readable name and description. An example from the
`Intervention` sub-component is shown below. `Factor`/`Param` are used to declare defaults and
validate metadata only: a Domain does not hold a `ModelParameters.Model`.

```julia
guided::Param = Factor(
    0;
    ptype="ordered categorical",
    dist=CategoricalDistribution,
    dist_params=(-1.0, 0.0, 1.0),
    name="Guided",
    description="Intervention effort level: -1 no intervention (counterfactual), 0 unguided, 1 guided (MCDA-driven)."
)
```

Note that factor values are provided as floats - even where discrete values are expected -
to maintain type stability. Mixing floats with integers will lead to an error. Similarly,
values used to update the model should always be floats.

The factors of all sub-components are held by the Domain in one table (a `DataFrame` with a row per
factor: its value, distribution, bounds, name and description). The table is built from the
sub-component definitions above when the Domain is created, and is the source of truth for factor
values and bounds from then on: `model_spec(dom)` returns it (with derived lower/upper bounds),
`component_params(dom, Component)` returns the rows of one sub-component, and `update!(dom, spec)`,
`update_params!(dom, scenario_row)` and `fix_factor!` write to it. Changing a default in a
sub-component definition therefore changes the table of every Domain created afterwards.

The table is a `SpecStore` (`src/spec_table.jl`) wrapping a `DataFrame` with one row per factor, in
component order (`EnvironmentalLayer`, `Intervention`, `CAqCriteriaWeights`, `FogCriteriaWeights`,
`LvMCriteriaWeights`, `DepthThresholds`, `Coral`, `GrowthAcceleration`, `DepthAttenuation`,
`LowDHWBleaching`), followed by the parameters of the submodels attached with `attach!`, one component per submodel in attach order. Its columns are `component`, `fieldname`, `val` (always `Float64`),
`ptype`, `dist`, `dist_params`, `default_dist_params`, `direction` (criteria weights only), `name` and
`description`; `model_spec` adds `lower_bound`, `upper_bound` and `is_constant`. Calibration overrides are
applied while the rows are built. `update_params!` matches by factor name and errors on unknown names.
A shallow `copy` of a Domain shares its table with the original; use `deepcopy` for an independent Domain.

!!! warning "Migration: `Model`/`Param` access removed"
    `dom.model`, the `Model` type, access to a Domain's `Param`s, and `component_params(::Model)`
    have been removed (`dom.model` throws an error naming the replacements). Use `model_spec(dom)`
    to read the table, `component_params(dom, Component)` for one sub-component, and
    `update!(dom, spec)` / `update_params!(dom, row)` to change values.

Combinations of the realized factor values then represent a "scenario".

!!! note "Parameter Collation and Scenario Generation"
    See [Cookbook examples](@ref) for an example how-to on collating model factors and
    generating samples.

### Conditional sampling dependencies

Many model factors only matter under a subset of scenario regimes — coral aquaculture deployment
factors have no effect on a counterfactual scenario, and criteria weights have no effect
unless a `guided` MCDA approach is active. Sampling every factor unconditionally would
waste sample budget on combinations that can't affect model output, and would dilute
sensitivity/PAWN analyses with dead dimensions. ADRIA instead resolves these dependencies
automatically, as early as it safely can:

```
   model spec (all factors)
            |
            v
  +----------------------+
  |  fix known-inactive   |   pre-sampling: factors are fixed to a
  |  factors to constants |   constant and never sampled at all
  +----------------------+
            |
            v
     QMC sampling (Sobol' / LHS / ...)
            |
            v
  +----------------------+
  |  zero/adjust factors  |   post-sampling: fixes applied per-row,
  |  that depend on drawn |   using each scenario's own drawn values
  |  values               |
  +----------------------+
            |
            v
      scenario DataFrame
```

The split exists because not every dependency can be resolved before sampling — some only
depend on a setting fixed for the whole call (e.g. `guided` in `sample_cf`), which can be
resolved up-front, while others depend on a value that's only known once a row has
actually been sampled (e.g. whether a *drawn* `fogging` value happens to be `0`), which
can only be resolved afterwards, row by row.

!!! note "Where this lives"
    - `src/io/sampling/sampling_dependencies.jl` — pre-sampling: fixes spec columns to
      constants before sampling begins.
    - `src/io/sampling/sampling_transforms.jl` — post-sampling: zeroes/adjusts sampled
      values row-wise, in `_apply_transforms!` (ordering here is load-bearing — see its
      docstring).

Both stages share the same declarative rule format — a table of parent → child rules,
each checking whether `child` is active given a known `parent` value:

| Field    | Meaning                                                              |
|----------|-----------------------------------------------------------------------|
| `parent` | Factor whose value the rule checks                                    |
| `child`  | Factor (or named group of factors) to fix if inactive                 |
| `op`     | Comparison applied to `parent`'s value (e.g. `:eq`, `:gt`)            |
| `value`  | Threshold/comparison value passed to `op`                             |
| `negate` | Invert the result of `op`, for rules more naturally stated as "inactive when..." |
| `fix_to` | Constant `child` is set to when inactive                              |

A fixed-point loop applies these rules pre-sampling (a fixed child can itself gate further
rules), and `_validate_dependencies` checks the table for unknown parents/ops/children,
cycles, and rules that would fix the same column to conflicting values. To add a new
dependency: if it depends on `guided` and is knowable before sampling, add it to
`sampling_dependencies.jl`; otherwise add it to `sampling_transforms.jl` — see the header
comment in `sampling_dependencies.jl` for a worked example.

!!! warning "Effect on Sobol' sampling"
    Both pre- and post-sampling adjustment break the low-discrepancy structure of the
    Sobol' sequence used for scenario generation. Adjusted scenario sets must **not** be
    treated as valid Sobol' samples for the purpose of estimating Sobol' sensitivity
    indices. This is why PAWN (Pianosi and Wagener 2015, 2018), a distribution-based
    method, is used for sensitivity analysis instead of Sobol' indices — see
    [Generating scenarios](@ref).

# References

Pianosi, F., K. Beven, J. Freer, J. W. Hall, J. Rougier, D. B. Stephenson, and T. Wagener. 2016.
Sensitivity analysis of environmental models: A systematic review with practical workflow.
Environmental Modelling & Software 79:214–232.
