# Pinned baseline driver: runs a small fixed-seed ensemble on an ADRIA checkout.
#
#   julia --project=<checkout>/ADRIA -t4 driver.jl <checkout>/ADRIA <outdir>
#
# Writes one result store per case under <outdir>/<case>/ (ADRIA_OUTPUT_DIR is set per
# case) and <outdir>/META (Julia version and thread count of this process). Nothing is
# written inside the checkout. The same driver runs on checkouts where COTS is switched per
# scenario by the `cots_on` factor (before stage 3b-ii) and where it is a submodel attached
# with `attach!` (after); the ensemble is the same. Cases:
#   cots_off  8 guided scenarios without COTS (no COTS logs in the store).
#   cots_on   the same 8 scenarios and 4 unguided ones with COTS (juvenile predation on for
#             half of the guided ones): outcomes, ranks, intervention logs and COTS logs.
#   overrides 4 guided scenarios with COTS and `cots_juvenile_predation` = 1 and
#             `cots_bh_a` = 1.2: attach overrides against the same values in the scenarios.
#   attached  4 guided scenarios without COTS, then 4 with COTS, each on a domain with
#             `ShrinkMock(0.1)` attached (defined below, so the reference and the candidate
#             run identical mock code whatever the checkout's test support holds): exercises
#             the submodel hook path (step, decrease-only check, record) and the propagation
#             of the reduced cover. Needs `attach!` and the ADRIAinterfaces hook API in the
#             checkout.
#
# The scenario tables of the two sides differ by the COTS factor columns (`cots_on` and the
# others before; the others only after, and none for a domain without COTS), so compare with
# `--ignore-factor-prefix cots_`.
#
# Per-stage variants: if a stage renames accessors, copy this file to e.g. driver_stage1.jl
# and point ADRIA_REGRESSION_DRIVER at it (see README.md). Keep the ensemble identical.
using Random
using ADRIA
using ADRIA: ADRIAinterfaces

# Where COTS is COTSMod's extension (stage 3c) the environment holds COTSMod: load it here,
# at top level, so the extension's methods are visible to everything that runs later
if !isdefined(ADRIA, :CotsSubmodel) && !isnothing(Base.find_package("COTSMod"))
    @eval using COTSMod
end

"""
Pinned copy of `ShrinkMock` from ADRIAinterfaces/test/MockSubmodels.jl (as of the hook
plumbing, 331795c88): reduces all cover by `frac` at `AfterDisturbances`. Kept here, not
included from the checkout, so that a change to the checkout's mocks cannot change the
`attached` case. Uses only interface functions present since the hook plumbing landed;
all of them are qualified, so the checkout's exports do not matter.
"""
module PinnedShrinkMock
using Random
using ADRIA: ADRIAinterfaces
const AI = ADRIAinterfaces

struct ShrinkMock <: AI.Submodel
    frac::Float64
end
mutable struct MockState
    nsteps::Int
    last_tstep::Int
end
AI.phases(::ShrinkMock) = (AI.AfterDisturbances(),)
AI.submodel_name(::ShrinkMock) = :shrink_mock
AI.parameters(::ShrinkMock) = AI.ParamSpec[]
if isdefined(AI, :active)
    AI.active(::ShrinkMock, ::NamedTuple) = true
end
AI.load_inputs(::ShrinkMock, path::AbstractString) = (; path=String(path))
AI.prepare(::ShrinkMock, ctx::AI.SubmodelContext) = (; n_locs=ctx.n_locs)
function AI.log_specs(::ShrinkMock, ctx::AI.SubmodelContext)
    return [
        AI.LogSpec(:mock_cover, [:timesteps], [ctx.tf]; units="m2"),
        AI.LogSpec(:mock_calls, [:timesteps], [ctx.tf])
    ]
end
function AI.init_state(
    ::ShrinkMock, ::AI.SubmodelContext, ::NamedTuple, ::Random.AbstractRNG
)
    return MockState(0, 0)
end
function AI.step!(
    sm::ShrinkMock, ::AI.AfterDisturbances, state::MockState, ::AI.SubmodelContext,
    view::AI.CoralStepView, tstep::Int, year::Int
)::Nothing
    c = AI.cover(view)
    @inbounds for i in eachindex(c)
        c[i] *= (1.0 - sm.frac)
    end
    state.nsteps += 1
    state.last_tstep = tstep
    return nothing
end
function AI.record!(::ShrinkMock, bufs::NamedTuple, state::MockState, tstep::Int)::Nothing
    bufs.mock_calls[tstep] = state.nsteps
    bufs.mock_cover[tstep] = state.last_tstep
    return nothing
end
end # module
using .PinnedShrinkMock: ShrinkMock

const N_GUIDED = 8
const N_UNGUIDED = 4
const SEED = 20261116
const SHRINK_FRAC = 0.1

"""Whether COTS is switched by a `cots_on` factor (checkouts before stage 3b-ii)."""
const LEGACY_COTS = isdefined(ADRIA, :CotsParams)

if !LEGACY_COTS && !isdefined(ADRIA, :CotsSubmodel) && !isdefined(Main, :COTSMod)
    throw(
        ArgumentError(
            "This checkout has no COTS adapter in ADRIA, and COTSMod is not in the " *
            "environment. Set ADRIA_REGRESSION_COTSMOD to a COTSMod checkout that provides " *
            "the ADRIA extension."
        )
    )
end

"""
    cots_model()

The COTS submodel to attach: `ADRIA.CotsSubmodel()` where the adapter lives in ADRIA
(stage 3b-ii), or `COTSMod.adria_model()` where it is COTSMod's extension (stage 3c; the
environment then holds COTSMod).
"""
function cots_model()
    isdefined(ADRIA, :CotsSubmodel) && return ADRIA.CotsSubmodel()
    return COTSMod.adria_model()
end

"""
    cots_domain(path, extra...; overrides)

A fresh domain with the submodels `extra` attached, and COTS attached (with `overrides`)
unless the checkout has the `cots_on` factor, where COTS needs no attaching.
"""
function cots_domain(path::String, extra...; overrides=Dict{Symbol,Any}())
    dom = ADRIA.load_domain(path, "45")
    LEGACY_COTS || ADRIA.attach!(dom, cots_model(); overrides=overrides)
    for sm in extra
        ADRIA.attach!(dom, sm)
    end
    return dom
end

"""
    with_cots(scens, dom; factors...)

The scenarios `scens` (sampled from a domain without COTS) for the domain `dom`, with COTS
on in all of them and the COTS factors `factors` set. Before stage 3b-ii, the `cots_on`
column switches COTS on; after, the domain's COTS columns are added at its table values.
"""
function with_cots(scens, dom; factors...)
    out = copy(scens)
    if LEGACY_COTS
        out.cots_on .= 1
    else
        ms = ADRIA.model_spec(dom)
        for r in eachrow(ms[ms.component .== "cots", :])
            out[!, r.fieldname] .= r.val
        end
    end
    for (k, v) in factors
        out[!, k] .= v
    end
    return out
end

function build_cases(dom)
    Random.seed!(SEED)
    guided = ADRIA.sample_guided(dom, N_GUIDED)
    unguided = ADRIA.sample_unguided(dom, N_UNGUIDED)
    LEGACY_COTS && (guided.cots_on .= 0)
    return guided, unguided
end

function main(checkout::String, outdir::String)
    mkpath(outdir)
    # Apply the default configuration now: otherwise the first run_scenarios call does it
    # and overrides ADRIA_OUTPUT_DIR (the cwd must not hold a config.toml; the runner uses
    # an empty scratch dir)
    ADRIA.setup()
    path = joinpath(checkout, "test", "data", "Test_domain")
    dom = ADRIA.load_domain(path, "45")
    guided, unguided = build_cases(dom)

    dom_on = cots_domain(path)
    on = with_cots(guided, dom_on)
    on.cots_juvenile_predation[1:2:end] .= 1
    unguided_on = with_cots(unguided, dom_on)

    dom_ovr = cots_domain(
        path; overrides=Dict(:cots_juvenile_predation => 1.0,
            :cots_bh_a => 1.2)
    )
    ovr = with_cots(guided[1:4, :], dom_ovr; cots_juvenile_predation=1.0, cots_bh_a=1.2)

    shrink = ShrinkMock(SHRINK_FRAC)
    dom_shrink = cots_domain(path, shrink)
    dom_shrink_off = ADRIA.load_domain(path, "45")
    ADRIA.attach!(dom_shrink_off, shrink)

    cases = Dict(
        "cots_off" => (dom, guided),
        "cots_on" => (dom_on, vcat(on, unguided_on)),
        "overrides" => (dom_ovr, ovr),
        "attached" => (dom_shrink, with_cots(guided[1:4, :], dom_shrink)),
        "attached_off" => (dom_shrink_off, guided[1:4, :])
    )
    for name in sort!(collect(keys(cases)))
        case_dir = joinpath(outdir, name)
        mkpath(case_dir)
        d, scens = cases[name]
        withenv("ADRIA_OUTPUT_DIR" => case_dir) do
            t = @elapsed ADRIA.run_scenarios(d, scens, "45"; show_progress=false)
            println("case $(name): $(size(scens, 1)) scenarios, $(round(t; digits=1)) s")
        end
    end
    # Run metadata of this process (run_regression.sh appends the driver and the source):
    # recorded here, so it is the Julia and thread count that produced the results
    write(
        joinpath(outdir, "META"),
        "julia_version=$(VERSION)\nthreads=$(Threads.nthreads())\n"
    )
    return nothing
end

main(abspath(ARGS[1]), abspath(ARGS[2]))
