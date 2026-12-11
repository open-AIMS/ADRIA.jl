# Fixed-seed regression test of the COTS submodel (COTS on and off).
#
# The reference values were regenerated on Julia 1.13.4 (see EXPECTED). A refactor that is
# meant to leave results unchanged must keep them: sums and extrema agree to rtol=1e-12 on
# 1.13 and for COTS-off on all versions, with coarse tolerances for COTS-on elsewhere (see
# `check`). Exact equality of floating-point sums can differ across CPUs and Julia
# versions; the bit-exact comparison is the baseline regression harness in test/regression/.
#
# To regenerate the reference values after an intended change in results (this needs
# sign-off: see docs/src/development/development_setup.md), run this file with the
# environment variable COTS_REGRESSION_PRINT=true and paste the printed `EXPECTED` block
# over the old one.
#
# Scenarios use derived per-scenario seeds unless stated. The results do not depend on the
# number of Julia threads, so the same values must hold for serial and threaded test runs.
using Random
using Test
using ADRIA

if !@isdefined(TEST_DOMAIN_PATH)
    const TEST_DOMAIN_PATH = joinpath(pkgdir(ADRIA), "test", "data", "Test_domain")
end
@isdefined(with_temp_output_dir) || include(joinpath(@__DIR__, "..", "output_sandbox.jl"))

# Printed by this file (COTS_REGRESSION_PRINT=true): (sum, minimum, maximum). Regenerated on
# Julia 1.13.4, the reference version (other versions get coarse tolerances for COTS-on
# cases); main at 47aa93686 prints identical values.
const EXPECTED = Dict{String,NTuple{3,Float64}}(
    "td_cover_off1" => (185.06570051028393, 0.0, 0.6361874341964722),
    "td_cover_off2" => (137.23470478484523, 0.0, 0.5700444579124451),
    "td_cover_on1" => (182.66809507808648, 0.0, 0.6250181198120117),
    "td_cover_on2" => (136.7465579144482, 0.0, 0.5700624585151672),
    "td_pop_on1" => (4.371739282068449, 0.0, 0.012000000104308128),
    "td_pop_on2" => (1.7520945164965884, 0.0, 0.09001278877258301),
    "td_cond_on1" => (419.53832054696977, 0.0, 0.9997701644897461),
    "td_cond_on2" => (325.56291886931285, 0.0, 0.9999986290931702),
    "td_cover_off1_seed123" => (185.06684342375956, 0.0, 0.6361715793609619),
    "td_cover_on1_seed123" => (182.6290912006516, 0.0, 0.6250007152557373),
    "td_pop_on1_seed123" => (4.461096832626958, 0.0, 0.022473735734820366),
    "pkg_pop1" => (1168.1821847551319, 0.0, 21.779870986938477),
    "pkg_cover1" => (54.31623769433645, 0.0, 0.44789180159568787),
    "pkg_pop2" => (538.1780502438974, 0.0, 6.544388294219971),
    "pkg_cover2" => (66.51424795271305, 0.0, 0.44789180159568787),
    "pkg_pop3" => (539.1414117617686, 0.0, 6.559757232666016),
    "pkg_cover3" => (66.4500939064892, 0.0, 0.44789180159568787),
    "pkg_pop4" => (539.7067135808627, 0.0, 7.235876560211182),
    "pkg_cover4" => (66.44270263962972, 0.0, 0.44789180159568787),
    "pkg_cover_off" => (136.78537853142188, 0.0, 0.5669973492622375)
)
@testset "COTS regression (fixed seeds)" begin
    # (sum, minimum, maximum) of an array, accumulated in Float64
    summary_of(x) = (sum(Float64, x), Float64(minimum(x)), Float64(maximum(x)))
    printing = get(ENV, "COTS_REGRESSION_PRINT", "false") == "true"
    printed = Pair{String,Any}[]
    # The expected values were generated on Julia 1.13 (see the header)
    is_reference_julia = VERSION.major == 1 && VERSION.minor == 13
    # `loose` applies on Julia versions other than the reference, for COTS-on results only:
    # the stochastic COTS dynamics draw differently there (COTS-off results are identical
    # across versions), so only a coarse agreement is checked. `nothing` skips the comparison
    # of values (all must still be finite and non-negative).
    function check(name, actual; loose=0.0)
        if printing
            push!(printed, name => actual)
            return nothing
        end
        expected = collect(EXPECTED[name])
        if loose == 0.0 || is_reference_julia
            @test all(isapprox.(collect(actual), expected; rtol=1e-12, atol=1e-12))
        elseif loose isa Real
            @test all(isapprox.(collect(actual), expected; rtol=loose, atol=1e-12))
        else
            @test all(isfinite, actual) && all(>=(0), actual)
        end
    end
    function run_in_scratch(dom, scens)
        return with_temp_output_dir(() -> ADRIA.run_scenarios(dom, scens, "45"))
    end
    cover(rs, i) = rs.outcomes[:relative_cover][scenarios = i].data
    # Total relative cover over time and locations of scenario `i`
    total_cover(rs, i) = sum(Float64, cover(rs, i))

    dom = ADRIA.load_domain(TEST_DOMAIN_PATH, "45")

    # Rows 1-2 with COTS off and on (row 4 also with juvenile predation); the on/off pairs
    # share their parameters other than COTS factors and therefore their derived seeds.
    Random.seed!(20261022)
    base = ADRIA.sample(dom, 2)
    scens = vcat(base, base)
    scens.cots_on[3:4] .= 1
    scens.cots_juvenile_predation[4] = 1
    rs = run_in_scratch(dom, scens)

    @testset "Test_domain, derived seeds" begin
        @test haskey(rs.logs, :cots)
        @test all(rs.logs.cots.pop[scenarios = 1].data .== 0.0)
        @test all(rs.logs.cots.pop[scenarios = 2].data .== 0.0)
        check("td_cover_off1", summary_of(cover(rs, 1)))
        check("td_cover_off2", summary_of(cover(rs, 2)))
        check("td_cover_on1", summary_of(cover(rs, 3)), loose=0.1)
        check("td_cover_on2", summary_of(cover(rs, 4)), loose=0.1)
        check("td_pop_on1", summary_of(rs.logs.cots.pop[scenarios = 3].data), loose=nothing)
        check("td_pop_on2", summary_of(rs.logs.cots.pop[scenarios = 4].data), loose=nothing)
        check(
            "td_cond_on1",
            summary_of(rs.logs.cots.condition[scenarios = 3].data),
            loose=0.05
        )
        check(
            "td_cond_on2",
            summary_of(rs.logs.cots.condition[scenarios = 4].data),
            loose=0.05
        )
    end

    @testset "COTS lowers coral cover" begin
        # The pairs differ only in COTS (same derived seed), so COTS is the only cause
        for (off, on) in ((1, 3), (2, 4))
            @test total_cover(rs, on) < total_cover(rs, off)
        end
    end

    @testset "Test_domain, fixed ADRIA_RNG_SEED" begin
        rs_seed = withenv("ADRIA_RNG_SEED" => "123") do
            run_in_scratch(dom, scens[[1, 3], :])
        end
        check("td_cover_off1_seed123", summary_of(cover(rs_seed, 1)))
        check("td_cover_on1_seed123", summary_of(cover(rs_seed, 2)), loose=0.1)
        check(
            "td_pop_on1_seed123",
            summary_of(rs_seed.logs.cots.pop[scenarios = 2].data),
            loose=nothing
        )
    end

    @testset "data package inputs: forcing modes, derived and fixed larval seeds" begin
        @isdefined(make_cots_test_package) ||
            include(joinpath(@__DIR__, "..", "io", "cots_test_package.jl"))
        pkg_dom = ADRIA.load_domain(
            make_cots_test_package(joinpath(mktempdir(), "Test_domain")), "45"
        )
        Random.seed!(20261024)
        pkg = ADRIA.sample(pkg_dom, 2)[1:1, :]
        pscens = vcat(pkg, pkg, pkg, pkg, pkg)
        pscens.cots_on[1:4] .= 1
        pscens.cots_separated_recruitment[2:4] .= 1
        pscens.cots_larval_fecundity[2:4] .= 20.0
        pscens.cots_larval_conn_mode[3:4] .= [1, 2]
        pscens.cots_larval_conn_seed[4] = 20260930  # row 5 (COTS off) also has the package
        prs = run_in_scratch(pkg_dom, pscens)
        for i in 1:4
            check(
                "pkg_pop$i", summary_of(prs.logs.cots.pop[scenarios = i].data); loose=0.01
            )
            check("pkg_cover$i", summary_of(cover(prs, i)); loose=0.01)
        end
        check("pkg_cover_off", summary_of(cover(prs, 5)))
        @test all(prs.logs.cots.pop[scenarios = 5].data .== 0.0)
        # COTS lowers cover with the package inputs too (row 5 is row 1 with COTS off)
        @test total_cover(prs, 1) < total_cover(prs, 5)
    end

    if printing
        println("const EXPECTED = Dict{String,NTuple{3,Float64}}(")
        for (k, v) in printed
            println("    ", repr(k), " => ", repr(v), ",")
        end
        println(")")
    end
end
