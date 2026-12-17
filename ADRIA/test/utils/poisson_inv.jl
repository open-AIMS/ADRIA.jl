using Test
using ADRIA
using ADRIA.Distributions

@testset "poisson_inv" begin
    us = [1e-9, 1e-4, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 1 - 1e-4, 1 - 1e-9]

    # Exact below the switch (away from pmf ties, where float rounding could differ)
    for λ in (1e-3, 0.1, 1.0, 5.5, 20.0, 39.9, prevfloat(40.0)), u in us
        @test ADRIA.poisson_inv(λ, u) == quantile(Poisson(λ), u)
    end

    # Approximate above it: within one count, and the distribution function is close
    for λ in (40.0, 100.0, 1e3, 1e5, 1e7, 1e8), u in us
        q = ADRIA.poisson_inv(λ, u)
        @test abs(q - quantile(Poisson(λ), u)) <= 1.0
    end
    function approx_cdf(λ, k)
        lo, hi = 0.0, 1.0
        for _ in 1:60
            m = (lo + hi) / 2
            ADRIA.poisson_inv(λ, m) <= k ? (lo = m) : (hi = m)
        end
        return lo
    end
    for λ in (40.0, 100.0, 1e4)
        ks = floor(Int, λ - 6sqrt(λ)):ceil(Int, λ + 6sqrt(λ))
        @test maximum(abs(approx_cdf(λ, k) - cdf(Poisson(λ), k)) for k in ks) < 1e-4
    end

    # Mean and variance of the induced distribution match the Poisson (no lattice bias)
    for λ in (40.0, 100.0, 1e4)
        ks = floor(Int, λ - 8sqrt(λ)):ceil(Int, λ + 8sqrt(λ))
        p = diff([0.0; [approx_cdf(λ, k) for k in ks]])
        μ = sum(p .* ks)
        @test isapprox(μ, λ; atol=1e-6)
        @test isapprox(sum(p .* (ks .- μ) .^ 2), λ; atol=1e-3)
    end

    @test ADRIA.poisson_inv(0.0, 0.5) == 0.0
    @test ADRIA.poisson_inv(-1.0, 0.5) == 0.0
    @test_throws DomainError ADRIA.poisson_inv(NaN, 0.5)
    @test_throws DomainError ADRIA.poisson_inv(Inf, 0.5)

    # Finite at the extreme uniforms unit_open can return, and within the far tail of the
    # distribution (Distributions.quantile is itself inaccurate that close to 1)
    u_lo, u_hi = 2.0^-53, 1 - 2.0^-53
    @test all(
        isfinite(ADRIA.poisson_inv(λ, u)) for λ in exp10.(range(-6, 8; length=200)),
        u in (u_lo, u_hi)
    )
    for λ in (1.0, 10.0, 39.0, 1e3, 1e6)
        @test abs(ADRIA.poisson_inv(λ, u_hi) - λ) <= 9sqrt(λ) + 10
    end

    # The step across the switch is at most one
    switch_step(u) = ADRIA.poisson_inv(40.0, u) - ADRIA.poisson_inv(prevfloat(40.0), u)
    @test all(abs(switch_step(u)) <= 1 for u in range(1e-6, 1 - 1e-6; length=2001))

    # Monotone in u and in λ (step of at most one allowed at the branch switch)
    for λ in (0.5, 7.0, 39.0, 41.0, 500.0)
        q = ADRIA.poisson_inv.(λ, range(1e-6, 1 - 1e-6; length=400))
        @test issorted(q)
    end
    for u in (0.05, 0.5, 0.95)
        below = ADRIA.poisson_inv.(range(0.01, 39.99; length=400), u)
        above = ADRIA.poisson_inv.(range(40.0, 2000.0; length=400), u)
        @test issorted(below)
        @test issorted(above)
        @test above[1] >= below[end] - 1.0
    end
end
