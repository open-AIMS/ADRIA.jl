# Inverse CDF (quantile function) of the Poisson distribution.
# Pure numerics: no random number generation, hashing or RNG seeds live here. Turning a
# uniform `u` into a count is this file; where `u` comes from is `common_random_numbers.jl`.

using SpecialFunctions: erfcinv

# Exact pmf summation below this λ (cost ~λ terms); Cornish-Fisher expansion from here on
const POISSON_INV_SWITCH = 40.0

"""
    poisson_inv(λ::Float64, u::Float64)::Float64

Quantile of `Poisson(λ)` at `u ∈ (0, 1)`: the smallest `k` with `P(K ≤ k) ≥ u`, so that
`poisson_inv(λ, u)` with `u` uniform on (0, 1) is Poisson distributed ("inversion method").
Returns 0 for `λ <= 0` and throws a `DomainError` if `λ` is not finite.

- `λ < $(Int(POISSON_INV_SWITCH))`: exact, by summing the probability mass function (pmf) from
  `k = 0` upwards. For `u` within about `1e-12` of 1, Float64 rounding of the running
  sum can shift the result by a few counts.
- `λ ≥ $(Int(POISSON_INV_SWITCH))`: Cornish-Fisher expansion of the quantile function to order
  `λ^-1/2`, evaluated at the continuity-corrected point and rounded to the nearest
  integer. With

  - `s = √λ`, the standard deviation of `Poisson(λ)` (its variance equals `λ`),
  - `Φ`, the cumulative distribution function of the standard normal distribution (mean 0,
    standard deviation 1), and `Φ⁻¹` its inverse (the normal quantile function, computed
    with `erfcinv`),
  - `z = Φ⁻¹(u)`, the number of standard deviations from the mean at which a normal
    distribution has cumulative probability `u` (`u = 0.5` gives `z = 0`, `u = 0.975`
    gives `z ≈ 1.96`),

  the approximate quantile before rounding is

      x = λ + s·z + (z²-1)/6 - (z³+2z)/(72s)

  The first two terms are the normal approximation `λ + s·z`. The others correct for the
  skewness (`1/s`) and excess kurtosis (`1/λ`) of the Poisson,
  `(z²-1)/6 + (z³-3z)/(24s) - (2z³-5z)/(36s)`, and for the lattice (Sheppard) term
  `-z/(24s)`; without the latter the variance is `λ + 1/12`. All these terms add up to the
  cubic above. The polynomials in `z` are the probabilists' Hermite polynomials (`z²-1` is
  `He₂`, `z³-3z` is `He₃`), written out as plain powers. The total-variation distance to
  the exact Poisson is about 6e-5 at the switch and falls as `λ^(-3/2)`.

Non-decreasing in `u`, and in `λ` except for steps of one at the switch
(`λ = $(Int(POISSON_INV_SWITCH))`) and in that extreme upper tail.

# Arguments
- `λ` : Mean (and variance) of the Poisson distribution, i.e. the expected number of
    events (here, of recruits). Must be finite; values `<= 0` give 0.
- `u` : Uniform number in the open interval (0, 1), e.g. from `unit_open`. It is not
    checked: outside (0, 1) the result is not meaningful.

# References
1. Devroye, L. (1986). Non-Uniform Random Variate Generation. Springer. Inversion by
   sequential search for discrete distributions (ch. III) and the Poisson distribution
   (ch. X).
2. Fisher, R. A. & Cornish, E. A. (1960). The percentile points of distributions having
   known cumulants. Technometrics 2(2), 209-225; and Cornish, E. A. & Fisher, R. A.
   (1938). Moments and cumulants in the specification of distributions. Revue de
   l'Institut International de Statistique 5, 307-320.
3. Abramowitz, M. & Stegun, I. A. (1964). Handbook of Mathematical Functions, ch. 26
   (Cornish-Fisher expansion of percentiles).
4. R's `qpois` (nmath/qpois.c, qDiscrete_search.h) starts from the two-term (skewness-only)
   Cornish-Fisher value and then searches with the exact distribution function; this
   function uses a higher-order expansion and stops there.
"""
@inline function poisson_inv(λ::Float64, u::Float64)::Float64
    isfinite(λ) || throw(DomainError(λ, "λ must be finite"))
    λ <= 0.0 && return 0.0
    if λ < POISSON_INV_SWITCH
        k = 0
        p = exp(-λ)
        F = p
        while u > F
            k += 1
            p *= λ / k
            # Near u = 1 the rounded sum can stop growing below u
            F + p == F && break
            F += p
        end
        return Float64(k)
    end

    z = -sqrt(2.0) * erfcinv(2u)
    s = sqrt(λ)
    x = λ + s * z + (z^2 - 1) / 6 - (z^3 + 2z) / (72s)
    return max(0.0, floor(x + 0.5))
end
