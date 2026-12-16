# Inverse CDF (quantile function) of the Poisson distribution.
# Pure numerics: no random number generation, hashing or seeds live here. Turning a
# uniform `u` into a count is this file; where `u` comes from is `crn.jl`.

using SpecialFunctions: erfcinv

# Exact pmf summation below this λ (cost ~λ terms); Cornish-Fisher expansion from here on
const POISSON_INV_SWITCH = 40.0

"""
    poisson_inv(λ::Float64, u::Float64)::Float64

Quantile of `Poisson(λ)` at `u ∈ (0, 1)`: the smallest `k` with `P(K ≤ k) ≥ u`, so that
`poisson_inv(λ, u)` with `u` uniform on (0, 1) is Poisson distributed ("inversion method").
Returns 0 for `λ <= 0`.

- `λ < $(Int(POISSON_INV_SWITCH))`: exact, by summing the probability mass function (pmf) from `k = 0`
  upwards. For `u` within about `1e-12` of 1, Float64 rounding of the running sum can shift
  the result by a few counts.
- `λ ≥ $(Int(POISSON_INV_SWITCH))`: Cornish-Fisher expansion of the quantile function, rounded to the nearest
  integer (continuity correction). With `z = Φ⁻¹(u)`, `s = √λ`, skewness `γ₁ = 1/s` and
  excess kurtosis `γ₂ = 1/λ` of the Poisson,

      x = λ + s·(z + γ₁(z²-1)/6 + γ₂(z³-3z)/24 - γ₁²(2z³-5z)/36)

  The total-variation distance to the exact Poisson is about 5e-4 at the switch, 2e-4 at
  `λ = 100`, and falls roughly as `1/λ`.

Non-decreasing in `u`, and in `λ` except for steps of one at the switch (`λ = $(Int(POISSON_INV_SWITCH))`) and
in that extreme upper tail.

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
4. R's `qpois` (nmath/qpois.c) starts from the same Cornish-Fisher expansion, then
   searches with the exact distribution function; this function stops at the expansion.
"""
@inline function poisson_inv(λ::Float64, u::Float64)::Float64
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
    x = λ + s * z + (z^2 - 1) / 6 + (z^3 - 3z) / (24s) - (2z^3 - 5z) / (36s)
    return max(0.0, floor(x + 0.5))
end
