# Counter-based random numbers for paired (cf/iv) scenario comparison.
# Every draw is a pure function of (scenario seed, stream, indices), so scenarios that agree
# on the inputs of a draw agree on the draw, whatever else differs between them.
# Any change to the constants, key layout or POISSON_INV_SWITCH changes all results.

using SpecialFunctions: erfcinv

const RNG_SCHEME_VERSION = 2

const STREAM_RECRUITMENT = UInt64(1)
const STREAM_SELECTION = UInt64(2)
const STREAM_SUBMODEL = UInt64(3)

const SELECTION_FOG = 1
const SELECTION_LVM = 2
const SELECTION_CAQ = 3

const POISSON_INV_SWITCH = 40.0

@inline function splitmix(x::UInt64)::UInt64
    x += 0x9e3779b97f4a7c15
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

"""
    entry_key(seed::UInt64, stream::UInt64, t, g, r)::UInt64

Hash identifying one random draw. Injective in `(stream, t, g, r)` for a given `seed` while
`stream < 2^4`, `t < 2^16`, `g < 2^12` and `r < 2^32`.
"""
@inline function entry_key(seed::UInt64, stream::UInt64, t, g, r)::UInt64
    return splitmix(
        seed ⊻ splitmix(
            stream << 60 ⊻ UInt64(t) << 44 ⊻ UInt64(g) << 32 ⊻ UInt64(r)
        )
    )
end

"""
Map a hash to a uniform on the open interval (0, 1): the values lie in
`[2^-53, 1 - 2^-53]`, all exactly representable, so 0 and 1 are never returned.
"""
@inline unit_open(h::UInt64)::Float64 = ((h >> 12) + 0.5) * 0x1.0p-52

"""
    poisson_inv(λ::Float64, u::Float64)::Float64

Quantile of `Poisson(λ)` at `u ∈ (0, 1)`. Exact for `λ < 40` (bottom-up summation of the
pmf), except for `u` within about `1e-12` of 1, where Float64 rounding of the summed
distribution function can shift the result by a few counts; for larger `λ`, a
Cornish-Fisher expansion with continuity correction. Returns 0 for `λ <= 0`.
Non-decreasing in `u`, and in `λ` except for steps of one at `λ = 40` and in that extreme
upper tail.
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

"""
    stream_rng(seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro

Generator for the sequence `(i, j, k)` of a stream, seeded from SplitMix words. Distinct
`(stream, i, j, k)` give independent sequences, and a sequence does not depend on any other
consumer. The indices have the ranges of `entry_key`.
"""
function stream_rng(seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro
    a = splitmix(entry_key(seed, stream, i, j, k))
    b = splitmix(a)
    c = splitmix(b)
    return Xoshiro(a, b, c, splitmix(c))
end

@inline _hash_bits(x::Float64)::UInt64 = reinterpret(UInt64, x + 0.0)

"""
    factor_hash(values::AbstractVector{<:Real}; replicate=nothing)::UInt64

Order-dependent hash of the bit patterns of `values` (`-0.0` is treated as `0.0`), with an
optional integer `replicate` index mixed in.
"""
function factor_hash(values::AbstractVector{<:Real}; replicate=nothing)::UInt64
    h = splitmix(UInt64(length(values)))
    for v in values
        h = splitmix(h ⊻ _hash_bits(Float64(v)))
    end
    if !isnothing(replicate)
        h = splitmix(h ⊻ splitmix(reinterpret(UInt64, Int64(replicate))))
    end
    return h
end
