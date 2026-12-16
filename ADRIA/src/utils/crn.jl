# Counter-based random numbers for paired (cf/iv) scenario comparison.
# Every draw is a pure function of (scenario rnd_seed, stream, indices), so scenarios that agree
# on the inputs of a draw agree on the draw, whatever else differs between them.
# Any change to the constants or the key layout changes all results.

const STREAM_RECRUITMENT = UInt64(1)
const STREAM_SELECTION = UInt64(2)
const STREAM_SUBMODEL = UInt64(3)

const SELECTION_FOG = 1
const SELECTION_LVM = 2
const SELECTION_CAQ = 3

@inline function splitmix(x::UInt64)::UInt64
    x += 0x9e3779b97f4a7c15
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

"""
    entry_key(rnd_seed::UInt64, stream::UInt64, t, g, r)::UInt64

Hash identifying one random draw. Injective in `(stream, t, g, r)` for a given `rnd_seed` while
`stream < 2^4`, `t < 2^16`, `g < 2^12` and `r < 2^32`.
"""
@inline function entry_key(rnd_seed::UInt64, stream::UInt64, t, g, r)::UInt64
    return splitmix(
        rnd_seed ⊻ splitmix(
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
    stream_rng(rnd_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro

Generator for the sequence `(i, j, k)` of a stream, seeded from SplitMix words. Distinct
`(stream, i, j, k)` give independent sequences, and a sequence does not depend on any other
consumer. The indices have the ranges of `entry_key`.
"""
function stream_rng(rnd_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro
    a = splitmix(entry_key(rnd_seed, stream, i, j, k))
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
