# Counter-based random numbers for paired (cf/iv) scenario comparison.
# Every draw is a pure function of (scenario rng_seed, stream, indices), so scenarios that agree
# on the inputs of a draw agree on the draw, whatever else differs between them.
# The draws are Philox4x64-10 (Random123). Any change to the key layout changes all results.

using Random123: philox

# Each stream is a separate, named supply of random numbers within one scenario
const STREAM_RECRUITMENT = UInt64(1)    # feeds Poisson recruit counts
const STREAM_SELECTION = UInt64(2)      # feeds random/unguided site selection
const STREAM_SUBMODEL = UInt64(3)       # feeds submodels (e.g., COTSmod)

const SELECTION_FOG = 1
const SELECTION_LVM = 2
const SELECTION_CAQ = 3

"""
    philox_words(rng_seed::UInt64, stream::UInt64, i, j, k)::NTuple{4,UInt64}

Four random words for the draw `(stream, i, j, k)` of a scenario: Philox4x64-10 (Random123) with
key `(rng_seed, stream)` and counter `(i, j, k, 0)`. A pure function of its arguments, so two
scenarios with the same `rng_seed` get the same words for the same indices.
"""
@inline function philox_words(rng_seed::UInt64, stream::UInt64, i, j, k)::NTuple{4,UInt64}
    return philox((rng_seed, stream), (UInt64(i), UInt64(j), UInt64(k), UInt64(0)), Val(10))
end

"""
Map a random word to a uniform on the open interval (0, 1): the values lie in
`[2^-53, 1 - 2^-53]`, all exactly representable, so 0 and 1 are never returned.
"""
@inline unit_open(h::UInt64)::Float64 = ((h >> 12) + 0.5) * 0x1.0p-52

"""
    stream_rng(rng_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro

Generator for the sequence `(i, j, k)` of a stream, seeded from the four `philox_words` of that
index. Distinct `(stream, i, j, k)` give independent sequences, and a sequence does not depend on
any other consumer.
"""
function stream_rng(rng_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro
    return Xoshiro(philox_words(rng_seed, stream, i, j, k)...)
end

@inline _hash_bits(x::Float64)::UInt64 = reinterpret(UInt64, x + 0.0)

"""
    factor_hash(values::AbstractVector{<:Real}; replicate=nothing)::UInt64

Order-dependent hash of the bit patterns of `values` (`-0.0` is treated as `0.0`), with an
optional integer `replicate` index mixed in. Each value is absorbed by one Philox4x64-10 call
whose key is the running state and whose counter holds the value; the first two output words
become the next state.
"""
function factor_hash(values::AbstractVector{<:Real}; replicate=nothing)::UInt64
    state = (UInt64(length(values)), UInt64(0))
    for v in values
        state = philox(
            state, (_hash_bits(Float64(v)), UInt64(0), UInt64(0), UInt64(0)), Val(10)
        )[1:2]
    end
    if !isnothing(replicate)
        state = philox(
            state, (reinterpret(UInt64, Int64(replicate)), UInt64(1), UInt64(0), UInt64(0)),
            Val(10)
        )[1:2]
    end
    return state[1]
end
