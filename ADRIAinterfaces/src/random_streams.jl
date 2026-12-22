# Counter-based random numbers for paired (cf/iv) scenario comparison and for submodels.
# Every draw is a pure function of (scenario rng_seed, stream, indices), so scenarios that agree
# on the inputs of a draw agree on the draw, whatever else differs between them.
# The draws are Philox4x64-10 (Random123). Any change to the key layout changes all results.

using Random123: philox
using Random: Xoshiro

const PHILOX_ROUNDS = Val(10)
const COUNTER_PAD = UInt64(0)    # unused fourth counter word

"""First key word of the streams of submodels, see [`submodel_stream_id`](@ref). The streams of
the core model (recruitment, site selection) use their own small constants, so a submodel
stream never coincides with one of them."""
const STREAM_SUBMODEL = UInt64(3)

"""
    philox_words(rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer, k::Integer)::NTuple{4,UInt64}

Four random words for the draw `(stream, i, j, k)` of a scenario: Philox4x64-10 (Random123) with
key `(rng_seed, stream)` and counter `(i, j, k, 0)`. A pure function of its arguments, so two
scenarios with the same `rng_seed` get the same words for the same indices.

# Arguments
- `rng_seed`: seed of the scenario, first half of the Philox key.
- `stream`: which supply of numbers to draw from, second half of the key.
- `i`, `j`, `k`: non-negative indices that identify the draw within the stream (for example
  timestep, coral group and location), the first three counter words. The fourth is `COUNTER_PAD`.
"""
@inline function philox_words(
    rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer, k::Integer
)::NTuple{4,UInt64}
    return philox(
        (rng_seed, stream), (UInt64(i), UInt64(j), UInt64(k), COUNTER_PAD), PHILOX_ROUNDS
    )
end

"""
Map a random word to a uniform on the open interval (0, 1): the values lie in
`[2^-53, 1 - 2^-53]`, all exactly representable, so 0 and 1 are never returned.
"""
@inline unit_open(h::UInt64)::Float64 = ((h >> 12) + 0.5) * 0x1.0p-52

"""
    stream_rng(rng_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro

Low-level form, used by the core model: a `Xoshiro` generator for the address `(i, j, k)` of
`stream`, seeded from the four `philox_words` of that address. Distinct `(stream, i, j, k)` give
independent sequences, and a sequence does not depend on any other consumer. Submodels call the
[`SubmodelStreams`](@ref) method, which supplies `rng_seed` and `stream` itself.

The numbers of a generator are only as stable across Julia versions as the sampler that turns
them into values: raw words and `rand(rng)` floats are stable, `randperm`, `shuffle` and some
range samplers are not. Use [`unit_uniform`](@ref) where results must not depend on the Julia
version.
"""
function stream_rng(rng_seed::UInt64, stream::UInt64, i, j=0, k=0)::Xoshiro
    return Xoshiro(philox_words(rng_seed, stream, i, j, k)...)
end

"""
    factor_hash(values::AbstractVector{<:Real}; base_seed=nothing)::UInt64

Order-dependent hash of the bit patterns of `values` (`-0.0` is treated as `0.0`), with an
optional integer `base_seed` mixed in. Each value is absorbed by one Philox4x64-10 call
whose key is the running state and whose counter holds the value; the first two output words
become the next state.
"""
function factor_hash(values::AbstractVector{<:Real}; base_seed=nothing)::UInt64
    state = (UInt64(length(values)), UInt64(0))
    for v in values
        bits = reinterpret(UInt64, Float64(v) + 0.0)    # + 0.0 maps -0.0 to 0.0
        state = philox(state, (bits, UInt64(0), UInt64(0), COUNTER_PAD), PHILOX_ROUNDS)[1:2]
    end

    if !isnothing(base_seed)
        state = philox(
            state,
            (reinterpret(UInt64, Int64(base_seed)), UInt64(1), UInt64(0), COUNTER_PAD),
            PHILOX_ROUNDS
        )[1:2]
    end

    return state[1]
end

"""
    submodel_stream_id(name::Symbol)::UInt64

Stream id of the submodel called `name` (see [`submodel_name`](@ref)): a 64-bit FNV-1a hash of
the name, mixed once through Philox with `STREAM_SUBMODEL`. It depends only on the name, so
attaching another submodel, or attaching the models in another order, does not change the draws
of a submodel. (`Base.hash` is not used: it is not stable across Julia versions.)
"""
function submodel_stream_id(name::Symbol)::UInt64
    h = 0xcbf29ce484222325
    for byte in codeunits(String(name))
        h = xor(h, UInt64(byte)) * 0x00000100000001b3
    end

    return philox(
        (STREAM_SUBMODEL, h), (UInt64(0), UInt64(0), UInt64(0), COUNTER_PAD), PHILOX_ROUNDS
    )[1]
end

"""
    SubmodelStreams(rng_seed::UInt64, name::Symbol)

Keyed random numbers of one submodel in one scenario, carried by [`SubmodelContext`](@ref) as
`ctx.streams`. Every draw is addressed by `(i, j, k)`, normally the timestep `tstep` first, then
whatever identifies the draw (location, group, ...), so it does not depend on how many other
draws were made, on the order of hooks, on threads, or on other submodels. The index `i = 0` is
used for [`init_state`](@ref) (its `rng` argument is `stream_rng(ctx.streams, 0)`); use
`i = tstep` (from 1) in [`step!`](@ref).

The draws follow the scenario `rng_seed` of the host, so a counterfactual and an intervention
scenario with the same environment get the same draws. Two submodels never share draws, because
the stream id is a hash of the submodel name.

Fields: `rng_seed` (seed of the scenario), `stream` (the [`submodel_stream_id`](@ref)).
"""
struct SubmodelStreams
    rng_seed::UInt64
    stream::UInt64
end

function SubmodelStreams(rng_seed::UInt64, name::Symbol)
    return SubmodelStreams(rng_seed, submodel_stream_id(name))
end

"""
    stream_rng(s::SubmodelStreams, i, j=0, k=0)::Xoshiro

A `Xoshiro` generator for the address `(i, j, k)` of the submodel's stream: the same as the
low-level [`stream_rng`](@ref) with `s.rng_seed` and `s.stream`. Use it when one address needs
several numbers (a vector, a shuffle); use [`unit_uniform`](@ref) when it needs one. The same
address always gives the same generator, whatever was drawn elsewhere. See the note on sampler
stability at the low-level method.
"""
function stream_rng(s::SubmodelStreams, i, j=0, k=0)::Xoshiro
    return stream_rng(s.rng_seed, s.stream, i, j, k)
end

"""
    unit_uniform(s::SubmodelStreams, i, j=0, k=0)::Float64

Uniform number on the open interval (0, 1) for the draw `(i, j, k)`, a pure function of the
stream and the indices and identical on every Julia version. Use it to pick, rank or accept
items (for example `partialsortperm(uniforms, 1:n)` to choose `n` locations at random) where
`randperm` or `shuffle` would give other numbers on other Julia versions.
"""
function unit_uniform(s::SubmodelStreams, i, j=0, k=0)::Float64
    return unit_open(first(philox_words(s.rng_seed, s.stream, i, j, k)))
end
