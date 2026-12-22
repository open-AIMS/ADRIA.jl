# Counter-based random numbers for paired (cf/iv) scenario comparison and for submodels.
#
# Every draw is a pure function of (scenario rng_seed, stream, indices), so scenarios that
# agree on the inputs of a draw agree on the draw, whatever else differs between them.
# The draws are Philox4x64-10 (Random123). Any change to the key layout changes all results.

using Random123: philox
using Random: Xoshiro

"Number of Philox rounds of every draw (Philox4x64-10)."
const PHILOX_ROUNDS = Val(10)

"Fourth counter word of every Philox call. It is unused, so it is always zero."
const COUNTER_PAD = UInt64(0)

"""
Salt (not a stream id) of the Philox call that turns a hashed submodel name into its stream
id, see [`submodel_stream_id`](@ref): the first key word of that call.
"""
const SALT_SUBMODEL_STREAM = UInt64(3)

"""
Salt (not a stream id) of the Philox call that turns a hashed core stream name into its
stream id, see [`core_stream_id`](@ref). It differs from `SALT_SUBMODEL_STREAM`, so a core
stream and a submodel with the same name still get different ids.
"""
const SALT_CORE_STREAM = UInt64(4)

"""
    _nonneg_uint64(x::Integer, name::Symbol)::UInt64

Convert `x` to a `UInt64`, throwing a `DomainError` that names the argument `name` if `x` is
negative.
"""
@inline function _nonneg_uint64(x::Integer, name::Symbol)::UInt64
    x < 0 && throw(DomainError(x, "`$name` must be non-negative"))
    return UInt64(x)
end

"""
    philox_words(
        rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer, k::Integer
    )::NTuple{4,UInt64}

Four random words for the draw `(stream, i, j, k)` of a scenario: Philox4x64-10 (Random123)
with key `(rng_seed, stream)` and counter `(i, j, k, 0)`. A pure function of its arguments, so
two scenarios with the same `rng_seed` get the same words for the same indices.

# Arguments
- `rng_seed`: seed of the scenario, first half of the Philox key.
- `stream`: which supply of numbers to draw from, second half of the key.
- `i`, `j`, `k`: non-negative indices that identify the draw within the stream (for example
  timestep, coral group and location), the first three counter words. The fourth is
  `COUNTER_PAD`. A negative index throws a `DomainError`.
"""
@inline function philox_words(
    rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer, k::Integer
)::NTuple{4,UInt64}
    counter = (
        _nonneg_uint64(i, :i), _nonneg_uint64(j, :j), _nonneg_uint64(k, :k), COUNTER_PAD
    )
    return philox((rng_seed, stream), counter, PHILOX_ROUNDS)
end

"""
Map a random word to a uniform on the open interval (0, 1): the values lie in
`[2^-53, 1 - 2^-53]`, all exactly representable, so 0 and 1 are never returned.
"""
@inline unit_open(h::UInt64)::Float64 = ((h >> 12) + 0.5) * 0x1.0p-52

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
    _stream_id(name::Symbol, salt::UInt64)::UInt64

A 64-bit FNV-1a hash of `name`, mixed once through Philox with `salt` as the first key word.
It depends only on the name and the salt. (`Base.hash` is not used: it is not stable across
Julia versions.)
"""
function _stream_id(name::Symbol, salt::UInt64)::UInt64
    h = 0xcbf29ce484222325
    for byte in codeunits(String(name))
        h = xor(h, UInt64(byte)) * 0x00000100000001b3
    end

    return philox(
        (salt, h), (UInt64(0), UInt64(0), UInt64(0), COUNTER_PAD), PHILOX_ROUNDS
    )[1]
end

"""
    submodel_stream_id(name::Symbol)::UInt64

Stream id of the submodel called `name` (see [`submodel_name`](@ref)), derived from the name
with `SALT_SUBMODEL_STREAM`. It depends only on the name, so attaching another submodel, or
attaching the models in another order, does not change the draws of a submodel.
"""
submodel_stream_id(name::Symbol)::UInt64 = _stream_id(name, SALT_SUBMODEL_STREAM)

"""
    core_stream_id(name::Symbol)::UInt64

Stream id of the core model stream called `name`, derived from the name with
`SALT_CORE_STREAM`, so it cannot equal the id of a submodel of the same name. Meant for the
host model: define it once as a constant (do not hash inside a draw loop). A submodel should
use [`SubmodelStreams`](@ref) instead, or it would be correlated with the core draws.

The name is part of the results: renaming a stream changes every draw made from it.
"""
core_stream_id(name::Symbol)::UInt64 = _stream_id(name, SALT_CORE_STREAM)

"""
    SubmodelStreams(rng_seed::Integer, name::Symbol)

Keyed random numbers of one submodel in one scenario, carried by [`SubmodelContext`](@ref) as
`ctx.streams`. Every draw is addressed by `(i, j, k)`, normally the timestep first, then
whatever identifies the draw (location, group, ...), so it does not depend on how many other
draws were made, on the order of hooks, on threads, or on other submodels.

Address convention: `i = 0` belongs to [`init_state`](@ref), whose `rng` argument is
`stream_rng(ctx.streams, 0)`, seeded from the address `(0, 0, 0)`. In [`step!`](@ref) use
`i = tstep`, which is never 0. Draws for different purposes should differ in at least one
index (for example a fixed `k` per purpose), or they will repeat each other.

The draws follow the scenario `rng_seed` of the host, so a counterfactual and an intervention
scenario with the same environment get the same draws. Submodels with different names get
different draws, because the stream id is a 64-bit hash of the (unique) submodel name.

Fields: `rng_seed` (seed of the scenario) and `stream` (the [`submodel_stream_id`](@ref)).
A negative `rng_seed` throws a `DomainError`.
"""
struct SubmodelStreams
    rng_seed::UInt64
    stream::UInt64
end

function SubmodelStreams(rng_seed::Integer, name::Symbol)::SubmodelStreams
    return SubmodelStreams(_nonneg_uint64(rng_seed, :rng_seed), submodel_stream_id(name))
end

"""
    stream_rng(
        rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer=0, k::Integer=0
    )::Xoshiro

Low-level form, used by the core model: a `Xoshiro` generator for the address `(i, j, k)` of
`stream`, seeded from the four `philox_words` of that address. Distinct `(stream, i, j, k)`
give independent sequences, and a sequence does not depend on any other consumer. Submodels
call the [`SubmodelStreams`](@ref) method, which supplies `rng_seed` and `stream` itself.

The numbers of a generator are only as stable across Julia versions as the sampler that turns
them into values: raw words and `rand(rng)` floats are stable, `randperm`, `shuffle` and some
range samplers are not. Use [`unit_uniform`](@ref) where results must not depend on the Julia
version.
"""
function stream_rng(
    rng_seed::UInt64, stream::UInt64, i::Integer, j::Integer=0, k::Integer=0
)::Xoshiro
    return Xoshiro(philox_words(rng_seed, stream, i, j, k)...)
end

"""
    stream_rng(s::SubmodelStreams, i::Integer, j::Integer=0, k::Integer=0)::Xoshiro

A `Xoshiro` generator for the address `(i, j, k)` of the submodel's stream: the same as the
low-level [`stream_rng`](@ref) with `s.rng_seed` and `s.stream`. Use it when one address needs
several numbers (a vector, a shuffle); use [`unit_uniform`](@ref) when it needs one. The same
address always gives the same generator, whatever was drawn elsewhere. See the note on sampler
stability at the low-level method.
"""
function stream_rng(s::SubmodelStreams, i::Integer, j::Integer=0, k::Integer=0)::Xoshiro
    return stream_rng(s.rng_seed, s.stream, i, j, k)
end

"""
    unit_uniform(s::SubmodelStreams, i::Integer, j::Integer=0, k::Integer=0)::Float64

Uniform number on the open interval (0, 1) for the address `(i, j, k)`, a pure function of the
stream and the indices and identical on every Julia version. Use it to pick, rank or accept
items (for example `partialsortperm(uniforms, 1:n)` to choose `n` locations at random) where
`randperm` or `shuffle` would give other numbers on other Julia versions.

It uses the first word of the Philox block that also seeds `stream_rng(s, i, j, k)`, so do
not use both at the same address: the two draws are related.
"""
function unit_uniform(s::SubmodelStreams, i::Integer, j::Integer=0, k::Integer=0)::Float64
    return unit_open(first(philox_words(s.rng_seed, s.stream, i, j, k)))
end
