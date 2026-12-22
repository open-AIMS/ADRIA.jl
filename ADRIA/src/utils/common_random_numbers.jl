# Random streams of the core model for paired (cf/iv) scenario comparison.
#
# Every draw is a pure function of (scenario rng_seed, stream, indices), so scenarios that
# agree on the inputs of a draw agree on the draw, whatever else differs between them. The
# generator (Philox4x64-10) and the helpers `philox_words`, `unit_open`, `stream_rng` and
# `factor_hash` live in ADRIAinterfaces, which also gives each submodel its keyed
# `SubmodelStreams`; this file defines the streams of the core model. Any change to a key
# layout changes all results.

using ADRIAinterfaces: philox_words, unit_open, stream_rng, factor_hash

"""
Stream of the Poisson recruit counts. The draw for one coral group in one location and
timestep is
`unit_open(first(philox_words(rng_seed, STREAM_RECRUITMENT, tstep, group, loc)))`, a uniform
on (0, 1) that is passed through the inverse Poisson CDF, so a counterfactual and its
intervention scenarios get paired counts wherever their mean settler density agrees.
"""
const STREAM_RECRUITMENT = UInt64(1)

"""
Stream of the random (unguided) site selection. The generator for one selection is
`stream_rng(rng_seed, STREAM_SELECTION, tstep, procedure, share)`, where `procedure` is one
of `SELECTION_FOG`, `SELECTION_LVM` or `SELECTION_CAQ` and `share` is the index of the
target-location share being filled (0 for fog, which has none).
"""
const STREAM_SELECTION = UInt64(2)

"Second index of `STREAM_SELECTION` for the fogging site selection."
const SELECTION_FOG = 1

"Second index of `STREAM_SELECTION` for the LvM site selection."
const SELECTION_LVM = 2

"Second index of `STREAM_SELECTION` for the coral aquaculture (CAq) site selection."
const SELECTION_CAQ = 3
