# Counter-based random numbers for paired (cf/iv) scenario comparison.
# Every draw is a pure function of (scenario rng_seed, stream, indices), so scenarios that agree
# on the inputs of a draw agree on the draw, whatever else differs between them.
# The generator (Philox4x64-10) lives in ADRIAinterfaces, which also gives submodels their
# keyed streams; this file holds the streams of the core model. Any change to the key layout
# changes all results.

using ADRIAinterfaces: philox_words, unit_open, stream_rng, factor_hash

# Each stream is a separate, named supply of random numbers within one scenario. Submodels have
# one stream each, keyed by their name (see `ADRIAinterfaces.submodel_stream_id`).
const STREAM_RECRUITMENT = UInt64(1)    # feeds Poisson recruit counts
const STREAM_SELECTION = UInt64(2)      # feeds random/unguided site selection

const SELECTION_FOG = 1
const SELECTION_LVM = 2
const SELECTION_CAQ = 3
