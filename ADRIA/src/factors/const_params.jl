"""
Key of each GBRMPA zone in `SimConstants.zone_scores`: the value of `loc_data.GBRMPA_zones`
=> a key made of the zone colour and the zone name.
"""
const GBRMPA_ZONE_KEYS = Dict{String,Symbol}(
    "Habitat Protection Zone" => :dark_blue_habitat_protection,
    "General Use Zone" => :light_blue_general_use,
    "Marine National Park Zone" => :green_marine_national_park,
    "Preservation Zone" => :pink_preservation,
    "Conservation Park Zone" => :yellow_conservation_park,
    "Buffer Zone" => :olive_green_buffer,
    "Scientific Research Zone" => :orange_scientific_research,
    "Scientific Research Zone (closed to public access)" =>
        :orange_scientific_research_closed
)

"""
Key of reefs without a GBRMPA zone (`missing`, `"NA"` or `""` in `loc_data.GBRMPA_zones`).
"""
const NO_ZONE_KEY = :no_zone

"""
Default score of each GBRMPA zone: 1.0 for every zone and 0.0 for reefs without one.
"""
const DEFAULT_ZONE_SCORES = Dict{Symbol,Float64}(
    [key => 1.0 for key in values(GBRMPA_ZONE_KEYS)]..., NO_ZONE_KEY => 0.0
)

"""
Default caps on the values of the criteria in a decision matrix: criterion => cap. Values
above the cap are treated as equal. The cap is also the upper bound of the criterion, so
both change together. Part of `SimConstants.criteria_value_caps`.

- `coral_cover` : a reference maximum above the cover the model reaches: in the
counterfactual runs on the GBR domain the highest relative cover (of the habitable area) is
0.757, from an initial maximum of 0.594, so 0.8 caps almost nothing. The historical LTMP
manta-tow record is not used to set it because its cover is not in the units of the model.
"""
const DEFAULT_CRITERIA_VALUE_CAPS = Dict{Symbol,Float64}(:coral_cover => 0.8)

"""
Default caps on the inputs a criterion is computed from, applied before the computation:
criterion => cap. Part of `SimConstants.criteria_input_caps`.

- `heat_stress` : Depth-adjusted DHW (see `effective_dhw_at_depth`) above the cap are
treated as equal before the projection (see [`weighted_projection`](@ref)), so one extreme
value cannot stretch the scale of the criterion and the projection never exceeds the cap.
The cap is the highest upper bound `heat_stress` can have, see `_heat_stress_bounds`.
"""
const DEFAULT_CRITERIA_INPUT_CAPS = Dict{Symbol,Float64}(:heat_stress => 30.0)

"""
    SimConstants

Struct of simulation constants for ADRIA

# References
1. Lough, J. M., Anderson, K. D., & Hughes, T. P. (2018).
   Increasing thermal stress for tropical coral reefs: 1871-2017.
   Scientific Reports, 8(1), 6079.
   https://doi.org/10.1038/s41598-018-24530-9

2. Hughes, T. P., Kerry, J. T., Baird, A. H., Connolly, S. R.,
     Dietzel, A., Eakin, C. M., Heron, S. F., Hoey, A. S.,
     Hoogenboom, M. O., Liu, G., McWilliam, M. J., Pears, R. J.,
     Pratchett, M. S., Skirving, W. J., Stella, J. S., & Torda, G. (2018).
   Global warming transforms coral reef assemblages.
   Nature, 556(7702), 492-496.
   https://doi.org/10.1038/s41586-018-0041-2

3. Bozec, Y.-M., Rowell, D., Harrison, L., Gaskell, J., Hock, K.,
     Callaghan, D., Gorton, R., Kovacs, E. M., Lyons, M., Mumby, P.,
     & Roelfsema, C. (2021).
   Baseline mapping to support reef restoration and
     resilience-based management in the Whitsundays.
   https://doi.org/10.13140/RG.2.2.26976.20482

4. Bozec, Y.-M., Hock, K., Mason, R. A. B., Baird, M. E., Castro-Sanguino, C.,
     Condie, S. A., Puotinen, M., Thompson, A., & Mumby, P. J. (2022).
   Cumulative impacts across Australia's Great Barrier Reef: A mechanistic evaluation.
   Ecological Monographs, 92(1), e01494.
   https://doi.org/10.1002/ecm.1494
"""
Base.@kwdef mutable struct SimConstants
    # Score of each GBRMPA zone (zone key => score in [0, 1]) for the `gbrmpa_zone`
    # criterion, see `GBRMPA_ZONE_KEYS` and `set_gbrmpa_zone_scores!`
    zone_scores::Dict{Symbol,Float64} = copy(DEFAULT_ZONE_SCORES)

    # Caps of the criteria, see `DEFAULT_CRITERIA_VALUE_CAPS` and `DEFAULT_CRITERIA_INPUT_CAPS`
    criteria_value_caps::Dict{Symbol,Float64} = copy(DEFAULT_CRITERIA_VALUE_CAPS)
    criteria_input_caps::Dict{Symbol,Float64} = copy(DEFAULT_CRITERIA_INPUT_CAPS)

    ## Environmental parameters
    # # Bleaching stress and coral fecundity parameters
    # LPdhwcoeff::Float64 = 0.4  # shape parameters relating dhw affecting cover to larval production
    # LPDprm2::Float64 = 5.0  # parameter offsetting LPD curve

    # # competition: probability that large Tabular Acropora overtop small massives
    # comp::Float64 = 0.3

    # Modified for use in ADRIA
    # max_settler_density::Vector{Float64} = Float64[0.75, 3.75, 3.75, 2.25, 2.25, 2.25]
    # 2026-10-26: large massives (last entry) was briefly set to 0.694 because its first size
    # class was 2.5-11 cm (midpoint 6.75 cm vs 3.75 cm in the :legacy edges, so area per
    # settler rose by 3.24). Reverted to 2.25 once that class became 2.5-5 cm, which matches
    # the :legacy first class.
    # max_settler_density::Vector{Float64} = Float64[3.75, 3.75, 2.25, 2.25, 0.694]
    max_settler_density::Vector{Float64} = Float64[3.75, 3.75, 2.25, 2.25, 2.25]
    # max_larval_density::Vector{Float64} = Float64[
    #     12_500.0, 12_500.0, 12_500.0, 12_500.0, 12_500.0, 12_500.0
    # ]
    max_larval_density::Vector{Float64} = Float64[
        12_500.0, 12_500.0, 12_500.0, 12_500.0, 12_500.0
    ]
end

function Base.show(io::IO, ::MIME"text/plain", sc::SimConstants)
    println(io, "SimConstants")
    field_names = fieldnames(SimConstants)
    width = maximum(length ∘ string, field_names)
    for name in field_names
        value = getfield(sc, name)
        if value isa AbstractDict
            println(io, "  ", name, ":")
            for key in sort(collect(keys(value)))
                println(io, "    ", key, " = ", repr(value[key]))
            end
        else
            println(io, "  ", rpad(string(name), width), " = ", repr(value))
        end
    end

    return nothing
end
