# Venue setting types (NightClub, Shop, ...), defined here instead of in GEMS src.
# GEMS accepts any mutable struct <: IndividualSetting with a keyword constructor and the fields
# id, individuals, contact_sampling_method, ags, isopen and deceased (see the GEMS docs,
# "Custom Setting Types"). The remaining fields are ours, filled from the venue CSV files.
#
# A new venue type: copy one struct, rename it, register it with a free log char, and add a
# VenueSpec for it in venues_config.jl.

"""
Supertype for venues that have different people each day (filled and emptied by venues.jl).
"""
abstract type TemporarySetting <: Geolocated end

"""
    NightClub <: TemporarySetting

A night club. Members are tonight's guests; venues.jl replaces them every day.
"""
Base.@kwdef mutable struct NightClub <: TemporarySetting
    # required by GEMS (written by GEMS, don't set them yourself except id)
    id::Int32
    individuals::Vector{Individual} = Individual[]
    contact_sampling_method::ContactSamplingMethod = ContactparameterSampling(contactparameter = 0.0)
    ags::AGS = AGS()
    isopen::Bool = true
    deceased::Int32 = 0
    scale_bound::Float32 = 1.0      # allows member scales above 1
    # ours
    name::String = ""
    popularity::Float64 = 1.0       # relative chance of a goer picking this venue
    capacity::Int = typemax(Int)    # max guests per day
    lat::Float32 = NaN
    lon::Float32 = NaN
end

"""
    Shop <: TemporarySetting

A shop. Members are today's customers; venues.jl replaces them every day.
"""
Base.@kwdef mutable struct Shop <: TemporarySetting
    # required by GEMS (written by GEMS, don't set them yourself except id)
    id::Int32
    individuals::Vector{Individual} = Individual[]
    contact_sampling_method::ContactSamplingMethod = ContactparameterSampling(contactparameter = 0.0)
    ags::AGS = AGS()
    isopen::Bool = true
    deceased::Int32 = 0
    scale_bound::Float32 = 1.0      # allows member scales above 1
    # ours
    name::String = ""
    popularity::Float64 = 1.0       # relative chance of a goer picking this venue
    capacity::Int = typemax(Int)    # max customers per day
    lat::Float32 = NaN
    lon::Float32 = NaN
end

# log chars in the infections table (built-in chars h m s w g c x y d o p are taken)
register_setting_type!(NightClub; char = 'n')
register_setting_type!(Shop;      char = 'k')
