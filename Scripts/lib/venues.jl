# Machinery for temporary venues (NightClub, Shop, ...).
# Users decide WHICH venues exist and WHO goes in venues_config.jl (and the CSV files in
# Scripts/inputs/venues/); this file does the work and should rarely need changes. Everything here
# loops over the specs, so a new venue type only needs an @venue_type line and a VenueSpec in venues_config.jl.

const WEEKDAYS = ("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun")

###
### VENUE TYPES
###

"""
Supertype for venues that have different people each day (filled and emptied by this file).
"""
abstract type TemporarySetting <: Geolocated end

"""
    @venue_type Name char "description"

Defines the venue setting type `Name <: TemporarySetting` and registers `char` as its log char in the infections
table (built-in chars h m s w g c x y d o p are taken). Used in venues_config.jl, one line per venue type.

GEMS accepts any mutable struct <: IndividualSetting with a keyword constructor and the fields id, individuals,
contact_sampling_method, ags, isopen and deceased (GEMS docs, "Custom Setting Types"). The other fields are ours,
filled from the venue CSV files (`venue_rows`). A field added here goes to every venue type.
"""
macro venue_type(name, char, description)
    esc(quote
        Base.@kwdef mutable struct $name <: TemporarySetting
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
            capacity::Int = typemax(Int)    # max visitors per day
            lat::Float32 = NaN
            lon::Float32 = NaN
        end
        @doc $description $name
        register_setting_type!($name; char = $char)
    end)
end

"""
    VenueSpec

All user decisions for one venue type.

Which venues exist (use one of the two):
- `venues_file`: CSV in Scripts/ with one row per venue. Columns (all optional except one row
  per venue): `name, popularity, capacity, contacts, lat, lon`. Empty cells use the defaults below.
- `n`: number of identical venues (quick tests).

Defaults for venues:
- `contacts`: mean contacts per tick for an infectious attendee (`ContactparameterSampling`)
- `capacity`: max attendees per venue per day (default: unlimited)
- `popularity`: relative chance of a goer picking the venue (default 1)

Who goes and when (probability per day = attendance(age) * sex_weights[sex] * day_weights[weekday]):
- `attendance`: function `age -> probability` of going on a fully open day
- `sex_weights`: multipliers for (female, male, diverse), GEMS sex codes 1, 2, 3; other codes use 1
- `day_weights`: Mon..Sun multipliers for `attendance` (0 = closed, 1 = full)

- `enabled`: switch the venue type on or off
"""
Base.@kwdef struct VenueSpec
    type::DataType
    enabled::Bool = true
    venues_file::String = ""
    n::Int = 0
    contacts::Float64
    capacity::Int = typemax(Int)
    popularity::Float64 = 1.0
    attendance::Function
    sex_weights::NTuple{3, Float64} = (1.0, 1.0, 1.0)
    day_weights::NTuple{7, Float64} = (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
end

"""
    VenueState

Run-time data of one venue type, built once by `create_venues!`.

- `pool`: everyone who might ever attend (attendance > 0)
- `prob`: per pool member, the attendance probability on a fully open day (age and sex)

Per-venue data (name, popularity, capacity, location) lives in the venue structs (@venue_type).
"""
struct VenueState
    pool::Vector{Individual}
    prob::Vector{Float64}
end

"""
    VenueVisits

Who was in which venue on which tick: one entry per person per visit, stored as the columns
of a long table (`tick, type, venue_id, person_id`). Filled by `fill_all_venues!`, read by
the run report (report.jl). Entries come grouped by tick, then type, then venue.
"""
struct VenueVisits
    tick::Vector{Int16}
    type::Vector{Symbol}
    venue_id::Vector{Int32}
    person_id::Vector{Int32}
end
VenueVisits() = VenueVisits(Int16[], Symbol[], Int32[], Int32[])

Base.length(v::VenueVisits) = length(v.tick)

# value of a CSV cell, or `default` if the column is absent or the cell is empty
_cell(row, col::Symbol, default) =
    (col in propertynames(row) && !ismissing(getproperty(row, col))) ? getproperty(row, col) : default

"""
    venue_rows(spec)

The venues of a spec as a vector of NamedTuples, from `venues_file` or `n` identical ones.
"""
function venue_rows(spec::VenueSpec)
    if !isempty(spec.venues_file)
        df = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(@__DIR__, "..", spec.venues_file); stripwhitespace = true))
        return [(name       = string(_cell(r, :name, "$(nameof(spec.type)) $i")),
                 popularity = Float64(_cell(r, :popularity, spec.popularity)),
                 capacity   = Int(_cell(r, :capacity, spec.capacity)),
                 contacts   = Float64(_cell(r, :contacts, spec.contacts)),
                 lat        = Float32(_cell(r, :lat, NaN)),
                 lon        = Float32(_cell(r, :lon, NaN)))
                for (i, r) in enumerate(eachrow(df))]
    end
    spec.n > 0 || error("VenueSpec for $(spec.type): give either venues_file or n > 0")
    return [(name = "$(nameof(spec.type)) $i", popularity = spec.popularity, capacity = spec.capacity,
             contacts = spec.contacts, lat = NaN32, lon = NaN32) for i in 1:spec.n]
end

"""
    create_venues!(sim, specs)

Adds the venues of every enabled spec to the simulation and returns their run-time data
(`Dict{DataType, VenueState}`). Venue ids run 1..n in row order, as GEMS looks settings up by position.
"""
function create_venues!(sim, specs)
    c = settingscontainer(sim)
    everyone = individuals(population(sim))
    state = Dict{DataType, VenueState}()
    for spec in specs
        spec.enabled || continue
        rows = venue_rows(spec)
        add_type!(c, spec.type)
        for (i, r) in enumerate(rows)
            add!(c, spec.type(id = Int32(i), name = r.name, popularity = r.popularity,
                capacity = r.capacity, lat = r.lat, lon = r.lon,
                contact_sampling_method = ContactparameterSampling(contactparameter = r.contacts)))
        end
        probs = [Float64(spec.attendance(age(i))) * sex_weight(spec, sex(i)) for i in everyone]
        keep  = probs .> 0
        state[spec.type] = VenueState(everyone[keep], probs[keep])
    end
    return state
end

"""
    sex_weight(spec, s)

Multiplier of `spec` for GEMS sex code `s` (1 female, 2 male, 3 diverse); 1 for any other code.
"""
sex_weight(spec::VenueSpec, s::Integer) = 1 <= s <= 3 ? spec.sex_weights[s] : 1.0

"""
    weekday_of(sim, t)

Weekday index (1 = Mon ... 7 = Sun) of tick `t`, from the simulation's start date (daily ticks).
"""
weekday_of(sim, t) = GEMS.Dates.dayofweek(sim.startdate + GEMS.Dates.Day(t))

"""
    fill_venues!(sim, spec, st, rng, t; visits = nothing)

Fills the venues of one type for tick `t`: each pool member goes with probability
`attendance(age) * day_weights[weekday]` (so at most one venue per type per day; people in isolation on day `t`
stay home), then picks
a venue weighted by popularity among those not yet at capacity. If all venues are full,
the remaining goers stay home. Records the attendees in `visits` if given.
Returns the number of attendees.
"""
function fill_venues!(sim, spec::VenueSpec, st::VenueState, rng, t; visits = nothing)
    w = spec.day_weights[weekday_of(sim, t)]
    w > 0 || return 0                                        # closed today
    # people isolated on day `t` stay home (the draw is made for everyone, so without isolations nothing changes)
    goers = [st.pool[k] for k in eachindex(st.pool) if rand(rng) < st.prob[k] * w && !is_quarantined(st.pool[k], Int16(t))]
    GEMS.Random.shuffle!(rng, goers)                         # no id order at the door

    venues  = settings(sim, spec.type)
    weights = [v.popularity for v in venues]
    buckets = [Individual[] for _ in venues]
    placed  = 0
    for ind in goers
        sum(weights) > 0 || break                            # everything full
        v = GEMS.StatsBase.sample(rng, eachindex(weights), GEMS.StatsBase.Weights(weights))
        push!(buckets[v], ind)
        placed += 1
        length(buckets[v]) >= venues[v].capacity && (weights[v] = 0.0)
    end
    for (v, b) in zip(venues, buckets)
        foreach(ind -> add_member!(v, ind, sim), b)
        isnothing(visits) || record_visits!(visits, t, nameof(spec.type), id(v), b)
    end
    return placed
end

"""
    record_visits!(visits, t, type, venue_id, attendees)

Adds one entry per attendee of venue `venue_id` of `type` at tick `t` to `visits`.
"""
function record_visits!(visits::VenueVisits, t, type::Symbol, venue_id, attendees)
    for ind in attendees
        push!(visits.tick, Int16(t))
        push!(visits.type, type)
        push!(visits.venue_id, Int32(venue_id))
        push!(visits.person_id, id(ind))
    end
    return visits
end

"""
    clear_venues!(sim, specs)

Removes everyone from the venues of every enabled spec (yesterday's guests leave).
"""
function clear_venues!(sim, specs)
    for spec in specs
        spec.enabled || continue
        for v in settings(sim, spec.type)
            for ind in collect(individuals(v))      # copy: removing edits the member list
                remove_member!(v, ind, sim)
            end
        end
    end
    return nothing
end

"""
    fill_all_venues!(sim, specs, state, rng, t; attendance_log = nothing, visits = nothing)

Empties every temporary venue, then fills all enabled venue types for tick `t`.
Each type draws independently: a person can visit several types on the same day.
If `attendance_log` is a vector, pushes one `(tick, weekday, type, attendees)` entry per type.
If `visits` is a `VenueVisits`, records who went to which venue (used by the run report).
"""
function fill_all_venues!(sim, specs, state, rng, t; attendance_log = nothing, visits = nothing)
    clear_venues!(sim, specs)
    for spec in specs
        spec.enabled || continue
        n = fill_venues!(sim, spec, state[spec.type], rng, t; visits = visits)
        isnothing(attendance_log) || push!(attendance_log, (tick = t, weekday = WEEKDAYS[weekday_of(sim, t)],
                                      type = nameof(spec.type), attendees = n))
    end
    return nothing
end

"""
    install_daily_hook!(sim, specs, state, rng; attendance_log = nothing, visits = nothing)

GEMS runs `stepmod` at the end of each tick, after spreading; the hook refills the venues
for the next tick. Keeps any stepmod that was already set.
"""
function install_daily_hook!(sim, specs, state, rng; attendance_log = nothing, visits = nothing)
    previous = stepmod(sim)
    stepmod!(sim, s -> (previous(s); fill_all_venues!(s, specs, state, rng, tick(s) + 1;
                                                      attendance_log = attendance_log, visits = visits)))
    return nothing
end

"""
    setup_venues!(sim, specs) -> (; state, attendance_log, visits)

All venue work before `run!(sim)`: creates the venues of every enabled spec, fills them for the first tick, prints a
summary and installs the daily refill. Draws use GEMS's own RNG (one seed in config.toml for everything).
`attendance_log`: attendees per day and type; `visits`: who went where (venue table in the report).
"""
function setup_venues!(sim, specs)
    rng = GEMS.rng(sim)
    state = create_venues!(sim, specs)
    attendance_log = NamedTuple[]
    visits = VenueVisits()
    fill_all_venues!(sim, specs, state, rng, tick(sim); attendance_log = attendance_log, visits = visits)
    print_venue_summary(sim, specs, state)
    install_daily_hook!(sim, specs, state, rng; attendance_log = attendance_log, visits = visits)
    return (; state, attendance_log, visits)
end

"""
    print_venue_summary(sim, specs, state)

One line per enabled venue type: venues, pool, attendees now, min/max per venue.
"""
function print_venue_summary(sim, specs, state)
    for spec in specs
        spec.enabled || continue
        sizes = [length(individuals(v)) for v in settings(sim, spec.type)]
        println(rpad(string(nameof(spec.type)), 12), length(sizes), " venues, pool ",
                length(state[spec.type].pool), ", attending ", sum(sizes),
                ", per venue ", extrema(sizes))
    end
end

"""
    print_attendance_log(attendance_log)

Attendees per day (rows) and venue type (columns).
"""
function print_attendance_log(attendance_log)
    isempty(attendance_log) && return
    types = unique(e.type for e in attendance_log)
    println(rpad("tick", 6), rpad("day", 5), join(rpad.(string.(types), 12)))
    for t in sort(unique(e.tick for e in attendance_log))
        es = [e for e in attendance_log if e.tick == t]
        println(rpad(t, 6), rpad(es[1].weekday, 5),
                join(rpad(string(sum(e.attendees for e in es if e.type == ty; init = 0)), 12) for ty in types))
    end
end
