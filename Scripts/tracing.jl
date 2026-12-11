# Post-hoc contact tracing (no isolation): after a run, finds who tracing would have reached.
# Reads the infection log and the venue visits (venues.jl); never changes the simulation.
# User decisions: TRACING in trace_run.jl. Saving a run and tracing it later: save_run / trace_saved_run.
#
# For each detected infection (the index), looks at two windows before the detection tick D:
# - backward: from D - lookback to just before the index became infectious (who infected them, who else was there)
# - forward:  from infectiousness onset (or D - lookback) to D - 1 (who they met while infectious)
# Contacts in each traced setting type are re-drawn per tick with the setting's own contact sampling,
# as GEMS's tracing measures do. Built-in settings use the person's memberships; venues
# (TemporarySetting types) use the attendees of that day from the visits. True transmissions in the
# window are always added. Each contact is then traced with the success probability of its setting type.

"""
    TracingSpec

All user decisions for contact tracing.

- `settings`: setting type => chance that a contact there is traced. Only these types are traced.
  Use the smallest level people actually meet (SchoolClass, Office), not containers (School, Workplace).
- `detect_prob`: chance that a symptomatic infection is detected (asymptomatic ones never are)
- `detect_delay`: days from symptom onset to detection; tracing happens on that tick
- `lookback`: days looked back from detection, in both directions
- `venue_contacts`: `:redrawn` (re-drawn with the venue's contact sampling) or `:all` (everyone in the venue that day)
- `max_depth`: 1 traces detected cases only; with more, traced infected contacts are traced in turn
  on the same tick, up to this many steps from a detected case
- `seed`: seed of tracing's own RNG
"""
Base.@kwdef struct TracingSpec
    settings::Dict{DataType, Float64}
    detect_prob::Float64 = 1.0
    detect_delay::Int = 2
    lookback::Int = 14
    venue_contacts::Symbol = :redrawn
    max_depth::Int = 1
    seed::Int = 1
end

"""
    VisitIndex

Lookups on `VenueVisits`: the visit rows of each person, and the rows of each
`(type, tick, venue_id)` (visits come grouped by tick, type and venue).
"""
struct VisitIndex
    visits::VenueVisits
    by_person::Dict{Int32, Vector{Int}}
    groups::Dict{Tuple{Symbol, Int16, Int32}, UnitRange{Int}}
end

function VisitIndex(v::VenueVisits)
    by_person = Dict{Int32, Vector{Int}}()
    groups = Dict{Tuple{Symbol, Int16, Int32}, UnitRange{Int}}()
    n = length(v)
    start = 1
    for k in 1:n
        push!(get!(Vector{Int}, by_person, v.person_id[k]), k)
        key = (v.type[k], v.tick[k], v.venue_id[k])
        if k == n || (v.type[k + 1], v.tick[k + 1], v.venue_id[k + 1]) != key
            haskey(groups, key) && error("visits are not grouped by tick, type and venue")
            groups[key] = start:k
            start = k + 1
        end
    end
    return VisitIndex(v, by_person, groups)
end

"""
    venue_of(ix, person, type, t)

Id of the venue of `type` that `person` attended at tick `t`, or 0 if none.
"""
function venue_of(ix::VisitIndex, person::Int32, type::Symbol, t::Int16)
    for k in get(ix.by_person, person, Int[])
        ix.visits.tick[k] == t && ix.visits.type[k] == type && return ix.visits.venue_id[k]
    end
    return Int32(0)
end

"""
    attendee_ids(ix, type, t, venue_id)

Ids of everyone in venue `venue_id` of `type` at tick `t`.
"""
attendee_ids(ix::VisitIndex, type::Symbol, t::Int16, venue_id::Int32) =
    ix.visits.person_id[ix.groups[(type, t, venue_id)]]

"""
    InfectionIndex

The infection log with its rows grouped by infectee (`id_b`) and by infecter (`id_a`).
"""
struct InfectionIndex
    df::GEMS.DataFrames.DataFrame
    by_infectee::Dict{Int32, Vector{Int}}
    by_infecter::Dict{Int32, Vector{Int}}
end

function InfectionIndex(df)
    by_b = Dict{Int32, Vector{Int}}()
    by_a = Dict{Int32, Vector{Int}}()
    for r in 1:GEMS.DataFrames.nrow(df)
        push!(get!(Vector{Int}, by_b, Int32(df.id_b[r])), r)
        df.id_a[r] > 0 && push!(get!(Vector{Int}, by_a, Int32(df.id_a[r])), r)
    end
    return InfectionIndex(df, by_b, by_a)
end

"""
    latest_infection(inf, person, t)

Row of `person`'s latest infection with exposure at or before tick `t`, or 0 if none.
"""
function latest_infection(inf::InfectionIndex, person::Int32, t)
    best = 0
    for r in get(inf.by_infectee, person, Int[])
        inf.df.tick[r] <= t && (best == 0 || inf.df.tick[r] >= inf.df.tick[best]) && (best = r)
    end
    return best
end

# a contact: (contact id, setting type, setting id)
const ContactKey = Tuple{Int32, DataType, Int32}

# keeps the latest tick of each contact
_add_contact!(contacts, key::ContactKey, t) = (contacts[key] = max(get(contacts, key, Int16(t)), Int16(t)))

"""
    redraw_contacts!(contacts, buf, sim, ix, spec, ind, T, a, b, rng)

Adds `ind`'s contacts in its setting of type `T` from tick `a` to `b` to `contacts`.
"""
function redraw_contacts!(contacts, buf, sim, ix::VisitIndex, spec::TracingSpec, ind, T::DataType, a, b, rng)
    pop = population(sim)
    if T <: TemporarySetting
        tname = nameof(T)
        for t in Int16(a):Int16(b)
            vid = venue_of(ix, id(ind), tname, t)
            vid == 0 && continue
            ids = attendee_ids(ix, tname, t, vid)
            if spec.venue_contacts == :all
                for c in ids
                    c == id(ind) || _add_contact!(contacts, (c, T, vid), t)
                end
            else
                members = [get_individual_by_id(pop, c) for c in ids]
                s = GEMS.setting(settingscontainer(sim), T, vid)
                _redraw_in!(contacts, buf, s, T, vid, members, ind, t, t, rng)
            end
        end
    else
        s = GEMS._member_setting(ind, sim, T)
        isnothing(s) && return contacts
        _redraw_in!(contacts, buf, s, T, id(s), individuals(s, sim), ind, a, b, rng)
    end
    return contacts
end

# re-draws `ind`'s contacts among `members` of setting `s` at every tick from `a` to `b`
function _redraw_in!(contacts, buf, s, T, sid, members, ind, a, b, rng)
    length(members) < 2 && return contacts
    pos = findfirst(m -> m === ind, members)
    isnothing(pos) && return contacts
    for t in Int16(a):Int16(b)
        empty!(buf)
        GEMS.sample_contacts!(buf, s.contact_sampling_method, s, pos, members, t, true, rng)
        for c in buf
            id(c) == id(ind) || _add_contact!(contacts, (id(c), T, Int32(sid)), t)
        end
    end
    return contacts
end

"""
    trace_contacts(sim, infections, visits, spec; end_tick)

Traces every detected infection (see `TracingSpec`) and returns one row per contact found,
traced or not:

- `index_id`, `index_infection_id`, `detection_tick`, `depth` (1 = detected case)
- `direction`: "backward" or "forward"
- `contact_id`, `setting_type`, `setting_id`, `contact_tick` (latest tick they met in that setting)
- `transmission`: this pair is a logged transmission in that setting (either way)
- `contact_infected`: the contact had been infected by the detection tick
- `traced`: the contact was traced (success probability of the setting type)

`infections` is the infection log (`infections(sim)` or a saved one), `visits` the venue visits,
`end_tick` the last simulated tick (no detection after it). `sim` gives memberships and
contact sampling; it does not need to have run.
"""
function trace_contacts(sim, infections, visits::VenueVisits, spec::TracingSpec; end_tick)
    spec.venue_contacts in (:redrawn, :all) || error("venue_contacts must be :redrawn or :all")
    rng = GEMS.Random.Xoshiro(spec.seed)
    inf = InfectionIndex(infections)
    ix = VisitIndex(visits)
    df = inf.df

    # traced setting types present in the simulation, and their characters in the infection log
    types = DataType[]
    type_of_char = Dict{Char, DataType}()
    for T in sort!(collect(keys(spec.settings)), by = string)
        vec = settings(settingscontainer(sim), T)
        if isempty(vec)
            @warn "Tracing: no $(T) settings in this simulation; skipped"
            continue
        end
        push!(types, T)
        type_of_char[settingchar(first(vec))] = T
    end

    # detected infections: (person, infection row, detection tick, depth)
    queue = Tuple{Int32, Int, Int16, Int}[]
    for r in 1:GEMS.DataFrames.nrow(df)
        df.symptom_onset[r] >= 0 || continue
        D = df.symptom_onset[r] + spec.detect_delay
        D <= end_tick || continue
        rand(rng) < spec.detect_prob || continue
        push!(queue, (Int32(df.id_b[r]), r, Int16(D), 1))
    end
    sort!(queue, by = q -> (q[3], q[1]))
    queued = Set(df.infection_id[q[2]] for q in queue)

    out = (index_id = Int32[], index_infection_id = Int32[], detection_tick = Int16[], depth = Int[],
           direction = String[], contact_id = Int32[], setting_type = String[], setting_id = Int32[],
           contact_tick = Int16[], transmission = Bool[], contact_infected = Bool[], traced = Bool[])
    buf = Individual[]
    pop = population(sim)

    i = 0
    while i < length(queue)
        i += 1
        p, r, D, depth = queue[i]
        ind = get_individual_by_id(pop, p)
        onset = df.infectiousness_onset[r]
        recovery = df.recovery[r]

        windows = Tuple{String, Int, Int}[]
        back_end = onset >= 0 ? min(onset - 1, D - 1) : D - 1
        push!(windows, ("backward", max(0, D - spec.lookback), back_end))
        if onset >= 0
            fwd_end = recovery >= 0 ? min(recovery - 1, D - 1) : D - 1
            push!(windows, ("forward", max(onset, D - spec.lookback), fwd_end))
        end

        for (direction, a, b) in windows
            a <= b || continue
            contacts = Dict{ContactKey, Int16}()
            for T in types
                redraw_contacts!(contacts, buf, sim, ix, spec, ind, T, a, b, rng)
            end

            # logged transmissions in the window: the index's own infecter (backward), its infectees (forward)
            transmissions = Set{ContactKey}()
            rows = direction == "backward" ? [r] : get(inf.by_infecter, p, Int[])
            for tr in rows
                other = Int32(direction == "backward" ? df.id_a[tr] : df.id_b[tr])
                other > 0 && a <= df.tick[tr] <= b || continue
                T = get(type_of_char, only(string(df.setting_type[tr])), nothing)
                isnothing(T) && continue
                key = (other, T, Int32(df.setting_id[tr]))
                push!(transmissions, key)
                _add_contact!(contacts, key, df.tick[tr])
            end

            # one success draw per contact, in a fixed order
            for key in sort!(collect(keys(contacts)), by = k -> (k[1], string(k[2]), k[3]))
                c, T, sid = key
                c_row = latest_infection(inf, c, D)
                traced = rand(rng) < spec.settings[T]
                push!(out.index_id, p);  push!(out.index_infection_id, df.infection_id[r])
                push!(out.detection_tick, D);  push!(out.depth, depth)
                push!(out.direction, direction);  push!(out.contact_id, c)
                push!(out.setting_type, string(nameof(T)));  push!(out.setting_id, sid)
                push!(out.contact_tick, contacts[key]);  push!(out.transmission, key in transmissions)
                push!(out.contact_infected, c_row > 0);  push!(out.traced, traced)

                # chains: a traced infected contact is traced in turn, on the same tick
                if depth < spec.max_depth && traced && c_row > 0 && !(df.infection_id[c_row] in queued)
                    push!(queue, (c, c_row, D, depth + 1))
                    push!(queued, df.infection_id[c_row])
                end
            end
        end
    end
    return GEMS.DataFrames.DataFrame(out)
end

"""
    print_tracing_summary(traced)

Detected cases, and contacts found / traced / infected per setting type and direction.
"""
function print_tracing_summary(tr)
    n = GEMS.DataFrames.nrow(tr)
    println("Tracing: ", length(unique(tr.index_infection_id)), " index cases with contacts, ", n, " contacts found")
    n == 0 && return
    println(rpad("setting", 14), rpad("direction", 11), rpad("found", 9), rpad("traced", 9),
            rpad("infected", 10), "transmissions")
    g = GEMS.DataFrames.groupby(tr, [:setting_type, :direction])
    for k in sort(collect(keys(g)), by = k -> (k.setting_type, k.direction))
        d = g[k]
        println(rpad(k.setting_type, 14), rpad(k.direction, 11), rpad(GEMS.DataFrames.nrow(d), 9),
                rpad(sum(d.traced), 9), rpad(sum(d.contact_infected), 10), sum(d.transmission))
    end
end

###
### SAVING A RUN AND TRACING IT LATER
###

"""
    save_run(sim, visits; dir = new folder in Scripts/results)

Writes what tracing needs: `infections.csv`, `venue_visits.csv` and `run_info.csv` (last tick,
start date). Returns the folder.
"""
function save_run(sim, visits::VenueVisits;
        dir = joinpath(@__DIR__, "results", GEMS.Dates.format(GEMS.Dates.now(), "yyyy-mm-dd_HHMMSS")))
    mkpath(dir)
    GEMS.CSV.write(joinpath(dir, "infections.csv"), infections(sim))
    save_visits(joinpath(dir, "venue_visits.csv"), visits)
    GEMS.CSV.write(joinpath(dir, "run_info.csv"),
        GEMS.DataFrames.DataFrame(end_tick = [Int(tick(sim))], startdate = [sim.startdate]))
    return dir
end

"""
    trace_saved_run(sim, dir, spec)

Traces a run saved by `save_run` and writes `traced_contacts.csv` into `dir`. `sim` must be
built from the same population and venue setup (it need not run). Returns the table.
"""
function trace_saved_run(sim, dir, spec::TracingSpec)
    inf = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "infections.csv")))
    visits = load_visits(joinpath(dir, "venue_visits.csv"))
    end_tick = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "run_info.csv"))).end_tick[1]
    tr = trace_contacts(sim, inf, visits, spec; end_tick = end_tick)
    GEMS.CSV.write(joinpath(dir, "traced_contacts.csv"), tr)
    return tr
end
