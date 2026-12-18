# Contact tracing during the run, and isolation. Feeds the tracer of tracing.jl day by day (infections from GEMS's
# infection logger, meetings from the contact log) and runs its steps as GEMS events, which can isolate people.
# Tracing has its own random draws: with ISOLATION off it never changes the simulation.
#
#   live = enable_live_tracing!(sim, TRACING, ISOLATION, contact_log; visits)   # before run!(sim)
#   run!(sim)
#   write_live_tracing(results_dir, live; inf = infections(sim), plots = PLOTS)
#
# GEMS events: detection starts with GEMS's SymptomTrigger: a strategy whose measure runs the detection draw at symptom
# onset. Every pipeline step of tracing.jl (detection, isolation + contact list, test, retest, queue drain) is a GEMS IMeasureEvent
# with a CustomIMeasure, queued in GEMS's event queue for its day: GEMS runs it at the start of that day, before
# quarantines are updated and before spreading. So an isolation counts from that same day, and a contact list made
# on day t sees the meetings up to day t - 1.
# Isolation = GEMS household quarantine (only the household stays active), set by us: it only ever starts or
# continues (never shortened by a later find) and ends when tracing releases the person.
# Extra contacts (tracing.jl EXTRA CONTACTS): the tracer asks this file for a person's fixed settings (GEMS activity
# plans), the venues they went to (from the venues' visit log) and who was isolated on a day (EXTRA CONTACTS below).

"""
    IsolationSpec

- `on`: isolate the people tracing finds (false: tracing runs the same, but changes nothing in the simulation)
- `compliance`: chance that a person isolates when asked. Every person gets a uniform number u in [0, 1) at setup
  (tracing's own RNG, stored in GEMS's `mandate_compliance` field) and complies if u < `compliance`, so someone who
  does not comply never does, and with the same seed a higher `compliance` only adds people. Non-compliers are
  still found, listed and tested.
"""
Base.@kwdef struct IsolationSpec
    on::Bool = true
    compliance::Float64 = 1.0
end

"""
    LiveTracing

The tracer, the simulation it runs in, the isolation decisions, and how far it has read the contact log and the
infection logger (per thread).
"""
mutable struct LiveTracing
    st::TracingState
    sim::Any
    iso::Any                         # IsolationSpec
    log::ContactLog
    keep_contacts::Bool              # false: contacts are dropped from the log once fed (no contacts.csv)
    contacts_read::Vector{Int}       # per thread: contact rows already fed
    infections_read::Vector{Int}     # per thread: infection log rows already fed
    min_tick::Int                    # earliest tick a step may be queued for now
    complies::Dict{Int32, Bool}      # people asked to isolate => whether they complied
    open_isolation::Dict{Int32, Int} # person => first day of their current isolation
    isolations::Vector{NTuple{3, Int}}   # (person, first day, day of release) of finished isolations
    isolated_days::Dict{Int32, Vector{UnitRange{Int}}}   # person => days of their finished isolations
    # extra contacts (tracing.jl EXTRA CONTACTS): venue visits by day, read from the venues' `visits`
    visits::Any                      # VenueVisits of setup_venues!, or nothing
    visits_read::Int
    venues_by_day::Dict{Int16, Dict{Int32, Vector{Tuple{Char, Int32}}}}   # day => person => (char, venue id)
    guests_by_day::Dict{Int16, Dict{Tuple{Char, Int32}, Vector{Int32}}}   # day => (char, venue id) => guests
    venue_rates::Dict{Tuple{Char, Int32}, Float64}
    repacked_tick::Int               # last tick GEMS's member pools were repacked for a lookup
end

"""
    enable_live_tracing!(sim, spec, iso, contact_log; keep_contacts = false, visits = nothing) -> LiveTracing

Feeds the tracer at the end of every tick (GEMS `stepmod`, after spreading; keeps any stepmod already set, e.g. the
venue refill). Its steps run as GEMS events at the start of their day (below).
`keep_contacts = true` keeps the contact log whole for contacts.csv; false empties it every day.
`visits`: the venues' VenueVisits (setup_venues!), needed for venue extra contacts (`extra_contacts`).
"""
function enable_live_tracing!(sim, spec::TracingSpec, iso, clog::ContactLog; keep_contacts = false, visits = nothing)
    logger = GEMS.infectionlogger(sim)
    lt = LiveTracing(TracingState(spec), sim, iso, clog, keep_contacts, zeros(Int, length(clog.rows)),
        zeros(Int, length(logger.id_b)), Int(tick(sim)), Dict{Int32, Bool}(), Dict{Int32, Int}(), NTuple{3, Int}[],
        Dict{Int32, Vector{UnitRange{Int}}}(), visits, 0, Dict{Int16, Dict{Int32, Vector{Tuple{Char, Int32}}}}(),
        Dict{Int16, Dict{Tuple{Char, Int32}, Vector{Int32}}}(), Dict{Tuple{Char, Int32}, Float64}(), -1)
    lt.st.schedule = (t, p, kind, token) -> schedule_step!(lt, t, p, kind, token)
    lt.st.isolate = (p, t) -> isolate!(lt, p)
    lt.st.release = (p, t) -> release!(lt, p)
    lt.st.fixed_settings = p -> fixed_settings(lt, p)
    lt.st.venues_on = (p, d) -> venues_on(lt, p, d)
    lt.st.isolated_on = (p, d) -> isolated_on(lt, p, d)
    spec.extra_contacts !== :off && visits === nothing &&
        @warn("Tracing: extra_contacts is on but no venue visits were given (enable_live_tracing!(...; visits)): no venue extra contacts")
    for ind in GEMS.individuals(GEMS.population(sim))    # compliance number per person, drawn at setup
        GEMS.mandate_compliance!(ind, rand(lt.st.rng, Float32))
    end
    enable_detection!(lt)
    previous = stepmod(sim)
    stepmod!(sim, s -> (previous(s); live_trace_day!(lt, s)))
    return lt
end

# end of one tick: feed the new infections (detections get queued) and today's meetings
function live_trace_day!(lt::LiveTracing, sim)
    day = Int(tick(sim))
    lt.min_tick = day + 1                       # GEMS has run today's events; new ones go to tomorrow or later
    logger = GEMS.infectionlogger(sim)
    tk = Int16[]; a = Int32[]; b = Int32[]; inf_on = Int16[]; onset = Int16[]; rec = Int16[]; ch = Char[]
    for t in eachindex(logger.id_b)
        n = length(logger.id_b[t])
        for k in lt.infections_read[t]+1:n
            push!(tk, logger.tick[t][k]); push!(a, logger.id_a[t][k]); push!(b, logger.id_b[t][k])
            push!(inf_on, logger.infectiousness_onset[t][k])
            push!(onset, logger.symptom_onset[t][k]); push!(rec, logger.recovery[t][k]); push!(ch, logger.setting_type[t][k])
        end
        lt.infections_read[t] = n
    end
    add_infections!(lt.st, tk, a, b, inf_on, onset, rec, ch)

    ctk = Int16[]; ca = Int32[]; cb = Int32[]; cch = Char[]; csid = Int32[]
    for (t, rows) in enumerate(lt.log.rows)
        for k in lt.contacts_read[t]+1:length(rows)
            r = rows[k]
            push!(ctk, r.tick); push!(ca, r.id_infectious); push!(cb, r.id_contact)
            push!(cch, r.setting_type); push!(csid, r.setting_id)
        end
        lt.keep_contacts ? (lt.contacts_read[t] = length(rows)) : empty!(rows)
    end
    add_meetings!(lt.st, ctk, ca, cb, cch, csid)
    prune_meetings!(lt.st, day)
    lt.st.spec.extra_contacts === :off || index_visits!(lt, day)
    day % 10 == 0 && stamp("live tracing: day $(day) done, $(length(lt.st.people)) people reached, " *
        "$(length(lt.st.checks)) tests, $(length(lt.open_isolation)) isolated now")
    return nothing
end

"""
    finish_live_tracing(lt) -> (traced, steps, isolation)

The tracing tables after `run!(sim)`, plus `isolation`: per day, people in isolation and the queues (day, isolated,
trace_done, trace_waiting, tests_done, tests_waiting; queue columns are zero without capacity limits).
"""
function finish_live_tracing(lt::LiveTracing)
    tr, steps = trace_results(lt.st)
    last_day = Int(tick(lt.sim)) - 1
    iso = hcat(isolation_per_day(lt, last_day), queue_per_day(lt.st, last_day))
    GEMS.DataFrames.metadata!(tr, "isolation", isolation_summary(lt, last_day))
    return tr, steps, iso
end

"""
    write_live_tracing(results_dir, lt; inf, plots) -> String

After `run!(sim)`: writes the tracing tables (traced.csv, steps.csv, isolation.csv), prints the
summaries and writes tracing_summary.txt and the plots (tracing_plots.jl) into `<results_dir>/trace`.
`inf` = infections(sim), `plots` = PLOTS from tracing_config.jl. Returns the trace folder.
"""
function write_live_tracing(results_dir, lt::LiveTracing; inf, plots)
    dir = joinpath(results_dir, "trace")
    mkpath(dir)
    traced, steps, iso = finish_live_tracing(lt)
    GEMS.CSV.write(joinpath(dir, "traced.csv"), traced)
    GEMS.CSV.write(joinpath(dir, "steps.csv"), steps)
    GEMS.CSV.write(joinpath(dir, "isolation.csv"), iso)
    print_tracing_summary(traced)
    print_isolation_summary(traced)
    write_tracing_report(dir, traced, lt.st.spec; inf = inf, startdate = lt.sim.startdate,
        last_day = Int(tick(lt.sim)) - 1, steps = steps, iso = iso, plots = plots)
    return dir
end

###
### GEMS EVENTS AND ISOLATION
###

"""
    enable_detection!(lt)

GEMS SymptomTrigger -> IStrategy "tracing: symptom onset" -> CustomIMeasure: at symptom onset, the person may be
detected (`detect_prob`, `detect_delay`; tracing.jl `symptoms!`). The trigger fires during GEMS's (threaded) disease
update; the measure runs the same day, serially, in GEMS's event processing.
"""
function enable_detection!(lt::LiveTracing)
    str = IStrategy("tracing: symptom onset", lt.sim)
    add_measure!(str, CustomIMeasure((ind, sim) -> begin
        lt.min_tick = Int(tick(sim))
        symptoms!(lt.st, id(ind), Float64(tick(sim)))
    end))
    add_symptom_trigger!(lt.sim, SymptomTrigger(str))
    return str
end

# one labelled measure per step kind (the step itself is the event's process function)
const TRACING_MEASURES = Dict(k => CustomIMeasure((i, s) -> nothing) for k in (:detect, :isolate, :test, :retest, :drain))

"""
    schedule_step!(lt, t, p, kind, token)

Queues tracing step `kind` for person `p` at time `t` as a GEMS event on day floor(t) (not before the earliest
day still open).
"""
function schedule_step!(lt::LiveTracing, t::Float64, p::Int32, kind::Symbol, token::Int)
    tk = max(floor(Int, t), lt.min_tick)
    t = max(t, Float64(tk))
    ind = GEMS.get_individual_by_id(GEMS.population(lt.sim), p)
    run_step = i -> (lt.min_tick = Int(tick(lt.sim)); handle!(lt.st, kind, p, token, t); nothing)
    ev = GEMS.IMeasureEvent(ind, TRACING_MEASURES[kind], GEMS.IPredicate(_ -> true), GEMS.IProcessFn(run_step))
    GEMS.enqueue!(GEMS.event_queue(lt.sim), ev, Int16(tk))
    return nothing
end

# whether `p` complies with isolation (their setup number u < compliance); recorded for the summary
complies!(lt::LiveTracing, p::Int32) = get!(lt.complies, p) do
    GEMS.mandate_compliance(GEMS.get_individual_by_id(GEMS.population(lt.sim), p)) < lt.iso.compliance
end

"""
    isolate!(lt, p) -> Bool

Puts `p` into household quarantine from today, open-ended (until `release!`), if isolation is on and they
comply. Someone already isolated stays so. Returns whether they are isolated.
"""
function isolate!(lt::LiveTracing, p::Int32)
    lt.iso.on || return false
    haskey(lt.open_isolation, p) && return true
    complies!(lt, p) || return false
    t = Int(tick(lt.sim))
    ind = GEMS.get_individual_by_id(GEMS.population(lt.sim), p)
    GEMS.quarantine_tick!(ind, Int16(t))
    GEMS.quarantine_release_tick!(ind, lt.sim, typemax(Int16))
    lt.open_isolation[p] = t
    return true
end

"""
    release!(lt, p)

Ends `p`'s isolation today (if isolated).
"""
function release!(lt::LiveTracing, p::Int32)
    from = pop!(lt.open_isolation, p, nothing)
    from === nothing && return nothing
    t = Int(tick(lt.sim))
    ind = GEMS.get_individual_by_id(GEMS.population(lt.sim), p)
    GEMS.quarantine_release_tick!(ind, lt.sim, Int16(t))
    push!(lt.isolations, (Int(p), from, t))
    t > from && push!(get!(Vector{UnitRange{Int}}, lt.isolated_days, p), from:t-1)
    return nothing
end

# all isolations as (person, first day, release day), still open ones released after `last_day`
_all_isolations(lt::LiveTracing, last_day) =
    vcat(lt.isolations, [(Int(p), from, last_day + 1) for (p, from) in lt.open_isolation])

"""
    isolation_per_day(lt, last_day) -> DataFrame

People in isolation per day (a release day does not count), days 0 to `last_day`.
"""
function isolation_per_day(lt::LiveTracing, last_day)
    n = zeros(Int, last_day + 1)
    for (_, from, to) in _all_isolations(lt, last_day), d in max(from, 0):min(to - 1, last_day)
        n[d + 1] += 1
    end
    return GEMS.DataFrames.DataFrame(day = 0:last_day, isolated = n)
end

function isolation_summary(lt::LiveTracing, last_day)
    all = _all_isolations(lt, last_day)
    return (on = lt.iso.on, compliance = lt.iso.compliance, isolations = length(all),
        people = length(unique(first.(all))), person_days = sum((x[3] - x[2] for x in all); init = 0),
        open_at_end = length(lt.open_isolation), not_complied = count(!, values(lt.complies)))
end

"""
    print_isolation_summary(tr; io = stdout)

Isolation numbers of a live run (from the metadata `finish_live_tracing` adds).
"""
function print_isolation_summary(tr; io = stdout)
    "isolation" in GEMS.DataFrames.metadatakeys(tr) || return nothing
    s = GEMS.DataFrames.metadata(tr, "isolation")
    println(io, "Isolation: ", s.on ? "ON" : "off", s.on ? ", compliance $(s.compliance)" : "")
    s.on || return nothing
    println(io, "  isolations ", s.isolations, " (", s.people, " people), person-days ", s.person_days,
        ", still isolated at the end ", s.open_at_end, ", did not comply ", s.not_complied)
end

###
### EXTRA CONTACTS: what the tracer asks about settings and isolations (tracing.jl EXTRA CONTACTS)
###

# whether `p` was isolated on `day` (a release day does not count, as in isolation.csv)
function isolated_on(lt::LiveTracing, p::Int32, day::Integer)
    from = get(lt.open_isolation, p, nothing)
    from !== nothing && from <= day && return true
    for r in get(lt.isolated_days, p, ())
        day in r && return true
    end
    return false
end

# leaf types of the fixed settings (from GEMS activity plans); their container levels are added above them
const FIXED_LEAF_TYPES = (Household, SchoolClass, Office, Municipality)

"""
    fixed_settings(lt, p) -> Vector{(char, rate, members)}

`p`'s fixed settings at every level (household, class, year, school, complex, office, department, workplace, site,
municipality), as they are now: open ones only, members = GEMS's living members, rate = the setting's
`contactparameter`. Types whose finding chance is 0 are left out.
"""
function fixed_settings(lt::LiveTracing, p::Int32)
    sim = lt.sim
    cntnr = settingscontainer(sim)
    if lt.repacked_tick != Int(tick(sim))           # container member frames must be clean to be read
        GEMS.repack_dirty_pools!(cntnr)
        lt.repacked_tick = Int(tick(sim))
    end
    plans = GEMS.activity_plans(sim)
    ind = GEMS.get_individual_by_id(GEMS.population(sim), p)
    out = Tuple{Char, Float64, Any}[]
    for T in FIXED_LEAF_TYPES
        get(lt.st.probs, BUILTIN_TYPE_CHARS[T], 0.0) > 0 || continue
        for slot in GEMS.plan_slots(plans, ind, T)
            _push_levels!(out, GEMS.settings(cntnr, T)[GEMS.setting_id(plans.entries[slot])], cntnr)
        end
    end
    return out
end

function _push_levels!(out, s, cntnr)
    GEMS.is_open(s) && push!(out, (settingchar(s, cntnr), _contact_rate(s), GEMS.living_members(s, cntnr)))
    GEMS._has_container(s) || return out
    return _push_levels!(out, GEMS.settings(cntnr, GEMS.contained_type(typeof(s)))[s.contained], cntnr)
end

function _contact_rate(s)
    m = s.contact_sampling_method
    m isa ContactparameterSampling && return Float64(m.contactparameter)
    @warn "Tracing: extra contacts only know ContactparameterSampling; $(typeof(s)) uses $(typeof(m)) (no extra contacts there)" maxlog = 1
    return 0.0
end

"""
    venues_on(lt, p, day) -> Vector{(char, rate, guests)}

The venues `p` went to on `day` (from the venue visits), with that day's guests.
"""
function venues_on(lt::LiveTracing, p::Int32, day::Integer)
    byp = get(lt.venues_by_day, Int16(day), nothing)
    byp === nothing && return ()
    vs = get(byp, p, nothing)
    vs === nothing && return ()
    guests = lt.guests_by_day[Int16(day)]
    return [(ch, _venue_rate(lt, ch, vid), guests[(ch, vid)]) for (ch, vid) in vs]
end

# a venue's contact rate (its contactparameter), looked up once
_venue_rate(lt::LiveTracing, ch::Char, vid::Int32) = get!(lt.venue_rates, (ch, vid)) do
    T = only(T for (T, c) in GEMS.SETTING_TYPE_CHARS if c == ch)
    _contact_rate(GEMS.settings(settingscontainer(lt.sim), T)[vid])
end

# reads the new venue visits into the per-day index and drops days older than `max_lookback`
function index_visits!(lt::LiveTracing, day::Integer)
    v = lt.visits
    v === nothing && return nothing
    chars = Dict(nameof(T) => c for (T, c) in GEMS.SETTING_TYPE_CHARS)
    for k in lt.visits_read+1:length(v.tick)
        d, ch, vid, p = v.tick[k], chars[v.type[k]], v.venue_id[k], v.person_id[k]
        push!(get!(Vector{Tuple{Char, Int32}}, get!(Dict{Int32, Vector{Tuple{Char, Int32}}}, lt.venues_by_day, d), p), (ch, vid))
        push!(get!(Vector{Int32}, get!(Dict{Tuple{Char, Int32}, Vector{Int32}}, lt.guests_by_day, d), (ch, vid)), p)
    end
    lt.visits_read = length(v.tick)
    lb = lt.st.spec.max_lookback
    if lb !== nothing
        for d in collect(keys(lt.venues_by_day))
            d < day + 1 - lb && (delete!(lt.venues_by_day, d); delete!(lt.guests_by_day, d))
        end
    end
    return nothing
end
