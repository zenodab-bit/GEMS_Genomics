# Tracing steps as GEMS interventions, and isolation.
# Detection starts with GEMS's SymptomTrigger: a strategy whose measure runs the detection draw at symptom onset.
# Every pipeline step of tracing.jl (detection, isolation + contact list, test, retest) is a GEMS IMeasureEvent with
# a CustomIMeasure, queued in GEMS's event queue for its day: GEMS runs it at the start of that day, before
# quarantines are updated and before spreading. So an isolation counts from that same day, and a contact list made
# on day t sees the meetings up to day t - 1.
# Isolation = GEMS household quarantine (only the household stays active), set by us: it only ever starts or
# continues (never shortened by a later find) and ends when tracing releases the person.

"""
    IsolationSpec

- `on`: isolate the people tracing finds (false: tracing runs the same, but changes nothing in the simulation)
- `compliance`: chance that a person isolates when asked; drawn once per person (with tracing's own RNG),
  so someone who does not comply never does. Non-compliers are still found, listed and tested.
"""
Base.@kwdef struct IsolationSpec
    on::Bool = true
    compliance::Float64 = 1.0
end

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
const TRACING_MEASURES = Dict(k => CustomIMeasure((i, s) -> nothing) for k in (:detect, :isolate, :test, :retest))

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

# whether `p` complies with isolation (drawn once)
complies!(lt::LiveTracing, p::Int32) =
    get!(() -> rand(lt.st.rng) < lt.iso.compliance, lt.complies, p)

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
