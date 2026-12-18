# Contact tracing during the run: feeds the tracer of tracing.jl day by day (infections from GEMS's infection
# logger, meetings from the contact log) and runs its steps as GEMS events (tracing_strategies.jl), which can
# isolate people. Tracing has its own random draws: with ISOLATION off it never changes the simulation.
#
#   live = enable_live_tracing!(sim, TRACING, ISOLATION, contact_log)   # before run!(sim)
#   run!(sim)
#   traced, checks, steps, isolation = finish_live_tracing(live)

"""
    LiveTracing

The tracer, the simulation it runs in, the isolation decisions, and how far it has read the contact log and the
infection logger (per thread).
"""
mutable struct LiveTracing
    st::TracingState
    sim::Any
    iso::Any                         # IsolationSpec (tracing_strategies.jl)
    log::ContactLog
    keep_contacts::Bool              # false: contacts are dropped from the log once fed (no contacts.csv)
    contacts_read::Vector{Int}       # per thread: contact rows already fed
    infections_read::Vector{Int}     # per thread: infection log rows already fed
    min_tick::Int                    # earliest tick a step may be queued for now
    complies::Dict{Int32, Bool}      # drawn once per person
    open_isolation::Dict{Int32, Int} # person => first day of their current isolation
    isolations::Vector{NTuple{3, Int}}   # (person, first day, day of release) of finished isolations
end

"""
    enable_live_tracing!(sim, spec, iso, contact_log; keep_contacts = false) -> LiveTracing

Feeds the tracer at the end of every tick (GEMS `stepmod`, after spreading; keeps any stepmod already set, e.g. the
venue refill). Its steps run as GEMS events at the start of their day (tracing_strategies.jl).
`keep_contacts = true` keeps the contact log whole for contacts.csv; false empties it every day.
"""
function enable_live_tracing!(sim, spec::TracingSpec, iso, clog::ContactLog; keep_contacts = false)
    logger = GEMS.infectionlogger(sim)
    lt = LiveTracing(TracingState(spec), sim, iso, clog, keep_contacts, zeros(Int, length(clog.rows)),
        zeros(Int, length(logger.id_b)), Int(tick(sim)), Dict{Int32, Bool}(), Dict{Int32, Int}(), NTuple{3, Int}[])
    lt.st.schedule = (t, p, kind, token) -> schedule_step!(lt, t, p, kind, token)
    lt.st.isolate = (p, t) -> isolate!(lt, p)
    lt.st.release = (p, t) -> release!(lt, p)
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
    tk = Int16[]; a = Int32[]; b = Int32[]; onset = Int16[]; rec = Int16[]; ch = Char[]
    for t in eachindex(logger.id_b)
        n = length(logger.id_b[t])
        for k in lt.infections_read[t]+1:n
            push!(tk, logger.tick[t][k]); push!(a, logger.id_a[t][k]); push!(b, logger.id_b[t][k])
            push!(onset, logger.symptom_onset[t][k]); push!(rec, logger.recovery[t][k]); push!(ch, logger.setting_type[t][k])
        end
        lt.infections_read[t] = n
    end
    add_infections!(lt.st, tk, a, b, onset, rec, ch)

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
    day % 10 == 0 && stamp("live tracing: day $(day) done, $(length(lt.st.people)) people reached, " *
        "$(length(lt.st.checks)) tests, $(length(lt.open_isolation)) isolated now")
    return nothing
end

"""
    finish_live_tracing(lt) -> (traced, checks, steps, isolation)

The tracing tables after `run!(sim)`, plus `isolation`: people in isolation per day (day, isolated).
"""
function finish_live_tracing(lt::LiveTracing)
    tr, checks, steps = trace_results(lt.st)
    last_day = Int(tick(lt.sim)) - 1
    iso = isolation_per_day(lt, last_day)
    GEMS.DataFrames.metadata!(tr, "isolation", isolation_summary(lt, last_day))
    return tr, checks, steps, iso
end
