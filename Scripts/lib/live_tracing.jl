# Contact tracing during the run: the tracer of tracing.jl, fed by the simulation day by day
# (contacts from the contact log, infections from GEMS's infection logger) instead of the saved tables.
# Same feeding order as `trace_run`, so tracing the saved run afterwards (trace_run.jl, same TRACING)
# gives the same result. Never changes the simulation (tracing has its own RNG).
#
#   live = enable_live_tracing!(sim, TRACING, contact_log)   # before run!(sim)
#   run!(sim)
#   traced, checks = finish_live_tracing(live)

"""
    LiveTracing

The tracer plus how far it has read the contact log and the infection logger (per thread).
"""
mutable struct LiveTracing
    st::TracingState
    log::ContactLog
    keep_contacts::Bool              # false: contacts are dropped from the log once fed (no contacts.csv)
    contacts_read::Vector{Int}       # per thread: contact rows already fed
    infections_read::Vector{Int}     # per thread: infection log rows already fed
end

"""
    enable_live_tracing!(sim, spec, contact_log; keep_contacts = false) -> LiveTracing

Traces at the end of every tick (GEMS `stepmod`, after spreading; keeps any stepmod already set, e.g. the
venue refill). `keep_contacts = true` keeps the contact log whole for contacts.csv; false empties it every day.
"""
function enable_live_tracing!(sim, spec::TracingSpec, clog::ContactLog; keep_contacts = false)
    logger = GEMS.infectionlogger(sim)
    lt = LiveTracing(TracingState(spec), clog, keep_contacts, zeros(Int, length(clog.rows)), zeros(Int, length(logger.id_b)))
    previous = stepmod(sim)
    stepmod!(sim, s -> (previous(s); live_trace_day!(lt, s)))
    return lt
end

# one tick: feed the new infections and today's contacts, then trace
function live_trace_day!(lt::LiveTracing, sim)
    day = Int(tick(sim))
    logger = GEMS.infectionlogger(sim)
    tk = Int16[]; a = Int32[]; b = Int32[]; onset = Int16[]; ch = Char[]
    for t in eachindex(logger.id_b)
        n = length(logger.id_b[t])
        for k in lt.infections_read[t]+1:n
            push!(tk, logger.tick[t][k]); push!(a, logger.id_a[t][k]); push!(b, logger.id_b[t][k])
            push!(onset, logger.symptom_onset[t][k]); push!(ch, logger.setting_type[t][k])
        end
        lt.infections_read[t] = n
    end
    add_infections!(lt.st, tk, a, b, onset, ch)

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

    trace_day!(lt.st, day)
    prune_meetings!(lt.st, day)
    day % 10 == 0 && stamp("live tracing: day $(day) done, $(length(lt.st.checks)) tests so far")
    return nothing
end

"""
    finish_live_tracing(lt) -> (traced, checks)

The tracing tables after `run!(sim)` (same as `trace_run`).
"""
finish_live_tracing(lt::LiveTracing) = trace_results(lt.st)
