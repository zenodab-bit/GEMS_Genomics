# Contact log: every contact an infectious person makes during the run, whether it infected or not.
# The basis for contact tracing (tracing.jl). Uses GEMS.CONTACT_HOOK (src/simulation/infections.jl).
# Also holds save_run, which writes everything a run leaves for tracing and the report.
#
# Needs `transmission_prethinning = false` in config.toml: with prethinning on, GEMS draws only the
# contacts that might transmit (about beta of them), so the log would miss most contacts.

"""
    ContactRow

One contact: on `tick`, the infectious person `id_infectious` met `id_contact` in the setting
`setting_type` (log char, e.g. 'h', 'o', 'n') with id `setting_id`; `infected` = it transmitted.
"""
struct ContactRow
    tick::Int16
    id_infectious::Int32
    id_contact::Int32
    setting_type::Char
    setting_id::Int32
    infected::Bool
end

"""
    ContactLog

The contacts logged during a run, one vector per thread (spreading is multithreaded).
"""
struct ContactLog
    rows::Vector{Vector{ContactRow}}
end

Base.length(log::ContactLog) = sum(length, log.rows)

"""
    enable_contact_log!(sim) -> ContactLog

Starts logging every contact of every infectious person. Call before `run!(sim)`.
"""
function enable_contact_log!(sim)
    sim.prethinning && @warn "transmission_prethinning is on: the contact log only holds the contacts " *
        "GEMS kept for transmission (about beta of them). Set `transmission_prethinning = false` in config.toml."
    clog = ContactLog([ContactRow[] for _ in 1:Threads.maxthreadid()])
    cntnr = settingscontainer(sim)
    GEMS.CONTACT_HOOK[] = function (ind, c, setting, t, hit)
        push!(clog.rows[Threads.threadid()],
            ContactRow(Int16(t), id(ind), id(c), settingchar(setting, cntnr), Int32(id(setting)), hit))
        return nothing
    end
    return clog
end

"""
    disable_contact_log!()

Stops logging (the hook is global, so a second simulation in the same session would log into the old log).
"""
disable_contact_log!() = (GEMS.CONTACT_HOOK[] = nothing; nothing)

"""
    contact_table(log) -> DataFrame

All logged contacts sorted by tick, infectious id, contact id (the thread order is random).
"""
function contact_table(log::ContactLog)
    rows = sort!(reduce(vcat, log.rows; init = ContactRow[]),
        by = r -> (r.tick, r.id_infectious, r.id_contact, r.setting_type, r.setting_id))
    return GEMS.DataFrames.DataFrame(
        tick          = [r.tick for r in rows],
        id_infectious = [r.id_infectious for r in rows],
        id_contact    = [r.id_contact for r in rows],
        setting_type  = [r.setting_type for r in rows],
        setting_id    = [r.setting_id for r in rows],
        infected      = [r.infected for r in rows])
end

###
### SAVING A RUN
###

"""
    save_run(sim, visits, contacts; seed = "not set", dir = new_results_dir())

Writes what tracing and report_run.jl need, into a new folder (`new_results_dir`, lib/runs.jl): `infections.csv`, `contacts.csv` (not if `contacts` is
`nothing`: the run can't be traced afterwards), `venue_visits.csv` and `run_info.csv` (last tick,
start date, population size, seed). Returns the folder.
"""
function save_run(sim, visits::VenueVisits, contacts::Union{ContactLog, Nothing}; seed = "not set",
        dir = new_results_dir())
    mkpath(dir)
    GEMS.CSV.write(joinpath(dir, "infections.csv"), infections(sim))
    contacts === nothing || GEMS.CSV.write(joinpath(dir, "contacts.csv"), contact_table(contacts))
    save_visits(joinpath(dir, "venue_visits.csv"), visits)
    GEMS.CSV.write(joinpath(dir, "run_info.csv"),
        GEMS.DataFrames.DataFrame(end_tick = [Int(tick(sim))], startdate = [sim.startdate],
            popsize = [length(individuals(population(sim)))], seed = [string(seed)],
            prethinning = [sim.prethinning], contacts_saved = [contacts !== nothing]))
    return dir
end
