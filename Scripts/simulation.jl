# Runs a simulation on the Düsseldorf population with temporary venues and saves it for contact tracing.
#
#   julia Scripts/simulation.jl
#
# Run length, start date and seed come from config.toml ([Simulation] seed, StopCriterion limit).
# Venue decisions: venues_config.jl. Venue machinery: lib/venues.jl.
# Every contact of every infectious person is logged (lib/contacts.jl); needs transmission_prethinning = false.
# Contact tracing (decisions in tracing_config.jl) runs during the run if LIVE_TRACING (output in <run>/trace),
# and/or afterwards on the saved run if SAVE_CONTACTS:
#   julia Scripts/trace_run.jl [results folder]

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # NightClub, Shop structs
include("lib/venues.jl")
include("venues_config.jl")
include("lib/runs.jl")                         # results folder names
include("lib/contacts.jl")                     # contact log, save_run
include("lib/report.jl")                       # write_report: summary.txt and plots
include("lib/tracing.jl")
include("lib/live_tracing.jl")                 # tracing during the run
include("lib/tracing_plots.jl")
include("tracing_config.jl")                   # TRACING and PLOTS (shared with trace_run.jl)

LIVE_TRACING  = true     # trace during the run (results/<run>/trace)
SAVE_CONTACTS = false    # write contacts.csv (large; needed to re-trace the run later with trace_run.jl)

const CONFIG = joinpath(@__DIR__, "config.toml")

# build
sim = Simulation(configfile = CONFIG, population = "DUS")
println("Population: ", size(population(sim)))

# venues
rng   = GEMS.rng(sim)                       # GEMS's own RNG: one seed (config) for everything
state = create_venues!(sim, VENUES)
attendance_log = NamedTuple[]                                      # attendees per day and type
visits = VenueVisits()                                             # who went where, for tracing
fill_all_venues!(sim, VENUES, state, rng, tick(sim); attendance_log = attendance_log, visits = visits)  # first tick
print_venue_summary(sim, VENUES, state)
install_daily_hook!(sim, VENUES, state, rng; attendance_log = attendance_log, visits = visits)  # refill at the end of every tick

# contact log: every contact of every infectious person (fed to live tracing and/or saved)
contact_log = (LIVE_TRACING || SAVE_CONTACTS) ? enable_contact_log!(sim) : nothing
live = LIVE_TRACING ? enable_live_tracing!(sim, TRACING, contact_log; keep_contacts = SAVE_CONTACTS) : nothing

# run
t0 = time()
run!(sim)
println("Ran $(tick(sim)) days in $(round(time() - t0, digits = 1)) s")
disable_contact_log!()
SAVE_CONTACTS && println("Contacts logged: ", length(contact_log))

# results: infections per setting type (settingchar, e.g. 'h' household, 'n' nightclub)
inf = infections(sim)
println("Infections: ", GEMS.DataFrames.nrow(inf))
for (ch, k) in sort(collect(GEMS.StatsBase.countmap(inf.setting_type)), by = last, rev = true)
    println("  ", rpad(settingstring(ch), 14), k)
end
println("\nAttendees per day (start date $(sim.startdate)):")
print_attendance_log(attendance_log)

# save what contact tracing needs; trace it with: julia Scripts/trace_run.jl
seed = get(get(GEMS.TOML.parsefile(CONFIG), "Simulation", Dict()), "seed", "not set in config")
results_dir = save_run(sim, visits, SAVE_CONTACTS ? contact_log : nothing; seed = seed)
println("\nSaved to ", results_dir)

# report: summary.txt, epidemic_overview.png, cases_by_setting.png (redraw later: julia Scripts/report_run.jl)
write_report(results_dir; inf = inf, visits = visits, popsize = length(individuals(population(sim))),
    startdate = sim.startdate, end_tick = Int(tick(sim)), seed = seed)

# live tracing results: traced.csv, checks.csv, tracing_summary.txt and plots in <run>/trace
if LIVE_TRACING
    trace_dir = joinpath(results_dir, "trace")
    mkpath(trace_dir)
    traced, checks = finish_live_tracing(live)
    GEMS.CSV.write(joinpath(trace_dir, "traced.csv"), traced)
    GEMS.CSV.write(joinpath(trace_dir, "checks.csv"), checks)
    print_tracing_summary(traced)
    write_tracing_report(results_dir, traced, TRACING; out = trace_dir, plots = PLOTS)
end
