# Runs a simulation on the Düsseldorf population with temporary venues, traces contacts during the run and saves it.
#
#   julia Scripts/simulation.jl
#
# Run length, start date and seed come from config.toml ([Simulation] seed, StopCriterion limit). Without a seed,
# GEMS draws one; it is saved in run_info.csv and summary.txt.
# Venue decisions: venues_config.jl. Venue machinery: lib/venues.jl.
# Every contact of every infectious person is logged (lib/contacts.jl); needs transmission_prethinning = false.
# Contact tracing (decisions in tracing_config.jl, pipeline in lib/tracing.jl) runs during the run if TRACING_ON,
# and can isolate the people it finds (ISOLATION below). Output in <run>/trace.

T_START = time()                               # wall time per phase: timings.csv in the results folder

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("lib/runs.jl")                         # results folders, save_run, timings
include("lib/venues.jl")
include("venues_config.jl")                    # venue types (NightClub, Shop) and who goes
include("lib/contacts.jl")                     # contact log
include("lib/report.jl")                       # write_report: summary.txt and plots
include("lib/tracing.jl")
include("lib/live_tracing.jl")                 # tracing during the run: GEMS events, isolation, output
include("lib/tracing_plots.jl")
include("tracing_config.jl")                   # TRACING and PLOTS

TRACING_ON    = true     # trace during the run (results/<run>/trace)
SAVE_CONTACTS = false    # write contacts.csv (large; for analysis only)

# isolation of the people tracing finds (household quarantine; fields explained in lib/live_tracing.jl)
ISOLATION = IsolationSpec(
    on         = true,   # false: tracing runs the same but changes nothing in the simulation (comparison runs)
    compliance = 1.0,    # chance that a person isolates when asked, drawn once per person
)

times = PhaseTimes(T_START)
lap!(times, "load packages and scripts")

const CONFIG = joinpath(@__DIR__, "config.toml")

# build
sim = Simulation(configfile = CONFIG, population = "DUS")
println("Population: ", size(population(sim)))

# venues: created, filled for the first tick, refilled at the end of every tick
(; attendance_log, visits) = setup_venues!(sim, VENUES)

# contact log: every contact of every infectious person (fed to live tracing and/or saved)
contact_log = (TRACING_ON || SAVE_CONTACTS) ? enable_contact_log!(sim) : nothing
live = TRACING_ON ? enable_live_tracing!(sim, TRACING, ISOLATION, contact_log;
    keep_contacts = SAVE_CONTACTS, visits = visits) : nothing

lap!(times, "build (population, venues)")

# run
t0 = time()
run!(sim)
println("Ran $(tick(sim)) days in $(round(time() - t0, digits = 1)) s")
disable_contact_log!()
SAVE_CONTACTS && println("Contacts logged: ", length(contact_log))
lap!(times, TRACING_ON ? "simulation (incl. tracing)" : "simulation")

# results: infections per setting type (settingchar, e.g. 'h' household, 'n' nightclub)
inf = infections(sim)
println("Infections: ", GEMS.DataFrames.nrow(inf))
for (ch, k) in sort(collect(GEMS.StatsBase.countmap(inf.setting_type)), by = last, rev = true)
    println("  ", rpad(settingstring(ch), 14), k)
end
println("\nAttendees per day (start date $(sim.startdate)):")
print_attendance_log(attendance_log)

# save the run (infections, run info; contacts.csv if SAVE_CONTACTS)
# seed: from config.toml, or drawn by GEMS if it has none (recorded either way, so every run can be repeated)
seed_drawn = !haskey(get(GEMS.TOML.parsefile(CONFIG), "Simulation", Dict()), "seed")
run_seed = string(GEMS.seed(sim), seed_drawn ? " (drawn by GEMS; set it in config.toml to repeat the run)" : "")
results_dir = save_run(sim, SAVE_CONTACTS ? contact_log : nothing; seed_drawn = seed_drawn)
println("\nSaved to ", results_dir)
lap!(times, "results and saving")

# report: summary.txt, epidemic_overview.png, cases_by_setting.png
write_report(results_dir; inf = inf, visits = visits, popsize = length(individuals(population(sim))),
    startdate = sim.startdate, end_tick = Int(tick(sim)), seed = run_seed)
lap!(times, "report")

# tracing results in <run>/trace: traced.csv, steps.csv, isolation.csv, tracing_summary.txt and plots
TRACING_ON && write_live_tracing(results_dir, live; inf = inf, plots = PLOTS)
TRACING_ON && lap!(times, "tracing output and plots")

write_phase_times(joinpath(results_dir, "timings.csv"), times)
