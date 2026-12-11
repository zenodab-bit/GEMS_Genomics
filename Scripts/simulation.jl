# Runs a simulation on the Düsseldorf population with temporary venues and saves it for contact tracing.
#
#   julia Scripts/simulation.jl
#
# Run length, start date and seed come from config.toml ([Simulation] seed, StopCriterion limit).
# Venue decisions: venues_config.jl. Venue machinery: venues.jl.
# Contact tracing runs separately on the run saved here, with its decisions in trace_run.jl:
#   julia Scripts/trace_run.jl [results folder]

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # NightClub, Shop structs
include("venues.jl")
include("venues_config.jl")
include("tracing.jl")                      # save_run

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

# run
t0 = time()
run!(sim)
println("Ran $(tick(sim)) days in $(round(time() - t0, digits = 1)) s")

# results: infections per setting type (settingchar, e.g. 'h' household, 'n' nightclub)
inf = infections(sim)
println("Infections: ", GEMS.DataFrames.nrow(inf))
for (ch, k) in sort(collect(GEMS.StatsBase.countmap(inf.setting_type)), by = last, rev = true)
    println("  ", rpad(settingstring(ch), 14), k)
end
println("\nAttendees per day (start date $(sim.startdate)):")
print_attendance_log(attendance_log)

# save what contact tracing needs; trace it with: julia Scripts/trace_run.jl
results_dir = save_run(sim, visits)
println("\nSaved to ", results_dir)
