# Contact tracing on a run saved by simulation.jl (the simulation is not run again or rebuilt).
#
#   julia Scripts/trace_run.jl                     # the newest folder in Scripts/results
#   julia Scripts/trace_run.jl <results folder>
#
# Tracing decisions: TRACING below; running again with other settings re-traces the same run.
# Reads contacts.csv and infections.csv, writes traced.csv (one row per person reached).

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # registers the venue log chars ('n', 'k')
include("lib/tracing.jl")
include("lib/venues.jl")                   # VenueVisits, needed by report.jl
include("lib/report.jl")                   # plot style and day axis helpers
include("lib/tracing_plots.jl")

# tracing decisions; fields are explained in lib/tracing.jl (TracingSpec)
TRACING = TracingSpec(
    # leaf setting type => chance that a meeting there is found
    # (container levels inherit: Department/Workplace/WorkplaceSite use Office, SchoolYear/School/SchoolComplex use SchoolClass)
    settings = Dict(
        Household    => 1.0,
        SchoolClass  => 1.0,
        Office       => 1.0,
        Municipality => 0.0,
        NightClub    => 1.0,
        Shop         => 1.0,
    ),
    window         = 10,     # days looked back from the day a person is traced
    max_incubation = 7,      # meeting at most this many days before the infectee got sick
    min_incubation = 0,      # meeting at least this many days before the infectee got sick
    check_delay    = 0.5,    # days from tracing someone to testing their contacts (fractions add up)
    max_depth      = 3,      # steps from a found case (1 = test their contacts, trace no further)
    detect_prob    = 1.0,    # placeholder start: chance that a symptomatic case is found
    detect_delay   = 2.0,    # placeholder start: days from symptom onset to being found
    seed           = 1,      # tracing's own RNG; never touches the simulation
)

function newest_results_dir()
    root = joinpath(@__DIR__, "results")
    dirs = isdir(root) ? filter(isdir, readdir(root; join = true)) : String[]
    isempty(dirs) && error("no saved runs in $root; run simulation.jl first")
    return last(sort(dirs))
end

dir = isempty(ARGS) ? newest_results_dir() : ARGS[1]
println("Tracing ", dir)

t0 = time()
traced = trace_saved_run(dir, TRACING)
print_tracing_summary(traced)
println("Saved to ", joinpath(dir, "traced.csv"), " (", round(time() - t0, digits = 1), " s)")
write_tracing_report(dir, traced, TRACING)
