# Contact tracing on a run saved by simulation.jl (the simulation is not run again).
#
#   julia Scripts/trace_run.jl                     # the newest folder in Scripts/results
#   julia Scripts/trace_run.jl <results folder>
#
# Tracing decisions: TRACING below; running again with other settings re-traces the same run.
# The population and venues_config.jl must be the ones the run used: memberships and venues
# are rebuilt from them.

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venues.jl")
include("venues_config.jl")
include("tracing.jl")

const CONFIG = joinpath(@__DIR__, "config.toml")

# tracing decisions; fields are explained in tracing.jl (TracingSpec)
TRACING = TracingSpec(
    # setting types to trace => chance that a contact in that type is traced
    # (use the smallest level people actually meet: SchoolClass, Office, not School, Workplace)
    settings = Dict(
        Household   => 1.0,
        SchoolClass => 1.0,
        Office      => 1.0,
        NightClub   => 1.0,
        Shop        => 1.0,
    ),
    detect_prob    = 1.0,        # chance that a symptomatic infection is detected
    detect_delay   = 2,          # days from symptom onset to detection (= tracing)
    lookback       = 14,         # days looked back from detection, both directions
    venue_contacts = :redrawn,   # :redrawn (sample_contacts!) or :all (everyone in the venue)
    max_depth      = 1,          # 1 = trace detected cases only; > 1 = traced infected contacts trace on
    seed           = 1,          # tracing's own RNG; never touches the simulation
)

function newest_results_dir()
    root = joinpath(@__DIR__, "results")
    dirs = isdir(root) ? filter(isdir, readdir(root; join = true)) : String[]
    isempty(dirs) && error("no saved runs in $root; run simulation.jl first")
    return last(sort(dirs))
end

dir = isempty(ARGS) ? newest_results_dir() : ARGS[1]
println("Tracing ", dir)

sim = Simulation(configfile = CONFIG, population = "DUS")
create_venues!(sim, VENUES)

traced = trace_saved_run(sim, dir, TRACING)
print_tracing_summary(traced)
println("Saved to ", joinpath(dir, "traced_contacts.csv"))
