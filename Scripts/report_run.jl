# Redraws the report (summary.txt and plots) of a run saved by simulation.jl, without simulating.
#
#   julia Scripts/report_run.jl                     # the newest folder in Scripts/results
#   julia Scripts/report_run.jl <results folder>
#
# Overwrites summary.txt, epidemic_overview.png and cases_by_setting.png in that folder.
# Folders saved before population size and seed were stored show those as "not saved".

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # registers the venue log chars ('n', 'k')
include("lib/venues.jl")                       # VenueVisits, load_visits
include("lib/report.jl")

function newest_results_dir()
    root = joinpath(@__DIR__, "results")
    dirs = isdir(root) ? filter(isdir, readdir(root; join = true)) : String[]
    isempty(dirs) && error("no saved runs in $root; run simulation.jl first")
    return last(sort(dirs))
end

dir = isempty(ARGS) ? newest_results_dir() : ARGS[1]
println("Report for ", dir)
write_report(dir; load_run(dir)...)
