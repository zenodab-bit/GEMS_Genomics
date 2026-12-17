# Contact tracing on a run saved by simulation.jl (the simulation is not run again or rebuilt).
#
#   julia Scripts/trace_run.jl                     # RUN_FOLDER below (empty = the newest folder in Scripts/results)
#   julia Scripts/trace_run.jl <run>               # this run (animal, folder name or path), whatever RUN_FOLDER says
#
# Tracing decisions: TRACING and PLOTS in tracing_config.jl; running again with other settings re-traces the same run.
# Needs contacts.csv (simulation.jl with SAVE_CONTACTS = true).
# Reads contacts.csv and infections.csv, writes traced.csv (one row per person reached), checks.csv (every test),
# tracing_summary.txt and the tracing plots, into a subfolder of the run folder (NEW_TRACE_FOLDER below).

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # registers the venue log chars ('n', 'k')
include("lib/runs.jl")                     # find_results_dir
include("lib/tracing.jl")
include("lib/venues.jl")                   # VenueVisits, needed by report.jl
include("lib/report.jl")                   # plot style and day axis helpers
include("lib/tracing_plots.jl")
include("tracing_config.jl")               # TRACING and PLOTS (shared with simulation.jl)

# run to trace: "" = the newest in Scripts/results; its animal (e.g. "otter"), a folder name there or a full path
RUN_FOLDER = ""

# output, always a subfolder of the run folder:
# true = a new one each time, trace_<yyMMdd-HHmm>; false = "trace" (replaced at each run)
# TRACE_NAME (if not "") overrides both; reusing a name replaces that folder's tracing
NEW_TRACE_FOLDER = true
TRACE_NAME = "posthoc"

dir = find_results_dir(!isempty(ARGS) ? ARGS[1] : RUN_FOLDER)
out = joinpath(dir, !isempty(TRACE_NAME) ? TRACE_NAME :
    NEW_TRACE_FOLDER ? "trace_" * GEMS.Dates.format(GEMS.Dates.now(), "yymmdd-HHMM") : "trace")
stamp("tracing " * dir * " into " * out)

t0 = time()
traced = trace_saved_run(dir, TRACING; out)
print_tracing_summary(traced)
println("Saved traced.csv and checks.csv to ", out, " (", round(time() - t0, digits = 1), " s)")
write_tracing_report(dir, traced, TRACING; out, plots = PLOTS)
