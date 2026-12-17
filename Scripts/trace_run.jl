# Contact tracing on a run saved by simulation.jl (the simulation is not run again or rebuilt).
#
#   julia Scripts/trace_run.jl                     # RUN_FOLDER below (empty = the newest folder in Scripts/results)
#   julia Scripts/trace_run.jl <results folder>    # this folder, whatever RUN_FOLDER says
#
# Tracing decisions: TRACING below; running again with other settings re-traces the same run.
# Reads contacts.csv and infections.csv, writes traced.csv (one row per person reached), checks.csv (every test),
# tracing_summary.txt and the tracing plots, into a subfolder of the run folder (NEW_TRACE_FOLDER below).

import Pkg; Pkg.activate(@__DIR__)

using GEMS

include("venue_types.jl")                  # registers the venue log chars ('n', 'k')
include("lib/tracing.jl")
include("lib/venues.jl")                   # VenueVisits, needed by report.jl
include("lib/report.jl")                   # plot style and day axis helpers
include("lib/tracing_plots.jl")

# run to trace: "" = the newest in Scripts/results; a folder name there (e.g. "2026-12-14_083249") or a full path
RUN_FOLDER = ""

# output, always a subfolder of the run folder:
# true = a new one each time, trace_<date_time>; false = "trace" (replaced at each run)
# TRACE_NAME (if not "") overrides both; reusing a name replaces that folder's tracing
NEW_TRACE_FOLDER = false
TRACE_NAME = ""

# which traces get a plot (tracing_chain_<k>.png and tracing_tree_<k>.png)
PLOTS = (
    n             = 1,           # number of traces to plot
    cases         = Int[],       # plot exactly these detected cases instead, e.g. [523024, 225794]
    rank_by       = :positives,  # pick the largest by :positives or by :tested (people tested)
    min_positives = 2,           # only traces with at least this many positives (detected case included)
    max_positives = 26,          # ... at most this many positives
    max_tested    = 200,         # ... and at most this many people tested (bigger plots are unreadable)
    labels        = true,        # letters on the positives (key in tracing_labels_<k>.csv)
)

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

dir = !isempty(ARGS) ? ARGS[1] :
    isempty(RUN_FOLDER) ? newest_results_dir() :
    isabspath(RUN_FOLDER) ? RUN_FOLDER : joinpath(@__DIR__, "results", RUN_FOLDER)
isdir(dir) || error("run folder not found: $dir")
out = joinpath(dir, !isempty(TRACE_NAME) ? TRACE_NAME :
    NEW_TRACE_FOLDER ? "trace_" * GEMS.Dates.format(GEMS.Dates.now(), "yyyy-mm-dd_HHMMSS") : "trace")
stamp("tracing " * dir * " into " * out)

t0 = time()
traced = trace_saved_run(dir, TRACING; out)
print_tracing_summary(traced)
println("Saved traced.csv and checks.csv to ", out, " (", round(time() - t0, digits = 1), " s)")
write_tracing_report(dir, traced, TRACING; out, plots = PLOTS)
