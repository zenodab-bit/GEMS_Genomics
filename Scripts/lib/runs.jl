# Results folders in Scripts/results: names `yyMMdd-HHmm_<animal>` (e.g. 261217-1353_otter) and finding them;
# saving a run (save_run); wall time per phase of a script (PhaseTimes, timings.csv) and progress lines (stamp).
# Every run gets an animal no other folder uses, so the animal alone names the run (RUN_FOLDER = "otter").
# Older folders named like 2026-12-17_133019 still work by full name; sorting by name keeps the newest last.

const RESULTS_ROOT = normpath(joinpath(@__DIR__, "..", "results"))

# animal names for results folders (any lowercase word without spaces or "_" works)
# 105 options
const RUN_ANIMALS = [
    "alpaca", "armadillo", "badger", "bat", "bear", "beaver", "beetle", "bison", "boar", "buffalo", "camel",
    "cheetah", "chipmunk", "cobra", "condor", "cougar", "coyote", "crane", "deer", "dingo", "dolphin",
    "donkey", "dove", "duck", "eagle", "falcon", "ferret", "finch", "flamingo", "fox", "frog", "gazelle",
    "gecko", "gibbon", "giraffe", "goose", "gorilla", "hamster", "hare", "hawk", "hedgehog", "heron",
    "hippo", "hyena", "ibex", "ibis", "iguana", "impala", "jackal", "jaguar", "kiwi", "koala", "lemur",
    "lion", "lizard", "llama", "lynx", "magpie", "marten", "meerkat", "mink", "mole", "mongoose", "moose",
    "narwhal", "newt", "ocelot", "octopus", "okapi", "orca", "otter", "owl", "panda", "parrot", "pelican",
    "penguin", "pigeon", "puffin", "puma", "quokka", "rabbit", "raven", "rhino", "robin", "salmon", "seal",
    "shark", "shrew", "sloth", "sparrow", "squid", "stork", "swan", "tapir", "tiger", "toucan", "turtle",
    "viper", "vulture", "walrus", "weasel", "wolf", "wombat", "yak", "zebra"]

results_dirs() = isdir(RESULTS_ROOT) ? filter(isdir, readdir(RESULTS_ROOT; join = true)) : String[]

# the animal of a folder named yyMMdd-HHmm_<animal>, nothing for other names
function run_animal(dir)
    m = match(r"^\d{6}-\d{4}_(.+)$", basename(dir))
    return m === nothing ? nothing : String(m.captures[1])
end

"""
    new_results_dir() -> String

A new folder path in Scripts/results: `yyMMdd-HHmm_<animal>` with an animal no existing folder uses (if all are
used, one is reused with a warning). Drawn with the system's random device: the simulation and tracing RNGs are
not touched.
"""
function new_results_dir()
    ts = GEMS.Dates.format(GEMS.Dates.now(), "yymmdd-HHMM")
    used = Set(filter(!isnothing, run_animal.(results_dirs())))
    free = [a for a in RUN_ANIMALS if a ∉ used]
    if isempty(free)
        @warn "All $(length(RUN_ANIMALS)) animal names are used; reusing one (add names to RUN_ANIMALS in lib/runs.jl)"
        free = RUN_ANIMALS
    end
    for _ in 1:100
        dir = joinpath(RESULTS_ROOT, ts * "_" * rand(GEMS.Random.RandomDevice(), free))
        isdir(dir) || return dir
    end
    error("no free results folder name for $ts")
end

"""
    newest_results_dir() -> String

The newest folder in Scripts/results (last by name).
"""
function newest_results_dir()
    dirs = results_dirs()
    isempty(dirs) && error("no saved runs in $RESULTS_ROOT; run simulation.jl first")
    return last(sort(dirs))
end

"""
    find_results_dir(name) -> String

`""` = the newest run; a full path; a folder name in Scripts/results; or just the animal (e.g. "otter").
Stops with an error if nothing or more than one folder matches.
"""
function find_results_dir(name::AbstractString)
    isempty(name) && return newest_results_dir()
    if isabspath(name)
        isdir(name) || error("run folder not found: $name")
        return name
    end
    dir = joinpath(RESULTS_ROOT, name)
    isdir(dir) && return dir
    hits = [d for d in results_dirs() if run_animal(d) == name]
    isempty(hits) && error("no results folder named $name or ending in _$name in $RESULTS_ROOT")
    length(hits) > 1 && error("several results folders end in _$name: $(join(basename.(hits), ", ")); use the full name")
    return hits[1]
end

###
### TIMING
###

"""
    PhaseTimes(start = time())

Wall time per phase of a script. `lap!(pt, name)` ends the phase that ran since the previous lap (or `start`)
and prints it; `write_phase_times(path, pt)` prints all phases plus the total and writes them to a CSV
(columns phase, seconds).
"""
mutable struct PhaseTimes
    start::Float64
    last::Float64
    phases::Vector{Pair{String, Float64}}
end

PhaseTimes(start = time()) = PhaseTimes(start, start, Pair{String, Float64}[])

_duration(s) = s < 60 ? string(round(s, digits = 1), " s") : string(floor(Int, s / 60), " min ", round(Int, s % 60), " s")

function lap!(pt::PhaseTimes, name)
    t = time()
    push!(pt.phases, name => t - pt.last)
    pt.last = t
    println("[time] ", name, ": ", _duration(last(pt.phases[end])))
    return pt
end

function write_phase_times(path, pt::PhaseTimes)
    total = pt.last - pt.start
    println("\nTime per phase:")
    for (name, s) in pt.phases
        println("  ", rpad(name, 34), _duration(s))
    end
    println("  ", rpad("total", 34), _duration(total))
    GEMS.CSV.write(path, GEMS.DataFrames.DataFrame(phase = vcat(first.(pt.phases), "total"),
        seconds = round.(vcat(last.(pt.phases), total), digits = 1)))
    return path
end

# progress line with the clock time, shown at once (long runs)
function stamp(msg)
    println(GEMS.Dates.format(GEMS.Dates.now(), "HH:MM:SS"), "  ", msg)
    flush(stdout)
end

###
### SAVING A RUN (needs venues.jl, and contacts.jl if contacts are saved)
###

"""
    save_run(sim, visits, contacts; seed = "not set", dir = new_results_dir())

Writes what report_run.jl needs into a new results folder (`new_results_dir`): `infections.csv`,
`venue_visits.csv` and `run_info.csv` (last tick, start date, population size, seed), plus `contacts.csv` if
`contacts` is a ContactLog (contacts.jl; for analysis only, `nothing` skips it). Returns the folder.
"""
function save_run(sim, visits, contacts; seed = "not set", dir = new_results_dir())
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
