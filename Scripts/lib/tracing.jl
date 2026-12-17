# Contact tracing (no isolation) on the contact log of a run (contacts.jl).
# Never changes the simulation. User decisions: TRACING in tracing_config.jl (TracingSpec below).
# Two drivers feed the same tracer day by day: `trace_run` (post hoc, from the saved tables) and
# live_tracing.jl (during the run). Same feeding order, so both give the same result.
#
# The tracer works day by day and only uses what is known on that day:
# 1. A person A is found (for now: symptomatic cases, detected with `detect_prob` after `detect_delay`).
# 2. A's meetings from (day - window) to today are listed. Meetings are undirected: the tracer does
#    not see who was infectious or who infected whom.
# 3. Each meeting is found with the probability of its setting type (container levels such as
#    Department or School use the probability of their leaf type, Office or SchoolClass).
# 4. Each found person B is tested at A's time + `check_delay` (fractions add up along a chain; the day
#    is the time rounded down), with `sensitivity` and `specificity` (`test_result`). Detected cases are
#    tested too. Someone already positive is not tested again.
# 5. If B is positive, the link is judged on "sick times" (symptom onset if it has happened, else the
#    first positive test): whoever got sick first is the inferred infector, if they met at most
#    `max_incubation` and at least `min_incubation` days before the infectee's sick time. Equal sick
#    times give "unknown: direction"; a second, different source gives "unknown: multiple_sources".
# 6. Every newly positive person is traced in turn, up to `max_depth` steps from a found case.
#
# Each day: `add_infections!` and `add_meetings!` with that day's data, then `trace_day!` and
# `prune_meetings!` (meetings older than the window are dropped).

"""
    TracingSpec

All user decisions for contact tracing.

- `settings`: leaf setting type => chance that a meeting there is found (Household, Office,
  SchoolClass, Municipality, NightClub, Shop, ...). Container levels inherit from their leaf type.
  Types not listed are never found.
- `window`: days looked back from the day a person is traced
- `max_incubation`: a meeting more than this many days before the infectee's sick time is no link
- `min_incubation`: a meeting must be at least this many days before the infectee's sick time
- `check_delay`: days from tracing A to testing the people found (fractions allowed)
- `max_depth`: steps from a found case; 1 = test the contacts of found cases, but trace no further
- `detect_prob`, `detect_delay`: placeholder starting points: a symptomatic case is found with
  `detect_prob`, `detect_delay` days after symptom onset (fractions allowed)
- `sensitivity`: chance that an infected person tests positive
- `specificity`: chance that a non-infected person tests negative
  (infected = infected on or before the test day; at 1.0 no random draws are made)
- `seed`: seed of tracing's own RNG
"""
Base.@kwdef struct TracingSpec
    settings::Dict{DataType, Float64}
    window::Int = 10
    max_incubation::Int = 7
    min_incubation::Int = 0
    check_delay::Float64 = 1.0
    max_depth::Int = 3
    detect_prob::Float64 = 1.0
    detect_delay::Float64 = 2.0
    sensitivity::Float64 = 1.0
    specificity::Float64 = 1.0
    seed::Int = 1
end

###
### MEETINGS: the undirected view of the contact log
###

"""
    Meeting

`other` was met on `tick` in the setting `setting_type` (log char) / `setting_id`.
"""
struct Meeting
    tick::Int16
    other::Int32
    setting_type::Char
    setting_id::Int32
end

"""
    add_meetings!(st, tick, a, b, setting_type, setting_id)

Adds logged contacts (columns of contacts.csv, or the contact log) to the meetings per person, without
direction or infection flag. A pair met twice in the same setting on the same tick (both directions, or
drawn twice) counts once. Add the contacts day by day in tick order: each person's meetings stay sorted
by tick (the order matters for the finding draws).
"""
function add_meetings!(st, tick, a, b, setting_type, setting_id)
    rows = [(Int16(tick[k]), min(Int32(a[k]), Int32(b[k])), max(Int32(a[k]), Int32(b[k])), _char(setting_type[k]),
             Int32(setting_id[k])) for k in eachindex(tick)]
    unique!(sort!(rows))
    for (t, p, q, ch, sid) in rows
        p == q && continue
        push!(get!(Vector{Meeting}, st.meetings, p), Meeting(t, q, ch, sid))
        push!(get!(Vector{Meeting}, st.meetings, q), Meeting(t, p, ch, sid))
    end
    return st
end

"""
    prune_meetings!(st, day)

Drops the meetings no later trace can look at (before `day + 1 - window`). Call after `trace_day!(st, day)`.
"""
function prune_meetings!(st, day::Integer)
    cutoff = day + 1 - st.spec.window
    for ms in values(st.meetings)
        filter!(m -> m.tick >= cutoff, ms)
    end
    filter!(kv -> !isempty(kv.second), st.meetings)
    return st
end

_char(c::Char) = c
_char(c::AbstractString) = only(c)

###
### FINDING PROBABILITIES PER LOG CHAR
###

# log chars of the built-in setting types (GEMS settingchar); custom types are in GEMS.SETTING_TYPE_CHARS
const BUILTIN_TYPE_CHARS = Dict{DataType, Char}(
    Household => 'h', Municipality => 'm', GEMS.School => 's', GEMS.Workplace => 'w',
    GlobalSetting => 'g', SchoolClass => 'c', GEMS.SchoolComplex => 'x', GEMS.SchoolYear => 'y',
    GEMS.Department => 'd', Office => 'o', GEMS.WorkplaceSite => 'p')

_leaf(T) = T <: GEMS.ContainerSetting ? GEMS._leaf_type(T) : T

"""
    find_prob_by_char(spec) -> Dict{Char, Float64}

The chance to find a meeting, per log char; container levels get their leaf type's chance.
"""
function find_prob_by_char(spec::TracingSpec)
    for T in keys(spec.settings)
        _leaf(T) === T || @warn "Tracing: $(T) is a container level; use its leaf type $(_leaf(T)) instead (ignored)"
    end
    probs = Dict{Char, Float64}()
    for (T, ch) in merge(BUILTIN_TYPE_CHARS, GEMS.SETTING_TYPE_CHARS)
        probs[ch] = get(spec.settings, _leaf(T), 0.0)
    end
    return probs
end

###
### TRACING STATE
###

# what the infection log says about a person (first infection only)
struct InfectionInfo
    tick::Int16          # infection tick
    onset::Int16         # symptom onset, -1 if none
    infector::Int32      # true infector, -1 for seeds
    setting_type::Char   # true infection setting
end

# what tracing knows about a person it reached
mutable struct Traced
    found_via::Symbol    # :detected or :traced (first time reached)
    found_by::Int32      # whose trace first reached them, -1 if detected
    positive_by::Int32   # whose trace gave the positive test, -1 if detected (or never positive)
    first_check::Float64
    depth::Int           # steps from a found case when they tested positive (or first check)
    checks::Int
    positive::Bool
    pos_time::Float64    # time of the first positive test, NaN if never
    traced::Bool         # own meetings traced
    infector::Int32      # inferred infector, -1 if none
    unknown::String      # "", "direction" or "multiple_sources"
    own_trace::Bool      # traced because they were detected (starts a trace of their own)
    joint_by::Vector{Int32}  # other finders that tested them on the day of their first positive (joint find)
end

# a test to do: `person` at `time`, found by `finder` (-1 = detected) who met them on `days`
struct CheckEvent
    time::Float64
    person::Int32
    depth::Int
    finder::Int32
    days::Vector{Int16}
    via::Symbol
end

"""
    TracingState

Everything tracing needs and has found so far. Build empty with `TracingState(spec)`, then for each day
in order: `add_infections!`, `add_meetings!`, `trace_day!`, `prune_meetings!`.
"""
# one test: `person` tested at `time` after `finder`'s trace (-1 = detected);
# result "negative", "positive" (first positive) or "already_positive"
struct CheckRecord
    time::Float64
    person::Int32
    finder::Int32
    result::String
    infected::Bool       # truly infected on or before the test day
end

struct TracingState
    spec::TracingSpec
    meetings::Dict{Int32, Vector{Meeting}}
    info::Dict{Int32, InfectionInfo}
    probs::Dict{Char, Float64}
    rng::GEMS.Random.Xoshiro
    events::Vector{CheckEvent}       # sorted by (time, person, finder)
    people::Dict{Int32, Traced}
    checks::Vector{CheckRecord}      # every test, in the order done
    repeats::Base.RefValue{Int}      # reinfections ignored (only first infections are used)
end

TracingState(spec::TracingSpec) = TracingState(spec, Dict{Int32, Vector{Meeting}}(), Dict{Int32, InfectionInfo}(),
    find_prob_by_char(spec), GEMS.Random.Xoshiro(spec.seed), CheckEvent[], Dict{Int32, Traced}(), CheckRecord[], Ref(0))

"""
    add_infections!(st, tick, id_a, id_b, symptom_onset, setting_type)

Adds new infections (columns of infections.csv, or GEMS's infection logger), in (tick, id_b) order:
first infections go into what the infection log says about a person, and symptomatic ones may be
detected (placeholder starting points: `detect_prob`, `detect_delay` days after symptom onset).
Add them day by day: the detection draws come in that order.
"""
function add_infections!(st, tick, id_a, id_b, symptom_onset, setting_type)
    for r in sortperm(collect(zip(tick, id_b)))
        p = Int32(id_b[r])
        haskey(st.info, p) && (st.repeats[] += 1; continue)
        i = InfectionInfo(Int16(tick[r]), Int16(symptom_onset[r]), Int32(id_a[r]), _char(setting_type[r]))
        st.info[p] = i
        i.onset >= 0 || continue
        rand(st.rng) < st.spec.detect_prob || continue
        schedule!(st, CheckEvent(i.onset + st.spec.detect_delay, p, 0, Int32(-1), Int16[], :detected))
    end
    return st
end

_event_key(e::CheckEvent) = (e.time, e.person, e.finder)

schedule!(st::TracingState, e::CheckEvent) =
    insert!(st.events, searchsortedlast(st.events, e; by = _event_key) + 1, e)

###
### ONE DAY
###

"""
    trace_day!(st, day)

Does every test and trace due on `day` (time rounded down), including those that tracing on
that day schedules for the same day.
"""
function trace_day!(st::TracingState, day::Integer)
    while !isempty(st.events) && floor(Int, first(st.events).time) <= day
        e = popfirst!(st.events)
        floor(Int, e.time) < day && error("tracing: an event for day $(floor(Int, e.time)) was left before day $day")
        _check!(st, e)
    end
    return st
end

# infected by `day` (the test is perfect)
_infected(st::TracingState, p::Int32, day::Integer) = (i = get(st.info, p, nothing); i !== nothing && i.tick <= day)

"""
    test_result(st, p, time) -> (positive, infected)

One test of `p` at `time`: `infected` = truly infected on or before that day; positive with chance
`sensitivity` if infected, `1 - specificity` if not (no random draw when that chance is 0 or 1).
Every test of the tracer goes through here.
"""
function test_result(st::TracingState, p::Int32, time::Float64)
    infected = _infected(st, p, floor(Int, time))
    chance = infected ? st.spec.sensitivity : 1 - st.spec.specificity
    positive = chance >= 1 ? true : chance <= 0 ? false : rand(st.rng) < chance
    return positive, infected
end

# when `p` got sick as known at time `t`: symptom onset if it has happened, else the first positive test
function _sick_time(st::TracingState, p::Int32, t::Float64)
    s = Inf
    i = get(st.info, p, nothing)
    i !== nothing && 0 <= i.onset <= floor(t) && (s = Float64(i.onset))
    tr = get(st.people, p, nothing)
    tr !== nothing && tr.positive && (s = min(s, tr.pos_time))
    return s
end

# tests `e.person`; if positive, judges the link to the finder and traces them
function _check!(st::TracingState, e::CheckEvent)
    day = floor(Int, e.time)
    tr = get!(st.people, e.person) do
        Traced(e.via, e.finder, Int32(-1), e.time, e.depth, 0, false, NaN, false, Int32(-1), "", false, Int32[])
    end
    tr.checks += 1
    if tr.positive
        push!(st.checks, CheckRecord(e.time, e.person, e.finder, "already_positive", _infected(st, e.person, day)))
        # joint find: another trace reaches them on the day of their first positive; the shortest path counts
        if e.finder >= 0 && e.finder != tr.positive_by && floor(e.time) == floor(tr.pos_time)
            e.finder in tr.joint_by || push!(tr.joint_by, e.finder)
            tr.depth = min(tr.depth, e.depth)
        end
    else
        positive, infected = test_result(st, e.person, e.time)
        if !positive
            push!(st.checks, CheckRecord(e.time, e.person, e.finder, "negative", infected))
            return nothing
        end
        push!(st.checks, CheckRecord(e.time, e.person, e.finder, "positive", infected))
        tr.positive = true
        tr.positive_by = e.finder
        tr.pos_time = e.time
        tr.depth = e.depth
    end
    e.finder >= 0 && _judge_link!(st, e.finder, e.person, e.days, e.time)
    # a detected case starts a new chain at depth 0
    depth = e.via == :detected ? 0 : tr.depth
    if !tr.traced && depth < st.spec.max_depth
        tr.own_trace = e.via == :detected
        _trace!(st, e.person, e.time, depth)
    end
    return nothing
end

# lists `p`'s meetings in the window, finds them, and schedules their tests
function _trace!(st::TracingState, p::Int32, t::Float64, depth::Int)
    st.people[p].traced = true
    day = floor(Int, t)
    found = Dict{Int32, Vector{Int16}}()
    for m in get(st.meetings, p, Meeting[])
        day - st.spec.window <= m.tick <= day || continue
        rand(st.rng) < get(st.probs, m.setting_type, 0.0) || continue
        days = get!(Vector{Int16}, found, m.other)
        m.tick in days || push!(days, m.tick)
    end
    for c in sort!(collect(keys(found)))
        schedule!(st, CheckEvent(t + st.spec.check_delay, c, depth + 1, p, found[c], :traced))
    end
    return nothing
end

# finder `f` and positive `b` met on `days`: the one sick first infected the other, if a meeting
# lies in the infectee's incubation window
function _judge_link!(st::TracingState, f::Int32, b::Int32, days::Vector{Int16}, t::Float64)
    sf = _sick_time(st, f, t)
    sb = _sick_time(st, b, t)
    in_window(s) = any(m -> s - st.spec.max_incubation <= m <= s - st.spec.min_incubation, days)
    if sf < sb
        in_window(sb) && _assign!(st, b, f)
    elseif sb < sf
        in_window(sf) && _assign!(st, f, b)
    elseif isfinite(sf) && in_window(sb)
        _assign_unknown!(st, b, "direction")
        _assign_unknown!(st, f, "direction")
    end
    return nothing
end

function _assign!(st::TracingState, infectee::Int32, infector::Int32)
    tr = st.people[infectee]
    if tr.infector < 0 && tr.unknown == ""
        tr.infector = infector
    elseif tr.infector != infector
        tr.infector = -1
        tr.unknown = "multiple_sources"
    end
    return nothing
end

function _assign_unknown!(st::TracingState, p::Int32, reason::String)
    tr = st.people[p]
    if tr.infector < 0 && tr.unknown == ""
        tr.unknown = reason
    elseif tr.unknown != reason
        tr.infector = -1
        tr.unknown = "multiple_sources"
    end
    return nothing
end

###
### POST-HOC DRIVER AND OUTPUT
###

"""
    trace_run(spec, contacts, infections; last_day) -> (traced, checks)

Runs tracing day by day up to `last_day`. `checks` has one row per test done
(`time`, `person`, `finder` (-1 if detected), `result`: negative / positive / already_positive,
`infected`: truly infected then).
`traced` has one row per person reached:

- `id`, `found_via` (detected / traced), `found_by` (whose trace first reached them, -1 if detected),
  `positive_by` (whose trace gave the positive test, -1 if detected or never positive),
  `positive_by_all` (positive_by plus the other finders that tested them on the same day: joint find, ";"-separated),
  `own_trace` (traced because detected: their trace starts its own plot),
  `first_check` (time), `depth` (smallest over joint finds), `checks`
- `positive`, `false_positive` (positive but not infected then), `pos_time` (first positive test), `symptom_onset` (-1 if none)
- `inferred_infector` (-1 if none), `unknown_reason` ("", direction, multiple_sources)
- `true_infector`, `true_infection_tick`, `true_setting_type` (-1 / '-' if never infected)
- `correct`: positive and the inferred infector is the true one
"""
function trace_run(spec::TracingSpec, contacts, infections; last_day::Integer)
    st = TracingState(spec)
    ct = contacts.tick
    it = infections.tick
    cperm = sortperm(ct)
    iperm = sortperm(it)
    ci = ii = 1
    stamp("tracing days 0 to $(last_day)")
    for day in 0:last_day
        # this day's infections and contacts (and any before day 0)
        j = ii
        while j <= length(iperm) && it[iperm[j]] <= day; j += 1; end
        r = iperm[ii:j-1]; ii = j
        add_infections!(st, it[r], infections.id_a[r], infections.id_b[r], infections.symptom_onset[r], infections.setting_type[r])
        j = ci
        while j <= length(cperm) && ct[cperm[j]] <= day; j += 1; end
        r = cperm[ci:j-1]; ci = j
        add_meetings!(st, ct[r], contacts.id_infectious[r], contacts.id_contact[r], contacts.setting_type[r], contacts.setting_id[r])
        trace_day!(st, day)
        prune_meetings!(st, day)
        (day % 10 == 0 || day == last_day) && stamp("  day $(day) done, $(length(st.checks)) tests so far")
    end
    return trace_results(st)
end

"""
    trace_results(st) -> (traced, checks)

The two output tables of a finished tracing (see `trace_run`).
"""
function trace_results(st::TracingState)
    st.repeats[] > 0 && @warn "Tracing: $(st.repeats[]) reinfections ignored (only first infections are used)"
    tr = tracing_table(st)
    GEMS.DataFrames.metadata!(tr, "tests_after_last_day", length(st.events))
    # test outcomes (already positive people are not tested again)
    tests = [c for c in st.checks if c.result != "already_positive"]
    GEMS.DataFrames.metadata!(tr, "tests", (
        true_pos  = count(c -> c.result == "positive" && c.infected, tests),
        false_pos = count(c -> c.result == "positive" && !c.infected, tests),
        false_neg = count(c -> c.result == "negative" && c.infected, tests),
        true_neg  = count(c -> c.result == "negative" && !c.infected, tests)))
    return tr, checks_table(st)
end

function checks_table(st::TracingState)
    return GEMS.DataFrames.DataFrame(
        time = getfield.(st.checks, :time),
        person = getfield.(st.checks, :person),
        finder = getfield.(st.checks, :finder),
        result = getfield.(st.checks, :result),
        infected = getfield.(st.checks, :infected))
end

function tracing_table(st::TracingState)
    ids = sort!(collect(keys(st.people)))
    tr = [st.people[p] for p in ids]
    inf = [get(st.info, p, nothing) for p in ids]
    true_inf = [i === nothing ? Int32(-1) : i.infector for i in inf]
    inferred = [x.infector for x in tr]
    false_pos = [x.positive && !_infected(st, p, floor(Int, x.pos_time)) for (p, x) in zip(ids, tr)]
    return GEMS.DataFrames.DataFrame(
        id = ids,
        found_via = string.(getfield.(tr, :found_via)),
        found_by = getfield.(tr, :found_by),
        positive_by = getfield.(tr, :positive_by),
        positive_by_all = [join(filter(>=(0), vcat(x.positive_by, x.joint_by)), ";") for x in tr],
        own_trace = getfield.(tr, :own_trace),
        first_check = getfield.(tr, :first_check),
        depth = getfield.(tr, :depth),
        checks = getfield.(tr, :checks),
        positive = getfield.(tr, :positive),
        false_positive = false_pos,
        pos_time = getfield.(tr, :pos_time),
        symptom_onset = [i === nothing ? Int16(-1) : i.onset for i in inf],
        inferred_infector = inferred,
        unknown_reason = getfield.(tr, :unknown),
        true_infector = true_inf,
        true_infection_tick = [i === nothing ? Int16(-1) : i.tick for i in inf],
        true_setting_type = [i === nothing ? '-' : i.setting_type for i in inf],
        correct = [x.positive && !fp && x.infector >= 0 && x.infector == t for (x, t, fp) in zip(tr, true_inf, false_pos)])
end

"""
    print_tracing_summary(tr; io = stdout)

People reached, tested positive / negative, and how the inferred infectors compare to the true ones.
"""
function print_tracing_summary(tr; io = stdout)
    n = GEMS.DataFrames.nrow(tr)
    pos = tr[tr.positive, :]
    np = GEMS.DataFrames.nrow(pos)
    pct(k, m) = m == 0 ? "-" : string(round(100k / m, digits = 1), "%")
    println(io, "Tracing: ", n, " people reached, ", count(==("detected"), tr.found_via), " detected cases")
    println(io, "  tested positive: ", np, ", negative: ", n - np)
    "tests_after_last_day" in GEMS.DataFrames.metadatakeys(tr) &&
        println(io, "  tests due after the last day (not done): ", GEMS.DataFrames.metadata(tr, "tests_after_last_day"))
    linked = count(>=(0), pos.inferred_infector)
    println(io, "  among positives: inferred infector ", linked, " (", pct(linked, np), "), correct ",
        sum(pos.correct), " (", pct(sum(pos.correct), linked), " of inferred)")
    for reason in ("direction", "multiple_sources")
        k = count(==(reason), pos.unknown_reason)
        println(io, "  unknown: ", rpad(reason, 17), k, " (", pct(k, np), ")")
    end
    none = count(i -> pos.inferred_infector[i] < 0 && pos.unknown_reason[i] == "", 1:np)
    println(io, "  no link found:    ", rpad("", 9), none, " (", pct(none, np), ")")
    println(io, "  positives by depth: ", sort(collect(GEMS.StatsBase.countmap(pos.depth))))
    if "tests" in GEMS.DataFrames.metadatakeys(tr)
        t = GEMS.DataFrames.metadata(tr, "tests")
        println(io, "Tests: true positive ", t.true_pos, ", false positive ", t.false_pos,
            ", false negative ", t.false_neg, ", true negative ", t.true_neg)
        t.false_pos > 0 && println(io, "  Note: the contact log only holds meetings where one side was infectious, ",
            "so the traces of false positives miss most of their (negative) contacts and look better than they should.")
    end
end

"""
    trace_saved_run(dir, spec; out = dir) -> DataFrame

Traces a run saved by `save_run` (contacts.jl) in `dir` and writes `traced.csv` and `checks.csv` (every test) into `out`.
"""
function trace_saved_run(dir, spec::TracingSpec; out = dir)
    isfile(joinpath(dir, "contacts.csv")) ||
        error("no contacts.csv in $dir: the run was saved with SAVE_CONTACTS = false and can't be traced afterwards")
    stamp("reading contacts.csv")
    contacts = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "contacts.csv")))
    stamp("  $(GEMS.DataFrames.nrow(contacts)) contacts read; reading infections.csv")
    inf = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "infections.csv")))
    info = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "run_info.csv")))
    hasproperty(info, :prethinning) && info.prethinning[1] &&
        @warn "This run used transmission prethinning: its contact log misses most contacts"
    tr, checks = trace_run(spec, contacts, inf; last_day = info.end_tick[1] - 1)
    stamp("writing traced.csv and checks.csv")
    mkpath(out)
    GEMS.CSV.write(joinpath(out, "traced.csv"), tr)
    GEMS.CSV.write(joinpath(out, "checks.csv"), checks)
    return tr
end

# progress line with the clock time, shown at once (long runs)
function stamp(msg)
    println(GEMS.Dates.format(GEMS.Dates.now(), "HH:MM:SS"), "  ", msg)
    flush(stdout)
end
