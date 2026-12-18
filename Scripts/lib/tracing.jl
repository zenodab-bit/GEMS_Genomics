# Contact tracing with isolation, run during the simulation (driver: live_tracing.jl).
# This file is the tracer itself: what it knows, the pipeline rules and the output tables. It never touches the
# simulation; the driver feeds it each day and runs its steps through GEMS's event queue.
# User decisions: TRACING in tracing_config.jl (TracingSpec below), ISOLATION in simulation.jl.
#
# Pipeline, per person P (times are fractional days; a step runs on its day, the time rounded down):
# 1. P is found: detected (GEMS SymptomTrigger at symptom onset, then with `detect_prob`, `detect_delay` days later;
#    placeholder start) or named by someone's contact list.
# 2. `find_delay` (X) days later (more if the tracing queue is full, 7.) P is isolated (household only; see ISOLATION)
#    and P's contact list is made:
#    meetings from P's symptom onset - `max_incubation` to yesterday if P has a known onset, else the last
#    `no_onset_lookback` days (never more than `max_lookback` days). Each meeting is found with its setting type's
#    chance, halved every `recall_half_life` days of the meeting's age (except `recall_exempt` types); meetings so old that
#    this chance is below `min_find_chance` are not looked at (an automatic lookback per setting type). Everyone found starts at 1,
#    up to `max_depth` steps from a detected case.
#    `extra_contacts`: the log only has meetings where one side was infectious, so the list can add found contacts
#    drawn at listing for the meetings the log cannot have (EXTRA CONTACTS below).
# 3. `test_delay` (Y) days after isolation (more if the test queue is full, 7.) P is tested ("currently infected": from infection + `test_lag` to
#    recovery, with `sensitivity` and `specificity`). Negative: released. Positive: stays isolated, retested every
#    `retest_interval` days until negative.
# 4. Found again while waiting for the test: only a meeting LATER than the latest known one moves the test
#    (to refind + X + Y). Every finder is recorded (the first is `positive_by`, the others joint finds).
# 5. If P's first test is negative, the people found only through P are released too (and so on down their
#    lists), depending on `cancel_on_finder_negative`: :all always, :asymptomatic only if P had no symptom onset
#    by the test (with symptoms P's contacts stay until their own test) and only contacts without symptoms
#    themselves, :off never.
# 6. Who infected whom, judged once when the second of a found pair has tested positive: each person gets an
#    infection window from their symptom onset [S - max_incubation, S - min_incubation] and/or their first
#    positive test [T - max_infection_days, T] (both: the overlap). "A infected B" fits if a meeting lies in B's
#    window and A's window starts at least a day before it. One direction fits: that one (decided_by "windows").
#    None: no link. Both: the earlier sick day (onset, else test) is the infector (decided_by "guess");
#    same day: unknown: direction. A second, different source: unknown: multiple_sources.
# 7. Capacity (`trace_capacity`, `test_capacity`, per day): steps beyond it wait in a queue (QUEUES below), in the
#    order `queue_order`; a step waiting longer than `max_wait` days is given up and the person released. With a
#    trace capacity the test is timed from the actual isolation (isolation + Y), not from the find.
#
# Tracing's random draws come from its own RNG (`seed`); the simulation's draws are never touched.
# Known limitation: the contact log only has meetings where one side was infectious (`extra_contacts` adds the rest).

"""
    TracingSpec

All user decisions for contact tracing (see the pipeline above).

- `settings`: leaf setting type => chance that a meeting there is found. Container levels inherit from their
  leaf type. Types not listed are never found.
- `find_delay` (X): days from being found to isolation and the contact list
- `test_delay` (Y): days from isolation to the test
- `retest_interval`: days between tests of a positive, until negative
- `max_incubation`, `min_incubation`: incubation window (days before symptom onset)
- `presymptomatic`: days before onset that count as "uncertain" in the `zone` label of a find (output only)
- `no_onset_lookback`: days listed back for someone without a known symptom onset
- `max_infection_days`: longest infection; a positive test on day T means infected in [T - this, T]
- `max_depth`: steps from a detected case; people at max_depth are isolated and tested, but not listed
- `detect_prob`, `detect_delay`: placeholder start: a symptomatic case is found with `detect_prob`,
  `detect_delay` days after symptom onset
- `test_lag`: days after infection before a test can be positive (until then an infected person tests as not
  infected); the "truly infected" output columns ignore it
- `sensitivity`, `specificity`: of every test
- `cancel_on_finder_negative`: release the people found only through someone whose first test is negative:
  :all, :asymptomatic (only if that person had no symptom onset by the test, and only contacts without symptom
  onset themselves; same rules down the cascade), :off.
  true/false = :all/:off
- `recall_half_life`: recall fades: a meeting `age` days before the contact list keeps 0.5^(age / this) of its
  finding chance (nothing = no fading)
- `recall_exempt`: setting types that never fade (leaf types, e.g. Household)
- `max_lookback`: hard cutoff: contact lists never go back more than this many days, and older meetings are
  dropped from memory (nothing = no cutoff)
- `min_find_chance`: automatic lookback: a meeting whose finding chance (setting chance x recall fading) is below
  this is not looked at, so a setting type with chance p is listed back h x log2(p / this) days (h =
  `recall_half_life`); types that never fade only by `max_lookback`; a type with chance below it never.
  nothing = off
- `seed`: seed of tracing's own RNG; never touches the simulation. `nothing`: drawn at random (and shown in
  tracing_summary.txt, so the run can be repeated)
- `trace_capacity`: isolations + contact lists per day (nothing = unlimited); the rest wait in a queue, free.
  With it, the test is timed from the actual isolation (isolation + Y) instead of from the find (found + X + Y)
- `test_capacity`: tests + retests per day (nothing = unlimited); the rest wait in a queue (still isolated)
- `queue_order`: who goes first when a queue is longer than the capacity: :depth (detected cases first, then by
  depth, then earliest due), :fifo (earliest due), :recent (latest due first)
- `max_wait`: a queued step that has waited longer than this many days is given up ("expired" in steps.csv): the
  person is released (an isolation that only adds a contact list is just dropped). nothing = wait forever
- `extra_contacts`: found contacts drawn at listing for the meetings the contact log cannot have (EXTRA CONTACTS):
  :off, :count (drawn and counted in the summary, but the list uses the log only; same outcomes as :off), :on
"""
Base.@kwdef struct TracingSpec
    detect_prob::Float64 = 1.0
    detect_delay::Float64 = 2.0
    find_delay::Float64 = 1.0
    test_delay::Float64 = 1.0
    retest_interval::Float64 = 2.0
    max_depth::Int = 3
    trace_capacity::Union{Nothing, Int} = nothing
    test_capacity::Union{Nothing, Int} = nothing
    queue_order::Symbol = :depth
    max_wait::Union{Nothing, Float64} = nothing
    settings::Dict{DataType, Float64}
    recall_half_life::Union{Nothing, Float64} = nothing
    recall_exempt::Vector{DataType} = DataType[Household]
    extra_contacts::Symbol = :off
    max_incubation::Int = 7
    no_onset_lookback::Int = 10
    min_find_chance::Union{Nothing, Float64} = nothing
    max_lookback::Union{Nothing, Int} = nothing
    test_lag::Float64 = 0.0
    sensitivity::Float64 = 1.0
    specificity::Float64 = 1.0
    cancel_on_finder_negative::Union{Bool, Symbol} = :asymptomatic
    min_incubation::Int = 0
    max_infection_days::Int = 16
    presymptomatic::Int = 1
    seed::Union{Nothing, Int} = nothing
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

Adds logged contacts to the meetings per person, without direction or infection flag. A pair counts once per
tick and setting family (`LEVEL_FAMILY`): meeting in an office and its department on one day is one meeting, kept at
the most specific level the pair shares (one find draw). Different families (household, school, work, each venue
type) stay separate meetings. Add them day by day in tick order (each person's meetings stay sorted).
"""
function add_meetings!(st, tick, a, b, setting_type, setting_id)
    best = Dict{Tuple{Int16, Int32, Int32, Char}, Tuple{Int, Char, Int32}}()
    for k in eachindex(tick)
        x, y = Int32(a[k]), Int32(b[k])
        x == y && continue
        ch = _char(setting_type[k])
        fam, rank = get(LEVEL_FAMILY, ch, (ch, 1))
        key = (Int16(tick[k]), min(x, y), max(x, y), fam)
        cand = (rank, ch, Int32(setting_id[k]))
        old = get(best, key, nothing)
        (old === nothing || cand < old) && (best[key] = cand)
    end
    rows = sort!([(t, p, q, ch, sid) for ((t, p, q, _), (_, ch, sid)) in best])
    for (t, p, q, ch, sid) in rows
        push!(get!(Vector{Meeting}, st.meetings, p), Meeting(t, q, ch, sid))
        push!(get!(Vector{Meeting}, st.meetings, q), Meeting(t, p, ch, sid))
    end
    return st
end

"""
    prune_meetings!(st, day)

With `max_lookback` set: drops meetings older than `max_lookback` days. Without: keeps everything.
"""
function prune_meetings!(st, day::Integer)
    st.spec.max_lookback === nothing && return st
    cutoff = day + 1 - st.spec.max_lookback
    for ms in values(st.meetings)
        filter!(m -> m.tick >= cutoff, ms)
    end
    filter!(kv -> !isempty(kv.second), st.meetings)
    return st
end

# log char => (family, level): levels of one family are one place seen at different detail (1 = most specific).
# Other chars (household, municipality, venue types) are their own family.
const LEVEL_FAMILY = Dict{Char, Tuple{Char, Int}}(
    'c' => ('c', 1), 'y' => ('c', 2), 's' => ('c', 3), 'x' => ('c', 4),   # SchoolClass < SchoolYear < School < SchoolComplex
    'o' => ('o', 1), 'd' => ('o', 2), 'w' => ('o', 3), 'p' => ('o', 4))   # Office < Department < Workplace < WorkplaceSite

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

"""
    lookback_cutoff(spec, p, fades) -> Float64

The oldest meeting age (days before the contact list) still looked at for a setting type with finding chance `p`
(`min_find_chance`): h x log2(p / min_find_chance) if it fades, Inf if not (or no threshold, or p = 0, whose meetings
are never found anyway), -1 if p is below the threshold. `max_lookback` applies on top.
"""
function lookback_cutoff(spec::TracingSpec, p::Real, fades::Bool)
    t, h = spec.min_find_chance, spec.recall_half_life
    (t === nothing || t <= 0 || p <= 0) && return Inf
    p < t && return -1.0
    (h === nothing || !fades) && return Inf
    return h * log2(p / t)
end

# `lookback_cutoff` per log char
cutoff_by_char(spec::TracingSpec) = (ex = exempt_chars(spec);
    Dict(ch => lookback_cutoff(spec, p, !(ch in ex)) for (ch, p) in find_prob_by_char(spec)))

"""
    lookback_days(spec, T) -> String

How far back contact lists look for leaf setting type `T` (for the summary).
"""
function lookback_days(spec::TracingSpec, T)
    c = lookback_cutoff(spec, get(spec.settings, T, 0.0), !(T in spec.recall_exempt))
    c < 0 && return "never (chance below min_find_chance)"
    lb = spec.max_lookback === nothing ? Inf : Float64(spec.max_lookback)
    d = min(c, lb)
    return isinf(d) ? "no limit" : string(floor(Int, d), " days", c < lb ? " (min_find_chance)" : " (max_lookback)")
end

# log chars whose meetings never fade (`recall_exempt`, container levels follow their leaf type)
exempt_chars(spec::TracingSpec) =
    Set(ch for (T, ch) in merge(BUILTIN_TYPE_CHARS, GEMS.SETTING_TYPE_CHARS) if _leaf(T) in spec.recall_exempt)

###
### TRACING STATE
###

# what the infection log says about a person (first infection only)
struct InfectionInfo
    tick::Int16          # infection tick
    infectious::Int16    # infectiousness onset tick
    onset::Int16         # symptom onset, -1 if none
    recovery::Int16      # recovery tick, -1 if none (e.g. death)
    infector::Int32      # true infector, -1 for seeds
    setting_type::Char   # true infection setting
end

# what tracing knows about a person it reached
mutable struct Traced
    found_via::Symbol            # :detected or :traced (first time reached)
    found_by::Int32              # first finder ever, -1 if detected
    first_found::Float64
    zone::String                 # zone of the first find (relative to the finder's onset), "" if detected
    depth::Int                   # steps from a detected case (smallest in the current round)
    status::Symbol               # :waiting (found, test pending), :positive (retesting), :released
    round::Int                   # pipeline rounds (a new one starts when found after a release)
    token::Int                   # the only test that may run (a moved test makes older ones void)
    latest_meeting::Int          # latest known meeting day with a finder of this round (detected: detection day)
    active_finders::Vector{Int32}    # finders of this round that still hold (not negative)
    detected::Bool               # detected in this round (holds without finders)
    own_trace::Bool              # ever detected: starts a trace plot of their own
    isolated_round::Int          # round in which the isolation step ran (0 = never)
    listed_round::Int            # round in which their contacts were listed (0 = never)
    finders::Vector{Int32}       # everyone who ever found them
    days_by::Dict{Int32, Vector{Int16}}  # meeting days per finder
    found::Dict{Int32, Vector{Int16}}    # people their lists found, with the meeting days
    tests::Int
    first_test::Float64
    positive::Bool               # ever tested positive
    pos_time::Float64            # first positive test, NaN if never
    positive_by::Int32           # first finder of the round of the first positive (-1 detected)
    pos_finders::Vector{Int32}   # all finders of that round (positive_by + joint finds)
    infector::Int32              # inferred infector, -1 if none
    unknown::String              # "", "direction" or "multiple_sources"
    decided_by::String           # "windows" or "guess" (how the inferred infector was decided)
end

Traced(via, finder, t, zone, depth) = Traced(via, finder, t, zone, depth, :released, 0, 0, -1, Int32[], false, false, 0, 0,
    Int32[], Dict{Int32, Vector{Int16}}(), Dict{Int32, Vector{Int16}}(), 0, NaN, false, NaN, Int32(-1), Int32[],
    Int32(-1), "", "")

# one test: `person` at `time`, `kind` test or retest; `finder` = first active finder (-1 detected or none)
struct CheckRecord
    time::Float64
    person::Int32
    finder::Int32
    kind::String
    result::String
    infected::Bool       # truly infected at that time
end

# one step of the pipeline (steps.csv)
struct StepRecord
    time::Float64
    person::Int32
    event::String        # detected, found, test_moved, isolated, not_isolated, listed, released, contacts_kept,
                         # kept, waited, expired
    by::Int32            # finder (found), -1 otherwise
    depth::Int
    info::String         # zone (found), contacts found (listed), reason (released), ...
    infected::Bool       # truly infected at that time
end

"""
    TracingState

Everything tracing knows. The driver sets `schedule(time, person, kind, token)` (run `handle!` for that step at
`time`), `isolate(person, time) -> Bool` (whether they isolate) and `release(person, time)`.
"""
mutable struct TracingState
    spec::TracingSpec
    meetings::Dict{Int32, Vector{Meeting}}
    info::Dict{Int32, InfectionInfo}
    probs::Dict{Char, Float64}
    exempt::Set{Char}                     # chars that never fade (recall_exempt)
    cutoff::Dict{Char, Float64}           # oldest meeting age (days before the list) still looked at (min_find_chance)
    rng::GEMS.Random.Xoshiro
    extra_rng::GEMS.Random.Xoshiro        # extra contacts only (so :count does not shift the other draws)
    people::Dict{Int32, Traced}
    checks::Vector{CheckRecord}
    steps::Vector{StepRecord}
    judged::Set{Tuple{Int32, Int32}}
    pending::Dict{Int32, Float64}        # person => time of their pending test (for "tests after the last day")
    repeats::Int                          # reinfections ignored (only first infections are used)
    schedule::Function
    isolate::Function
    release::Function
    fixed_settings::Function              # p -> [(char, rate, members)] of p's fixed settings (EXTRA CONTACTS)
    venues_on::Function                   # (p, day) -> [(char, rate, members)] of the venues p went to that day
    isolated_on::Function                 # (p, day) -> whether p was isolated that day
    extra_stats::Dict{Symbol, Float64}    # summary counts of the extra contacts
    queues::Dict{Symbol, Vector{Any}}     # :trace / :test => waiting QueueItems (QUEUES)
    queue_seq::Int
    drain_days::Set{Int}                  # days a queue drain is scheduled for
    last_drain::Int
    cap_day::Int                          # day the capacity counts are for
    used::Dict{Symbol, Int}               # capacity used on `cap_day`
    queue_log::Dict{Int, Vector{Int}}     # day => [isolations done, still waiting, tests done, still waiting]
    waits::Dict{Symbol, Vector{Float64}}  # :trace / :test => [steps that waited, sum of waits, longest wait, expired]
end

function TracingState(spec::TracingSpec; schedule = (t, p, k, tok) -> nothing, isolate = (p, t) -> false,
        release = (p, t) -> nothing, fixed_settings = p -> (), venues_on = (p, d) -> (), isolated_on = (p, d) -> false)
    spec = _with_seed(spec)
    spec.extra_contacts in (:off, :count, :on) || error("tracing: extra_contacts must be :off, :count or :on")
    spec.queue_order in (:depth, :fifo, :recent) || error("tracing: queue_order must be :depth, :fifo or :recent")
    return TracingState(spec, Dict{Int32, Vector{Meeting}}(), Dict{Int32, InfectionInfo}(), find_prob_by_char(spec), exempt_chars(spec),
        cutoff_by_char(spec), GEMS.Random.Xoshiro(spec.seed), GEMS.Random.Xoshiro(hash((spec.seed, :extra_contacts))),
        Dict{Int32, Traced}(), CheckRecord[], StepRecord[], Set{Tuple{Int32, Int32}}(), Dict{Int32, Float64}(), 0,
        schedule, isolate, release, fixed_settings, venues_on, isolated_on,
        Dict(k => 0.0 for k in (:lists, :logged, :logged_found, :expected, :drawn_found, :new_people, :found_people)),
        Dict{Symbol, Vector{Any}}(:trace => Any[], :test => Any[]), 0, Set{Int}(), -1, -1, Dict(:trace => 0, :test => 0),
        Dict{Int, Vector{Int}}(), Dict(:trace => zeros(4), :test => zeros(4)))
end

# the spec with a seed: its own, or one drawn from the system's random device (the simulation's RNG is not touched)
function _with_seed(spec::TracingSpec)
    spec.seed === nothing || return spec
    s = rand(GEMS.Random.RandomDevice(), 1:10^9)
    println("Tracing seed: ", s, " (drawn; set seed = ", s, " in tracing_config.jl to repeat)")
    return TracingSpec(; (f => getfield(spec, f) for f in fieldnames(TracingSpec))..., seed = s)
end


"""
    add_infections!(st, tick, id_a, id_b, infectious_onset, symptom_onset, recovery, setting_type)

Adds new infections (from GEMS's infection logger), first infections only (what tests and the truth columns use).
"""
function add_infections!(st, tick, id_a, id_b, infectious_onset, symptom_onset, recovery, setting_type)
    for r in sortperm(collect(zip(tick, id_b)))
        p = Int32(id_b[r])
        haskey(st.info, p) && (st.repeats += 1; continue)
        i = InfectionInfo(Int16(tick[r]), Int16(infectious_onset[r]), Int16(symptom_onset[r]), Int16(recovery[r]),
            Int32(id_a[r]), _char(setting_type[r]))
        st.info[p] = i
    end
    return st
end

"""
    symptoms!(st, p, t)

`p` got symptoms at time `t` (GEMS SymptomTrigger): detected with `detect_prob`, `detect_delay` days later
(placeholder start).
"""
function symptoms!(st::TracingState, p::Int32, t::Float64)
    rand(st.rng) < st.spec.detect_prob || return nothing
    st.schedule(t + st.spec.detect_delay, p, :detect, 0)
    return nothing
end

# truly infected on `day`: from infection to recovery
function _infected(st::TracingState, p::Int32, day::Integer)
    i = get(st.info, p, nothing)
    i === nothing && return false
    return i.tick <= day && (i.recovery < 0 || day < i.recovery)
end

_step!(st, t, p, event, by = Int32(-1), depth = -1, info = "") =
    push!(st.steps, StepRecord(t, p, event, by, depth, info, _infected(st, p, floor(Int, t))))

# symptom onset of `p` if it has happened by `day`, else nothing
function _known_onset(st::TracingState, p::Int32, day::Integer)
    i = get(st.info, p, nothing)
    return (i !== nothing && 0 <= i.onset <= day) ? Int(i.onset) : nothing
end

# where a found meeting lies relative to the finder's onset S: forward (on or after S), backward (before
# S - presymptomatic), uncertain (in between, or both), no_onset
function _zone(st::TracingState, f::Int32, days, day::Integer)
    s = _known_onset(st, f, day)
    s === nothing && return "no_onset"
    all(m -> m >= s, days) && return "forward"
    all(m -> m < s - st.spec.presymptomatic, days) && return "backward"
    return "uncertain"
end

###
### PIPELINE STEPS (run by the driver at their time)
###

"""
    handle!(st, kind, p, token, t)

Runs one step for person `p` at time `t`: `:detect`, `:isolate` (token = round), `:test` or `:retest` (token),
`:drain` (the queues of that day; `p` is only a carrier, token = the day it was asked for).
"""
function handle!(st::TracingState, kind::Symbol, p::Int32, token::Int, t::Float64)
    kind === :detect  && return found!(st, p, Int32(-1), Int16[], 0, t)
    kind === :isolate && return _isolate_step!(st, p, token, t)
    kind === :test    && return _test_step!(st, p, token, t, :test)
    kind === :retest  && return _test_step!(st, p, token, t, :retest)
    kind === :drain   && return _drain!(st, token, t)
    error("tracing: unknown step $kind")
end

"""
    found!(st, p, finder, days, depth, t)

`p` is found at time `t` by `finder` (-1 = detected), who met them on `days`.
"""
function found!(st::TracingState, p::Int32, finder::Int32, days::Vector{Int16}, depth::Int, t::Float64)
    X, Y = st.spec.find_delay, st.spec.test_delay
    day = floor(Int, t)
    zone = finder >= 0 ? _zone(st, finder, days, day) : ""
    x = get!(st.people, p) do
        Traced(finder >= 0 ? :traced : :detected, finder, t, zone, depth)
    end
    if finder >= 0
        finder in x.finders || push!(x.finders, finder)
        ds = get!(Vector{Int16}, x.days_by, finder)
        foreach(d -> d in ds || push!(ds, d), days)
    else
        x.own_trace = true
    end
    _step!(st, t, p, finder >= 0 ? "found" : "detected", finder, depth, zone)

    if x.status === :positive                           # isolated and retesting: only record
        x.depth = min(x.depth, depth)
        finder >= 0 && _maybe_judge!(st, finder, p, t)
        return nothing
    end
    if x.status === :waiting                            # found again while waiting for the test
        x.depth = min(x.depth, depth)
        if finder >= 0
            finder in x.active_finders || push!(x.active_finders, finder)
            newest = Int(maximum(days))
            if newest > x.latest_meeting && _test_at_isolation(st) && x.isolated_round != x.round
                x.latest_meeting = newest                   # not isolated yet: the test follows the isolation
            elseif newest > x.latest_meeting            # a later meeting: the test moves
                x.latest_meeting = newest
                x.token += 1
                _schedule!(st, t + X + Y, p, :test, x.token)
                st.pending[p] = t + X + Y
                _step!(st, t, p, "test_moved", finder, x.depth, string(t + X + Y))
            end
        else
            x.detected = true
            x.latest_meeting = max(x.latest_meeting, day)    # earlier meetings found later do not move the test
        end
        # contacts not listed in this round although now allowed (smaller depth, e.g. detected): list them at t + X
        x.depth < st.spec.max_depth && x.listed_round != x.round && x.isolated_round == x.round &&
            _schedule!(st, t + X, p, :isolate, x.round)
        return nothing
    end
    # a new round: new person, or found after a release
    x.status = :waiting
    x.round += 1
    x.depth = depth
    x.active_finders = finder >= 0 ? Int32[finder] : Int32[]
    x.detected = finder < 0
    x.latest_meeting = finder >= 0 ? Int(maximum(days)) : day    # detected: meetings before detection do not move the test
    x.token += 1
    _schedule!(st, t + X, p, :isolate, x.round)
    if !_test_at_isolation(st)
        _schedule!(st, t + X + Y, p, :test, x.token)
        st.pending[p] = t + X + Y
    end
    return nothing
end

# isolation and contact list (each at most once per round)
function _isolate_step!(st::TracingState, p::Int32, round::Int, t::Float64)
    x = st.people[p]
    (x.round == round && x.status !== :released) || return nothing
    if x.isolated_round != round
        x.isolated_round = round
        complied = st.isolate(p, t)
        _step!(st, t, p, complied ? "isolated" : "not_isolated", Int32(-1), x.depth)
        if _test_at_isolation(st)                   # the test is timed from the actual isolation
            _schedule!(st, t + st.spec.test_delay, p, :test, x.token)
            st.pending[p] = t + st.spec.test_delay
        end
    end
    x.depth < st.spec.max_depth && x.listed_round != round && _list!(st, p, t)
    return nothing
end

# makes `p`'s contact list at time `t` and finds the people on it
function _list!(st::TracingState, p::Int32, t::Float64)
    x = st.people[p]
    x.listed_round = x.round
    day = floor(Int, t)
    s = _known_onset(st, p, day)
    from = s === nothing ? day - st.spec.no_onset_lookback : s - st.spec.max_incubation
    st.spec.max_lookback === nothing || (from = max(from, day - st.spec.max_lookback))
    to = day - 1
    in_window = 0
    found = Dict{Int32, Vector{Int16}}()
    ms = get(st.meetings, p, Meeting[])
    k0 = searchsortedfirst(ms, Meeting(Int16(from), 0, ' ', 0); by = m -> m.tick)
    for k in k0:length(ms)
        m = ms[k]
        m.tick > to && break
        day - m.tick > get(st.cutoff, m.setting_type, Inf) && continue    # too old to be looked at
        in_window += 1
        chance = _list_chance(st, m.setting_type, day - m.tick)
        rand(st.rng) < chance || continue
        ds = get!(Vector{Int16}, found, m.other)
        m.tick in ds || push!(ds, m.tick)
    end
    info = string(length(found), "/", in_window)
    if st.spec.extra_contacts !== :off
        extra, expected = _draw_extra!(st, p, from, to, day, ms, k0)
        info = _merge_extra!(st, found, extra, expected, in_window, info)
    end
    _step!(st, t, p, "listed", Int32(-1), x.depth, info)
    for c in sort!(collect(keys(found)))
        ds = get!(Vector{Int16}, x.found, c)
        foreach(d -> d in ds || push!(ds, d), found[c])
        found!(st, c, p, found[c], x.depth + 1, t)
    end
    return nothing
end

# the chance that a meeting `age` days before the list is found (setting chance, recall fading)
function _list_chance(st::TracingState, ch::Char, age::Integer)
    chance = get(st.probs, ch, 0.0)
    h = st.spec.recall_half_life
    (h === nothing || ch in st.exempt) || (chance *= 0.5^(age / h))
    return chance
end

###
### EXTRA CONTACTS
### GEMS only draws contacts for infectious people, so the log only has meetings where one side was infectious.
### At listing, for each day d of the window and each setting p was in that day, the found contacts the log
### cannot have are drawn directly: Poisson(m x rate x chance), chance = the finding chance of a meeting there on d
### (setting chance and recall fading), m = 2 if p was not infectious on d (p meets others and others meet p),
### 1 if p was (p's own draws are in the log). Drawing found contacts directly = drawing all meetings and then
### finding each with `chance` (Poisson thinning), without drawing the many that would not be found.
### Partners: uniform among the setting's members (venues: that day's guests), p excluded, drawn with
### replacement; partners isolated on d are dropped (not redrawn, like GEMS). Days p was isolated: household only.
### A drawn partner p also met in the log on d in the same setting family (`LEVEL_FAMILY`) is dropped: that meeting
### already had its find draw. Draws come from `extra_rng`, so :count leaves every other draw unchanged.
### The settings come from the driver: `fixed_settings(p)`, `venues_on(p, d)`, `isolated_on(p, d)`.
###

# infectious on `day`: from infectiousness onset to recovery
function _infectious(st::TracingState, p::Int32, day::Integer)
    i = get(st.info, p, nothing)
    i === nothing && return false
    return 0 <= i.infectious <= day && (i.recovery < 0 || day < i.recovery)
end

# Poisson draw (inversion, in pieces of at most 20 so exp(-lambda) never underflows)
function _poisson(rng, lambda::Float64)
    n = 0
    while lambda > 0
        l = min(lambda, 20.0)
        lambda -= l
        u, k, prob = rand(rng), 0, exp(-l)
        cdf = prob
        while u > cdf && k < 1000
            k += 1
            prob *= l / k
            cdf += prob
        end
        n += k
    end
    return n
end

_family(ch::Char) = first(get(LEVEL_FAMILY, ch, (ch, 1)))
_pid(x::Integer) = Int32(x)
_pid(x) = Int32(GEMS.id(x))

"""
    _draw_extra!(st, p, from, to, day, ms, k0) -> (found, expected)

The extra found contacts of `p`'s list made on `day` for meeting days `from:to` (`ms` = p's logged meetings, from
index `k0`): `found` = partner => days, `expected` = how many meetings (found or not) the draw stands for.
"""
function _draw_extra!(st::TracingState, p::Int32, from::Integer, to::Integer, day::Integer, ms, k0)
    logged = Set{Tuple{Int32, Int16, Char}}()
    for k in k0:length(ms)
        ms[k].tick > to && break
        push!(logged, (ms[k].other, ms[k].tick, _family(ms[k].setting_type)))
    end
    fixed = st.fixed_settings(p)
    found = Dict{Int32, Vector{Int16}}()
    expected = 0.0
    for d in max(from, 0):to                              # no days before the start
        own_iso = st.isolated_on(p, d)
        m = _infectious(st, p, d) ? 1.0 : 2.0
        for list in (fixed, st.venues_on(p, d)), (ch, rate, members) in list
            ch == 'h' || !own_iso || continue                # isolated: household only
            day - d > get(st.cutoff, ch, Inf) && continue    # too old to be looked at
            chance = _list_chance(st, ch, day - d)
            (chance > 0 && rate > 0) || continue
            n = length(members)
            n > 1 || continue
            expected += m * rate
            fam = _family(ch)
            for _ in 1:_poisson(st.extra_rng, m * rate * chance)
                q = p
                while q == p
                    q = _pid(members[rand(st.extra_rng, 1:n)])
                end
                (ch != 'h' && st.isolated_on(q, d)) && continue
                (q, Int16(d), fam) in logged && continue
                ds = get!(Vector{Int16}, found, q)
                Int16(d) in ds || push!(ds, Int16(d))
            end
        end
    end
    return found, expected
end

# adds the extra finds to `found` (:on) and to the summary counts; returns the "listed" step info
function _merge_extra!(st::TracingState, found, extra, expected, in_window, info)
    s = st.extra_stats
    new_people = count(q -> !haskey(found, q), keys(extra))
    s[:lists] += 1
    s[:logged] += in_window
    s[:logged_found] += length(found)
    s[:expected] += expected
    s[:drawn_found] += sum(length, values(extra); init = 0)
    s[:new_people] += new_people
    if st.spec.extra_contacts === :on
        for (q, ds) in extra
            fs = get!(Vector{Int16}, found, q)
            foreach(d -> d in fs || push!(fs, d), ds)
        end
        foreach(fs -> sort!(fs), values(found))
    end
    s[:found_people] += length(found)
    return string(info, " extra ", new_people, "/", round(expected, digits = 1))
end

# a test or retest of `p` at `t`, if it is still the one due
function _test_step!(st::TracingState, p::Int32, token::Int, t::Float64, kind::Symbol)
    x = st.people[p]
    x.token == token || return nothing
    delete!(st.pending, p)
    day = floor(Int, t)
    infected = _infected(st, p, day)
    detectable = infected && st.info[p].tick + st.spec.test_lag <= t
    chance = detectable ? st.spec.sensitivity : 1 - st.spec.specificity
    positive = chance >= 1 ? true : chance <= 0 ? false : rand(st.rng) < chance
    x.tests += 1
    isnan(x.first_test) && (x.first_test = t)
    finder = isempty(x.active_finders) ? Int32(-1) : first(x.active_finders)
    push!(st.checks, CheckRecord(t, p, finder, string(kind), positive ? "positive" : "negative", infected))
    if positive
        x.status = :positive
        if !x.positive
            x.positive = true
            x.pos_time = t
            x.positive_by = x.detected ? Int32(-1) : finder
            x.pos_finders = copy(x.active_finders)
        end
        for f in x.finders
            _maybe_judge!(st, f, p, t)
        end
        for c in sort!(collect(keys(x.found)))
            _maybe_judge!(st, p, c, t)
        end
        x.token += 1
        _schedule!(st, t + st.spec.retest_interval, p, :retest, x.token)
        st.pending[p] = t + st.spec.retest_interval
    else
        _release!(st, p, t, kind === :retest ? "negative_retest" : "negative")
        kind === :test && _cascade!(st, p, t)
    end
    return nothing
end

function _release!(st::TracingState, p::Int32, t::Float64, reason::String)
    x = st.people[p]
    x.status = :released
    x.token += 1                      # any pending test is void
    delete!(st.pending, p)
    st.release(p, t)
    _step!(st, t, p, "released", Int32(-1), x.depth, reason)
    return nothing
end

# `f` tested negative: the people found only through `f` (and still waiting) are released, and so on down
function _cascade!(st::TracingState, f::Int32, t::Float64)
    mode = _cancel_mode(st.spec)
    mode === :off && return nothing
    if mode === :asymptomatic && _known_onset(st, f, floor(Int, t)) !== nothing
        _step!(st, t, f, "contacts_kept", Int32(-1), st.people[f].depth, "symptoms")
        return nothing
    end
    for c in sort!(collect(keys(st.people[f].found)))
        y = st.people[c]
        y.status === :waiting || continue
        filter!(!=(f), y.active_finders)
        (isempty(y.active_finders) && !y.detected) || continue
        if mode === :asymptomatic && _known_onset(st, c, floor(Int, t)) !== nothing
            _step!(st, t, c, "kept", Int32(f), y.depth, "own_symptoms")      # waits for their own test
            continue
        end
        _release!(st, c, t, "finder_negative")
        _cascade!(st, c, t)
    end
    return nothing
end

_cancel_mode(spec) = spec.cancel_on_finder_negative === true ? :all :
    spec.cancel_on_finder_negative === false ? :off : spec.cancel_on_finder_negative

###
### QUEUES
### With `trace_capacity` / `test_capacity`, isolation steps (:isolate) and tests (:test, :retest) do not run at their
### time but join a queue. A drain step on each day with due steps runs as many as the day's capacity allows, in the
### order `queue_order`; the rest wait for the next day (people waiting for isolation are free, people waiting for a
### test stay isolated). A step that became void while waiting (person released, test moved) is dropped without
### using capacity. A step that waited runs at the start of the day it gets its turn ("waited" in steps.csv).
### A step waiting longer than `max_wait` days is given up ("expired"): the person is released.
###

struct QueueItem
    due::Float64
    p::Int32
    kind::Symbol
    token::Int
    seq::Int
end

_test_at_isolation(st::TracingState) = st.spec.trace_capacity !== nothing
_queue_of(kind::Symbol) = kind === :isolate ? :trace : :test
_capacity(st::TracingState, q::Symbol) = q === :trace ? st.spec.trace_capacity : st.spec.test_capacity

# runs a step at time `t`: straight away if its queue has no capacity limit, else through the queue
function _schedule!(st::TracingState, t::Float64, p::Int32, kind::Symbol, token::Int)
    q = _queue_of(kind)
    _capacity(st, q) === nothing && return st.schedule(t, p, kind, token)
    push!(st.queues[q], QueueItem(t, p, kind, token, st.queue_seq += 1))
    _ensure_drain!(st, floor(Int, t), p)
    return nothing
end

function _ensure_drain!(st::TracingState, day::Int, p::Int32)
    day = max(day, st.last_drain + 1)
    day in st.drain_days && return nothing
    push!(st.drain_days, day)
    st.schedule(Float64(day), p, :drain, day)
    return nothing
end

# whether a waiting step would still do something
function _still_due(st::TracingState, it::QueueItem)
    x = st.people[it.p]
    it.kind === :isolate || return x.token == it.token
    return x.round == it.token && x.status !== :released &&
        (x.isolated_round != it.token || (x.depth < st.spec.max_depth && x.listed_round != it.token))
end

function _queue_key(st::TracingState, it::QueueItem)
    o = st.spec.queue_order
    o === :fifo   && return (0, it.due, it.seq)
    o === :recent && return (0, -it.due, it.seq)
    return (st.people[it.p].depth, it.due, it.seq)                  # :depth
end

# runs the steps due by `t`'s day, up to the day's capacity per queue
function _drain!(st::TracingState, asked::Int, t::Float64)
    delete!(st.drain_days, asked)
    day = floor(Int, t)
    st.last_drain = max(st.last_drain, day)
    if st.cap_day != day
        st.cap_day = day
        st.used[:trace] = 0; st.used[:test] = 0
    end
    log = get!(() -> zeros(Int, 4), st.queue_log, day)
    for (k, q) in enumerate((:trace, :test))
        cap = _capacity(st, q)
        cap === nothing && continue
        due = [it for it in st.queues[q] if floor(Int, it.due) <= day]
        isempty(due) && continue
        filter!(it -> floor(Int, it.due) > day, st.queues[q])          # the due ones are handled below
        keep = QueueItem[]
        for it in sort!(due; by = it -> _queue_key(st, it))
            _still_due(st, it) || continue                              # void: dropped, no capacity used
            if st.spec.max_wait !== nothing && day - it.due > st.spec.max_wait
                _expire!(st, q, it, Float64(day))                       # waited too long: given up
                continue
            end
            if st.used[q] >= cap
                push!(keep, it)
                continue
            end
            st.used[q] += 1
            log[2k - 1] += 1
            tr = max(it.due, Float64(day))
            if tr > it.due
                w = st.waits[q]
                w[1] += 1; w[2] += tr - it.due; w[3] = max(w[3], tr - it.due)
                _step!(st, tr, it.p, "waited", Int32(-1), st.people[it.p].depth, string(q, " ", round(tr - it.due, digits = 2)))
            end
            handle!(st, it.kind, it.p, it.token, tr)
        end
        append!(st.queues[q], keep)
        log[2k] = length(keep)
        isempty(keep) || _ensure_drain!(st, day + 1, first(keep).p)
    end
    return nothing
end

# gives up a queued step: the person is released (an isolation that would only add a contact list is just dropped)
function _expire!(st::TracingState, q::Symbol, it::QueueItem, t::Float64)
    x = st.people[it.p]
    st.waits[q][4] += 1
    _step!(st, t, it.p, "expired", Int32(-1), x.depth, string(q, " ", round(t - it.due, digits = 2)))
    it.kind === :isolate && x.isolated_round == it.token && return nothing
    _release!(st, it.p, t, string("expired_", q))
    return nothing
end

"""
    queue_per_day(st, last_day) -> DataFrame

Per day: isolations (+ lists) done from the queue and still waiting at the end of the day, tests the same
(zeros without capacity limits).
"""
function queue_per_day(st::TracingState, last_day)
    r = [get(st.queue_log, d, zeros(Int, 4)) for d in 0:last_day]
    return GEMS.DataFrames.DataFrame(trace_done = getindex.(r, 1), trace_waiting = getindex.(r, 2),
        tests_done = getindex.(r, 3), tests_waiting = getindex.(r, 4))
end

###
### WHO INFECTED WHOM
###

# judges the pair once, when both are positive (`a` found `b`; if they found each other, all meeting days count)
function _maybe_judge!(st::TracingState, a::Int32, b::Int32, t::Float64)
    key = (min(a, b), max(a, b))
    key in st.judged && return nothing
    xa = get(st.people, a, nothing)
    xb = get(st.people, b, nothing)
    (xa !== nothing && xb !== nothing && xa.positive && xb.positive) || return nothing
    push!(st.judged, key)
    days = union(get(xb.days_by, a, Int16[]), get(xa.days_by, b, Int16[]))
    _judge_link!(st, a, b, days, t)
    return nothing
end

# infection window of `q` as known at time `t`, and their sick day (onset, else first positive test)
function _infection_window(st::TracingState, q::Int32, t::Float64)
    day = floor(Int, t)
    s = _known_onset(st, q, day)
    x = st.people[q]
    tt = x.positive ? floor(Int, x.pos_time) : nothing
    on = s === nothing ? nothing : (s - st.spec.max_incubation, s - st.spec.min_incubation)
    te = tt === nothing ? nothing : (tt - st.spec.max_infection_days, tt)
    w = on === nothing ? te : te === nothing ? on : (max(on[1], te[1]), min(on[2], te[2]))
    w[1] > w[2] && (w = on)                       # onset and test disagree: trust the onset
    return w, (s === nothing ? tt : s)
end

# "a infected b" fits: a meeting in b's window, with a infected at least a day before it
_fits(wa, wb, days) = any(m -> wb[1] <= m <= wb[2] && wa[1] <= m - 1, days)

function _judge_link!(st::TracingState, a::Int32, b::Int32, days::Vector{Int16}, t::Float64)
    wa, sa = _infection_window(st, a, t)
    wb, sb = _infection_window(st, b, t)
    ab, ba = _fits(wa, wb, days), _fits(wb, wa, days)
    if ab && !ba
        _assign!(st, b, a, "windows")
    elseif ba && !ab
        _assign!(st, a, b, "windows")
    elseif ab && ba
        if sa < sb
            _assign!(st, b, a, "guess")
        elseif sb < sa
            _assign!(st, a, b, "guess")
        else
            _assign_unknown!(st, b, "direction")
            _assign_unknown!(st, a, "direction")
        end
    end
    return nothing
end

function _assign!(st::TracingState, infectee::Int32, infector::Int32, how::String)
    x = st.people[infectee]
    if x.infector < 0 && x.unknown == ""
        x.infector = infector
        x.decided_by = how
    elseif x.infector != infector
        x.infector = -1
        x.unknown = "multiple_sources"
        x.decided_by = ""
    end
    return nothing
end

function _assign_unknown!(st::TracingState, p::Int32, reason::String)
    x = st.people[p]
    if x.infector < 0 && x.unknown == ""
        x.unknown = reason
        x.decided_by = "guess"
    elseif x.unknown != reason
        x.infector = -1
        x.unknown = "multiple_sources"
        x.decided_by = ""
    end
    return nothing
end

###
### OUTPUT
###

"""
    trace_results(st) -> (traced, steps)

`steps`: every pipeline step (steps.csv). The tests themselves are kept in memory only (`st.checks`), for the test
counts in the summary.
`traced`: one row per person reached:

- `id`, `found_via` (detected / traced, first time), `found_by` (first finder ever, -1 if detected),
  `first_found`, `zone` (of the first find: backward / uncertain / forward / no_onset, relative to the finder's onset)
- `positive_by` (first finder of the round with the first positive test, -1 if detected),
  `positive_by_all` (all finders of that round: joint finds, ";"-separated), `own_trace` (ever detected)
- `depth` (current round, smallest), `rounds`, `status` at the end, `tests`, `first_test`
- `positive`, `false_positive`, `pos_time` (first positive test), `symptom_onset` (-1 if none)
- `inferred_infector` (-1 if none), `unknown_reason`, `decided_by` (windows / guess)
- `true_infector`, `true_infection_tick`, `true_setting_type`, `correct`
"""
function trace_results(st::TracingState)
    st.repeats > 0 && @warn "Tracing: $(st.repeats) reinfections ignored (only first infections are used)"
    tr = tracing_table(st)
    tests = st.checks
    GEMS.DataFrames.metadata!(tr, "tests_after_last_day", length(st.pending))
    GEMS.DataFrames.metadata!(tr, "tests", (
        true_pos  = count(c -> c.result == "positive" && c.infected, tests),
        false_pos = count(c -> c.result == "positive" && !c.infected, tests),
        false_neg = count(c -> c.result == "negative" && c.infected, tests),
        true_neg  = count(c -> c.result == "negative" && !c.infected, tests)))
    rel = [s for s in st.steps if s.event == "released" && s.info == "finder_negative"]
    GEMS.DataFrames.metadata!(tr, "finder_negative", (mode = _cancel_mode(st.spec),
        released = length(rel), infected = count(s -> s.infected, rel),
        kept = count(s -> s.event == "contacts_kept", st.steps),
        kept_own = count(s -> s.event == "kept" && s.info == "own_symptoms", st.steps)))
    GEMS.DataFrames.metadata!(tr, "queues", (trace_capacity = st.spec.trace_capacity, test_capacity = st.spec.test_capacity,
        order = st.spec.queue_order, trace = copy(st.waits[:trace]), test = copy(st.waits[:test]),
        trace_left = count(it -> _still_due(st, it), st.queues[:trace]),
        test_left = count(it -> _still_due(st, it), st.queues[:test])))
    GEMS.DataFrames.metadata!(tr, "extra_contacts", (mode = st.spec.extra_contacts, (k => v for (k, v) in st.extra_stats)...))
    return tr, steps_table(st)
end

steps_table(st::TracingState) = GEMS.DataFrames.DataFrame(
    time = getfield.(st.steps, :time), person = getfield.(st.steps, :person), event = getfield.(st.steps, :event),
    by = getfield.(st.steps, :by), depth = getfield.(st.steps, :depth), info = getfield.(st.steps, :info),
    infected = getfield.(st.steps, :infected))

function tracing_table(st::TracingState)
    ids = sort!(collect(keys(st.people)))
    tr = [st.people[p] for p in ids]
    inf = [get(st.info, p, nothing) for p in ids]
    true_inf = [i === nothing ? Int32(-1) : i.infector for i in inf]
    false_pos = [x.positive && !_infected(st, p, floor(Int, x.pos_time)) for (p, x) in zip(ids, tr)]
    return GEMS.DataFrames.DataFrame(
        id = ids,
        found_via = string.(getfield.(tr, :found_via)),
        found_by = getfield.(tr, :found_by),
        first_found = getfield.(tr, :first_found),
        zone = getfield.(tr, :zone),
        positive_by = getfield.(tr, :positive_by),
        positive_by_all = [join(x.pos_finders, ";") for x in tr],
        own_trace = getfield.(tr, :own_trace),
        depth = getfield.(tr, :depth),
        rounds = getfield.(tr, :round),
        status = string.(getfield.(tr, :status)),
        tests = getfield.(tr, :tests),
        first_test = getfield.(tr, :first_test),
        positive = getfield.(tr, :positive),
        false_positive = false_pos,
        pos_time = getfield.(tr, :pos_time),
        symptom_onset = [i === nothing ? Int16(-1) : i.onset for i in inf],
        inferred_infector = getfield.(tr, :infector),
        unknown_reason = getfield.(tr, :unknown),
        decided_by = getfield.(tr, :decided_by),
        true_infector = true_inf,
        true_infection_tick = [i === nothing ? Int16(-1) : i.tick for i in inf],
        true_setting_type = [i === nothing ? '-' : i.setting_type for i in inf],
        correct = [x.positive && !fp && x.infector >= 0 && x.infector == t for (x, t, fp) in zip(tr, true_inf, false_pos)])
end

"""
    print_tracing_summary(tr; io = stdout)

People reached, tests, how the inferred infectors compare to the true ones, finder-negative releases.
"""
function print_tracing_summary(tr; io = stdout)
    n = GEMS.DataFrames.nrow(tr)
    pos = tr[tr.positive, :]
    np = GEMS.DataFrames.nrow(pos)
    pct(k, m) = m == 0 ? "-" : string(round(100k / m, digits = 1), "%")
    meta = GEMS.DataFrames.metadatakeys(tr)
    println(io, "Tracing: ", n, " people reached, ", count(tr.own_trace), " detected cases")
    println(io, "  ever positive: ", np, ", never positive: ", n - np)
    "tests_after_last_day" in meta &&
        println(io, "  tests due after the last day (not done): ", GEMS.DataFrames.metadata(tr, "tests_after_last_day"))
    linked = count(>=(0), pos.inferred_infector)
    println(io, "  among positives: inferred infector ", linked, " (", pct(linked, np), "), correct ",
        sum(pos.correct), " (", pct(sum(pos.correct), linked), " of inferred)")
    for how in ("windows", "guess")
        sel = (pos.inferred_infector .>= 0) .& (pos.decided_by .== how)
        println(io, "    decided by ", rpad(how, 8), count(sel), ", correct ", count(pos.correct[sel]), " (", pct(count(pos.correct[sel]), count(sel)), ")")
    end
    for reason in ("direction", "multiple_sources")
        k = count(==(reason), pos.unknown_reason)
        println(io, "  unknown: ", rpad(reason, 17), k, " (", pct(k, np), ")")
    end
    none = count(i -> pos.inferred_infector[i] < 0 && pos.unknown_reason[i] == "", 1:np)
    println(io, "  no link found:    ", rpad("", 9), none, " (", pct(none, np), ")")
    println(io, "  positives by depth: ", sort(collect(GEMS.StatsBase.countmap(pos.depth))))
    if "tests" in meta
        t = GEMS.DataFrames.metadata(tr, "tests")
        println(io, "Tests (incl. retests): true positive ", t.true_pos, ", false positive ", t.false_pos,
            ", false negative ", t.false_neg, ", true negative ", t.true_neg)
    end
    if "finder_negative" in meta
        f = GEMS.DataFrames.metadata(tr, "finder_negative")
        println(io, "Release when the finder tests negative (cancel_on_finder_negative): ", f.mode)
        f.mode === :off || println(io, "  released because their finder tested negative: ", f.released, " (", f.infected, " truly infected)")
        f.mode === :asymptomatic && println(io, "  kept: contacts of negative finders with symptoms: ", f.kept,
            " finders; contacts with symptoms themselves: ", f.kept_own)
    end
    if "queues" in meta
        q = GEMS.DataFrames.metadata(tr, "queues")
        cap(c) = c === nothing ? "unlimited" : string(c, "/day")
        println(io, "Capacity: tracing ", cap(q.trace_capacity), ", tests ", cap(q.test_capacity),
            (q.trace_capacity === nothing && q.test_capacity === nothing) ? "" : ", order $(q.order)")
        for (name, w, left) in (("isolations", q.trace, q.trace_left), ("tests", q.test, q.test_left))
            w[1] > 0 && println(io, "  ", name, " that waited: ", Int(w[1]), ", mean wait ", round(w[2] / w[1], digits = 2),
                " days, longest ", round(w[3], digits = 2), " days; still waiting at the end: ", left)
            w[4] > 0 && println(io, "  ", name, " given up after max_wait (people released): ", Int(w[4]))
        end
    end
    if "extra_contacts" in meta
        e = GEMS.DataFrames.metadata(tr, "extra_contacts")
        println(io, "Extra contacts (meetings the log cannot have, drawn at listing): ", e.mode)
        if e.mode !== :off && e.lists > 0
            avg(k) = round(k / e.lists, digits = 1)
            println(io, "  per list: logged meetings ", avg(e.logged), ", expected extra meetings ", avg(e.expected),
                "; people found from the log ", avg(e.logged_found), ", extra people found ", avg(e.new_people),
                " (", e.mode === :on ? "used" : "counted only", "), people found in total ", avg(e.found_people))
        end
    end
    extra_on = "extra_contacts" in meta && GEMS.DataFrames.metadata(tr, "extra_contacts").mode === :on
    extra_on || println(io, "Note: the contact log only holds meetings where one side was infectious (backward tracing looks better than it is).")
end
