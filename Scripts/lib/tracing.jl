# Contact tracing with isolation, run during the simulation (driver: live_tracing.jl).
# This file is the tracer itself: what it knows, the pipeline rules and the output tables. It never touches the
# simulation; the driver feeds it each day and runs its steps through GEMS's event queue.
# User decisions: TRACING in tracing_config.jl (TracingSpec below), ISOLATION in simulation.jl.
#
# Pipeline, per person P (times are fractional days; a step runs on its day, the time rounded down):
# 1. P is found: detected (GEMS SymptomTrigger at symptom onset, then with `detect_prob`, `detect_delay` days later;
#    placeholder start) or named by someone's contact list.
# 2. `find_delay` (X) days later P is isolated (household only; see ISOLATION) and P's contact list is made:
#    meetings from P's symptom onset - `max_incubation` to yesterday if P has a known onset, else the last
#    `no_onset_lookback` days (never more than `max_lookback` days). Each meeting is found with its setting type's
#    chance, halved every `recall_half_life` days of the meeting's age (except `recall_exempt` types). Everyone found starts at 1,
#    up to `max_depth` steps from a detected case.
# 3. `test_delay` (Y) days after isolation P is tested ("currently infected": from infection + `test_lag` to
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
#
# Tracing's random draws come from its own RNG (`seed`); the simulation's draws are never touched.
# Known limitation: the contact log only has meetings where one side was infectious.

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
- `seed`: seed of tracing's own RNG; never touches the simulation. `nothing`: drawn at random (and shown in
  tracing_summary.txt, so the run can be repeated)
"""
Base.@kwdef struct TracingSpec
    settings::Dict{DataType, Float64}
    find_delay::Float64 = 1.0
    test_delay::Float64 = 1.0
    retest_interval::Float64 = 2.0
    max_incubation::Int = 7
    min_incubation::Int = 0
    presymptomatic::Int = 1
    no_onset_lookback::Int = 10
    max_infection_days::Int = 16
    max_depth::Int = 3
    detect_prob::Float64 = 1.0
    detect_delay::Float64 = 2.0
    test_lag::Float64 = 0.0
    sensitivity::Float64 = 1.0
    specificity::Float64 = 1.0
    cancel_on_finder_negative::Union{Bool, Symbol} = :asymptomatic
    recall_half_life::Union{Nothing, Float64} = nothing
    recall_exempt::Vector{DataType} = DataType[Household]
    max_lookback::Union{Nothing, Int} = nothing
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

# log chars whose meetings never fade (`recall_exempt`, container levels follow their leaf type)
exempt_chars(spec::TracingSpec) =
    Set(ch for (T, ch) in merge(BUILTIN_TYPE_CHARS, GEMS.SETTING_TYPE_CHARS) if _leaf(T) in spec.recall_exempt)

###
### TRACING STATE
###

# what the infection log says about a person (first infection only)
struct InfectionInfo
    tick::Int16          # infection tick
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
    event::String        # detected, found, test_moved, isolated, not_isolated, listed, released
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
    rng::GEMS.Random.Xoshiro
    people::Dict{Int32, Traced}
    checks::Vector{CheckRecord}
    steps::Vector{StepRecord}
    judged::Set{Tuple{Int32, Int32}}
    pending::Dict{Int32, Float64}        # person => time of their pending test (for "tests after the last day")
    repeats::Int                          # reinfections ignored (only first infections are used)
    schedule::Function
    isolate::Function
    release::Function
end

function TracingState(spec::TracingSpec; schedule = (t, p, k, tok) -> nothing, isolate = (p, t) -> false,
        release = (p, t) -> nothing)
    spec = _with_seed(spec)
    return TracingState(spec, Dict{Int32, Vector{Meeting}}(), Dict{Int32, InfectionInfo}(), find_prob_by_char(spec), exempt_chars(spec),
        GEMS.Random.Xoshiro(spec.seed), Dict{Int32, Traced}(), CheckRecord[], StepRecord[], Set{Tuple{Int32, Int32}}(), Dict{Int32, Float64}(), 0,
        schedule, isolate, release)
end

# the spec with a seed: its own, or one drawn from the system's random device (the simulation's RNG is not touched)
function _with_seed(spec::TracingSpec)
    spec.seed === nothing || return spec
    s = rand(GEMS.Random.RandomDevice(), 1:10^9)
    println("Tracing seed: ", s, " (drawn; set seed = ", s, " in tracing_config.jl to repeat)")
    return TracingSpec(; (f => getfield(spec, f) for f in fieldnames(TracingSpec))..., seed = s)
end


"""
    add_infections!(st, tick, id_a, id_b, symptom_onset, recovery, setting_type)

Adds new infections (from GEMS's infection logger), first infections only (what tests and the truth columns use).
"""
function add_infections!(st, tick, id_a, id_b, symptom_onset, recovery, setting_type)
    for r in sortperm(collect(zip(tick, id_b)))
        p = Int32(id_b[r])
        haskey(st.info, p) && (st.repeats += 1; continue)
        i = InfectionInfo(Int16(tick[r]), Int16(symptom_onset[r]), Int16(recovery[r]), Int32(id_a[r]), _char(setting_type[r]))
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

Runs one step for person `p` at time `t`: `:detect`, `:isolate` (token = round), `:test` or `:retest` (token).
"""
function handle!(st::TracingState, kind::Symbol, p::Int32, token::Int, t::Float64)
    kind === :detect  && return found!(st, p, Int32(-1), Int16[], 0, t)
    kind === :isolate && return _isolate_step!(st, p, token, t)
    kind === :test    && return _test_step!(st, p, token, t, :test)
    kind === :retest  && return _test_step!(st, p, token, t, :retest)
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
            if newest > x.latest_meeting                # a later meeting: the test moves
                x.latest_meeting = newest
                x.token += 1
                st.schedule(t + X + Y, p, :test, x.token)
                st.pending[p] = t + X + Y
                _step!(st, t, p, "test_moved", finder, x.depth, string(t + X + Y))
            end
        else
            x.detected = true
            x.latest_meeting = max(x.latest_meeting, day)    # earlier meetings found later do not move the test
        end
        # contacts not listed in this round although now allowed (smaller depth, e.g. detected): list them at t + X
        x.depth < st.spec.max_depth && x.listed_round != x.round && x.isolated_round == x.round &&
            st.schedule(t + X, p, :isolate, x.round)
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
    st.schedule(t + X, p, :isolate, x.round)
    st.schedule(t + X + Y, p, :test, x.token)
    st.pending[p] = t + X + Y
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
    h = st.spec.recall_half_life
    in_window = 0
    found = Dict{Int32, Vector{Int16}}()
    ms = get(st.meetings, p, Meeting[])
    k0 = searchsortedfirst(ms, Meeting(Int16(from), 0, ' ', 0); by = m -> m.tick)
    for k in k0:length(ms)
        m = ms[k]
        m.tick > to && break
        in_window += 1
        chance = get(st.probs, m.setting_type, 0.0)
        (h === nothing || m.setting_type in st.exempt) || (chance *= 0.5^((day - m.tick) / h))
        rand(st.rng) < chance || continue
        ds = get!(Vector{Int16}, found, m.other)
        m.tick in ds || push!(ds, m.tick)
    end
    _step!(st, t, p, "listed", Int32(-1), x.depth, string(length(found), "/", in_window))
    for c in sort!(collect(keys(found)))
        ds = get!(Vector{Int16}, x.found, c)
        foreach(d -> d in ds || push!(ds, d), found[c])
        found!(st, c, p, found[c], x.depth + 1, t)
    end
    return nothing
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
        st.schedule(t + st.spec.retest_interval, p, :retest, x.token)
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
    println(io, "Note: the contact log only holds meetings where one side was infectious (backward tracing looks better than it is).")
end
