# Pictures and a summary file of one tracing run (traced.csv), written next to it.
# Uses the house plot style from report.jl (P, PLOT_STYLE, day axis helpers), so include that first.
#
# - tracing_summary.txt         tracing parameters and the numbers simulation.jl prints
# - tracing_outcomes.png        positives found per depth, split by how their infector was inferred
# - tracing_timeline.png        per day: true new infections, people first found, positives found
# - tracing_isolation.png       people in isolation per day (needs isolation.csv)
# - tracing_chain_<k>.png       one trace (a detected case and everyone its lists found, up to max_depth; needs steps.csv):
#                               who found whom (dot at the find time), negatives in grey, inferred vs true infectors
# - tracing_tree_<k>.png        the positives of trace k, ordered by the inferred infection tree
# - tracing_labels_<k>.csv      key of the letters on the positives of trace k (same letters in both plots)

# draw without opening windows (GR writes files only)
ENV["GKSwstype"] = "100"

# outcome of a positive person, in plotting order (bottom to top), with its colour (Okabe-Ito)
const OUTCOMES = [
    ("Correct infector",           "#009E73"),
    ("Wrong infector",             "#D55E00"),
    ("Unknown: direction",         "#E69F00"),
    ("Unknown: multiple sources",  "#CC79A7"),
    ("No link found",              "#999999"),
]

function outcome(row)
    row.correct && return "Correct infector"
    row.inferred_infector >= 0 && return "Wrong infector"
    row.unknown_reason == "direction" && return "Unknown: direction"
    row.unknown_reason == "multiple_sources" && return "Unknown: multiple sources"
    return "No link found"
end
const OUTCOME_COLOR = Dict(OUTCOMES)

# hex string -> colour object; passed as line, fill and marker colour so no default palette can step in
hexcolor(h) = P.RGB(parse(Int, h[2:3]; base = 16) / 255, parse(Int, h[4:5]; base = 16) / 255,
                    parse(Int, h[6:7]; base = 16) / 255)

# x ticks: every day for runs up to a month, else weekly
day_ticks(last_day) = last_day <= 31 ? (0:last_day) : (0:7:last_day)
tracing_day_label(startdate) = "Day (0 = $(GEMS.Dates.dayname(startdate)))"

"""
    write_tracing_summary(path, tr, spec)

Tracing parameters followed by `print_tracing_summary`.
"""
function write_tracing_summary(path, tr, spec::TracingSpec)
    open(path, "w") do io
        println(io, "=== Tracing summary ===\n")
        println(io, "Written: ", GEMS.Dates.format(GEMS.Dates.now(), "yyyy-mm-dd HH:MM"))
        println(io, "\n--- Parameters ---")
        for f in fieldnames(TracingSpec)
            f == :settings && continue
            println(io, rpad(string(f), 27), getfield(spec, f))
        end
        println(io, "Finding chance per setting type:")
        for (T, p) in sort(collect(spec.settings), by = x -> string(x[1]))
            println(io, "  ", rpad(string(nameof(T)), 14), p)
        end
        println(io, "\n--- Results ---")
        print_tracing_summary(tr; io = io)
        print_isolation_summary(tr; io = io)
    end
end

"""
    plot_tracing_outcomes(path, tr)

Stacked bars: positives per depth, split by outcome (correct / wrong / unknown / no link).
"""
function plot_tracing_outcomes(path, tr)
    pos = tr[tr.positive, :]
    depths = isempty(pos.depth) ? (0:0) : (0:maximum(pos.depth))
    counts = Dict(name => [count(i -> pos.depth[i] == d && outcome(pos[i, :]) == name, 1:GEMS.DataFrames.nrow(pos))
                           for d in depths] for (name, _) in OUTCOMES)
    totals = sum(counts[name] for (name, _) in OUTCOMES)
    p = P.plot(title = "Positives found by tracing, per depth", xlabel = "Depth (0 = detected case)",
        ylabel = "People", xticks = collect(depths), legend = :topright, yformatter = :plain,
        ylims = (0, 1.15 * max(maximum(totals), 1)))
    base = zeros(Int, length(depths))
    for (name, color) in OUTCOMES
        top = base .+ counts[name]
        P.bar!(p, collect(depths), top; fillto = base, fillcolor = hexcolor(color), linecolor = :white, label = name, bar_width = 0.7)
        base = top
    end
    p = P.plot(p; size = (1100, 700), PLOT_STYLE...)
    P.savefig(p, path)
end

"""
    plot_tracing_timeline(path, tr, inf, startdate, last_day)

Per day: true new infections (without seeds), people found for the first time, positives found.
"""
function plot_tracing_timeline(path, tr, inf, startdate, last_day)
    days = 0:last_day
    true_new = daily_counts(inf.tick[.!is_seed.(inf.id_a)], last_day)
    tested = daily_counts(floor.(Int, tr.first_found), last_day)
    found = daily_counts(floor.(Int, tr.pos_time[tr.positive]), last_day)
    detected = daily_counts(floor.(Int, tr.first_found[tr.found_via .== "detected"]), last_day)
    p = P.plot(title = "Infections and what tracing sees", ylabel = "People per day",
        xlims = (-0.5, last_day + 0.5), xticks = day_ticks(last_day), legend = :topright, yformatter = :plain)
    add_weekends!(p, startdate, last_day)
    P.plot!(p, days, true_new; linecolor = hexcolor(LINE_COLOR), linewidth = 2, label = "True new infections")
    P.plot!(p, days, tested; linecolor = hexcolor("#999999"), linewidth = 2, label = "Found for the first time")
    P.plot!(p, days, found; linecolor = hexcolor("#009E73"), linewidth = 2, label = "Positives found")
    P.plot!(p, days, detected; linecolor = hexcolor("#D55E00"), linewidth = 2, linestyle = :dash, label = "Detected cases (chain starts)")
    p = P.plot(p; size = (1200, 700), xlabel = tracing_day_label(startdate), PLOT_STYLE...)
    P.savefig(p, path)
end

"""
    plot_isolation(path, iso, startdate, last_day)

People in isolation per day (isolation.csv).
"""
function plot_isolation(path, iso, startdate, last_day)
    p = P.plot(title = "People in isolation", ylabel = "People", xlims = (-0.5, last_day + 0.5),
        xticks = day_ticks(last_day), legend = false, yformatter = :plain)
    add_weekends!(p, startdate, last_day)
    P.plot!(p, iso.day, iso.isolated; linecolor = hexcolor(LINE_COLOR), linewidth = 2, label = "")
    p = P.plot(p; size = (1200, 700), xlabel = tracing_day_label(startdate), PLOT_STYLE...)
    P.savefig(p, path)
end

###
### ONE PLOT PER TRACE (detected case)
###

"""
    finds_by_finder(steps) -> Dict{Int32, Vector{Int}}

Row numbers of the "found" steps (steps.csv) per finder.
"""
function finds_by_finder(steps)
    ix = Dict{Int32, Vector{Int}}()
    for i in 1:GEMS.DataFrames.nrow(steps)
        steps.event[i] == "found" || continue
        f = Int32(steps.by[i])
        f >= 0 && push!(get!(Vector{Int}, ix, f), i)
    end
    return ix
end

"""
    trace_members(root, tr, steps, ix, rowof; max_depth) -> Dict{Int32, NamedTuple}

Everyone the lists of the trace started by detected case `root` found, up to `max_depth` steps: per person `depth`
(shortest path from `root`), `finders` (people of this trace who found them: several = joint find), `neg_at` (empty,
kept for the plot code), `time` (when this trace first found them; root: when detected) and `positive` (ever tested
positive). Everyone found is followed (lists are made before the test), except people of the trace who were detected
themselves (restart): their trace has its own plot.
"""
function trace_members(root, tr, steps, ix, rowof; max_depth)
    members = Dict{Int32, Any}()
    r0 = rowof[root]
    members[root] = (depth = 0, finders = Int32[], neg_at = Dict{Int32, Float64}(), time = tr.first_found[r0], positive = tr.positive[r0])
    queue = [root]
    while !isempty(queue)
        f = popfirst!(queue)
        d = members[f].depth
        d < max_depth || continue
        (f == root || !tr.own_trace[rowof[f]]) || continue          # restarts: own plot
        for i in get(ix, f, Int[])
            q = Int32(steps.person[i])
            q == root && continue
            t = steps.time[i]
            if haskey(members, q)
                m = members[q]
                f in m.finders || push!(m.finders, f)
                t < m.time && (members[q] = merge(m, (time = t,)))
            else
                members[q] = (depth = d + 1, finders = Int32[f], neg_at = Dict{Int32, Float64}(), time = t,
                    positive = tr.positive[rowof[q]])
                push!(queue, q)
            end
        end
    end
    return members
end

"""
    trace_plots_selection(tr, steps, plots; max_depth) -> Vector{(root, members)}

Which traces to plot (`plots` from tracing_config.jl): the cases listed in `plots.cases` if any, else the `plots.n`
traces (detected cases with a trace of their own) ranked by `plots.rank_by` (:positives or :tested), keeping those
with `plots.min_positives` to `plots.max_positives` positives and at most `plots.max_tested` people tested.
"""
function trace_plots_selection(tr, steps, plots; max_depth)
    ix = finds_by_finder(steps)
    rowof = Dict(id => i for (i, id) in enumerate(tr.id))
    if !isempty(plots.cases)
        missing_cases = [c for c in plots.cases if !haskey(rowof, c) || !tr.own_trace[rowof[c]]]
        isempty(missing_cases) || @warn "Not detected cases with a trace of their own, skipped: $missing_cases"
        return [(root = Int32(c), members = trace_members(Int32(c), tr, steps, ix, rowof; max_depth))
                for c in plots.cases if c ∉ missing_cases]
    end
    found = []
    for i in 1:GEMS.DataFrames.nrow(tr)
        tr.own_trace[i] || continue
        m = trace_members(tr.id[i], tr, steps, ix, rowof; max_depth)
        npos = count(v -> v.positive, values(m))
        (plots.min_positives <= npos <= plots.max_positives && length(m) <= plots.max_tested) || continue
        push!(found, (root = tr.id[i], members = m, npos = npos, ntested = length(m)))
    end
    key = plots.rank_by == :tested ? (x -> (-x.ntested, -x.npos, x.root)) : (x -> (-x.npos, -x.ntested, x.root))
    sort!(found, by = key)
    return found[1:min(plots.n, length(found))]
end

# rows of a trace plot: tree order along the first finder (positive test first, then smallest depth), children by time
function trace_order(root, members)
    children = Dict{Int32, Vector{Int32}}()
    for (q, m) in members
        q == root && continue
        f = first(sort(m.finders, by = f -> (m.positive && haskey(m.neg_at, f), members[f].depth, f)))
        push!(get!(Vector{Int32}, children, f), q)
    end
    order = Int32[]
    stack = [root]
    while !isempty(stack)
        p = pop!(stack)
        push!(order, p)
        kids = sort(get(children, p, Int32[]), by = q -> (!members[q].positive, members[q].time, q))
        append!(stack, reverse(kids))
    end
    return order
end

"""
    inferred_order(chain, tr) -> Vector{Int32}

The people of `chain` reordered as the inferred infection tree: an inferred infector before its inferred infectees.
People whose inferred infector is not in the chain start their own subtree; those with no infectees in the
chain (loose ends: unknown, no link, or infector outside the plot) go to the bottom.
"""
function inferred_order(chain, tr)
    rowof = Dict(id => i for (i, id) in enumerate(tr.id))
    inchain = Set(chain)
    children = Dict{Int32, Vector{Int32}}()
    for id in chain
        a = tr.inferred_infector[rowof[id]]
        a in inchain && push!(get!(Vector{Int32}, children, a), id)
    end
    t(id) = tr.pos_time[rowof[id]]
    roots = [id for id in chain if tr.inferred_infector[rowof[id]] ∉ inchain]
    sort!(roots, by = id -> (!haskey(children, id), t(id), id))     # subtrees first, loose ends last
    order = Int32[]
    seen = Set{Int32}()
    for r in roots
        stack = [r]
        while !isempty(stack)
            p = pop!(stack)
            p in seen && continue
            push!(seen, p)
            push!(order, p)
            append!(stack, reverse(sort(get(children, p, Int32[]), by = id -> (t(id), id))))
        end
    end
    return order
end

# which traces get plots, unless tracing_config.jl says otherwise
const DEFAULT_PLOTS = (n = 3, cases = Int[], rank_by = :positives, min_positives = 2, max_positives = 40, max_tested = 200,
                       labels = true)

# simple open arrowheads; their size is set with GR.setarrowsize (GR ignores the head length/width of P.arrow)
const SMALL_ARROW = P.arrow(:simple, :head)
const ARROW_SIZE = 0.6
const NEGATIVE_COLOR = "#CCCCCC"

# points of a slightly bent line from (x1, y1) to (x2, y2), so true-infection lines do not run through dots or
# lie on top of other lines: bulges by half a row (sideways for people tested at the same time)
function bent_line(x1, y1, x2, y2; n = 20)
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    cx, cy = x1 == x2 ? (mx + 0.2, my) : (mx, my + 1.0)
    s = range(0, 1; length = n)
    bx = @. (1 - s)^2 * x1 + 2 * (1 - s) * s * cx + s^2 * x2
    by = @. (1 - s)^2 * y1 + 2 * (1 - s) * s * cy + s^2 * y2
    return bx, by
end

# x ticks of a trace plot: every half day for short traces (up to 4 days), whole days otherwise
function chain_ticks(times)
    lo, hi = floor(minimum(times)), ceil(maximum(times))
    return hi - lo <= 4 ? (lo:0.5:hi) : (lo:1:hi)
end

# letter names of the positives of a trace, in trace order: A (the detected case), B, ..., Z, AA, AB, ...
function trace_labels(root, members)
    letter(k) = k <= 26 ? string('A' + k - 1) : letter((k - 1) ÷ 26) * string('A' + (k - 1) % 26)
    pos = [q for q in trace_order(root, members) if members[q].positive]
    return Dict(q => letter(k) for (k, q) in enumerate(pos))
end

"""
    write_trace_labels(path, tr, root, members)

Key of the letters in a trace plot: letter, id, time of the positive test, depth, finders (letters), outcome.
"""
function write_trace_labels(path, tr, root, members)
    rowof = Dict(id => i for (i, id) in enumerate(tr.id))
    names = trace_labels(root, members)
    pos = sort(collect(keys(names)), by = q -> (length(names[q]), names[q]))
    GEMS.CSV.write(path, GEMS.DataFrames.DataFrame(
        letter = [names[q] for q in pos], id = pos, found_time = [members[q].time for q in pos],
        depth = [members[q].depth for q in pos],
        found_by = [join([get(names, f, string(f)) for f in members[q].finders], ";") for q in pos],
        outcome = [outcome(tr[rowof[q], :]) for q in pos],
        inferred_infector = [(a = tr.inferred_infector[rowof[q]]; a < 0 ? "" : get(names, a, string(a))) for q in pos],
        true_infector = [(t = tr.true_infector[rowof[q]]; t < 0 ? "" : get(names, t, string(t))) for q in pos]))
end

"""
    plot_trace(path, tr, root, members, startdate; inferred = false, labels = true)

One trace (detected case `root` and everyone its lists found, see `trace_members`), a row per person at the time
this trace first found them (root: detected). Colour: outcome if ever positive, grey if tested negative only,
hollow if never tested (released because their finder was negative, or test pending at the end).
Grey lines ("Found by"): who found whom in this trace (several for joint finds).
Coloured arrows ("Linked by tracing"): the inferred infector (green correct, red wrong).
Dashed black arrows: the true infector, where tracing did not link it and it is in the plot.
Positives carry letters (`labels`), A = the detected case; the key is written by `write_trace_labels`.
With `inferred = true`: positives only, rows ordered by the inferred infection tree (`inferred_order`), no "Found by" lines.
"""
function plot_trace(path, tr, root, members, startdate; inferred = false, labels = true)
    rowof = Dict(id => i for (i, id) in enumerate(tr.id))
    names = trace_labels(root, members)
    rows = inferred ? inferred_order([q for q in trace_order(root, members) if members[q].positive], tr) :
                      trace_order(root, members)
    y = Dict(id => length(rows) - k + 1 for (k, id) in enumerate(rows))       # first person on top
    x(id) = members[id].time
    npos = count(q -> members[q].positive, rows)
    title = inferred ? "Inferred tree, trace of detected case $(root): $(npos) positives" :
                       "Trace of detected case $(root): $(length(rows)) found, $(npos) positive"
    p = P.plot(; title, yticks = false, legend = :outerright, yformatter = :plain,
        ylabel = inferred ? "Person (inferred tree order, loose ends at bottom)" : "Person (trace order)",
        xticks = chain_ticks(x.(rows)), minorgrid = step(chain_ticks(x.(rows))) == 1, minorticks = 2)
    # who tested whom in this trace (a negative test before the first positive ends at a grey dot at the test time)
    earlier = Tuple{Float64, Int}[]
    if !inferred
        first_line = true
        for q in rows, f in members[q].finders
            haskey(y, f) || continue
            xq = get(members[q].neg_at, f, x(q))
            xq != x(q) && push!(earlier, (xq, y[q]))
            P.plot!(p, [x(f), xq], [y[f], y[q]]; linecolor = hexcolor("#BBBBBB"), linewidth = 1,
                label = first_line ? "Found by (trace)" : "")
            first_line = false
        end
    end
    positives = [q for q in rows if members[q].positive]
    # true infectors that differ from the inferred one
    first_line = true
    for q in positives
        r = rowof[q]
        t = tr.true_infector[r]
        (t != tr.inferred_infector[r] && haskey(y, t)) || continue
        cx, cy = bent_line(x(t), y[t], x(q), y[q])
        P.plot!(p, cx, cy; linecolor = hexcolor("#000000"), linestyle = :dash, linewidth = 0.8, linealpha = 0.6,
            label = first_line ? "True infection (not linked by tracing)" : "")
        first_line = false
        # arrowhead as its own short solid piece (last bit of the curve): GR loses the dash pattern on lines drawn with an arrow
        P.plot!(p, cx[end-1:end], cy[end-1:end]; linecolor = hexcolor("#000000"), linewidth = 0.8, linealpha = 0.6, arrow = SMALL_ARROW, label = "")
    end
    # inferred infectors
    shown = Set{Bool}()
    for q in positives
        r = rowof[q]
        a = tr.inferred_infector[r]
        haskey(y, a) || continue
        ok = tr.correct[r]
        P.plot!(p, [x(a), x(q)], [y[a], y[q]]; linecolor = hexcolor(ok ? "#009E73" : "#D55E00"), linewidth = 2, arrow = SMALL_ARROW,
            label = ok in shown ? "" : (ok ? "Linked by tracing (correct)" : "Linked by tracing (wrong)"))
        push!(shown, ok)
    end
    # people: positives by outcome (all outcomes listed), negatives grey
    for (name, color) in OUTCOMES
        ids = [q for q in positives if outcome(tr[rowof[q], :]) == name]
        P.scatter!(p, isempty(ids) ? [NaN] : x.(ids), isempty(ids) ? [NaN] : [y[q] for q in ids];
            markercolor = hexcolor(color), markersize = 6, markerstrokewidth = 0, label = name)
    end
    negatives = [q for q in rows if !members[q].positive && tr.tests[rowof[q]] > 0]
    isempty(negatives) || P.scatter!(p, x.(negatives), [y[q] for q in negatives]; markercolor = hexcolor(NEGATIVE_COLOR),
        markersize = 5, markerstrokewidth = 0, label = "Tested negative")
    untested = [q for q in rows if !members[q].positive && tr.tests[rowof[q]] == 0]
    isempty(untested) || P.scatter!(p, x.(untested), [y[q] for q in untested]; markercolor = hexcolor("#FFFFFF"),
        markerstrokecolor = hexcolor("#999999"), markerstrokewidth = 1, markersize = 5, label = "Not tested (released or pending)")
    isempty(earlier) || P.scatter!(p, first.(earlier), last.(earlier); markercolor = hexcolor("#FFFFFF"),
        markerstrokecolor = hexcolor("#999999"), markerstrokewidth = 1, markersize = 5, label = "Tested negative earlier")
    P.scatter!(p, [x(root)], [y[root]]; markercolor = hexcolor("#000000"), markershape = :star5, markersize = 10, label = "Detected case")
    # letters of the positives (same in the trace and tree plot; key in tracing_labels_<k>.csv)
    if labels
        for q in positives
            P.annotate!(p, x(q), y[q] + 0.25, P.text("  " * names[q], 10, :left, :bottom, hexcolor("#0033CC")))
        end
    end
    h = clamp(200 + 40 * length(rows), 800, 5000)      # ~40 px per person (capped)
    p = P.plot(p; size = (2000, h), xlabel = "Time found by this trace (day, 0 = $(GEMS.Dates.dayname(startdate)))",
        merge(PLOT_STYLE, (left_margin = 18 * P.mm,))...)
    isdefined(P, :GR) && P.GR.setarrowsize(ARROW_SIZE)
    P.savefig(p, path)
end

"""
    write_tracing_report(dir, tr, spec; out = dir, plots = DEFAULT_PLOTS)

Writes tracing_summary.txt and the tracing plots into `out` (default: the results folder `dir` of the run).
Reads run_info.csv and infections.csv from `dir`, steps.csv (and isolation.csv if there) from `out`.
Which traces get plots: `plots` (see `trace_plots_selection` and the PLOTS block in tracing_config.jl).
"""
function write_tracing_report(dir, tr, spec::TracingSpec; out = dir, plots = DEFAULT_PLOTS)
    stamp("writing summary, outcome and timeline plots")
    write_tracing_summary(joinpath(out, "tracing_summary.txt"), tr, spec)
    info = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "run_info.csv")))
    startdate = GEMS.Dates.Date(string(info[1, "startdate"]))
    last_day = Int(info[1, "end_tick"]) - 1
    inf = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "infections.csv")))
    plot_tracing_outcomes(joinpath(out, "tracing_outcomes.png"), tr)
    plot_tracing_timeline(joinpath(out, "tracing_timeline.png"), tr, inf, startdate, last_day)
    isfile(joinpath(out, "isolation.csv")) && plot_isolation(joinpath(out, "tracing_isolation.png"),
        GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(out, "isolation.csv"))), startdate, last_day)
    foreach(f -> (startswith(f, "tracing_chain_") || startswith(f, "tracing_tree_") || startswith(f, "tracing_labels_")) && rm(joinpath(out, f)), readdir(out))   # old diagrams
    stamp("choosing traces to plot")
    steps = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(out, "steps.csv")))
    sel = trace_plots_selection(tr, steps, plots; max_depth = spec.max_depth)
    stamp("trace and tree plots")
    for (k, s) in enumerate(sel)
        P.closeall()
        plot_trace(joinpath(out, "tracing_chain_$(k).png"), tr, s.root, s.members, startdate; plots.labels)
        P.closeall()
        plot_trace(joinpath(out, "tracing_tree_$(k).png"), tr, s.root, s.members, startdate; inferred = true, plots.labels)
        write_trace_labels(joinpath(out, "tracing_labels_$(k).csv"), tr, s.root, s.members)
    end
    stamp("done")
    println("Tracing report: tracing_summary.txt, tracing_outcomes.png, tracing_timeline.png, tracing_isolation.png, ",
        length(sel), " trace plots and their inferred trees")
end
