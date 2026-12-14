# Pictures and a summary file of one tracing run (traced.csv), written next to it.
# Uses the house plot style from report.jl (P, PLOT_STYLE, day axis helpers), so include that first.
#
# - tracing_summary.txt         tracing parameters and the numbers trace_run.jl prints
# - tracing_outcomes.png        positives found per depth, split by how their infector was inferred
# - tracing_timeline.png        per day: true new infections, people first tested, positives found
# - tracing_chain_<k>.png       whose trace tested whom positive and the inferred vs true infectors, for the largest chains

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
            println(io, rpad(string(f), 16), getfield(spec, f))
        end
        println(io, "Finding chance per setting type:")
        for (T, p) in sort(collect(spec.settings), by = x -> string(x[1]))
            println(io, "  ", rpad(string(nameof(T)), 14), p)
        end
        println(io, "\n--- Results ---")
        print_tracing_summary(tr; io = io)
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

Per day: true new infections (without seeds), people tested for the first time, positives found.
"""
function plot_tracing_timeline(path, tr, inf, startdate, last_day)
    days = 0:last_day
    true_new = daily_counts(inf.tick[.!is_seed.(inf.id_a)], last_day)
    tested = daily_counts(floor.(Int, tr.first_check), last_day)
    found = daily_counts(floor.(Int, tr.pos_time[tr.positive]), last_day)
    detected = daily_counts(floor.(Int, tr.first_check[tr.found_via .== "detected"]), last_day)
    p = P.plot(title = "Infections and what tracing sees", ylabel = "People per day",
        xlims = (-0.5, last_day + 0.5), xticks = day_ticks(last_day), legend = :topleft, yformatter = :plain)
    add_weekends!(p, startdate, last_day)
    P.plot!(p, days, true_new; linecolor = hexcolor(LINE_COLOR), linewidth = 2, label = "True new infections")
    P.plot!(p, days, tested; linecolor = hexcolor("#999999"), linewidth = 2, label = "Tested for the first time")
    P.plot!(p, days, found; linecolor = hexcolor("#009E73"), linewidth = 2, label = "Positives found")
    P.plot!(p, days, detected; linecolor = hexcolor("#D55E00"), linewidth = 2, linestyle = :dash, label = "Detected cases (chain starts)")
    p = P.plot(p; size = (1200, 700), xlabel = tracing_day_label(startdate), PLOT_STYLE...)
    P.savefig(p, path)
end

"""
    tracing_chains(tr) -> Vector{Vector{Int32}}

Chains of positives, each started by a detected case and followed through `positive_by` (the trace that tested someone positive), largest first.
Each chain lists its people in tree order (a finder before the people it found).
"""
function tracing_chains(tr)
    positive = Set(tr.id[tr.positive])
    children = Dict{Int32, Vector{Int32}}()
    for i in 1:GEMS.DataFrames.nrow(tr)
        tr.positive_by[i] >= 0 && tr.id[i] in positive && push!(get!(Vector{Int32}, children, tr.positive_by[i]), tr.id[i])
    end
    roots = [tr.id[i] for i in 1:GEMS.DataFrames.nrow(tr) if tr.positive_by[i] < 0 && tr.positive[i]]
    chains = Vector{Int32}[]
    for r in roots
        order = Int32[]
        stack = [r]
        while !isempty(stack)
            p = pop!(stack)
            push!(order, p)
            append!(stack, reverse(sort(get(children, p, Int32[]))))
        end
        push!(chains, order)
    end
    return sort!(chains, by = length, rev = true)
end

"""
    plot_tracing_chain(path, tr, chain, startdate)

One chain: a row per positive person at the time of their positive test, coloured by outcome.
Grey lines: whose trace tested whom positive. Arrows: inferred infector (green correct, red wrong).
Dashed black: the true infector, where it differs and is in the chain.
"""
function plot_tracing_chain(path, tr, chain, startdate)
    rowof = Dict(id => i for (i, id) in enumerate(tr.id))
    y = Dict(id => length(chain) - k + 1 for (k, id) in enumerate(chain))     # first person on top
    x(id) = tr.pos_time[rowof[id]]
    root = first(chain)
    p = P.plot(title = "Tracing chain from detected case $(root): $(length(chain)) positives",
        ylabel = "Person (chain order)", yticks = false, legend = :outerright, yformatter = :plain,
        xticks = floor(minimum(x.(chain))):0.5:ceil(maximum(x.(chain))))
    # whose trace tested whom positive
    first_line = true
    for id in chain
        f = tr.positive_by[rowof[id]]
        haskey(y, f) || continue
        P.plot!(p, [x(f), x(id)], [y[f], y[id]]; linecolor = hexcolor("#BBBBBB"), linewidth = 1,
            label = first_line ? "Tested positive by trace of" : "")
        first_line = false
    end
    # true infectors that differ from the inferred one
    first_line = true
    for id in chain
        r = rowof[id]
        t = tr.true_infector[r]
        (t != tr.inferred_infector[r] && haskey(y, t)) || continue
        P.plot!(p, [x(t), x(id)], [y[t], y[id]]; linecolor = hexcolor("#000000"), linestyle = :dash, linewidth = 1,
            label = first_line ? "True infector (if different)" : "")
        first_line = false
    end
    # inferred infectors
    shown = Set{Bool}()
    for id in chain
        r = rowof[id]
        a = tr.inferred_infector[r]
        haskey(y, a) || continue
        ok = tr.correct[r]
        P.plot!(p, [x(a), x(id)], [y[a], y[id]]; linecolor = hexcolor(ok ? "#009E73" : "#D55E00"), linewidth = 2, arrow = true,
            label = ok in shown ? "" : (ok ? "Inferred infector (correct)" : "Inferred infector (wrong)"))
        push!(shown, ok)
    end
    # people, coloured by outcome
    for (name, color) in OUTCOMES
        ids = [id for id in chain if outcome(tr[rowof[id], :]) == name]
        isempty(ids) && continue
        P.scatter!(p, x.(ids), [y[id] for id in ids]; markercolor = hexcolor(color), markersize = 6, markerstrokewidth = 0, label = name)
    end
    P.scatter!(p, [x(root)], [y[root]]; markercolor = hexcolor("#000000"), markershape = :star5, markersize = 10, label = "Detected case")
    h = clamp(200 + 18 * length(chain), 600, 2400)
    p = P.plot(p; size = (1500, h), xlabel = "Time of positive test (day, 0 = $(GEMS.Dates.dayname(startdate)))", PLOT_STYLE...)
    P.savefig(p, path)
end

"""
    write_tracing_report(dir, tr, spec; n_chains = 3, max_chain = 40)

Writes tracing_summary.txt and the tracing plots into `dir` (a results folder with traced.csv).
Chain diagrams are drawn for the `n_chains` largest chains with at most `max_chain` positives
(bigger ones are unreadable).
"""
function write_tracing_report(dir, tr, spec::TracingSpec; n_chains = 3, max_chain = 40)
    write_tracing_summary(joinpath(dir, "tracing_summary.txt"), tr, spec)
    info = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "run_info.csv")))
    startdate = GEMS.Dates.Date(string(info[1, "startdate"]))
    last_day = Int(info[1, "end_tick"]) - 1
    inf = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "infections.csv")))
    plot_tracing_outcomes(joinpath(dir, "tracing_outcomes.png"), tr)
    plot_tracing_timeline(joinpath(dir, "tracing_timeline.png"), tr, inf, startdate, last_day)
    foreach(f -> startswith(f, "tracing_chain_") && rm(joinpath(dir, f)), readdir(dir))   # old diagrams
    chains = filter(c -> length(c) <= max_chain, tracing_chains(tr))
    for (k, c) in enumerate(chains[1:min(n_chains, length(chains))])
        P.closeall()
        plot_tracing_chain(joinpath(dir, "tracing_chain_$(k).png"), tr, c, startdate)
    end
    println("Tracing report: tracing_summary.txt, tracing_outcomes.png, tracing_timeline.png, ",
        min(n_chains, length(chains)), " chain diagrams")
end
