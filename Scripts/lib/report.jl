# Run report: plots and a readable summary of one simulation run.
#
# Called at the end of simulation.jl. Works only from tables (infections, venue visits), so
# report_run.jl can redraw it from a saved results folder (load_run).
#
# Writes into the results folder:
# - summary.txt              run info, global metrics, infections by setting, venue table (also printed)
# - epidemic_overview.png    daily new infections, cumulative infections, effective R (7-day)
# - cases_by_setting.png     daily infections per setting type; venues in their own panel
#
# Seed infections (start condition, no infecter) are left out of the curves and the setting table.

const P = GEMS.Plots

# The plots group the work and school levels (they lie on top of each other); summary.txt keeps them apart
const SETTING_GROUPS = Dict(
    "Office" => "Work", "Department" => "Work", "Workplace" => "Work", "WorkplaceSite" => "Work",
    "School" => "School", "SchoolClass" => "School", "Schoolyear" => "School", "Schoolcomplex" => "School", "Schoolclass" => "School",
)
plot_group(s) = get(SETTING_GROUPS, s, s)

# Okabe-Ito colours (colour-blind friendly), fixed per setting group; other types get OTHER_COLORS
const SETTING_COLORS = Dict(
    "Household"    => "#0072B2",
    "School"       => "#009E73",
    "Work"         => "#CC79A7",
    "Municipality" => "#56B4E9",
    "NightClub"    => "#D55E00",
    "Shop"         => "#E69F00",
)
# Paul Tol colours, distinct from the fixed ones above; drawn dashed so they stand apart
const OTHER_COLORS = ["#882255", "#44AA99", "#999933", "#332288", "#AA4499",
                      "#000000", "#999999", "#DDCC77", "#117733"]
const LINE_COLOR   = "#0072B2"

const PLOT_STYLE = (dpi = 300, titlefontsize = 16, guidefontsize = 14, tickfontsize = 11,
                    legendfontsize = 11, left_margin = 8 * P.mm, bottom_margin = 6 * P.mm)

# === Data ===

# name of a GEMS setting char ('h' -> "Household"), or the char itself if GEMS does not know it
setting_name(ch) = try settingstring(ch) catch; string(ch) end

# seeds have no infecter
is_seed(id_a) = id_a <= 0

"""
    daily_counts(ticks, end_tick)

Number of entries per day 0..end_tick.
"""
function daily_counts(ticks, end_tick)
    c = zeros(Int, end_tick + 1)
    for t in ticks
        0 <= t <= end_tick && (c[t + 1] += 1)
    end
    return c
end

# onward infections per infection id
function offspring_counts(inf)
    off = Dict{Int, Int}()
    for s in inf.source_infection_id
        (ismissing(s) || s <= 0) && continue
        off[s] = get(off, s, 0) + 1
    end
    return off
end

"""
    rolling_R(inf, end_tick, offspring; window = 7)

Effective R per day: onward infections of the people infected in the last `window` days,
divided by how many they were (ratio of totals). Seeds left out, as in GEMS's effectiveR.
"""
function rolling_R(inf, end_tick, offspring; window = 7)
    n   = zeros(Int, end_tick + 1)
    sec = zeros(Int, end_tick + 1)
    for (iid, t, a) in zip(inf.infection_id, inf.tick, inf.id_a)
        (is_seed(a) || !(0 <= t <= end_tick)) && continue
        n[t + 1]   += 1
        sec[t + 1] += get(offspring, iid, 0)
    end
    R = fill(NaN, end_tick + 1)
    for i in eachindex(R)
        lo  = max(1, i - window + 1)
        tot = sum(view(n, lo:i))
        tot > 0 && (R[i] = sum(view(sec, lo:i)) / tot)
    end
    return R
end

"""
    infectious_cutoff(inf; coverage = 0.95)

Days from infection to recovery that `coverage` of infections stay within. People infected
in the last that many days can still infect others after the run ends, so their counts are incomplete.
"""
function infectious_cutoff(inf; coverage = 0.95)
    w = [r - t for (t, r) in zip(inf.tick, inf.recovery) if r >= 0]
    return isempty(w) ? 0 : ceil(Int, GEMS.Statistics.quantile(w, coverage))
end

"""
    r0_estimate(inf; fraction = GEMS.R0_CALCULATION_SAMPLE_FRACTION)

Onward infections of the first `fraction` of infections, as in GEMS's r0.
"""
function r0_estimate(inf; fraction = GEMS.R0_CALCULATION_SAMPLE_FRACTION)
    nrows = GEMS.DataFrames.nrow(inf)
    nrows == 0 && return NaN
    k = max(ceil(Int, fraction * nrows), 1)
    threshold = partialsort(collect(inf.infection_id), k)
    return count(s -> !ismissing(s) && 0 < s <= threshold, inf.source_infection_id) / k
end

"""
    offspring_k(inf, end_tick, offspring, cutoff)

Dispersion k of onward infections (method of moments): lower k = more superspreading,
Inf = no overdispersion. Uses infections up to `end_tick - cutoff` only (complete counts).
"""
function offspring_k(inf, end_tick, offspring, cutoff)
    counts = [get(offspring, iid, 0) for (iid, t) in zip(inf.infection_id, inf.tick) if t <= end_tick - cutoff]
    length(counts) < 2 && return (k = NaN, mean = NaN, n = length(counts))
    m, v = GEMS.Statistics.mean(counts), GEMS.Statistics.var(counts)
    return (k = v > m ? m^2 / (v - m) : Inf, mean = m, n = length(counts))
end

"""
    venue_table(inf, visits)

One row per venue type: open days, visits, visitors, infectious visits, infections there and
the attack rate among susceptible visits. A visitor counts as susceptible if not infected
before the visit day, and as infectious from infectiousness onset until recovery.
"""
function venue_table(inf, visits::VenueVisits)
    # first infection per person: (tick, infectiousness onset, recovery)
    first_inf = Dict{Int32, NTuple{3, Int}}()
    for (b, t, on, rec) in zip(inf.id_b, inf.tick, inf.infectiousness_onset, inf.recovery)
        haskey(first_inf, b) || (first_inf[b] = (t, on, rec))
    end
    inf_at = GEMS.StatsBase.countmap(setting_name.(inf.setting_type))

    rows = NamedTuple[]
    for ty in unique(visits.type)
        idx  = findall(==(ty), visits.type)
        days = unique(visits.tick[idx])
        susc = 0
        infectious = 0
        for i in idx
            t = visits.tick[i]
            st = get(first_inf, visits.person_id[i], nothing)
            if st === nothing || st[1] >= t
                susc += 1
            elseif 0 <= st[2] <= t && (st[3] < 0 || t < st[3])
                infectious += 1
            end
        end
        n_inf = get(inf_at, string(ty), 0)
        push!(rows, (type = string(ty), open_days = length(days), visits = length(idx),
            per_day = length(idx) / max(length(days), 1), visitors = length(unique(visits.person_id[idx])),
            infectious = infectious, infected = n_inf, per_1000 = 1000 * n_inf / max(length(idx), 1),
            attack = 100 * n_inf / max(susc, 1)))
    end
    return rows
end

# === Text ===

fmt(x::Integer) = string(x)
fmt(x::AbstractFloat) = isnan(x) ? "n/a" : isinf(x) ? "Inf" : string(round(x, digits = 2))

function table_lines(header, rows)
    cols  = length(header)
    width = [maximum(length, [header[c]; [r[c] for r in rows]]) + 2 for c in 1:cols]
    line(cells) = rpad(cells[1], width[1]) * join(lpad(cells[c], width[c]) for c in 2:cols)
    return [line(header); "-"^sum(width); [line(r) for r in rows]]
end

"""
    write_summary(path; inf, visits, popsize, startdate, end_tick, seed, dir)

Writes summary.txt and prints it.
"""
function write_summary(path; inf, visits, popsize, startdate, end_tick, seed, dir)
    seeds  = count(is_seed, inf.id_a)
    others = inf[.!is_seed.(inf.id_a), :]
    last_day = end_tick - 1               # ticks 0..end_tick-1 are simulated; the clock stops at end_tick
    daily  = daily_counts(others.tick, last_day)
    peak, peak_i = findmax(daily)
    offspring = offspring_counts(inf)
    cutoff = infectious_cutoff(inf)
    k = offspring_k(inf, last_day, offspring, cutoff)
    wd(t) = GEMS.Dates.dayname(startdate + GEMS.Dates.Day(t))[1:3]

    L = String[]
    push!(L, "=== Run summary ===", "",
        "Written:      $(GEMS.Dates.format(GEMS.Dates.now(), "yyyy-mm-dd HH:MM"))",
        "Folder:       $dir",
        "Population:   $(coalesce(popsize, "not saved"))",
        "Start date:   $startdate ($(wd(0)))",
        "Days:         $end_tick (days 0 to $last_day)",
        "Seed:         $seed", "")

    push!(L, "--- Epidemic ---",
        "Infections:   $(GEMS.DataFrames.nrow(inf)) ($seeds seeds + $(GEMS.DataFrames.nrow(others)) transmissions)",
        "Attack rate:  " * (ismissing(popsize) ? "n/a (population size not saved with this run)" :
                            "$(fmt(100 * GEMS.DataFrames.nrow(inf) / popsize)) %"),
        "Peak:         $peak new infections on day $(peak_i - 1) ($(wd(peak_i - 1)))",
        "R0:           $(fmt(r0_estimate(inf))) (onward infections of the first $(round(Int, 100 * GEMS.R0_CALCULATION_SAMPLE_FRACTION)) % of infections)",
        (k.n >= 2 ?
            ["Offspring k:  $(fmt(k.k)) (mean $(fmt(k.mean)) onward infections, $(k.n) infections used)",
             "              lower k = more superspreading, Inf = none. Infections of the last $cutoff days are left out:",
             "              95 % of infected people stop being infectious within that time, so their counts are incomplete."] :
            ["Offspring k:  n/a: needs a run longer than $cutoff days. 95 % of infected people stay infectious",
             "              up to $cutoff days, so in this run every count of onward infections is still incomplete."])..., "")

    push!(L, "--- Infections by setting (without seeds) ---")
    by_setting = sort(collect(GEMS.StatsBase.countmap(setting_name.(others.setting_type))), by = last, rev = true)
    n_tr = max(GEMS.DataFrames.nrow(others), 1)
    append!(L, table_lines(["Setting", "Infections", "Share %"],
        [[s, fmt(n), fmt(100 * n / n_tr)] for (s, n) in by_setting]))
    push!(L, "")

    if length(visits) > 0
        push!(L, "--- Venues ---")
        vt = venue_table(inf, visits)
        append!(L, table_lines(
            ["Type", "Open days", "Visits", "Per open day", "Visitors", "Infectious visits",
             "Infected there", "Per 1000 visits", "Attack rate %"],
            [[r.type, fmt(r.open_days), fmt(r.visits), fmt(r.per_day), fmt(r.visitors), fmt(r.infectious),
              fmt(r.infected), fmt(r.per_1000), fmt(r.attack)] for r in vt]))
        push!(L, "Visitors = distinct people. Infectious visits = visits by someone infectious that day.",
                 "Attack rate = infected there / visits by people not yet infected.", "")
    end

    text = join(L, "\n")
    write(path, text * "\n")
    println("\n", text)
    return daily, rolling_R(inf, last_day, offspring), cutoff
end

# === Plots ===

# x axis label, e.g. "Day (0 = Monday; Sundays in red)"
day_label(startdate) = "Day (0 = $(GEMS.Dates.dayname(startdate)); Sundays in red)"

# x axis ticks on Sundays only, labelled in red; light minor ticks for the other days.
# Runs without a Sunday keep the default ticks.
function sunday_ticks!(p, startdate, last_day)
    sundays = [t for t in 0:last_day if GEMS.Dates.dayofweek(startdate + GEMS.Dates.Day(t)) == 7]
    isempty(sundays) && return p
    P.plot!(p; xticks = (sundays, string.(sundays)), xtickfontcolor = :red,
        xminorticks = 7, xrotation = length(sundays) > 20 ? 90 : 0)
    return p
end

# shades Saturdays and Sundays
function add_weekends!(p, startdate, end_tick; label = "Weekend")
    edges = Float64[]
    for t in 0:end_tick
        GEMS.Dates.dayofweek(startdate + GEMS.Dates.Day(t)) >= 6 && append!(edges, [t - 0.5, t + 0.5])
    end
    isempty(edges) || P.vspan!(p, edges; color = :grey, alpha = 0.3, linewidth = 0, label = label)
    return p
end

"""
    plot_overview(path, daily, R, cutoff, startdate)

Daily new infections, cumulative infections and 7-day effective R, weekends shaded.
The last `cutoff` days of R are shaded too: those people can still infect after the run ends.
"""
function plot_overview(path, daily, R, cutoff, startdate)
    last_day = length(daily) - 1
    days = 0:last_day
    xl = (-0.5, last_day + 0.5)
    p1 = P.plot(title = "Daily new infections (without seeds)", ylabel = "Infections", xlims = xl, legend = :topleft)
    add_weekends!(p1, startdate, last_day)
    sunday_ticks!(p1, startdate, last_day)
    P.plot!(p1, days, daily; color = LINE_COLOR, linewidth = 2, label = "", yformatter = :plain)

    p2 = P.plot(title = "Cumulative infections (without seeds)", ylabel = "Infections", xlims = xl)
    add_weekends!(p2, startdate, last_day; label = "")
    sunday_ticks!(p2, startdate, last_day)
    P.plot!(p2, days, cumsum(daily); color = LINE_COLOR, linewidth = 2, label = "", yformatter = :plain)

    finite = filter(isfinite, R)
    rmax = isempty(finite) ? 2.0 : max(maximum(finite), 1.0) * 1.1
    all_incomplete = cutoff >= last_day
    p3 = P.plot(title = all_incomplete ? "Effective R (7-day; run too short, all days still incomplete)" :
                                         "Effective R (7-day)", ylabel = "R", xlims = xl, ylims = (0, rmax),
                legend = :topright)                                  # R starts high on the left
    add_weekends!(p3, startdate, last_day; label = "")
    sunday_ticks!(p3, startdate, last_day)
    cutoff > 0 && !all_incomplete && P.vspan!(p3, [last_day - cutoff - 0.5, last_day + 0.5];
        color = "#E69F00", alpha = 0.15, linewidth = 0, label = "Incomplete (still infecting)")
    P.hline!(p3, [1.0]; color = :black, linestyle = :dash, label = "R = 1")
    P.plot!(p3, days, R; color = LINE_COLOR, linewidth = 2, label = "")

    p = P.plot(p1, p2, p3; layout = (3, 1), size = (1200, 1300), xlabel = day_label(startdate),
        PLOT_STYLE...)
    P.savefig(p, path)
end

"""
    plot_cases_by_setting(path, inf, last_day, startdate, venue_types)

Daily infections per setting group (seeds left out; work and school levels grouped), days 0..last_day. Venue types also get their own panel,
as their counts are small next to households and offices.
"""
function plot_cases_by_setting(path, inf, last_day, startdate, venue_types)
    others = inf[.!is_seed.(inf.id_a), :]
    names  = plot_group.(setting_name.(others.setting_type))
    totals = GEMS.StatsBase.countmap(names)
    order  = sort(collect(keys(totals)), by = s -> totals[s], rev = true)
    colors = Dict{String, String}()
    n_other = 0
    for s in order
        haskey(SETTING_COLORS, s) && (colors[s] = SETTING_COLORS[s]; continue)
        n_other += 1
        colors[s] = OTHER_COLORS[mod1(n_other, length(OTHER_COLORS))]
    end
    days   = 0:last_day

    function panel(title, types; weekend_label = "Weekend")
        p = P.plot(title = title, ylabel = "Daily infections", xlims = (-0.5, last_day + 0.5), yformatter = :plain)
        add_weekends!(p, startdate, last_day; label = weekend_label)
        sunday_ticks!(p, startdate, last_day)
        for s in types
            P.plot!(p, days, daily_counts(others.tick[names .== s], last_day);
                color = colors[s], linewidth = 2, label = s,
                linestyle = haskey(SETTING_COLORS, s) ? :solid : :dash)
        end
        return p
    end

    venues = [s for s in order if s in venue_types]
    if isempty(venues)
        p = P.plot(panel("Infections by setting", order); size = (1300, 600),
            xlabel = day_label(startdate), legend = :topleft, PLOT_STYLE...)
    else
        # legends inside, so both panels keep the same width and their x axes line up
        p = P.plot(panel("Infections by setting", order),
                   panel("Venues only", venues; weekend_label = "");
            layout = (2, 1), size = (1300, 1100), xlabel = day_label(startdate),
            legend = :topleft, PLOT_STYLE...)
    end
    P.savefig(p, path)
end

# === Saved runs ===

"""
    load_run(dir)

Reads what `save_run` (runs.jl) wrote into `dir`: the infections table, venue visits and
run info (end tick, start date, and population size and seed if saved). Returns a NamedTuple
with the keyword arguments of `write_report`.
"""
function load_run(dir)
    inf = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "infections.csv")))
    inf.setting_type = [first(string(c)) for c in inf.setting_type]     # CSV reads chars as strings
    info = GEMS.DataFrames.DataFrame(GEMS.CSV.File(joinpath(dir, "run_info.csv")))
    col(name, default) = name in names(info) ? info[1, name] : default
    return (inf = inf, visits = load_visits(joinpath(dir, "venue_visits.csv")),
        popsize = col("popsize", missing), startdate = GEMS.Dates.Date(string(info[1, "startdate"])),
        end_tick = Int(info[1, "end_tick"]), seed = string(col("seed", "not saved")))
end

# === Run everything ===

"""
    write_report(dir; inf, visits, popsize, startdate, end_tick, seed = "not set")

Writes summary.txt, epidemic_overview.png and cases_by_setting.png into `dir`.
"""
function write_report(dir; inf, visits::VenueVisits, popsize, startdate, end_tick, seed = "not set")
    daily, R, cutoff = write_summary(joinpath(dir, "summary.txt");
        inf = inf, visits = visits, popsize = popsize, startdate = startdate,
        end_tick = end_tick, seed = seed, dir = dir)
    plot_overview(joinpath(dir, "epidemic_overview.png"), daily, R, cutoff, startdate)
    plot_cases_by_setting(joinpath(dir, "cases_by_setting.png"), inf, length(daily) - 1, startdate,
        Set(string.(unique(visits.type))))
    println("Report: summary.txt, epidemic_overview.png, cases_by_setting.png")
    return nothing
end
