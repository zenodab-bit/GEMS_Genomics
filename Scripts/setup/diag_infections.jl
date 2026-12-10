# Diagnostic: is the number of infections in a 10-day run plausible?
# Runs DUS (Düsseldorf cut) and stock HB (Bremen) for 10 days with a fixed seed and breaks the
# infections down by tick and by setting type.
#
#   julia --project=Scripts Scripts/setup/diag_infections.jl [DAYS] [POP ...]

using GEMS
using GEMS.DataFrames

const DAYS = isempty(ARGS) ? 10 : parse(Int, ARGS[1])
const POPS = length(ARGS) > 1 ? ARGS[2:end] : ["DUS", "HB"]
const SEED = 1234

for pop in POPS
    println("\n================ $pop ================")
    t0 = time()
    sim = Simulation(population = pop, stop_criterion = TimesUp(limit = DAYS), tickunit = 'd', seed = SEED)
    n = size(population(sim))
    println("population: $n individuals (built in $(round(time() - t0, digits = 1)) s)")
    p = try GEMS.pathogen(sim) catch; nothing end
    if p !== nothing
        println("pathogen: ", p)
        tf = try GEMS.transmission_function(p) catch; nothing end
        tf === nothing || println("transmission function: ", tf)
    end

    t0 = time()
    run!(sim)
    println("ran $(tick(sim)) days in $(round(time() - t0, digits = 1)) s")

    inf = infections(sim)
    println("columns: ", join(names(inf), ", "))
    total = nrow(inf)
    seeds = count(r -> r.id_a < 1 || r.tick == 0, eachrow(inf))
    println("total infections: $total ($(round(100 * total / n, digits = 2))% of pop), seeds: $seeds ($(round(100 * seeds / n, digits = 3))%)")

    println("\nper tick (all / non-seed):")
    for t in 0:DAYS
        rows = inf[inf.tick .== t, :]
        ns = count(<(1), rows.id_a)
        println("  tick $(lpad(t, 2)): $(lpad(nrow(rows), 7))  $(lpad(nrow(rows) - ns, 7))")
    end

    col = "setting_type" in names(inf) ? :setting_type : nothing
    if col !== nothing
        println("\nby setting type:")
        g = sort(combine(groupby(inf, col), nrow => :n), :n, rev = true)
        for r in eachrow(g)
            println("  $(rpad(string(r[col]), 16)) $(lpad(r.n, 7))  $(round(100 * r.n / total, digits = 1))%")
        end
    end
end
