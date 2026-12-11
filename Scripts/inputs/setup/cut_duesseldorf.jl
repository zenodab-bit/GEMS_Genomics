# Cut a single-city population out of a GEMS state population (data version 3.2).
#
# Default: Düsseldorf (AGS 05111000) out of "NRW". Residents only: households whose AGS is the
# city, the people living in them, and only the settings those people use.
#
#   julia --project=Scripts Scripts/inputs/setup/cut_duesseldorf.jl
#
# Output (gitignored, GEMS' own local population folder):
#   localdata/DUS/people_DUS.jld2, localdata/DUS/settings_DUS.jld2
# Load it with  Simulation(population = "DUS")  (or pass both file paths, see the end).
#
# Choices
# - Ids of people and of every setting type are renumbered 1..n. The person's id in the state
#   population is kept in the extra column `nw_id` (ignored by GEMS unless loaded as extension).
# - Offices / school classes outside the city that residents commute to are kept (with only the
#   resident members), unless KEEP_OUTSIDE_SETTINGS = false; then those people lose that setting.
# - Parent settings (SchoolYear, School, SchoolComplex, Department, Workplace, WorkplaceSite) are
#   kept if they contain a kept child, and their `contains` is trimmed to the kept children.

using GEMS
using GEMS.DataFrames
using GEMS.JLD2

const STATE         = "NRW"          # GEMS population identifier of the state
const CITY_AGS      = 5111000        # Düsseldorf (05111000), as stored (integer)
const OUT_ID        = "DUS"          # identifier of the new population
const KEEP_OUTSIDE_SETTINGS = true

# leaf setting type => person column; parent chain (child -> parent via `contained`)
const LEAVES = [(:Municipality, :municipality), (:SchoolClass, :schoolclass), (:Office, :office)]
const CHAINS = Dict(:SchoolClass => [:SchoolYear, :School, :SchoolComplex],
                    :Office      => [:Department, :Workplace, :WorkplaceSite],
                    :Municipality => Symbol[])

# old id -> new id (0 = dropped), for ids 1..maxid
function idmap(kept::AbstractVector{<:Integer}, maxid::Integer)
    m = zeros(Int32, maxid)
    for (new, old) in enumerate(kept)
        m[old] = new
    end
    return m
end
lookup(m, old) = (old >= 1 && old <= length(m) && m[old] > 0) ? m[old] : GEMS.DEFAULT_SETTING_ID

function main()
    t0 = time()
    people_path, settings_path = GEMS.obtain_remote_files(STATE)
    version = jldopen(f -> string(f["version"]), settings_path)
    version == "3.2" || @warn "Settings file has data version $version; this script was written for 3.2."

    println("Reading $people_path")
    people = load(people_path, "data")::DataFrame
    println("  $(nrow(people)) people")
    println("Reading $settings_path")
    raw = jldopen(f -> f["settings"], settings_path)

    # one DataFrame per type, vector columns unflattened
    tables = Dict{Symbol, DataFrame}()
    for (T, entry) in raw
        df = entry.table
        for (col, v) in entry.vectors
            df[!, col] = [v.values[v.offsets[i]:v.offsets[i+1]-1] for i in 1:length(v.offsets)-1]
        end
        tables[Symbol(T)] = df
    end
    known = Set([:Household; first.(LEAVES); reduce(vcat, values(CHAINS))])
    for T in keys(tables)
        T in known || @warn "Setting type $T is not handled by this script and will be dropped."
    end

    # ---- households and people
    hh = tables[:Household]
    keep_hh_rows = findall(a -> !ismissing(a) && a == CITY_AGS, hh.ags)
    hh = hh[keep_hh_rows, :]
    hh_map = idmap(hh.id, maximum(tables[:Household].id))
    hh.id = Int32.(1:nrow(hh))

    keep_people = [h >= 1 && h <= length(hh_map) && hh_map[h] > 0 for h in people.household]
    dus = people[keep_people, :]
    people = nothing; GC.gc()
    dus.nw_id = dus.id
    dus.id = Int32.(1:nrow(dus))
    dus.household = Int32[lookup(hh_map, h) for h in dus.household]
    println("Kept $(nrow(hh)) households, $(nrow(dus)) people")

    out = Dict{Symbol, DataFrame}(:Household => hh)

    # ---- leaves used by kept people, then their parents
    for (leaf, col) in LEAVES
        haskey(tables, leaf) || continue
        tab = tables[leaf]
        used = sort!(unique(filter(>(0), dus[!, col])))
        if !KEEP_OUTSIDE_SETTINGS && leaf != :Municipality && "ags" in names(tab)
            inside = Set(tab.id[findall(a -> !ismissing(a) && a == CITY_AGS, tab.ags)])
            dropped = count(x -> x > 0 && !(x in inside), dus[!, col])
            used = filter(in(inside), used)
            println("  $leaf: $dropped people lose a setting outside the city")
        end
        rowof = idmap(tab.id, maximum(tab.id))          # id -> row in the full table
        child = tab[[rowof[i] for i in used], :]
        child_map = idmap(child.id, maximum(tab.id))
        child.id = Int32.(1:nrow(child))
        dus[!, col] = Int32[lookup(child_map, x) for x in dus[!, col]]
        out[leaf] = child
        println("  $leaf: $(nrow(child)) of $(nrow(tab))")

        for parent in CHAINS[leaf]
            ptab = tables[parent]
            pused = sort!(unique(filter(>(0), child.contained)))
            prow = idmap(ptab.id, maximum(ptab.id))
            par = ptab[[prow[i] for i in pused], :]
            pmap = idmap(par.id, maximum(ptab.id))
            par.id = Int32.(1:nrow(par))
            child.contained = Int32[lookup(pmap, x) for x in child.contained]
            par.contains = [Int32[child_map[c] for c in cs if 1 <= c <= length(child_map) && child_map[c] > 0] for cs in par.contains]
            out[parent] = par
            println("  $parent: $(nrow(par)) of $(nrow(ptab))")
            child, child_map = par, pmap
        end
    end

    # ---- sanity checks
    for (leaf, col) in LEAVES
        haskey(out, leaf) || continue
        @assert all(x -> x == -1 || 1 <= x <= nrow(out[leaf]), dus[!, col])
    end
    @assert all(x -> 1 <= x <= nrow(hh), dus.household)
    for (_, chain) in CHAINS, T in chain
        @assert all(!isempty, out[T].contains) "$T with no children"
    end

    # ---- write, in the layout the state files have
    dir = GEMS.poplocal(OUT_ID)
    mkpath(dir)
    vec_type = Dict(Symbol(T) => typeof(e.vectors) for (T, e) in raw)
    settings_out = empty(raw)
    for (T, e) in raw
        Ts = Symbol(T)
        haskey(out, Ts) || continue
        df = copy(out[Ts])
        vectors = vec_type[Ts]()
        for (col, v) in e.vectors
            vs = df[!, col]
            offsets = Vector{eltype(v.offsets)}(undef, length(vs) + 1)
            offsets[1] = 1
            for i in eachindex(vs)
                offsets[i+1] = offsets[i] + length(vs[i])
            end
            vectors[col] = (offsets = offsets, values = convert(typeof(v.values), reduce(vcat, vs; init = eltype(v.values)[])))
            select!(df, Not(col))
        end
        settings_out[T] = (table = df, vectors = vectors)
    end
    raw = nothing

    ppath = GEMS.peoplelocal(OUT_ID)
    spath = GEMS.settingslocal(OUT_ID)
    jldsave(ppath; data = dus, version = version)
    jldsave(spath; settings = settings_out, version = version)
    println("Wrote\n  $ppath\n  $spath\nin $(round(time() - t0, digits = 1)) s")
    return ppath, spath
end

ppath, spath = main()

# ---- verify: build a Simulation from the cut (set VERIFY = false to skip)
const VERIFY = true
if VERIFY
    GC.gc()
    sim = Simulation(population = OUT_ID)   # same as Simulation(population = ppath, settingsfile = spath)
    pop = population(sim)
    println("Simulation built: $(size(pop)) individuals")
    for T in (Household, Municipality, SchoolClass, SchoolYear, School, SchoolComplex,
              Office, Department, Workplace, WorkplaceSite)
        n = length(settings(sim, T))
        println("  $(rpad(string(T), 14)) $n")
    end
    # for a short test run use Scripts/quick_sim.jl (10 days)
end
