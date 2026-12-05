const PYTHON_PROJECT = joinpath(pkgdir(@__MODULE__), "python")

"""
    simulate_antab(cfg::TrackConfig, sefd::SimulatedSEFD; uv = "uv") -> String

Write `simulated_antab(cfg)` from the track's uvfits files (see the path method).
"""
function simulate_antab(cfg::TrackConfig, sefd::SimulatedSEFD; uv = "uv")
    return simulate_antab(track_source_paths(cfg.data; skip = cfg.skip_sources), simulated_antab(cfg), sefd; uv)
end

"""
    simulate_antab(paths, out, sefd::SimulatedSEFD; uv = "uv") -> String

Write `out`: an ANTAB file whose system temperatures are ngehtsim's a-priori
SEFDs per station, scan and IF of the uvfits files at `paths`, with a DPFU of 1
and a flat gain curve, so `Gustavo.apriori_calibrate!` reads each value as the
SEFD. The SEFDs come from ngehtsim's weather, receiver and dish tables for the
files' dates, elevations and IF center frequencies (`python/simulate_antab.py`,
run with `uv`). `sefd.overrides`, when there are any, go to the script as a
TOML file written beside `out`.
"""
function simulate_antab(paths::AbstractVector{<:AbstractString}, out::AbstractString, sefd::SimulatedSEFD; uv = "uv")
    isempty(paths) && throw(ArgumentError("simulate_antab needs at least one uvfits file"))
    mkpath(dirname(out))
    stations = join(("$k=$v" for (k, v) in sort(collect(sefd.stations))), ",")
    receivers = isnothing(sefd.array) ? `--sites $(join(sefd.sites, ","))` : `--array $(sefd.array)`
    overrides = ``
    if !isempty(sefd.overrides)
        file = joinpath(dirname(out), "simulated_overrides.toml")
        open(io -> TOML.print(io, sefd.overrides), file, "w")
        overrides = `--overrides $file`
    end
    script = joinpath(PYTHON_PROJECT, "simulate_antab.py")
    run(`$uv run --project $PYTHON_PROJECT python $script --out $out $receivers $overrides --stations $stations --weather $(sefd.weather) $paths`)
    return out
end
