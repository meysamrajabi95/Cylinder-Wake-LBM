using CylinderWakeLBM

# This path also works when the example is called from outside the project.
const root = dirname(@__DIR__)
length(ARGS) <= 1 || error("Usage: julia --project=. examples/analyze.jl [probe.csv]")
csv = isempty(ARGS) ? joinpath(root, "data", "probe.csv") : only(ARGS)
result = analyze_probe(csv)
out = joinpath(root, "output")
mkpath(out)
path = write_probe_plot(joinpath(out, "probe.svg"), result.t, result.v, result.crossings)
println("$(result.cycles) cycles, TU/D = $(round(result.period; digits=5)), St = $(round(result.St; digits=6))")
println("Plot saved to $path")
