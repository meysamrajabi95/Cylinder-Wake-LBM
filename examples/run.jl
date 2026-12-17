using CylinderWakeLBM

function main(args)
    length(args) <= 1 || error("Usage: julia --project=. --threads=8 -O3 examples/run.jl [output-directory]")
    dir = isempty(args) ? joinpath(dirname(@__DIR__), "output", "run") : abspath(only(args))
    csv = simulate(dir)
    result = analyze_probe(csv)
    println("$(result.cycles) cycles, TU/D = $(round(result.period; digits=5)), St = $(round(result.St; digits=6))")
    write_probe_plot(joinpath(dir, "probe.svg"), result.t, result.v, result.crossings)
    write_wake_gif(joinpath(dir, "wake.gif"), joinpath(dir, "fields"), result.period)
    println("Probe, fields, plot and animation saved in $dir")
end

main(ARGS)
