module CylinderWakeLBM

using Base.Threads

export simulate, read_field, vorticity, analyze_probe, write_probe_plot, write_wake_gif

include("lattice.jl")
include("analysis.jl")
include("probeplot.jl")
include("gif.jl")
include("wake.jl")

end
