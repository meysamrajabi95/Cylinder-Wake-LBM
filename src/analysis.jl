# Probe times are stored as integer step numbers. Work in units of D/U so
# the reciprocal of the measured period is the Strouhal number.
function read_probe(path)
    t, v = Float64[], Float64[]
    open(path) do io
        readline(io) == "step,u_over_U,v_over_U" ||
            throw(ArgumentError("expected a CylinderWakeLBM probe CSV"))
        previous = 0
        for row in eachline(io)
            parts = split(row, ',')
            length(parts) == 3 || throw(ArgumentError("expected three columns"))
            n = parse(Int, parts[1])
            u, transverse = parse.(Float64, parts[2:3])
            n > previous || throw(ArgumentError("probe steps must increase"))
            isfinite(u) && isfinite(transverse) || throw(ArgumentError("non-finite probe velocity"))
            push!(t, n / STEPS_PER_D)
            push!(v, transverse)
            previous = n
        end
    end
    return t, v
end

function rising_crossings(t, v)
    length(t) == length(v) || throw(DimensionMismatch("one time is required per sample"))
    times = Float64[]
    for j in 2:length(t)
        a, b = v[j-1], v[j]
        if a <= 0 && b > 0
            push!(times, t[j-1] - a / (b - a) * (t[j] - t[j-1]))
        end
    end
    return times
end

"""
    analyze_probe(csv; start=55.0)

Keep samples at tU/D ≥ start. Interpolate the rising zero crossings of v/U,
then estimate the period from complete cycles between the first and last.
This estimator is intended for a periodic wake with one rising crossing per cycle.
"""
function analyze_probe(csv; start=55.0)
    times, values = read_probe(csv)
    window = searchsortedfirst(times, start):length(times)
    t, v = times[window], values[window]
    crossings = rising_crossings(t, v)
    cycles = length(crossings) - 1
    cycles >= 1 || throw(ArgumentError("need at least two rising crossings in the analysis window"))
    period = (last(crossings) - first(crossings)) / cycles
    return (; t, v, crossings, cycles, period, St=1/period)
end

"""Read a velocity snapshot as A[component, x, y] in units of U."""
function read_field(path)
    shape = (2, 15D, 6D)
    filesize(path) == prod(shape)*sizeof(Float32) || throw(ArgumentError("unexpected snapshot size"))
    A = read!(path, Array{Float32}(undef, shape))
    all(isfinite, A) || throw(ArgumentError("non-finite snapshot velocity"))
    return A
end

"""
    vorticity(A)

Compute ω_z D/U by centered differences on the saved velocity grid.
Use NaN at the edges and wherever a stencil touches the cylinder.
"""
function vorticity(A)
    size(A) == (2, 15D, 6D) || throw(DimensionMismatch("expected a 2 × 540 × 216 snapshot"))
    w = fill(NaN32, 15D, 6D)
    for j in 2:6D-1, i in 2:15D-1
        x, y = 2D + i, 3D + j
        if inside(x, y) || inside(x-1, y) || inside(x+1, y) || inside(x, y-1) || inside(x, y+1)
            continue
        end
        dvdx = A[2,i+1,j] - A[2,i-1,j]
        dudy = A[1,i,j+1] - A[1,i,j-1]
        w[i,j] = (D/2) * (dvdx - dudy)
    end
    return w
end
