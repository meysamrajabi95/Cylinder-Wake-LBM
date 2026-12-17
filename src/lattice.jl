# Fixed reference case. Lengths, velocities and time steps are in lattice units.
const D = 36
const Re = 165f0
const U = 0.075f0
const nx, ny = 22D, 12D
const x0, y0 = 5D + 0.5, ny/2 + 0.5
const omega = 1f0 / (0.5f0 + 3f0*U*D/Re)
const probe = (7D, 6D)
const STEPS_PER_D = 480  # D/U for this case
const FINAL_STEP = 96 * STEPS_PER_D
const FIRST_FRAME = 43152
const FRAME_INTERVAL = 24

# Rest, E, N, W, S, NE, NW, SW, SE. The second array index increases with y.
const cx = (0, 1, 0, -1, 0, 1, -1, -1, 1)
const cy = (0, 0, 1, 0, -1, 1, 1, -1, -1)
const opp = (1, 4, 5, 2, 3, 8, 9, 6, 7)
const weights = (4f0/9, 1f0/9, 1f0/9, 1f0/9, 1f0/9,
                 1f0/36, 1f0/36, 1f0/36, 1f0/36)

inside(x, y) = (x - x0)^2 + (y - y0)^2 < (D/2)^2

"""Initialize the populations and locate fluid–solid links for bounce-back."""
function initial_state()
    f = zeros(Float32, nx, ny, 9)
    links = Tuple{Int,Int}[]
    offsets = LinearIndices(f)
    for y in 1:ny, x in 1:nx
        # Potential flow outside the cylinder. A small transverse perturbation
        # downstream breaks symmetry so that alternate shedding can develop.
        dx, dy = (x - x0)/D, (y - y0)/D
        r2 = max(0.25, dx^2 + dy^2)
        u = Float32(U*(1 - 0.25*(dx^2 - dy^2)/r2^2))
        v = Float32(U*(-0.5*dx*dy/r2^2 + 0.08*exp(-((dx - 1.2)^2 + dy^2)*2)))
        if inside(x, y)
            u = v = 0f0
            for i in 2:9
                xb, yb = x + cx[i], y + cy[i]
                if !inside(xb, yb)
                    push!(links, (offsets[x,y,i], offsets[xb,yb,opp[i]]))
                end
            end
        end
        for i in 1:9
            a = cx[i]*u + cy[i]*v
            f[x,y,i] = weights[i]*(1f0 + 3f0*a + 4.5f0*a^2 - 1.5f0*(u^2 + v^2))
        end
    end
    return f, links
end

@inline equilibrium(wrho, q, a) = wrho*(q + a*(3f0 + 4.5f0*a))
@inline relax(p, peq) = muladd(omega, peq - p, p)

# Fill the incoming solid slots before pull streaming. The two population
# arrays must be distinct. The caller swaps them after each time step.
function step!(b, f, links)
    @inbounds for (solid, fluid) in links
        f[solid] = f[fluid]
    end

    @threads :static for y in 1:ny
        # Periodic transverse boundaries.
        ym = y == 1 ? ny : y - 1
        yp = y == ny ? 1 : y + 1
        @inbounds @fastmath @simd for x in 2:nx-1
            # Pull from the nine neighboring populations in lattice order.
            p0 = f[x,y,1]
            p1, p2, p3, p4 = f[x-1,y,2], f[x,ym,3], f[x+1,y,4], f[x,yp,5]
            p5, p6, p7, p8 = f[x-1,ym,6], f[x+1,ym,7], f[x+1,yp,8], f[x-1,yp,9]
            rho = p0 + p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8
            invr = 1f0/rho
            u = ((p1 + p5 + p8) - (p3 + p6 + p7))*invr
            v = ((p2 + p5 + p6) - (p4 + p7 + p8))*invr
            q = 1f0 - 1.5f0*(u*u + v*v)
            w1, w2 = rho*(1f0/9), rho*(1f0/36)

            # Single-relaxation-time (BGK) collision, unrolled for vectorization.
            b[x,y,1] = relax(p0, rho*(4f0/9)*q)
            b[x,y,2] = relax(p1, equilibrium(w1, q, u))
            b[x,y,3] = relax(p2, equilibrium(w1, q, v))
            b[x,y,4] = relax(p3, equilibrium(w1, q, -u))
            b[x,y,5] = relax(p4, equilibrium(w1, q, -v))
            b[x,y,6] = relax(p5, equilibrium(w2, q, u+v))
            b[x,y,7] = relax(p6, equilibrium(w2, q, v-u))
            b[x,y,8] = relax(p7, equilibrium(w2, q, -u-v))
            b[x,y,9] = relax(p8, equilibrium(w2, q, u-v))
        end

        # Uniform equilibrium inlet and first-order outlet update.
        @inbounds for i in 1:9
            b[1,y,i] = weights[i]*(1f0 + 3f0*cx[i]*U + 4.5f0*(cx[i]*U)^2 - 1.5f0*U^2)
            b[nx,y,i] = 0.9f0*f[nx,y,i] + 0.1f0*b[nx-1,y,i]
        end
    end
    return nothing
end

# Return both components in units of the inlet speed.
@inline function velocity(f, x, y)
    inside(x, y) && return (0f0, 0f0)
    rho = u = v = 0f0
    @inbounds for i in 1:9
        fi = f[x,y,i]
        rho += fi
        u += fi*cx[i]
        v += fi*cy[i]
    end
    return u/(U*rho), v/(U*rho)
end

function snapshot(f)
    A = Array{Float32}(undef, 2, 15D, 6D)
    for y in 1:6D, x in 1:15D
        A[1,x,y], A[2,x,y] = velocity(f, 2D+x, 3D+y)
    end
    return A
end

"""
    simulate(dir; steps=FINAL_STEP, save_fields=true, progress=true)

Run the fixed cylinder case into a new or empty directory. Record the velocity
probe every eight steps. By default save the last part of the wake as well.
"""
function simulate(dir; steps::Int=FINAL_STEP, save_fields::Bool=true, progress::Bool=true)
    steps >= 8 && steps % 8 == 0 || throw(ArgumentError("steps must be a positive multiple of 8"))
    mkpath(dir)
    isempty(readdir(dir)) || throw(ArgumentError("Choose an empty output directory. Found files in $dir."))
    fields = joinpath(dir, "fields")
    save_fields && steps >= FIRST_FRAME && mkpath(fields)
    f, links = initial_state()
    b = similar(f)
    progress && println("Re = $Re, grid = $nx × $ny, threads = $(nthreads())")
    start_time = time()
    csv = joinpath(dir, "probe.csv")
    open(csv, "w") do stream
        println(stream, "step,u_over_U,v_over_U")
        for n in 1:steps
            step!(b, f, links)
            f, b = b, f
            if n % 8 == 0
                u, v = velocity(f, probe...)
                isfinite(u) && isfinite(v) || error("Non-finite velocity at the probe at step $n")
                println(stream, "$n,$u,$v")
                if progress && (n % 2400 == 0 || n == STEPS_PER_D || n == steps)
                    elapsed = round(time() - start_time; digits=1)
                    println("step $n/$steps   tU/D = $(n/STEPS_PER_D)   v/U = $v   elapsed $(elapsed) s")
                    flush(stream)
                    flush(stdout)
                end
            end
            if save_fields && n >= FIRST_FRAME && n % FRAME_INTERVAL == 0
                A = snapshot(f)
                all(isfinite, A) || error("Non-finite velocity in field $n")
                write(joinpath(fields, "$n.f32"), A)
            end
        end
    end
    return csv
end
