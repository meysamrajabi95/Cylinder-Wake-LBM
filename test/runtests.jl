using Test
using CylinderWakeLBM
const C = CylinderWakeLBM
const reference = joinpath(dirname(@__DIR__), "data", "probe.csv")

# Evaluate one node in Float64 using the vector form of the BGK update.
# The production code unrolls these expressions in Float32.
function reference_node(f, x, y)
    incoming = zeros(9)
    for i in 1:9
        xx, yy = x - C.cx[i], mod1(y - C.cy[i], C.ny)
        incoming[i] = C.inside(xx, yy) ? f[x,y,C.opp[i]] : f[xx,yy,i]
    end
    rho = sum(incoming)
    u = sum(C.cx .* incoming) / rho
    v = sum(C.cy .* incoming) / rho
    a = C.cx .* u .+ C.cy .* v
    eq = rho .* C.weights .* (1 .+ 3 .* a .+ 4.5 .* a.^2 .- 1.5*(u^2 + v^2))
    return incoming .+ C.omega .* (eq .- incoming)
end

@testset "D2Q9 and boundary conditions" begin
    @test sum(C.weights) ≈ 1
    @test all(i -> C.opp[C.opp[i]] == i && C.cx[i] == -C.cx[C.opp[i]] &&
                   C.cy[i] == -C.cy[C.opp[i]], 1:9)
    @test 0 < C.omega < 2
    f, links = C.initial_state()
    @test size(f) == (792, 432, 9)
    @test all(isfinite, f)
    @test C.velocity(f, 180, 216) == (0f0, 0f0)
    # Perturb one incoming population across the periodic seam.
    f[50,C.ny,3] += 0.01f0
    points = [(50,1), (90,C.ny), (162,216), (199,216), (300,120)]
    expected = [reference_node(f, x, y) for (x,y) in points]
    b = similar(f)
    C.step!(b, f, links)
    for ((x,y), target) in zip(points, expected)
        @test b[x,y,:] ≈ target atol=4e-7
    end
    @test all(s -> f[s[1]] == f[s[2]], links)
    @test collect(C.velocity(b, 1, 7)) ≈ [1, 0] atol=1e-6
    @test b[end,:,:] ≈ 0.9f0*f[end,:,:] + 0.1f0*b[end-1,:,:]
    A = C.snapshot(b)
    @test size(A) == (2, 540, 216)
    @test Tuple(A[:,180,108]) == C.velocity(b, C.probe...)
end

@testset "Short simulation and output protection" begin
    mktempdir() do dir
        @test_throws ArgumentError simulate(dir; steps=7)
        csv = simulate(dir; steps=480, progress=false)
        t, v = C.read_probe(csv)
        tref, vref = C.read_probe(reference)
        @test t == tref[1:60]
        @test maximum(abs.(v .- vref[1:60])) < 1e-4
        @test !isdir(joinpath(dir, "fields"))
        @test_throws ArgumentError simulate(dir; steps=8)
        @test_throws ArgumentError analyze_probe(csv)
        @test_throws ArgumentError read_field(csv)
    end
end

@testset "Period from rising crossings" begin
    @test C.rising_crossings(0:5, [-1, 1, 0, -2, 0, 1]) == [0.5, 4.0]
    @test_throws DimensionMismatch C.rising_crossings([0, 1], [0])
    r = analyze_probe(reference)
    @test length(r.t) == 2461
    @test (first(r.t), last(r.t)) == (55, 96)
    @test r.cycles == 7
    @test r.period ≈ 5.056027 atol=1e-6
    @test r.St ≈ 0.197784 atol=1e-6
    @test_throws ArgumentError analyze_probe(reference; start=95)
    mktempdir() do dir
        svg = write_probe_plot(joinpath(dir, "probe.svg"), r.t, r.v, r.crossings)
        @test occursin("0.1978", read(svg, String))
        csv = joinpath(dir, "bad.csv")
        write(csv, "step,u_over_U,v_over_U\n8,0,1\n16,0,NaN\n")
        @test_throws ArgumentError C.read_probe(csv)
    end
end

@testset "Vorticity and animation" begin
    # Rigid rotation with unit angular speed in nondimensional coordinates.
    A = zeros(Float32, 2, 540, 216)
    for j in axes(A,3), i in axes(A,2)
        A[:,i,j] .= (-j/C.D, i/C.D)
    end
    w = vorticity(A)
    @test isnan(w[1,50]) && isnan(w[108,108]) && isnan(w[127,108])
    @test w[400,100] ≈ 2 atol=3e-5
    @test_throws DimensionMismatch vorticity(zeros(2,10,10))
    mktempdir() do dir
        for n in (C.FIRST_FRAME, C.FIRST_FRAME + C.FRAME_INTERVAL)
            write(joinpath(dir, "$n.f32"), A)
        end
        @test read_field(joinpath(dir, "$(C.FIRST_FRAME).f32")) == A
        gif = write_wake_gif(joinpath(dir, "tiny.gif"), dir, 0.1)
        bytes = read(gif)
        @test String(bytes[1:6]) == "GIF89a" && last(bytes) == 0x3b
        @test_throws ArgumentError write_wake_gif(gif, dir, 5.0)
    end
end
