# Map signed vorticity to a diverging palette. The colors saturate at ±3.
# Indices 0:252 are flow values, 253:255 are the cylinder and probe.
function wake_palette()
    teal = [(255,255,255), (155,225,228), (13,161,177), (0,82,117)]
    coral = [(255,255,255), (255,190,173), (233,76,78), (155,19,59)]
    palette = NTuple{3,UInt8}[]
    for i in -126:126
        stops = i < 0 ? teal : coral
        level = abs(i)/42
        j = min(2, floor(Int, level))
        a = level - j
        rgb = ntuple(k -> round(UInt8, (1-a)*stops[j+1][k] + a*stops[j+2][k]), 3)
        push!(palette, rgb)
    end
    push!(palette, (21,63,86), (255,255,255), (16,31,51))
    return palette
end

# Bilinear interpolation is only for display. Skip invalid stencil values.
function display_value(w, i, j, a, b)
    v1, v2, v3, v4 = w[i,j], w[i+1,j], w[i,j+1], w[i+1,j+1]
    if isfinite(v1) && isfinite(v2) && isfinite(v3) && isfinite(v4)
        return (1-b)*((1-a)*v1 + a*v2) + b*((1-a)*v3 + a*v4)
    end
    return 0.0
end

function wake_frame(w)
    # Equal horizontal and vertical scales, x to the right and y upward.
    width, height = size(w)
    scale = 1.5
    frame = Matrix{UInt8}(undef, round(Int, scale*width), round(Int, scale*height))
    for row in axes(frame, 2), col in axes(frame, 1)
        x = 0.5 + (col - 0.5)/scale
        y = height + 0.5 - (row - 0.5)/scale
        i, j = floor(Int, x), floor(Int, y)
        r2 = (x + 2D - x0)^2 + (y + 3D - y0)^2
        p2 = (x + 2D - probe[1])^2 + (y + 3D - probe[2])^2
        frame[col,row] = if r2 <= (D/2)^2
            253
        elseif r2 <= (D/2 + 2.25)^2
            # A uniform white rim covers the incomplete near-wall stencils.
            254
        elseif p2 <= 1.9^2
            255
        elseif p2 <= 3.2^2
            254
        elseif 1 <= i < width && 1 <= j < height
            value = display_value(w, i, j, x-i, y-j)
            126 + round(Int, 42 * clamp(value, -3, 3))
        else
            126
        end
    end
    return frame
end

"""
    write_wake_gif(path, fields, period)

Render one shedding cycle at the saved time spacing. The requested period
is in units of D/U. Only the number of frames is rounded for playback.
"""
function write_wake_gif(path, fields, period)
    nframes = round(Int, period*STEPS_PER_D/FRAME_INTERVAL)
    2 <= nframes <= 1 + (FINAL_STEP-FIRST_FRAME) ÷ FRAME_INTERVAL ||
        throw(ArgumentError("period is outside the saved time window"))
    steps = range(FIRST_FRAME; step=FRAME_INTERVAL, length=nframes)
    files = [joinpath(fields, "$n.f32") for n in steps]
    all(isfile, files) || throw(ArgumentError("wake snapshots are missing from $fields"))
    frames = (wake_frame(vorticity(read_field(file))) for file in files)
    write_gif(path, frames, wake_palette(); delay=5)
    return path
end
