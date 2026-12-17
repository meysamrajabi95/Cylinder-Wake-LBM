# Choose a readable tick interval while keeping the actual time limits.
function tick_interval(span, target)
    step = span / target
    decade = 10.0^floor(log10(step))
    first(m * decade for m in (1, 2, 2.5, 5, 10) if m * decade >= step)
end

"""
    write_probe_plot(path, t, v, crossings)

Save an SVG of the sampled transverse velocity v/U against tU/D. The
crossings are the interpolated times at which v/U passes through zero
from below. Only the intervals between these crossings contribute to St.
"""
function write_probe_plot(path, t, v, crossings)
    length(t) == length(v) >= 2 || throw(ArgumentError("expected paired samples"))
    length(crossings) >= 2 || throw(ArgumentError("need two rising zero crossings"))
    peak = maximum(abs, v)
    isfinite(peak) && peak > 0 || throw(ArgumentError("expected finite nonzero signal"))
    for times in (t, crossings)
        all(isfinite, times) && all(>(0), diff(times)) ||
            throw(ArgumentError("times must be finite and strictly increasing"))
    end
    first(t) <= first(crossings) && last(crossings) <= last(t) ||
        throw(ArgumentError("crossings lie outside the plotted time interval"))

    periods = length(crossings) - 1
    st = round(periods / (last(crossings) - first(crossings)), sigdigits=4)
    dt = tick_interval(last(t) - first(t), 10)
    dv = tick_interval(2 * peak, 4)
    levels = ceil(Int, peak / dv)

    left, right, top, bottom = 94, 926, 82, 300
    X(time) = round(left + (right - left) * (time - first(t)) / (last(t) - first(t)), digits=2)
    Y(value) = round((top + bottom) / 2 - (bottom - top) * value / (2 * levels * dv), digits=2)
    label(a) = isinteger(a) ? string(Int(a)) : string(round(a, sigdigits=5))

    # Highlight one complete cycle near the middle of the record.
    i = cld(periods, 2)
    x1, x2 = X(crossings[i]), X(crossings[i+1])
    open(path, "w") do io
        println(io, """
        <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 370" width="960" height="370"
             font-family="Arial, Helvetica, sans-serif" font-size="18" fill="#132f46">
          <title>Transverse velocity at the wake probe</title>
          <desc>St = $st from $periods complete $(periods == 1 ? "period" : "periods"). Coral markers show rising zero crossings.</desc>
          <rect width="960" height="370" fill="white"/>
          <text x="32" y="43" font-size="25" font-weight="bold">Transverse velocity</text>
          <circle cx="340" cy="36" r="6" fill="#db4350"/>
          <text x="356" y="42">Rising zero crossing</text>
          <rect x="574" y="27" width="24" height="18" fill="#d2eff0"/>
          <text x="608" y="42">One period</text>
          <text x="$right" y="43" text-anchor="end" font-size="25" font-weight="bold"><tspan font-style="italic">St</tspan> = $st</text>
          <rect x="$x1" y="$top" width="$(x2 - x1)" height="$(bottom - top)" fill="#d2eff0"/>""")
        for j in ceil(Int, first(t) / dt):floor(Int, last(t) / dt)
            x = X(j * dt)
            println(io, """  <path d="M$x $top V$bottom" stroke="#e2e9ed"/>""")
            println(io, """  <text x="$x" y="327" text-anchor="middle">$(label(j * dt))</text>""")
        end
        for j in -levels:levels
            y = Y(j * dv)
            color = iszero(j) ? "#7893a1" : "#dce6ec"
            println(io, """  <path d="M$left $y H$right" stroke="$color"/>""")
            println(io, """  <text x="$(left - 12)" y="$(y + 6)" text-anchor="end">$(label(j * dv))</text>""")
        end
        println(io, """
          <g font-size="23" font-family="Georgia, serif" font-style="italic" text-anchor="middle">
            <text x="$((left + right) / 2)" y="357">tU/D</text>
            <text transform="translate(28 $((top + bottom) / 2)) rotate(-90)">v/U</text>
          </g>
          <path d="M$left $top V$bottom H$right" stroke="#607c8c" fill="none"/>
          <polyline fill="none" stroke="#007f91" stroke-width="3" stroke-linejoin="round"
        """)
        print(io, "    points=\"")
        for (time, value) in zip(t, v)
            print(io, X(time), ',', Y(value), ' ')
        end
        println(io, "\"/>")
        for time in crossings
            println(io, """  <circle cx="$(X(time))" cy="$(Y(0))" r="6" fill="#db4350" stroke="white" stroke-width="2"/>""")
        end
        println(io, "</svg>")
    end
    return path
end
