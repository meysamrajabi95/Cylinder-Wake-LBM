# GIF LZW for 8-bit indexed images. Codes 0–255 are the palette indices.
function gif_lzw(pixels)
    clear, stop = 256, 257
    table = Dict{Tuple{Int,UInt8},Int}()
    bytes = UInt8[]

    # Pack codes least-significant bit first. The decoder adds each
    # dictionary entry one code later than the encoder, so the next slot
    # determines the width of the current code. GIF caps this at 12 bits.
    function emit(code, next_slot, state)
        bits, pending = state
        bits |= code << pending
        pending += min(12, ndigits(next_slot - 1; base=2))
        while pending >= 8
            push!(bytes, bits & 0xff)
            bits >>= 8
            pending -= 8
        end
        return bits, pending
    end

    next_slot = 258
    state = emit(clear, next_slot, (0, 0))
    prefix = Int(first(pixels))
    for i in 2:length(pixels)
        key = (prefix, pixels[i])
        code = get(table, key, -1)
        if code >= 0
            prefix = code
            continue
        end
        state = emit(prefix, next_slot, state)
        if next_slot < 4096
            table[key] = next_slot
            next_slot += 1
        else
            state = emit(clear, next_slot, state)
            empty!(table)
            next_slot = 258
        end
        prefix = Int(pixels[i])
    end
    state = emit(prefix, next_slot, state)
    tail, count = emit(stop, next_slot + 1, state)
    count > 0 && push!(bytes, tail)
    return bytes
end

"""
    write_gif(path, frames, palette; delay=5)

Write an infinitely looping GIF. Supply a sequence of equally sized UInt8
matrices indexed by [x, y] from the top left, with values 0–255 indexing
the 256 RGB byte triples in the palette. The delay is in centiseconds.
"""
function write_gif(path, frames, palette; delay=5)
    length(palette) == 256 && all(rgb -> rgb isa NTuple{3,UInt8}, palette) ||
        throw(ArgumentError("expected 256 RGB byte triples"))
    delay isa Integer && 0 <= delay <= 65535 || throw(ArgumentError("invalid frame delay"))
    item = iterate(frames)
    isnothing(item) && throw(ArgumentError("no frames to encode"))
    w, h = size(first(item))
    1 <= w <= 65535 && 1 <= h <= 65535 || throw(ArgumentError("invalid GIF dimensions"))
    width, height = htol(UInt16(w)), htol(UInt16(h))

    open(path, "w") do io
        write(io, "GIF89a", width, height, 0xf7, 0x00, 0x00)
        for rgb in palette
            write(io, rgb...)
        end
        # The Netscape extension uses loop count zero for infinite playback.
        write(io, "\x21\xff\x0bNETSCAPE2.0\x03\x01\x00\x00\x00")
        while !isnothing(item)
            frame, state = item
            frame isa AbstractMatrix{UInt8} || throw(ArgumentError("expected a UInt8 matrix"))
            size(frame) == (w, h) || throw(DimensionMismatch("frame size changed"))
            # Graphic control extension and full-frame image descriptor.
            write(io, 0x21, 0xf9, 0x04, 0x04, htol(UInt16(delay)), 0x00, 0x00)
            write(io, 0x2c, 0x00, 0x00, 0x00, 0x00, width, height, 0x00)
            write(io, 0x08)  # Minimum code size for 256 colors
            data = gif_lzw(frame)
            for block in Iterators.partition(data, 255)
                write(io, UInt8(length(block)), block)
            end
            write(io, 0x00)
            item = iterate(frames, state)
        end
        write(io, 0x3b)
    end
    return path
end
