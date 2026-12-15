# ============================================================================
# PNG writer for rendered figures.
#
# CairoMakie's `save` writes PNGs through FileIO/ImageIO/PNGFiles as RGBA with
# libpng's Paeth filter, which takes about 40 % of a panel's time. Figures are
# opaque, so this writer stores RGB (one byte in four less), filters every row
# with "Up" (cheap; the images are mostly smooth colour fields) and compresses
# with zlib level 1 from Julia's own Zlib_jll. The pixels are exactly the same;
# the files are about the same size. The colour metadata matches PNGFiles'
# (sRGB, gAMA, cHRM chunks and pHYs from the dpi), so viewers show them alike.
# ============================================================================

using Zlib_jll: libz

"Reusable work buffers for [`_write_png`](@ref) (one per figure avoids reallocating)."
mutable struct PNGBuffers
    raw::Vector{UInt8}
    out::Vector{UInt8}
end
PNGBuffers() = PNGBuffers(UInt8[], UInt8[])

_crc32(data::AbstractVector{UInt8}, crc::UInt32 = UInt32(0)) =
    GC.@preserve data UInt32(ccall((:crc32, libz), Culong, (Culong, Ptr{UInt8}, Cuint),
                                   crc, pointer(data), length(data)))

function _png_chunk(io::IO, typ::String, data::AbstractVector{UInt8})
    t = Vector{UInt8}(codeunits(typ))
    write(io, hton(UInt32(length(data))))
    write(io, t)
    write(io, data)
    write(io, hton(_crc32(data, _crc32(t))))
    return nothing
end

# Byte k (0 = least significant) of a Cairo ARGB32 pixel 0xAARRGGBB
@inline _byte(p::UInt32, k) = (p >> (8k)) % UInt8

"""
    _write_png(io, px::AbstractMatrix{UInt32}; dpi = 192, buffers = PNGBuffers())

Write a PNG of the Cairo ARGB32 pixel matrix `px` (width × height, i.e. each
image row is a column of `px`, as in a Cairo image surface) to `io`. Fully
opaque images are stored as RGB, others as RGBA with the stored bytes (as
PNGFiles does).
"""
function _write_png(io::IO, px::AbstractMatrix{UInt32}; dpi::Real = 192, buffers::PNGBuffers = PNGBuffers())
    W, H = size(px)
    opaque = all(p -> p >= 0xff000000, px)
    bpp = opaque ? 3 : 4
    rowlen = 1 + bpp * W
    n = H * rowlen
    length(buffers.raw) < n && resize!(buffers.raw, n)
    raw = buffers.raw
    # filter "Up": each byte minus the byte above it (row 1: minus zero)
    @inbounds for r in 1:H
        k = (r - 1) * rowlen + 1
        raw[k] = 0x02
        k += 1
        if opaque
            for c in 1:W
                v = px[c, r]; u = r == 1 ? zero(UInt32) : px[c, r-1]
                raw[k]   = _byte(v, 2) - _byte(u, 2)
                raw[k+1] = _byte(v, 1) - _byte(u, 1)
                raw[k+2] = _byte(v, 0) - _byte(u, 0)
                k += 3
            end
        else
            for c in 1:W
                v = px[c, r]; u = r == 1 ? zero(UInt32) : px[c, r-1]
                raw[k]   = _byte(v, 2) - _byte(u, 2)
                raw[k+1] = _byte(v, 1) - _byte(u, 1)
                raw[k+2] = _byte(v, 0) - _byte(u, 0)
                raw[k+3] = _byte(v, 3) - _byte(u, 3)
                k += 4
            end
        end
    end
    bound = Int(ccall((:compressBound, libz), Culong, (Culong,), n))
    length(buffers.out) < bound && resize!(buffers.out, bound)
    out = buffers.out
    len = Ref{Culong}(length(out))
    status = GC.@preserve raw out ccall((:compress2, libz), Cint,
                                        (Ptr{UInt8}, Ref{Culong}, Ptr{UInt8}, Culong, Cint),
                                        out, len, raw, n, 1)
    status == 0 || error("zlib compress2 failed with status $status")

    ppm = round(UInt32, dpi / 0.0254)          # pixels per metre
    write(io, UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a])
    ihdr = IOBuffer()
    write(ihdr, hton(UInt32(W)), hton(UInt32(H)), UInt8[8, opaque ? 2 : 6, 0, 0, 0])
    _png_chunk(io, "IHDR", take!(ihdr))
    _png_chunk(io, "sRGB", UInt8[0])                                   # perceptual
    _png_chunk(io, "gAMA", reinterpret(UInt8, [hton(UInt32(45455))]))
    _png_chunk(io, "cHRM", reinterpret(UInt8, hton.(UInt32[31270, 32900, 64000, 33000,
                                                           30000, 60000, 15000, 6000])))
    phys = IOBuffer(); write(phys, hton(ppm), hton(ppm), UInt8(1))
    _png_chunk(io, "pHYs", take!(phys))
    _png_chunk(io, "IDAT", view(out, 1:Int(len[])))
    _png_chunk(io, "IEND", UInt8[])
    return nothing
end

function _write_png(path::AbstractString, px::AbstractMatrix{UInt32}; kw...)
    isfile(path) && rm(path)
    open(io -> _write_png(io, px; kw...), path, "w")
    return path
end
