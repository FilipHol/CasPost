# ============================================================================
# CairoMakie extension: plots of plotfile variables in every geometry.
# Loaded automatically by `using CasPost, CairoMakie`.
#
#   1D plotfiles, and slices of 2D ones  -> line plot
#   2D Cartesian / cylindrical r–z         -> heatmap
#   2D spherical r–θ                       -> heatmap in the meridional (R, z)
#                                             plane, or in (r, θ) with native = true
#   3D (with slice = (axis, position))     -> heatmap of the plane
# AMR plotfiles are drawn from the composite at an automatically chosen level
# (cells about one pixel), optionally with the refined boxes outlined.
#
# Speed: `plot_series` keeps one figure per panel and only swaps its data and
# time label from plotfile to plotfile (building a figure costs more than
# drawing it), and PNGs are written by CasPost's own writer (src/png.jl). Both
# give exactly the pixels of a freshly built figure saved with `save`.
# ============================================================================
module CasPostMakieExt

using CasPost
using CairoMakie
using Printf
using CasPost: PlotfileHeader, read_header, load_variables, _available, _label_parts, _insert_scale,
               to_superscript, _fmt, UNIT_FACTORS, SECONDS_PER_DAY, SECONDS_PER_YEAR,
               _resolve_level, _index_box, _box_limits, _axis_index, axis_names,
               auto_level, pixelize_rtheta, grid_outlines, _plot_level, _panel_key, _load_panels,
               _first_task_error, PNGBuffers, _write_png, _byte, _latex_label, _latex_axis_label, _latex_text
import CasPost: process_frame, plot_frames, plot_series

# Colour-bar / axis label as Makie rich text (subscripts for species and components).
function _colorbar_label(parts, cb_label, prefix, exp10)
    !isnothing(cb_label) && return prefix * _insert_scale(cb_label, exp10)
    scale = exp10 == 0 ? "" : "×10" * to_superscript(exp10)
    sym, sub, unit = parts
    unit_txt = strip(join(filter(!isempty, [scale, unit]), " "))
    tail = isempty(unit_txt) ? "" : " ($unit_txt)"
    return isempty(sub) ? rich(prefix, String(sym), tail) : rich(prefix, String(sym), subscript(String(sub)), tail)
end

# Numeric keywords become Float64, so the code compiled by the precompile workload
# also serves calls with integer values (e.g. cmin = 0, start_day_offset = 5).
const _FLOAT_KW = (:cmin, :cmax, :start_day_offset)
_normalise_kw(kw) = (; (k => (k in _FLOAT_KW && v isa Real ? Float64(v) : v) for (k, v) in pairs(kw))...)

# `_slot` (internal, used by plot_series): a Ref holding the figure drawn for the
# previous plotfile; it is reused when only the data and time differ.
# `_owned` is accepted for backward compatibility; the data is never modified.
function process_frame(file_path, filename, out_dir, var_name;
                       strict::Bool = false, level = :auto, slice = nothing, npixels::Integer = 1000,
                       show_grids::Bool = false, native::Bool = false, allow_amr = nothing,
                       data = nothing, _owned::Bool = false, _slot = nothing, kw...)
    try
        kw = _normalise_kw(kw)
        h = read_header(file_path)
        h.ndim == 3 && isnothing(slice) &&
            throw(ArgumentError("3D plotfiles are drawn as slices: pass slice = (axis, position), e.g. slice = (:z, 0.0)"))
        lev = _plot_level(h, level, slice, npixels, allow_amr)
        arr = isnothing(data) ? load_variables(h, [var_name]; level = lev, slice)[var_name] : data
        lo, hi, sd = _index_box(h, lev, nothing, slice)
        lims = _box_limits(h, lev, lo, hi, sd)
        all_names = axis_names(h)
        names = Tuple(all_names[d] for d in 1:h.ndim if d != sd)
        tag = isnothing(slice) ? "" : "_" * all_names[sd] * @sprintf("%.4g", Float64(slice[2]))

        if ndims(arr) == 1
            e = range(lims[1][1], lims[1][2]; length = length(arr) + 1)
            x = collect(0.5 .* (e[1:end-1] .+ e[2:end]))
            marks = show_grids && h.ndim == 1 ?
                    unique(first(first(p)) for p in grid_outlines(h, h.finest_level)) : Float64[]
            unit = (h.ndim >= 2 && h.coord_sys == 2 && sd != 2 && names[1] == "θ") ? "°" : "cm"
            unit == "°" && (x = rad2deg.(x))
            return _render_line(h, arr, x, names[1], unit, marks, filename * tag, out_dir, var_name; kw...)
        end

        xe = collect(range(lims[1][1], lims[1][2]; length = size(arr, 1) + 1))
        ye = collect(range(lims[2][1], lims[2][2]; length = size(arr, 2) + 1))
        units = ("cm", "cm")
        mode = :native
        if h.ndim == 2 && h.coord_sys == 2
            if native
                ye = rad2deg.(ye); units = ("cm", "°")
            else
                crop = get(kw, :crop_z_zero, true)
                xe, ye, arr = pixelize_rtheta(arr, xe, ye; npixels, z_min = crop ? 0.0 : -Inf)
                names = ("R", "z"); mode = :meridional
            end
        end
        # outline every refined level, whatever resolution the image is drawn at
        outlines = show_grids && h.finest_level > 0 ? grid_outlines(h, h.finest_level; slice, mode) : nothing
        return _render_heatmap(h, arr, xe, ye, names, units, outlines, filename * tag, out_dir, var_name;
                               slot = _slot, kw...)
    catch e
        strict && rethrow()
        @error "Failed to plot '$var_name' from $filename" exception = (e, catch_backtrace())
        return nothing
    end
end

# ----------------------------------------------------------------------------
# Shared pieces
# ----------------------------------------------------------------------------

# Colour/value scaling. Returns (values, lo, hi, colorscale, label prefix, ×10ⁿ
# exponent); `values` is a new Float32 array, the input is left untouched.
# Makie draws heatmaps from Float32 values anyway, so converting here gives the
# same numbers and saves Makie a copy.
function _value_scaling(data::AbstractArray, var_name, cmin, cmax, scale_func)
    is_log = scale_func === log10
    lo, hi = Inf, -Inf
    @inbounds for x in data
        (isfinite(x) && (!is_log || x > 0)) || continue
        lo = min(lo, Float64(x)); hi = max(hi, Float64(x))
    end
    lo <= hi || error("'$var_name' has no finite$(is_log ? " positive" : "") values to plot")
    lo = isnothing(cmin) ? lo : Float64(cmin)
    hi = isnothing(cmax) ? hi : Float64(cmax)
    out = similar(data, Float32)
    if is_log
        (lo > 0 && hi > 0) || error("log10 scale needs positive cmin/cmax, got ($lo, $hi)")
        @. out = Float32(log10(ifelse(data <= 0, NaN, Float64(data))))
        return out, log10(lo), log10(hi), identity, "log₁₀ ", 0
    end
    max_abs = max(abs(lo), abs(hi))
    exp10 = 0
    if max_abs > 0 && (max_abs >= 1e4 || max_abs <= 1e-4)
        exp10 = floor(Int, log10(max_abs))
        f = 10.0^exp10
        @. out = Float32(Float64(data) / f)
        lo /= f; hi /= f
    else
        @. out = Float32(data)
    end
    return out, lo, hi, scale_func, "", exp10
end

# File-name tag of a time value: zero-padded so names sort by time, `width` digits
# before the decimal point, `digits` after it (as in the figure's time label), and a
# leading "-" for negative times (e.g. "0037", "0000000000.00013", "-0005").
function _time_tag(val, digits, width)
    digits = max(digits, 0)
    s = _fmt(abs(val), digits)
    neg = val < 0 && any(c -> c in '1':'9', s)        # no "-" when it rounds to zero
    return (neg ? "-" : "") * lpad(s, width + (digits > 0 ? digits + 1 : 0), "0")
end

function _time_text(h, start_day_offset, time_unit, time_digits)
    total = h.time + start_day_offset * SECONDS_PER_DAY
    if time_unit == "s"
        txt = time_digits > 0 ? _fmt(total, time_digits) : string(round(Int, total))
        return txt * " s", "sec" * _time_tag(total, time_digits, 10)
    elseif time_unit == "yr"
        val = total / SECONDS_PER_YEAR
        return _fmt(val, time_digits) * " yr", "yr" * _time_tag(val, time_digits, 8)
    elseif time_unit == "d"
        val = total / SECONDS_PER_DAY
        return _fmt(val, time_digits) * " d", "day" * _time_tag(val, time_digits, 4)
    end
    throw(ArgumentError("time_unit must be \"s\", \"d\" or \"yr\", got \"$time_unit\""))
end

function _length_unit(coord_unit)
    key = lowercase(coord_unit)
    haskey(UNIT_FACTORS, key) ||
        throw(ArgumentError("Unknown coord_unit \"$coord_unit\"; use one of $(join(keys(UNIT_FACTORS), ", "))"))
    return UNIT_FACTORS[key]
end

_power(max_dim) = (max_dim > 0 && (max_dim >= 1e4 || max_dim <= 1e-3)) ? floor(Int, log10(max_dim)) : 0

function _axis_label(name, unit, exponent)
    exponent != 0 && return rich(rich(name, font = :italic), " (10", superscript("$exponent"), " $unit)")
    return rich(rich(name, font = :italic), " ($unit)")
end

# Save a figure as PNG the way `save(path, fig)` renders it (same screen
# settings, same pixels), but written by CasPost's PNG writer. The screen stays
# attached to the figure, so a reused figure also reuses its image surface.
const _FAST_SAVE = all(s -> isdefined(Makie, s), (:getscreen, :update_state_before_display!, :isvisible,
                                                   :Tick, :OneTimeRenderTick, :px_per_unit))
function _save_png(fig, path, buffers::PNGBuffers = PNGBuffers())
    _FAST_SAVE || (save(path, fig); return path)
    px, dpi = _raster(fig)
    return _write_png(path, px; dpi, buffers)
end

# Render a figure into its Cairo image surface; returns the pixels (width ×
# height Cairo ARGB32, a view of the surface) and the dpi.
function _raster(fig, px_per_unit = nothing)
    scene = Makie.get_scene(fig)
    Makie.update_state_before_display!(fig)
    config = Dict{Symbol,Any}(:visible => Makie.isvisible(Makie.getscreen(scene, CairoMakie)))
    isnothing(px_per_unit) || (config[:px_per_unit] = Float64(px_per_unit))
    screen = Makie.getscreen(CairoMakie, scene, config, nothing, MIME"image/png"())
    Makie.events(fig).tick[] = Makie.Tick(Makie.OneTimeRenderTick, 0, 0.0, 0.0)
    img = Makie.colorbuffer(screen)                # view of the Cairo surface (width × height)
    return reinterpret(UInt32, parent(img)), Makie.px_per_unit(screen) * 96
end

# ----------------------------------------------------------------------------
# Output formats
# ----------------------------------------------------------------------------

const _FORMATS = (:png, :pdf, :svg, :eps, :jpg, :tiff, :pgf)
const _FORMAT_ALIAS = Dict(:jpeg => :jpg, :tif => :tiff, :tex => :pgf, :ps => :eps)
const _EXT = Dict(:png => ".png", :pdf => ".pdf", :svg => ".svg", :eps => ".eps", :jpg => ".jpg",
                  :tiff => ".tiff", :pgf => ".tex")

"`format` keyword (a format or a vector of them) → vector of canonical Symbols."
function _formats(format)
    fs = format isa Union{AbstractVector,Tuple} ? collect(format) : [format]
    out = Symbol[]
    for f in fs
        s = Symbol(lowercase(string(f)))
        s = get(_FORMAT_ALIAS, s, s)
        s in _FORMATS || throw(ArgumentError("unknown format \"$f\"; use one of $(join(_FORMATS, ", ")) " *
                                             "or a vector of them, e.g. format = [:png, :pdf]"))
        s in out || push!(out, s)
    end
    isempty(out) && throw(ArgumentError("format is empty"))
    return out
end

# Save a Makie figure as `base * ext` in each of `fmts` (not :pgf, which needs
# the data; see _write_pgf_*). Raster formats share one rendering. Returns the paths.
function _save_figure(fig, base, fmts; buffers = PNGBuffers(), px_per_unit = nothing,
                      pt_per_unit = nothing, jpg_quality::Integer = 90, on_raster = nothing)
    paths = String[]
    raster = filter(in((:png, :jpg, :tiff)), fmts)
    if !isempty(raster) || !isnothing(on_raster)
        if _FAST_SAVE || isempty(raster)
            px, dpi = _raster(fig, px_per_unit)
            isnothing(on_raster) || on_raster(px)
            for f in raster
                p = base * _EXT[f]
                f === :png ? _write_png(p, px; dpi, buffers) : _write_image(p, px, f; jpg_quality)
                push!(paths, p)
            end
        else
            for f in raster
                p = base * _EXT[f]
                isnothing(px_per_unit) ? save(p, fig) : save(p, fig; px_per_unit)
                push!(paths, p)
            end
        end
    end
    for f in fmts
        f in (:pdf, :svg, :eps) || continue
        p = base * _EXT[f]
        isfile(p) && rm(p)
        isnothing(pt_per_unit) ? save(p, fig; backend = CairoMakie) : save(p, fig; backend = CairoMakie, pt_per_unit)
        push!(paths, p)
    end
    return paths
end

# JPEG / TIFF from Cairo ARGB32 pixels (width × height, premultiplied alpha).
# JPEG has no alpha: transparent pixels are put on white. TIFF keeps alpha.
function _write_image(path, px::AbstractMatrix{UInt32}, f::Symbol; jpg_quality::Integer = 90)
    W, H = size(px)
    N0f8, RGB, RGBA = Makie.N0f8, Makie.RGB, Makie.RGBA
    u(x) = reinterpret(N0f8, x)
    opaque = all(p -> p >= 0xff000000, px)
    if f === :tiff && !opaque
        img = Matrix{RGBA{N0f8}}(undef, H, W)
        @inbounds for r in 1:H, c in 1:W
            p = px[c, r]; a = _byte(p, 3)
            un(k) = a == 0 ? 0x00 : round(UInt8, min(255, 255 * Int(_byte(p, k)) / a))
            img[r, c] = RGBA{N0f8}(u(un(2)), u(un(1)), u(un(0)), u(a))
        end
    else
        img = Matrix{RGB{N0f8}}(undef, H, W)
        @inbounds for r in 1:H, c in 1:W
            p = px[c, r]; w = 0xff - _byte(p, 3)        # premultiplied over white
            img[r, c] = RGB{N0f8}(u(_byte(p, 2) + w), u(_byte(p, 1) + w), u(_byte(p, 0) + w))
        end
    end
    isfile(path) && rm(path)
    FileIO = Makie.FileIO
    if f === :jpg
        FileIO.save(FileIO.File{FileIO.DataFormat{:JPEG}}(path), img; quality = Int(jpg_quality))
    else
        FileIO.save(FileIO.File{FileIO.DataFormat{:TIFF}}(path), img)
    end
    return path
end

# ----------------------------------------------------------------------------
# Cell-exact images: one pixel (or cell_px × cell_px pixels) per cell, coloured
# exactly as Makie colours the heatmap (same colormap lookup, same rounding).
# ----------------------------------------------------------------------------

# vals: nx × ny (y upwards); js: the rows (y indices) to include.
# Returns Cairo ARGB32 pixels, width × height, top row = largest y.
function _cell_pixels(vals::AbstractMatrix, js, lo, hi, colorscale, cmap, nan_color, k::Integer = 1)
    k >= 1 || throw(ArgumentError("cell_px must be ≥ 1, got $k"))
    cols = Makie.numbers_to_colors(view(vals, :, js), Makie.to_colormap(cmap), colorscale,
                                   Makie.Vec2f(lo, hi), Makie.automatic, Makie.automatic,
                                   Makie.to_color(nan_color), true)
    nx, nj = size(cols)
    px = Matrix{UInt32}(undef, nx * k, nj * k)
    @inbounds for jj in 1:nj, i in 1:nx
        v = CairoMakie.to_uint32_color(cols[i, jj])
        r0 = (nj - jj) * k
        for b in 1:k, a in 1:k
            px[(i-1)*k + a, r0 + b] = v
        end
    end
    return px
end

# Rows of a heatmap shown between y_bottom and y_top (cells cut by y_bottom stay).
_visible_rows(ys, y_bottom) = something(findfirst(j -> ys[j+1] > y_bottom, 1:length(ys)-1), 1):length(ys)-1

function CasPost.cell_image(data::AbstractMatrix; cmin = nothing, cmax = nothing, cmap = :inferno,
                            scale_func = identity, nan_color = :white, cell_px::Integer = 1)
    vals, lo, hi, colorscale, _, _ = _value_scaling(data, "data", cmin, cmax, scale_func)
    px = _cell_pixels(vals, 1:size(vals, 2), lo, hi, colorscale, cmap, nan_color, cell_px)
    W, H = size(px)
    N0f8 = Makie.N0f8
    u(x) = reinterpret(N0f8, x)
    img = Matrix{Makie.RGBA{N0f8}}(undef, H, W)
    @inbounds for r in 1:H, c in 1:W
        p = px[c, r]; a = _byte(p, 3)
        un(kk) = a == 0 ? 0x00 : round(UInt8, min(255, 255 * Int(_byte(p, kk)) / a))
        img[r, c] = Makie.RGBA{N0f8}(u(un(2)), u(un(1)), u(un(0)), u(a))
    end
    return img
end

# Cell edges for heatmap!. CairoMakie draws a heatmap as one bitmap only if its
# edges, rounded to Float32, are evenly spaced; otherwise it draws every cell
# as a polygon (tens of times slower, and it looks slightly different). That
# happens for domains far from zero relative to the cell size, e.g. r ∈ [0.9, 1]
# with 2048 cells. Then the edges are shifted to start at zero and the plot is
# moved back with a translation, which the bitmap path allows.
# Returns (x edges, y edges, shift or nothing).
function _heatmap_grid(xs, ys)
    isdefined(CairoMakie, :regularly_spaced_array_to_range) || return xs, ys, nothing
    regular(v) = CairoMakie.regularly_spaced_array_to_range(Float32.(v)) isa AbstractRange
    (regular(xs) && regular(ys)) && return xs, ys, nothing
    x0, y0 = Float64(first(xs)), Float64(first(ys))
    return xs .- x0, ys .- y0, (x0, y0)
end

# ----------------------------------------------------------------------------
# Heatmap (2D data on edges xe, ye in cm or degrees)
# ----------------------------------------------------------------------------

# A drawn heatmap figure, kept by plot_series for the next plotfile. `key`
# holds everything that shapes the figure apart from the data and the time.
mutable struct _HeatmapFigure
    key::Any
    fig::Figure
    hm::Any
    time_label::Any
    png::PNGBuffers
end

function _render_heatmap(h::PlotfileHeader, data::AbstractMatrix, xe, ye, names, units, outlines,
                         filename, out_dir, var_name; slot = nothing,
                         start_day_offset = 0.0, cmin = nothing, cmax = nothing, cmap = :inferno,
                         scale_func = identity, cb_label = nothing, x_name = nothing, y_name = nothing,
                         time_unit = "d", time_digits = 0, crop_z_zero = true, mirror_r = false,
                         coord_unit = "cm", raw_image = false, font = "Times New Roman",
                         grid_color = :white, format = :png, px_per_unit = nothing, pt_per_unit = nothing,
                         jpg_quality::Integer = 90, cell_px::Integer = 1, nan_color = :white,
                         rasterize::Integer = 4, movie_sink = nothing)
    raw_image in (false, true, :cells) ||
        throw(ArgumentError("raw_image must be false, true or :cells, got $(repr(raw_image))"))
    fmts = _formats(format)
    raw_image === true && :pgf in fmts &&
        throw(ArgumentError("format :pgf draws its own axes; use it without raw_image"))
    raw_image === :cells && !all(in((:png, :tiff)), fmts) &&
        throw(ArgumentError("raw_image = :cells writes :png or :tiff, got format = $(repr(format))"))
    vals, lo, hi, colorscale, prefix, exp10 = _value_scaling(data, var_name, cmin, cmax, scale_func)
    x_name = isnothing(x_name) ? names[1] : x_name
    y_name = isnothing(y_name) ? names[2] : y_name

    # lengths in coord_unit, scaled by a common power of ten; angles in degrees untouched
    c_factor = _length_unit(coord_unit)
    is_len = (units[1] == "cm", units[2] == "cm")
    max_dim = maximum((maximum(abs.(e)) / c_factor for (e, l) in zip((xe, ye), is_len) if l); init = 0.0)
    exponent = _power(max_dim)
    sx = is_len[1] ? c_factor * 10.0^exponent : 1.0
    sy = is_len[2] ? c_factor * 10.0^exponent : 1.0
    xs, ys = xe ./ sx, ye ./ sy

    xs_plot, vals_plot = xs, vals
    radial = x_name in ("r", "R") || names[1] in ("r", "R")
    if mirror_r
        if !radial
            @warn "mirror_r applies to radial plots; ignored for axis $(names[1])"
        else
            abs(xs[1]) <= 1e-12 * abs(xs[end]) ||
                @warn "mirror_r: the domain does not start at $(names[1]) = 0 (starts at $(xs[1])); the mirrored image will have a gap"
            xs_plot   = vcat(-reverse(xs), xs[2:end])
            vals_plot = vcat(reverse(vals, dims = 1), vals)
        end
    end
    mirrored = mirror_r && radial
    y_bottom = (crop_z_zero && names[2] == "z") ? max(0.0, ys[1]) : ys[1]
    y_top    = ys[end]

    time_txt, time_tag = _time_text(h, start_day_offset, time_unit, time_digits)
    time_str = rich(rich("t", font = :bold_italic), " = " * time_txt)
    base = joinpath(out_dir, "$(var_name)_$(time_tag)_$(filename)")

    # cell-exact image (raw_image = :cells, and the picture inside a pgfplots figure)
    js = _visible_rows(ys, y_bottom)
    cells_base = base * "_CELLS"
    cells_px() = _cell_pixels(vals_plot, js, lo, hi, colorscale, cmap, nan_color, cell_px)
    if raw_image === :cells
        px = cells_px()
        :png in fmts && _write_png(cells_base * ".png", px)
        :tiff in fmts && _write_image(cells_base * ".tiff", px, :tiff)
        isnothing(movie_sink) || movie_sink(px)
        return cells_base * _EXT[first(fmts)]
    end
    if :pgf in fmts
        _write_png(cells_base * ".png", cells_px())
        _write_pgf_heatmap(base * ".tex", basename(cells_base) * ".png";
                           xlim = (xs_plot[1], xs_plot[end]), ylim = (y_bottom, y_top),
                           img_y = (ys[first(js)], ys[last(js)+1]),
                           xlabel = _latex_axis_label(x_name, is_len[1] ? coord_unit : units[1], is_len[1] ? exponent : 0),
                           ylabel = _latex_axis_label(y_name, is_len[2] ? coord_unit : units[2], is_len[2] ? exponent : 0),
                           equal = units[1] == units[2], cmap, lo, hi, colorscale,
                           cblabel = _latex_label(var_name, h.coord_sys, cb_label, prefix, exp10),
                           time_txt, outlines, sx, sy, mirrored, grid_color,
                           source = "$var_name of $filename")
    end
    figure_fmts = filter(!=(:pgf), fmts)
    isempty(figure_fmts) && isnothing(movie_sink) && return base * ".tex"

    raw = raw_image === true
    key = (raw, xs_plot, ys, y_bottom, y_top, size(vals_plot), x_name, y_name, names, units,
           coord_unit, exponent, font, cmap, colorscale, lo, hi, prefix, exp10, cb_label, var_name,
           h.coord_sys, outlines, grid_color, mirrored, nan_color, rasterize)
    hf = isnothing(slot) ? nothing : slot[]
    if hf isa _HeatmapFigure && isequal(hf.key, key)
        hf.hm[3] = vals_plot
        raw || (hf.time_label.text = time_str)
    else
        hf = _build_heatmap(h, vals_plot, xs_plot, ys, y_bottom, y_top, names, units, outlines, sx, sy,
                            x_name, y_name, is_len, exponent, coord_unit, mirrored, time_str,
                            (colormap = cmap, colorscale = colorscale, colorrange = (lo, hi), nan_color = nan_color,
                             rasterize = rasterize),
                            _colorbar_label(_label_parts(var_name, h.coord_sys), cb_label, prefix, exp10),
                            raw, font, grid_color)
        hf.key = key
        isnothing(slot) || (slot[] = hf)
    end
    raw && (base *= "_RAW")
    _save_figure(hf.fig, base, figure_fmts; buffers = hf.png, px_per_unit, pt_per_unit, jpg_quality,
                 on_raster = movie_sink)
    return hf.fig
end

function _build_heatmap(h, vals_plot, xs_plot, ys, y_bottom, y_top, names, units, outlines, sx, sy,
                        x_name, y_name, is_len, exponent, coord_unit, mirrored, time_str, hm_kw,
                        final_label, raw_image, font, grid_color)
    ulab(k) = is_len[k] ? coord_unit : units[k]
    # equal scales only when both axes are lengths; r (cm) against θ (degrees)
    # in a native r–θ plot gets a square axis instead
    same_units = units[1] == units[2]
    ratio = same_units ? (y_top - y_bottom) / (xs_plot[end] - xs_plot[1]) : 1.0
    ax_aspect = same_units ? DataAspect() : AxisAspect(1)
    xg, yg, shift = _heatmap_grid(xs_plot, ys)
    draw_outlines!(ax) = if !isnothing(outlines)
        for poly in outlines
            px = [p[1] / sx for p in poly]; py = [p[2] / sy for p in poly]
            lines!(ax, px, py; color = grid_color, linewidth = 0.8)
            mirrored && lines!(ax, -px, py; color = grid_color, linewidth = 0.8)
        end
    end

    if raw_image
        fig = Figure(size = (1200, 1200), figure_padding = 0)
        ax = Axis(fig[1, 1], aspect = ax_aspect,
                  topspinevisible = false, rightspinevisible = false,
                  bottomspinevisible = false, leftspinevisible = false)
        hidedecorations!(ax)
        hm = heatmap!(ax, xg, yg, vals_plot; hm_kw...)
        isnothing(shift) || translate!(hm, shift[1], shift[2], 0)
        draw_outlines!(ax)
        limits!(ax, xs_plot[1], xs_plot[end], y_bottom, y_top)
        rowsize!(fig.layout, 1, Aspect(1, ratio))
        resize_to_layout!(fig)
        return _HeatmapFigure(nothing, fig, hm, nothing, PNGBuffers())
    end
    x_lab = _axis_label(x_name, ulab(1), is_len[1] ? exponent : 0)
    y_lab = _axis_label(y_name, ulab(2), is_len[2] ? exponent : 0)
    fig = Figure(size = (800, 800), fontsize = 18, font = font, figure_padding = 10)
    ax = Axis(fig[1, 1], xlabel = x_lab, ylabel = y_lab, aspect = ax_aspect,
              xticks = LinearTicks(5), yticks = LinearTicks(5),
              xtickwidth = 1.0, ytickwidth = 1.0, spinewidth = 1.5,
              xticksize = 8, yticksize = 8, xtickalign = 1, ytickalign = 1,
              xticksmirrored = true, yticksmirrored = true,
              xminorticksvisible = true, yminorticksvisible = true,
              xminortickalign = 1, yminortickalign = 1,
              xminortickwidth = 1.0, yminortickwidth = 1.0, xminorticksize = 4)
    hm = heatmap!(ax, xg, yg, vals_plot; hm_kw...)
    isnothing(shift) || translate!(hm, shift[1], shift[2], 0)
    draw_outlines!(ax)
    limits!(ax, xs_plot[1], xs_plot[end], y_bottom, y_top)
    tx = text!(ax, 0.05, 0.95, text = time_str, color = :white, font = :bold,
               align = (:left, :top), space = :relative, fontsize = 22)
    rowsize!(fig.layout, 1, Aspect(1, ratio))
    Colorbar(fig[1, 2], hm, label = final_label, height = Relative(1),
             spinewidth = 1.5, tickwidth = 1.0, tickalign = 1)
    resize_to_layout!(fig)
    return _HeatmapFigure(nothing, fig, hm, tx, PNGBuffers())
end

# ----------------------------------------------------------------------------
# pgfplots output (format = :pgf): LaTeX draws axes, labels and colour bar in
# the document's fonts; the heatmap is the cell-exact PNG next to the .tex.
# ----------------------------------------------------------------------------

_tex(x::Real) = isfinite(x) ? @sprintf("%.6g", x) : "nan"

# The colour bar as a pgfplots colormap: 256 colours at evenly spaced values of
# the colour range, coloured exactly like the image (also for non-linear scales).
function _pgf_colormap(cmap, lo, hi, colorscale; n = 256)
    v = collect(Float32, range(lo, hi; length = n))
    cols = Makie.numbers_to_colors(v, Makie.to_colormap(cmap), colorscale, Makie.Vec2f(lo, hi),
                                   Makie.automatic, Makie.automatic, Makie.to_color(:white), true)
    b(x) = round(Int, clamp(x, 0, 1) * 255)
    return join(("rgb255=($(b(c.r)),$(b(c.g)),$(b(c.b)))" for c in cols), " ")
end

_pgf_color(c) = c isa Symbol || c isa AbstractString ? string(c) : "white"

const _PGF_HEAD = """
% Include with \\input{...}; the preamble needs
%   \\usepackage{pgfplots}  \\pgfplotsset{compat=1.18}
% Size: \\pgfplotsset{width=..., height=...} before \\input. The image file is
% looked up relative to the main document (add its folder to \\graphicspath).
"""

function _write_pgf_heatmap(path, img; xlim, ylim, img_y, xlabel, ylabel, equal, cmap, lo, hi, colorscale,
                            cblabel, time_txt, outlines, sx, sy, mirrored, grid_color, source)
    io = IOBuffer()
    println(io, "% CasPost: ", source, ", t = ", time_txt)
    print(io, _PGF_HEAD)
    println(io, "\\begin{tikzpicture}")
    println(io, "\\begin{axis}[")
    equal && println(io, "  axis equal image,")
    println(io, "  enlargelimits = false, axis on top,")
    println(io, "  xmin = ", _tex(xlim[1]), ", xmax = ", _tex(xlim[2]), ", ymin = ", _tex(ylim[1]), ", ymax = ", _tex(ylim[2]), ",")
    println(io, "  xlabel = {", xlabel, "}, ylabel = {", ylabel, "},")
    println(io, "  tick align = inside, minor x tick num = 4, minor y tick num = 4,")
    println(io, "  colormap = {caspost}{", _pgf_colormap(cmap, lo, hi, colorscale), "},")
    println(io, "  colorbar, point meta min = ", _tex(lo), ", point meta max = ", _tex(hi), ",")
    println(io, "  colorbar style = {ylabel = {", cblabel, "}, tick align = inside},")
    println(io, "]")
    println(io, "\\addplot graphics[xmin = ", _tex(xlim[1]), ", xmax = ", _tex(xlim[2]),
            ", ymin = ", _tex(img_y[1]), ", ymax = ", _tex(img_y[2]), "] {", img, "};")
    if !isnothing(outlines)
        for poly in outlines, sgn in (mirrored ? (1, -1) : (1,))
            pts = join(("(" * _tex(sgn * p[1] / sx) * "," * _tex(p[2] / sy) * ")" for p in poly), " ")
            println(io, "\\addplot[", _pgf_color(grid_color), ", line width = 0.4pt, forget plot] coordinates {", pts, "};")
        end
    end
    println(io, "\\node[anchor = north west, text = white, font = \\bfseries\\boldmath] at (rel axis cs:0.04,0.96) {\$t\$ = ",
            _latex_text(time_txt), "};")
    println(io, "\\end{axis}")
    println(io, "\\end{tikzpicture}")
    isfile(path) && rm(path)
    write(path, take!(io))
    return path
end

function _write_pgf_line(path, x, y; xlabel, ylabel, is_log, ylim, marks, time_txt, color, source)
    io = IOBuffer()
    println(io, "% CasPost: ", source, ", t = ", time_txt)
    print(io, _PGF_HEAD)
    println(io, "\\begin{tikzpicture}")
    println(io, "\\begin{axis}[")
    println(io, "  xlabel = {", xlabel, "}, ylabel = {", ylabel, "},")
    is_log && println(io, "  ymode = log,")
    isnothing(ylim[1]) || println(io, "  ymin = ", _tex(ylim[1]), ",")
    isnothing(ylim[2]) || println(io, "  ymax = ", _tex(ylim[2]), ",")
    println(io, "  enlarge x limits = false, unbounded coords = jump,")
    println(io, "  tick align = inside, minor x tick num = 4, minor y tick num = 4,")
    println(io, "  title = {\$t\$ = ", _latex_text(time_txt), "}, title style = {at = {(0,1)}, anchor = south west},")
    println(io, "]")
    fin = filter(isfinite, y)
    if !isempty(marks) && !isempty(fin)
        ylo, yhi = extrema(fin)
        for xm in marks
            println(io, "\\addplot[gray, dashed, forget plot] coordinates {(", _tex(xm), ",", _tex(ylo), ") (",
                    _tex(xm), ",", _tex(yhi), ")};")
        end
    end
    println(io, "\\addplot[", _pgf_color(color), ", thick, no markers] table {")
    println(io, "x y")
    for (a, b) in zip(x, y)
        println(io, _tex(a), " ", _tex(b))
    end
    println(io, "};")
    println(io, "\\end{axis}")
    println(io, "\\end{tikzpicture}")
    isfile(path) && rm(path)
    write(path, take!(io))
    return path
end

# ----------------------------------------------------------------------------
# Line plot (1D data, or a line through a 2D file)
# ----------------------------------------------------------------------------

function _render_line(h::PlotfileHeader, y::AbstractVector, x::AbstractVector, xname, xunit, marks,
                      filename, out_dir, var_name;
                      start_day_offset = 0.0, cmin = nothing, cmax = nothing, scale_func = identity,
                      cb_label = nothing, x_name = nothing, time_unit = "d", time_digits = 0,
                      coord_unit = "cm", font = "Times New Roman", color = :black,
                      cmap = nothing, crop_z_zero = nothing, mirror_r = false, raw_image = false,
                      y_name = nothing, grid_color = nothing, format = :png, px_per_unit = nothing,
                      pt_per_unit = nothing, jpg_quality::Integer = 90, cell_px = 1, nan_color = :white,
                      rasterize = 4, movie_sink = nothing)
    fmts = _formats(format)
    y = Vector{Float64}(y)          # a copy: the caller's data is not modified
    is_log = scale_func === log10
    is_log && (y[y .<= 0] .= NaN)
    any(isfinite, y) || error("'$var_name' has no finite$(is_log ? " positive" : "") values to plot")
    exp10 = 0
    if !is_log
        m = maximum(abs, Iterators.filter(isfinite, y))
        if m > 0 && (m >= 1e4 || m <= 1e-4)
            exp10 = floor(Int, log10(m)); y ./= 10.0^exp10
        end
    end
    ylab = _colorbar_label(_label_parts(var_name, h.coord_sys), cb_label, "", exp10)
    x_name = isnothing(x_name) ? xname : x_name
    if xunit == "cm"
        c_factor = _length_unit(coord_unit)
        exponent = _power(maximum(abs, x) / c_factor)
        xs = x ./ (c_factor * 10.0^exponent)
        xm = marks ./ (c_factor * 10.0^exponent)
        x_lab = _axis_label(x_name, coord_unit, exponent)
    else
        xs, xm = x, marks
        x_lab = _axis_label(x_name, xunit, 0)
    end
    time_txt, time_tag = _time_text(h, start_day_offset, time_unit, time_digits)

    fig = Figure(size = (800, 520), fontsize = 18, font = font, figure_padding = 12)
    ax = Axis(fig[1, 1], xlabel = x_lab, ylabel = ylab, yscale = is_log ? log10 : identity,
              title = rich(rich("t", font = :bold_italic), " = " * time_txt), titlealign = :left,
              titlefont = :regular,
              xtickalign = 1, ytickalign = 1, xticksmirrored = true, yticksmirrored = true,
              xminorticksvisible = true, yminorticksvisible = true, spinewidth = 1.5)
    for xv in xm
        vlines!(ax, xv; color = (:gray, 0.6), linestyle = :dash, linewidth = 0.8)
    end
    lines!(ax, xs, y; color, linewidth = 2)
    if !(isnothing(cmin) && isnothing(cmax))
        ylims!(ax, isnothing(cmin) ? nothing : cmin / 10.0^exp10, isnothing(cmax) ? nothing : cmax / 10.0^exp10)
    elseif is_log
        # a constant field leaves a log axis no range to put ticks on: open it up one decade
        lo, hi = extrema(Iterators.filter(isfinite, y))
        lo == hi && ylims!(ax, lo / sqrt(10.0), hi * sqrt(10.0))
    end
    base = joinpath(out_dir, "$(var_name)_$(time_tag)_$(filename)")
    _save_figure(fig, base, filter(!=(:pgf), fmts); px_per_unit, pt_per_unit, jpg_quality, on_raster = movie_sink)
    if :pgf in fmts
        _write_pgf_line(base * ".tex", xs, y;
                        xlabel = xunit == "cm" ? _latex_axis_label(x_name, coord_unit, exponent) :
                                                 _latex_axis_label(x_name, xunit, 0),
                        ylabel = _latex_label(var_name, h.coord_sys, cb_label, "", exp10), is_log,
                        ylim = (isnothing(cmin) ? nothing : cmin / 10.0^exp10, isnothing(cmax) ? nothing : cmax / 10.0^exp10),
                        marks = xm, time_txt, color, source = "$var_name of $filename")
    end
    return fig
end

# ----------------------------------------------------------------------------
# Several panels from one read; series of plotfiles
# ----------------------------------------------------------------------------

function plot_frames(file_path, out_dir, specs::AbstractVector;
                     filename = nothing, level = :auto, slice = nothing, npixels::Integer = 1000,
                     allow_amr = nothing, strict::Bool = false, parallel::Bool = Threads.nthreads() > 1, kw...)
    h = read_header(file_path)
    readable, loaded = _load_panels(h, specs; level, slice, npixels, allow_amr, strict)
    name = isnothing(filename) ? basename(normpath(h.path)) : filename
    return _draw_panels(h, name, out_dir, specs, readable, loaded;
                        level, slice, npixels, strict, parallel, kw...)
end

# Draw one panel of a loaded plotfile; returns its figure, or nothing if it failed
function _draw_panel(h, filename, out_dir, s, readable, loaded, level, slice, npixels, strict, kw, slot)
    s.var in readable || return nothing
    k = _panel_key(s, level, slice, npixels)
    lev, data = loaded[k]
    opts = merge(values(kw), Base.structdiff(s, NamedTuple{(:var, :filename, :level, :slice, :npixels)}))
    return process_frame(h, get(s, :filename, filename), out_dir, s.var;
                         strict, level = lev, slice = k[2], npixels = k[3], data = data[s.var],
                         _slot = slot, opts...)
end

# Draw the panels of one plotfile, concurrently on Julia's threads when `parallel`.
# Each panel draws its own Figure, so panels share no Makie state; the outputs are
# byte-identical to drawing them one after another (checked in the tests).
function _draw_panels(h, filename, out_dir, specs, readable, loaded;
                      level = :auto, slice = nothing, npixels::Integer = 1000, strict::Bool = false,
                      parallel::Bool = false, kw...)
    panel(i) = _draw_panel(h, filename, out_dir, specs[i], readable, loaded, level, slice, npixels, strict, kw, nothing)
    if parallel && Threads.nthreads() > 1 && length(specs) > 1
        tasks = [Threads.@spawn panel(i) for i in eachindex(specs)]
        out = Any[]
        for t in tasks
            r = try
                fetch(t)
            catch e
                strict && throw(_first_task_error(e))
                @error "Failed to draw a panel of $filename" exception = (_first_task_error(e), catch_backtrace())
                nothing
            end
            push!(out, r)
        end
        return out
    end
    return Any[panel(i) for i in eachindex(specs)]
end

_wait_quietly(t) = (try wait(t) catch end; nothing)

# ----------------------------------------------------------------------------
# Movies: one ffmpeg process per panel receives the frames' pixels as they are
# drawn (the rendering made for the image file, no second rendering).
# ----------------------------------------------------------------------------

const _MOVIE_FORMATS = (:mp4, :gif)

mutable struct _MovieSink
    path::String
    fps::Float64
    kind::Symbol
    proc::Any
    W::Int
    H::Int
    buf::Matrix{UInt32}
    frames::Int
end
_MovieSink(path, fps, kind) = _MovieSink(path, Float64(fps), kind, nothing, 0, 0, Matrix{UInt32}(undef, 0, 0), 0)

function (s::_MovieSink)(px::AbstractMatrix{UInt32})
    if isnothing(s.proc)
        s.W, s.H = size(px) .+ (s.kind === :mp4 ? size(px) .% 2 : (0, 0))   # H.264 needs even sizes
        s.buf = fill(0xffffffff, s.W, s.H)
        isfile(s.path) && rm(s.path)
        enc = s.kind === :mp4 ? `-c:v libx264 -pix_fmt yuv420p -crf 18 -movflags +faststart` :
                                `-vf "split[a][b];[a]palettegen[p];[b][p]paletteuse"`
        cmd = `$(Makie.FFMPEG_jll.ffmpeg()) -y -loglevel error -f rawvideo -pix_fmt bgra -s $(s.W)x$(s.H)
               -r $(s.fps) -i pipe:0 $enc $(s.path)`
        s.proc = open(pipeline(cmd; stderr = devnull), "w")
    end
    # a frame of another size (figure rebuilt with another layout) is cropped/padded
    w, h = min.(size(px), (s.W, s.H))
    size(px) == (s.W, s.H) ? copyto!(s.buf, px) : (fill!(s.buf, 0xffffffff); s.buf[1:w, 1:h] .= view(px, 1:w, 1:h))
    write(s.proc, s.buf)      # Cairo ARGB32 in memory is B, G, R, A: ffmpeg's bgra
    s.frames += 1
    return nothing
end

function _close_movie(s::_MovieSink)
    isnothing(s.proc) && return nothing
    close(s.proc.in)
    wait(s.proc)
    success(s.proc) || @warn "ffmpeg failed to write $(s.path)"
    s.proc = nothing
    return s.path
end

# plot_series: every panel keeps one figure for the whole run (see _HeatmapFigure).
# With threads, each panel is drawn by its own chain of tasks, one task per
# plotfile, each waiting for the panel's previous task. So panels of the next
# plotfile start as soon as their own previous image is done, with no barrier
# between plotfiles, and every figure is used by one task at a time. At most
# two plotfiles are drawn at once (plus one being read), which bounds memory.
function plot_series(files, out_dir, specs::AbstractVector;
                     level = :auto, slice = nothing, npixels::Integer = 1000,
                     allow_amr = nothing, strict::Bool = false, parallel::Bool = Threads.nthreads() > 1,
                     movie = nothing, fps::Real = 10, kw...)
    files = collect(String, files)
    n, m = length(files), length(specs)
    written = [fill(false, m) for _ in 1:n]
    n == 0 && return written
    sinks = Any[nothing for _ in 1:m]
    if !isnothing(movie)
        kind = Symbol(lowercase(string(movie)))
        kind in _MOVIE_FORMATS || throw(ArgumentError("movie must be one of $(join(_MOVIE_FORMATS, ", ")), got $(repr(movie))"))
        fps > 0 || throw(ArgumentError("fps must be positive"))
        mkpath(out_dir)
        span = basename(normpath(files[1])) * "-" * basename(normpath(files[end]))
        vars = [s.var for s in specs]
        for j in 1:m
            tag = count(==(vars[j]), vars) > 1 ? "_panel$j" : ""
            sinks[j] = _MovieSink(joinpath(out_dir, "$(vars[j])_$(span)$(tag).$(kind)"), fps, kind)
        end
    end
    load(f) = (h = read_header(f); (h, _load_panels(h, specs; level, slice, npixels, allow_amr, strict)...))
    # Read the next plotfile on another thread while this one is drawn. Without a
    # second thread, read it when needed.
    background = Threads.nthreads(:default) + Threads.nthreads(:interactive) > 1
    start(f) = background ? Threads.@spawn(load(f)) : f
    finish(t) = t isa Task ? (try fetch(t) catch e; throw(_first_task_error(e)) end) : load(t)

    slots = [Ref{Any}(nothing) for _ in 1:m]
    threaded = parallel && Threads.nthreads() > 1
    tasks = [Union{Nothing,Task}[nothing for _ in 1:m] for _ in 1:n]
    previous = Union{Nothing,Task}[nothing for _ in 1:m]
    function collect_results(k)
        for j in 1:m
            t = tasks[k][j]
            isnothing(t) && continue
            written[k][j] = try
                fetch(t)
            catch e
                strict && throw(_first_task_error(e))
                @error "Failed to draw a panel of $(files[k])" exception = (_first_task_error(e), catch_backtrace())
                false
            end
            tasks[k][j] = nothing
        end
    end

    # Finished tasks can stay referenced by their threads after we return, and
    # with them the reused figures (about 75 MB each): empty the slots at the end.
    try
        pending = start(files[1])
        for (k, f) in enumerate(files)
            current = pending
            pending = k < n ? start(files[k+1]) : nothing
            threaded && k > 2 && collect_results(k - 2)
            result = try
                finish(current)
            catch e
                strict && rethrow()
                @error "Failed to read $f" exception = (e, catch_backtrace())
                continue
            end
            # (these bindings are captured by the panel tasks; each iteration has its own,
            # so a plotfile's data is freed once its last panel is drawn)
            h, readable, loaded = result
            name = basename(normpath(f))
            for j in 1:m
                kwj = isnothing(sinks[j]) ? kw : pairs(merge(values(kw), (movie_sink = sinks[j],)))
                draw() = !isnothing(_draw_panel(h, name, out_dir, specs[j], readable, loaded,
                                                level, slice, npixels, strict, kwj, slots[j]))
                if threaded
                    # The task drops its reference to the previous task once it starts;
                    # otherwise the chain of finished tasks would keep every plotfile's
                    # data alive until the end of the run.
                    wait_for = Ref{Any}(previous[j])
                    tasks[k][j] = previous[j] = Threads.@spawn begin
                        prev = wait_for[]
                        wait_for[] = nothing
                        isnothing(prev) || _wait_quietly(prev)
                        prev = nothing
                        draw()
                    end
                else
                    written[k][j] = draw()
                end
            end
        end
        threaded && foreach(collect_results, max(1, n - 1):n)
    finally
        threaded && foreach(t -> isnothing(t) || _wait_quietly(t), previous)
        foreach(s -> s[] = nothing, slots)
        foreach(s -> isnothing(s) || _close_movie(s), sinks)
    end
    return written
end

# ----------------------------------------------------------------------------
# Precompile workload: draw the figures users make, from tiny synthetic
# plotfiles, while the extension precompiles. With PrecompileTools ≥ 1.3 on
# Julia ≥ 1.12 this caches Makie's runtime-dispatched drawing code, so the first
# frame of a session no longer compiles it.
# ----------------------------------------------------------------------------

using PrecompileTools: PrecompileTools, @setup_workload, @compile_workload

function __init__()
    if VERSION >= v"1.12" && pkgversion(PrecompileTools) < v"1.3"
        @warn "CasPost: PrecompileTools $(pkgversion(PrecompileTools)) cannot cache Makie's drawing code on " *
              "Julia $(VERSION); the first plot of each session will be slow. Update it with `import Pkg; Pkg.update(\"PrecompileTools\")`." maxlog = 1
    end
end

@setup_workload begin
    vars = ["density", "Temp", "x_velocity", "y_velocity", "rho_e", "rad", "rho_He4"]
    vals(c, i, j) = exp(-0.05 * c) * (1.0 + i + 0.5 * j) * 10.0^(-c)
    vals1(c, i) = exp(-0.05 * c) * (1.0 + i) * 10.0^(-c)
    @compile_workload begin
        Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(stderr, Base.CoreLogging.Error)) do
            mktempdir() do dir
                w(name; kw...) = CasPost.write_synthetic_plotfile(joinpath(dir, name); vars, kw...)
                # 2D r–z: the panel shapes of a typical batch (log and linear, with ×10ⁿ scaling)
                pf = w("pltf_00000"; nx = 16, ny = 32, prob_lo = (0.0, -16.0), prob_hi = (16.0, 16.0), values = vals)
                plot_frames(pf, dir, [
                    (var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
                    (var = "Temp", scale_func = log10),
                    (var = "velocity_magnitude", cmin = 0.0, cmax = 8e8),
                    (var = "rho_He4", scale_func = log10, cmin = 1e-20, cmax = 1e-5),
                ]; cmap = :jet, time_unit = "d", crop_z_zero = false, strict = true)
                plot_frames(pf, dir, [(var = "density", scale_func = log10), (var = "x_velocity",)];
                            mirror_r = true, strict = true)
                # a series reuses each panel's figure from the second plotfile on
                plot_series([pf, pf, pf], dir, [(var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
                                                (var = "velocity_magnitude", cmin = 0.0, cmax = 8e8)];
                            cmap = :jet, time_unit = "d", strict = true)
                plot_frames(pf, dir, [(var = "density", scale_func = log10), (var = "Temp", scale_func = log10)];
                            cmap = :jet, strict = true, parallel = true)
                h = read_header(pf)
                d = load_variables(h, ["density"])
                process_frame(h, "pf", dir, "density"; data = d["density"], strict = true, scale_func = log10,
                              cmin = 1e-16, cmax = 1e-8, cmap = :jet, time_unit = "d", crop_z_zero = false)
                process_frame(pf, "pf", dir, "Temp"; strict = true, start_day_offset = 1.0, time_unit = "yr",
                              coord_unit = "au")
                process_frame(pf, "raw", dir, "density"; strict = true, raw_image = true, scale_func = log10)
                process_frame(pf, "line", dir, "density"; strict = true, slice = (:z, 0.0), scale_func = log10)
                # AMR with grid outlines
                pa = w("amr"; ncell = (8, 8), prob_lo = (0.0, -4.0), prob_hi = (4.0, 4.0),
                       levels = [(2, [((2, 4), (9, 11))])])
                process_frame(pa, "amr", dir, "density"; strict = true, show_grids = true, scale_func = log10)
                # spherical r–θ, 1D, 3D slice
                pr = w("rth"; ncell = (8, 8), coord_sys = 2, prob_lo = (1.0, 0.0), prob_hi = (2.0, π), values = vals)
                process_frame(pr, "rth", dir, "density"; strict = true, mirror_r = true, npixels = 64)
                p1 = w("sph1d"; ncell = (16,), coord_sys = 2, prob_lo = (1.0,), prob_hi = (17.0,), values = vals1)
                process_frame(p1, "sph1d", dir, "density"; strict = true, scale_func = log10)
                p3 = w("cart3d"; ncell = (8, 8, 8), coord_sys = 0, prob_lo = (0.0, 0.0, 0.0), prob_hi = (1.0, 1.0, 1.0))
                process_frame(p3, "c3", dir, "density"; strict = true, slice = (:z, 0.5))
            end
        end
        isdefined(CairoMakie.Makie, :cleanup_globals) && CairoMakie.Makie.cleanup_globals()
    end
end

end # module
