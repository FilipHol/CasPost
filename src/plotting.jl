# ============================================================================
# Plotting entry points. The methods live in the CasPostMakieExt extension
# (ext/CasPostMakieExt.jl), which Julia loads automatically once both CasPost
# and CairoMakie are loaded:
#
#     using CasPost, CairoMakie
#
# Scripts that only read or convert data never pay CairoMakie's load time.
# ============================================================================

"""
    process_frame(file_path, filename, out_dir, var_name; kwargs...) -> Figure or nothing

Render one variable of a plotfile as a 2D heatmap (a line plot for 1D data)
and save it as `<var>_<timetag>_<filename>.png` (or the `format` chosen) in
`out_dir`. Requires `using CairoMakie`.

`file_path` may also be a [`PlotfileHeader`](@ref).

Keyword arguments
* `start_day_offset = 0` – added to the simulation time [days].
* `cmin`, `cmax` – colour limits (default: data range).
* `cmap = :inferno` – any Makie colormap.
* `scale_func = identity` – `log10` plots log₁₀ of the data (non-positive values
  become blank); any other function is passed as Makie `colorscale`.
* `cb_label` – override the colour-bar label.
* `x_name`, `y_name` – axis names (default from geometry: r/z in RZ).
* `time_unit = "d"` – `"s"`, `"d"` or `"yr"`; `time_digits = 0`.
* `crop_z_zero = true` – show only z ≥ 0.
* `mirror_r = false` – reflect the data across the axis (r → −r).
* `coord_unit = "cm"` – `"cm"`, `"m"`, `"km"`, `"au"` or `"pc"`.
* `format = :png` – output format, or several at once (`format = [:png, :pdf]`
  draws the figure once and saves it in each):
  `:png` (default), `:pdf`, `:svg`, `:eps` (vector axes and text, the heatmap
  embedded as an image), `:jpg` (lossy: smears colour maps; `jpg_quality = 90`),
  `:tiff`, and `:pgf` – a pgfplots `.tex` file you `\\input` in LaTeX, so axes,
  labels and colour bar use the document's fonts, plus the cell-exact image
  `<name>_CELLS.png` it shows.
* `px_per_unit` (raster formats, default 2 = 192 dpi), `pt_per_unit` (vector
  formats), `rasterize = 4` – resolution of the heatmap image inside PDF/SVG/EPS
  (pixels per figure unit; vector formats cannot draw cells crisply otherwise).
* `raw_image = false` – `true` saves a bare 1200 px rendering without axes
  (`<name>_RAW.png`); `:cells` saves the heatmap alone with exactly one pixel per
  cell (`cell_px = n` for n × n pixels per cell), coloured exactly like the
  figure, as `<name>_CELLS.png` (or `.tiff`); fast, no Makie figure is drawn.
* `nan_color = :white` – colour of NaN and masked cells (and non-positive values
  on log scales); `:transparent` gives transparent pixels in PNG and TIFF.
* `font = "Times New Roman"`; `color = :black` – line colour of line plots.
* `level = :auto` – AMR level to draw: the coarsest level with about one cell
  per output pixel (`npixels = 1000` across), or a level number / `:finest`.
* `show_grids = false` – outline the refined AMR boxes; `grid_color = :white`.
* `slice = (axis, position)` – required for 3D plotfiles (a heatmap of the
  plane, e.g. `(:z, 0.0)`); in 2D it gives a line plot along the other axis.
* `native = false` – for 2D spherical r–θ data, `true` draws the (r, θ) grid
  instead of the meridional (R, z) plane.
* `strict = false` – rethrow errors instead of logging them (useful when
  debugging; batch runs keep going by default).
* `data = nothing` – pre-loaded `nx x ny` array (skips reading the file).
* `allow_amr` – deprecated (0.2); `true` means `level = 0`.
"""
function process_frame end

"""
    plot_frames(file_path, out_dir, specs; filename = basename(file_path), kwargs...)

Render several variables of one plotfile, reading every needed component only
once. Requires `using CairoMakie`. `specs` is a vector of NamedTuples, each
with a `var` field plus any [`process_frame`](@ref) keywords for that panel
(and optionally `filename`); `kwargs` are shared defaults.

```julia
using CasPost, CairoMakie
plot_frames("Disk/part3/pltf_01000", "out", [
    (var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
    (var = "Temp",    scale_func = log10, cmin = 1e2,   cmax = 2e4),
    (var = "velocity_magnitude", cmin = 0.0, cmax = 8e8),
]; cmap = :jet, time_unit = "d")
```

When Julia runs with several threads (`julia -t auto`), the panels are drawn
in parallel (`parallel = true` by default then); the images are identical to
drawing them one after another. Pass `parallel = false` to draw sequentially.

Returns the vector of figures (`nothing` for failed panels).
"""
function plot_frames end

"""
    plot_series(files, out_dir, specs; kwargs...) -> Vector{Vector{Bool}}

Draw the same panels for a sequence of plotfiles (e.g. all plotfiles of a run),
as [`plot_frames`](@ref) would for each one, with output names taken from each
plotfile's folder name. Requires `using CairoMakie`.

This is the fastest way to draw a run:
* Each panel keeps its figure from one plotfile to the next and only swaps the
  data and the time label, which is about twice as fast as building a new
  figure; when anything else changes (grid, colour range, labels) the figure is
  rebuilt. The images are identical to [`plot_frames`](@ref)'s.
* While one plotfile is drawn, the next one is read on another thread (Julia
  1.12 does this by default).
* With `julia -t auto`, panels are drawn in parallel and each panel moves on to
  the next plotfile as soon as its own image is done, so threads do not wait
  for the slowest panel (`parallel = false` draws sequentially). At most two
  plotfiles are drawn at once. One Julia process with threads is faster than
  several Julia processes, because each process would load CairoMakie again.

Returns, per plotfile, whether each panel was written. Only one figure per
panel is kept, so long series do not accumulate memory.

`movie = :mp4` (or `:gif`) with `fps = 10` also writes one movie per panel,
`<var>_<first plotfile>-<last plotfile>.mp4` in `out_dir`, from the images
rendered for the frames (with any `format`, also `raw_image = :cells`). Frames
are padded to the size of the first one if a figure changes size.

```julia
using CasPost, CairoMakie
files = filter(isdir, joinpath.("Disk/part3", readdir("Disk/part3")))
plot_series(files, "frames", [
    (var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
    (var = "velocity_magnitude", cmin = 0.0, cmax = 8e8),
]; cmap = :jet, time_unit = "d")
```
"""
function plot_series end

"""
    cell_image(data; cmin, cmax, cmap = :inferno, scale_func = identity, nan_color = :white, cell_px = 1)
        -> Matrix{RGBA{N0f8}}

The colours of a 2D array (`nx × ny`, y upwards) exactly as CasPost's heatmaps
show them, one pixel per cell (`cell_px` × `cell_px` with `cell_px > 1`), as an
image matrix with the top row first (save it with `FileIO.save`). Requires
`using CairoMakie`.
"""
function cell_image end

const _PLOT_FUNCTIONS = (process_frame, plot_frames, plot_series, cell_image)

# Turn "no method matching process_frame(...)" into a clear instruction when
# the plotting extension is not loaded.
function _plotting_error_hint(io, exc, argtypes, kwargs)
    f = exc.f
    if f === Core.kwcall && length(exc.args) >= 2
        f = exc.args[2]
    end
    if f in _PLOT_FUNCTIONS && Base.get_extension(@__MODULE__, :CasPostMakieExt) === nothing
        print(io, "\n\nPlotting in CasPost needs CairoMakie. Run `using CairoMakie` ",
              "(install it once with `import Pkg; Pkg.add(\"CairoMakie\")`) and call ",
              nameof(f), " again.")
    end
end

# ============================================================================
# Plot preparation that does not need Makie (tested without CairoMakie)
# ============================================================================

"""
    auto_level(h, npixels; axes = 1:h.ndim) -> Int

The coarsest level with at least `npixels` cells along the longest of `axes`,
i.e. cells no larger than about one output pixel; the finest level if none
is that fine. Plots use it so a figure never builds a finer grid than it can
show.
"""
function auto_level(h, npixels::Integer; axes = 1:h.ndim)
    for l in 0:h.finest_level
        n = grid_size(h; level = l)
        maximum(n[d] for d in axes) >= npixels && return l
    end
    return h.finest_level
end

"""
    rtheta_extent(r_lo, r_hi, θ_lo, θ_hi) -> (R_min, R_max, z_min, z_max)

Bounding box in the meridional (R, z) plane of the r–θ region.
"""
function rtheta_extent(r_lo, r_hi, θ_lo, θ_hi)
    θs = range(θ_lo, θ_hi; length = 721)
    pts = [rtheta_to_cartesian(r, θ) for r in (r_lo, r_hi) for θ in θs]
    R = first.(pts); z = last.(pts)
    return (minimum(R), maximum(R), minimum(z), maximum(z))
end

"""
    pixelize_rtheta(A, r_edges, θ_edges; npixels = 1000, z_min = -Inf)
        -> (R_edges, z_edges, image)

Resample data on a uniform r–θ grid (θ in radians from +z) onto square pixels
in the meridional (R, z) plane: `npixels` across the longer side of the
bounding box. Each pixel takes the value of the r–θ cell containing its centre
(r = hypot(R, z), θ = atan(R, z)); pixels outside the r–θ region are NaN.
`z_min` crops the box from below (e.g. 0 for the upper hemisphere).
"""
function pixelize_rtheta(A::AbstractMatrix, r_edges, θ_edges; npixels::Integer = 1000, z_min = -Inf)
    nr, nθ = size(A)
    r0, r1 = r_edges[1], r_edges[end]
    t0, t1 = θ_edges[1], θ_edges[end]
    dr, dθ = (r1 - r0) / nr, (t1 - t0) / nθ
    R0, R1, z0, z1 = rtheta_extent(r0, r1, t0, t1)
    z0 = max(z0, z_min)
    z1 > z0 || throw(ArgumentError("nothing to draw above z = $z_min"))
    side = max(R1 - R0, z1 - z0)
    px = side / npixels
    nR = max(1, ceil(Int, (R1 - R0) / px))
    nz = max(1, ceil(Int, (z1 - z0) / px))
    Re = [R0 + i * px for i in 0:nR]
    ze = [z0 + j * px for j in 0:nz]
    img = fill(NaN, nR, nz)
    @inbounds for j in 1:nz, i in 1:nR
        r, θ = cartesian_to_rtheta(R0 + (i - 0.5) * px, z0 + (j - 0.5) * px)
        (r0 <= r < r1 && t0 <= θ < t1) || continue
        img[i, j] = A[clamp(floor(Int, (r - r0) / dr) + 1, 1, nr), clamp(floor(Int, (θ - t0) / dθ) + 1, 1, nθ)]
    end
    return Re, ze, img
end

"""
    grid_outlines(h, top_level; slice = nothing, mode = :native)
        -> Vector{Vector{NTuple{2,Float64}}}

Outlines of the boxes of levels 1…`top_level`, as polylines in plot
coordinates: physical (x, y) for 2D Cartesian / r–z; the in-plane axes of a
3D `slice = (axis, position)` (only boxes the plane crosses); for 2D r–θ,
`mode = :meridional` gives (R, z) curves (arcs sampled) and `mode = :native`
gives (r, θ in degrees) rectangles. For 1D files each box gives its two edges
as degenerate segments `[(x, 0), (x, 1)]`.
"""
function grid_outlines(h, top_level::Integer; slice = nothing, mode::Symbol = :native)
    out = Vector{Vector{NTuple{2,Float64}}}()
    sd = nothing; si = 0
    for l in 1:top_level
        Lv = _level(h, l)
        if !isnothing(slice)
            sd = _axis_index(h, slice[1])
            si = _cell_index(h, Lv, sd, Float64(slice[2]))
        end
        edge(d, i) = h.prob_lo[d] + (i - Lv.domain_lo[d]) * Lv.dx[d]
        for f in Lv.fabs
            lo = ntuple(d -> edge(d, f.lo[d]), h.ndim)
            hi = ntuple(d -> edge(d, f.hi[d] + 1), h.ndim)
            if h.ndim == 1
                push!(out, [(lo[1], 0.0), (lo[1], 1.0)], [(hi[1], 0.0), (hi[1], 1.0)])
                continue
            end
            if h.ndim == 3
                isnothing(sd) && throw(ArgumentError("3D outlines need a slice"))
                f.lo[sd] <= si <= f.hi[sd] || continue
                ax = Tuple(d for d in 1:3 if d != sd)
                lo = (lo[ax[1]], lo[ax[2]]); hi = (hi[ax[1]], hi[ax[2]])
            end
            a0, b0 = lo; a1, b1 = hi
            if h.ndim == 2 && h.coord_sys == 2
                if mode == :meridional
                    poly = vcat([rtheta_to_cartesian(a0, t) for t in range(b0, b1; length = 33)],
                                [rtheta_to_cartesian(a1, t) for t in range(b1, b0; length = 33)])
                    push!(poly, poly[1])
                    push!(out, poly)
                    continue
                end
                b0, b1 = rad2deg(b0), rad2deg(b1)
            end
            push!(out, [(a0, b0), (a1, b0), (a1, b1), (a0, b1), (a0, b0)])
        end
    end
    return out
end

# ============================================================================
# Loading the data of a set of panels (no Makie: safe on a background task)
# ============================================================================

# Level at which a plot is drawn: `:auto` picks cells of about one output pixel
function _plot_level(h, level, slice, npixels, allow_amr)
    level === :auto || return _resolve_level(h, level, allow_amr)
    isnothing(allow_amr) || return _resolve_level(h, :finest, allow_amr)
    h.ndim == 1 && return h.finest_level
    sd = isnothing(slice) ? 0 : _axis_index(h, slice[1])
    axes = [d for d in 1:h.ndim if d != sd]
    length(axes) == 1 && return h.finest_level          # a line through a 2D file
    return auto_level(h, npixels; axes)
end

# Panels that share a level, slice and resolution are loaded together
_panel_key(s, level, slice, npixels) = (get(s, :level, level), get(s, :slice, slice), get(s, :npixels, npixels))

"""
    _load_panels(h, specs; level, slice, npixels, allow_amr, strict)
        -> (readable, Dict(key => (level, data)))

Read everything the panels in `specs` need, one `load_variables` call per
distinct (level, slice, npixels). Missing variables are reported (or raise
with `strict`) and left out of `readable`.
"""
function _load_panels(h, specs; level = :auto, slice = nothing, npixels::Integer = 1000,
                      allow_amr = nothing, strict::Bool = false)
    vars = unique(String[s.var for s in specs])
    readable = Set(filter(v -> _available(h.var_names, v), vars))
    for v in setdiff(vars, readable)
        msg = "Variable '$v' not found in $(h.path)"
        strict ? error(msg) : @error(msg)
    end
    loaded = Dict{Any,Any}()
    for s in specs
        s.var in readable || continue
        k = _panel_key(s, level, slice, npixels)
        haskey(loaded, k) && continue
        lev = _plot_level(h, k[1], k[2], k[3], allow_amr)
        names_k = unique(String[t.var for t in specs if _panel_key(t, level, slice, npixels) == k && t.var in readable])
        loaded[k] = (lev, load_variables(h, names_k; level = lev, slice = k[2]))
    end
    return readable, loaded
end
