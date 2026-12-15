# Plotting

[← Manual](README.md)

Plotting uses [CairoMakie](https://docs.makie.org/stable/explanations/backends/cairomakie), which CasPost loads only when you plot, so scripts that only read or convert data start in a fraction of a second. CairoMakie needs no display, so the same scripts run on a laptop, a remote server or in a batch job.

```julia
using CasPost, CairoMakie
```

## Three entry points

```julia
# One panel of one plotfile
process_frame("plt00100", "plt00100", "out", "density";
              scale_func = log10, cmin = 1e-16, cmax = 1e-8, time_unit = "d")

# Several panels from one plotfile, reading it once
plot_frames("plt00100", "out", [
    (var = "density",            scale_func = log10, cmin = 1e-16, cmax = 1e-8),
    (var = "Temp",               scale_func = log10, cmin = 1e2,   cmax = 2e4),
    (var = "velocity_magnitude",                     cmin = 0.0,   cmax = 8e8),
]; cmap = :inferno, time_unit = "d", mirror_r = true)

# The same panels for every plotfile of a run (the fastest way to draw a run)
files = filter(p -> isfile(joinpath(p, "Header")), joinpath.("run", readdir("run")))
plot_series(files, "frames", [
    (var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
    (var = "velocity_magnitude",          cmin = 0.0,   cmax = 8e8),
]; cmap = :jet, time_unit = "d", movie = :mp4)
```

- `process_frame(plotfile, name, out_dir, variable; keywords...)` draws one panel and returns the Makie `Figure` (or `nothing` if it failed). `name` goes into the file name.
- `plot_frames(plotfile, out_dir, specs; keywords...)` draws one panel per entry of `specs`. Each entry is a named tuple with `var` and any keywords for that panel; the keywords after `;` are defaults for all panels. A panel may also set its own `filename`.
- `plot_series(files, out_dir, specs; keywords...)` does what `plot_frames` does for every plotfile in `files`, named after each plotfile's folder. Each panel keeps its figure from one plotfile to the next and only swaps the data and time label (about twice as fast as a new figure), and the next plotfile is read while the current one is drawn. Fixed colour ranges (`cmin`, `cmax`) keep frames comparable and allow the reuse. It returns, per plotfile, whether each panel was written.

Output files are named `<variable>_<time>_<name>.<ext>`, e.g. `density_day0037_plt00100.png`. The time part sorts in time order: `day` + 4 digits for `time_unit = "d"`, `sec` + 10 digits for `"s"`, `yr` + 8 digits for `"yr"`, with `time_digits` decimals if set (e.g. `day0000.25`) and a leading `-` for negative times. Slices add the plane, e.g. `_z0`.

## What gets drawn

| Plotfile | Plot |
|---|---|
| 1D | line plot (log y-axis with `scale_func = log10`) |
| 2D Cartesian, cylindrical r–z | heatmap |
| 2D spherical r–θ | heatmap in the meridional (R, z) plane; `native = true` draws the (r, θ) grid |
| 3D | heatmap of a plane: `slice = (:z, 0.0)` is required |
| 2D with `slice = (:z, 0.0)` | line plot along the remaining axis |

## Keywords

All three functions take these keywords; in `plot_frames` and `plot_series` they can also be set per panel.

**Colours and scale**

| Keyword | Default | Meaning |
|---|---|---|
| `cmin`, `cmax` | data range | colour limits (y-axis limits for line plots) |
| `scale_func` | `identity` | `log10` for a logarithmic colour scale (non-positive values become blank); other functions are passed to Makie as `colorscale` |
| `cmap` | `:inferno` | any [Makie colour map](https://docs.makie.org/stable/explanations/colors), e.g. `:jet`, `:viridis`, `:plasma`, `:RdBu` |
| `nan_color` | `:white` | colour of NaN cells (and non-positive values on log scales); `:transparent` for transparent pixels |
| `cb_label` | automatic | colour-bar label instead of the generated one (e.g. `log₁₀ ρ (g cm⁻³)`) |
| `color` | `:black` | line colour of line plots |

**Axes, time and text**

| Keyword | Default | Meaning |
|---|---|---|
| `coord_unit` | `"cm"` | axis unit: `"cm"`, `"m"`, `"km"`, `"au"`, `"pc"` |
| `x_name`, `y_name` | from the geometry | axis names, e.g. `"R"` |
| `time_unit` | `"d"` | time label and file name in `"s"`, `"d"` or `"yr"` |
| `time_digits` | `0` | decimals of the time |
| `start_day_offset` | `0` | days added to the simulation time (e.g. the time from the explosion to the simulation's t = 0) |
| `font` | `"Times New Roman"` | font of all text |

**Domain**

| Keyword | Default | Meaning |
|---|---|---|
| `crop_z_zero` | `true` | show only z ≥ 0 (cylindrical r–z and r–θ) |
| `mirror_r` | `false` | reflect the data across the axis (r → −r), for a full picture of an axisymmetric run |
| `slice` | `nothing` | `(axis, position)`: required for 3D (a heatmap of the plane); in 2D a line plot |
| `native` | `false` | r–θ data on its own (r, θ) grid instead of the meridional plane |
| `level` | `:auto` | AMR level to draw: `:auto` takes the coarsest level with about one cell per pixel (`npixels = 1000` across), so a figure never builds a finer grid than it can show; or a level number, or `:finest` |
| `show_grids` | `false` | outline the refined AMR boxes (arcs in r–θ plots); `grid_color = :white` |
| `data` | `nothing` | a pre-loaded array to draw instead of reading the plotfile |

**Output**

| Keyword | Default | Meaning |
|---|---|---|
| `format` | `:png` | file format, or several: `format = [:png, :pdf]`; see [file formats](#file-formats) |
| `px_per_unit` | `2` | resolution of raster formats (2 ≈ 192 dpi) |
| `pt_per_unit` | Makie's | size of vector formats |
| `rasterize` | `4` | resolution of the heatmap image inside PDF/SVG/EPS |
| `jpg_quality` | `90` | JPEG quality |
| `raw_image` | `false` | `:cells`: the heatmap alone, one pixel per cell; `true`: the plot area without axes at 1200 px (`_RAW.png`) |
| `cell_px` | `1` | with `raw_image = :cells`, pixels per cell side |

**Batch behaviour**

| Keyword | Default | Meaning |
|---|---|---|
| `strict` | `false` | `true` stops at the first error; by default a failed panel is logged and the rest continue |
| `parallel` | `true` with several threads | `plot_frames` / `plot_series`: draw panels in parallel (images are identical to sequential drawing) |
| `movie`, `fps` | `nothing`, `10` | `plot_series` only: `:mp4` or `:gif`, see [movies](#movies) |

In the Julia REPL, `?process_frame` shows the same list.

## File formats

`format` works in all three functions, for heatmaps and line plots. With several formats the figure is built once and saved in each.

| `format` | File | Notes |
|---|---|---|
| `:png` | `.png` | default |
| `:pdf`, `:svg`, `:eps` (`:ps`) | `.pdf`, `.svg`, `.eps` | axes, text and grid outlines as vectors; the heatmap is embedded as one bitmap (`rasterize`), never one polygon per cell, so files stay small |
| `:jpg` (`:jpeg`) | `.jpg` | JPEG blurs sharp colour-map edges; prefer PNG for data |
| `:tiff` (`:tif`) | `.tiff` | uncompressed, for journals that ask for TIFF |
| `:pgf` (`:tex`) | `.tex` + `_CELLS.png` | a pgfplots figure for LaTeX, below |

### LaTeX (pgfplots)

`format = :pgf` writes a `tikzpicture` that shows the cell-exact image (`<name>_CELLS.png`) inside a pgfplots axis, with LaTeX labels (`$\log_{10}\rho$ (g cm$^{-3}$)`, `$r$ ($10^{15}$ cm)`), a colour bar with the same colour map and range, the time label and AMR outlines. Line plots become an `\addplot table` with the data inline. Fonts and sizes then follow your document:

```latex
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
...
\begin{figure}
  \centering
  \pgfplotsset{width=0.45\textwidth}
  \input{figures/density_day0037_plt00100.tex}
\end{figure}
```

The image path inside the `.tex` is relative to the main document: keep the image next to it, or add `\graphicspath{{figures/}}`.

## Bare heatmap images

`raw_image = :cells` writes only the heatmap: one pixel per cell (`cell_px = 3` for 3 × 3 pixels), with the colours of the figure, no axes or colour bar, as `<name>_CELLS.png` (or `.tiff`). It is fast, because no figure is drawn, and exact: nothing is resampled between cells and pixels. `mirror_r`, `crop_z_zero`, AMR levels and r–θ pixelisation apply as in figures; grid outlines are not drawn. `nan_color = :transparent` makes empty cells transparent, for overlays.

`cell_image(data; cmin, cmax, cmap, scale_func, nan_color, cell_px)` returns the same colours as an image matrix for your own scripts.

## Movies

```julia
plot_series(files, "frames", specs; movie = :mp4, fps = 10)   # or movie = :gif
```

writes one movie per panel next to the frames, `<variable>_<first plotfile>-<last plotfile>.mp4`, from the images already rendered (no second drawing; also with `raw_image = :cells`). ffmpeg comes with CairoMakie, there is nothing to install. MP4 uses H.264 (plays everywhere); GIF uses one palette per movie.

## Errors

A panel that fails (a missing variable, no positive values on a log scale, …) is logged with the reason and skipped, so a long batch keeps going; pass `strict = true` while you set up a script to stop at the first error with the full message. Without `using CairoMakie`, the plotting functions say that it is missing.

## Your own figures

`process_frame` returns the Makie `Figure`, which you can change and save again (`save("my.png", fig)`). To build figures from scratch, load the data with `load_variables` and the coordinates with `cell_edges`, and use Makie directly, e.g. `heatmap(r_edges, z_edges, log10.(ρ))`. See the [Makie documentation](https://docs.makie.org).
