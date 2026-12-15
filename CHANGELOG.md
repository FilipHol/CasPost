# Changelog

## 0.5

New output; images in the default format are unchanged.

- **File formats:** `format = :pdf`, `:svg`, `:eps`, `:jpg`, `:tiff`, `:pgf` (pgfplots `.tex` with LaTeX labels) besides `:png`, or several at once. Vector formats embed the heatmap as one bitmap (`rasterize`), never one polygon per cell.
- **Bare heatmaps:** `raw_image = :cells` writes one pixel (or `cell_px` × `cell_px`) per cell with the figure's colours, no decorations; `cell_image` returns the same as a matrix. `nan_color` sets the colour of empty cells in figures and images.
- **Movies:** `plot_series(...; movie = :mp4 | :gif, fps)` writes one movie per panel from the rendered frames.
- **SEDONA export:** `export_to_sedona` writes 1D spherical, 2D cylindrical and 3D Cartesian SEDONA models (HDF5) with a required `time_offset`, composition from the species densities, the Ni56 decay chain, mirroring of half-plane models and a homology check. HDF5.jl is an optional dependency, loaded only for this (a package extension, like CairoMakie).
- **Fixed:** the time in file names. With `time_unit = "s"` and `time_digits > 0` it appeared twice (`density_sec0000000000_0.00013_…`, now `density_sec0000000000.00013_…`); `time_unit = "d"` ignored `time_digits` (every frame of the first day was `day0000`, now e.g. `day0000.25`); negative times were padded inside the number (`00000000-5`, now `-0000000005`). Names with the default `time_digits = 0` are unchanged, apart from negative times; `"yr"` names with `time_digits > 0` get one more leading zero, so every unit pads the integer part to the same width.
- **Fixed:** plots of mass fractions (`X(He4)`, `X(Ni56)`, …) failed while building the colour-bar label.
- **Documentation:** a manual in `docs/` (reading, plotting with every keyword, exporting, speed, a setup guide for Julia and MetaCentrum), runnable examples with demo data in `examples/` (including a MetaCentrum batch job), MIT license. The `process_frame` docstring now lists all keywords (`level`, `npixels`, `show_grids`, `slice`, `native`, …).

## 0.4

Faster drawing; every image is pixel-identical to 0.3 except the fixes below.

- **`plot_series` reuses figures:** each panel keeps its figure from one plotfile to the next and only swaps the data and the time label (a new figure is built when the grid, colour range or labels change). Single-threaded, a 40-plotfile batch takes about 104 s instead of the 194 s of calling `process_frame` panel by panel.
- **Own PNG writer** (`src/png.jl`, using the zlib that ships with Julia, no new package): RGB instead of RGBA, a cheaper row filter and zlib level 1. Writing an image takes about a third of the time it took through FileIO/PNGFiles; the pixels and the colour metadata (sRGB, gAMA, cHRM, pHYs chunks) are the same, files are about 10 % larger.
- **Less memory churn:** values are handed to Makie as Float32 (Makie converted them anyway) and the input data is no longer copied per panel. Garbage collection, which pauses every thread, has less to do.
- **Threads:** with `-t auto`, `plot_series` lets each panel move on to the next plotfile as soon as its own image is done instead of waiting for the slowest panel; at most two plotfiles are drawn at once.
- **Fixed:** heatmaps of domains far from zero relative to the cell size (e.g. `region` r ∈ [0.9, 1.0] with 2048 cells) fell into CairoMakie's per-cell polygon drawing, tens of times slower; they are now drawn as one bitmap like every other heatmap.
- **Fixed:** a line plot of a constant field with `scale_func = log10` failed (no range for the log axis); `native = true` r–θ plots used equal scales for cm and degrees and came out hundreds of thousands of pixels tall; they now get a square axis.
- New dependency: `Zlib_jll` (a Julia standard library).

## 0.3

- **All Castro geometries:** 1D, 2D and 3D; Cartesian, cylindrical and spherical (including 2D r–θ). Exact cell volumes for each.
- **AMR:** uniform grids at any level (default: finest, with a memory limit), `load_patches`, `leaf_mask`, `integrate`; refinement ratios per direction. `allow_amr` is deprecated.
- **Regions and slices** read only the data they need.
- **Plotting:** 1D line plots, r–θ runs in the meridional plane, 3D slices, automatic level choice for AMR, `show_grids`. `plot_series` draws a whole run, reading the next plotfile while the current one is drawn.
- **Startup:** the plotting extension precompiles its drawing code, so the first frame of a session takes about 1 s instead of about 11 s (figures unchanged). This needs PrecompileTools 1.3 or newer on Julia 1.12; CasPost warns if an older one is installed. Reading allocates less and uses all threads Julia is started with; with several threads `plot_frames` and `plot_series` also draw panels in parallel (`parallel = false` to turn it off).
- **SIROCCO export** rebuilt from SIROCCO's import code, and now also writes polar (r–θ) and 1D spherical models. Changes to cylindrical output: velocities are written at cell corners (they were cell-centre values at corner positions, half a cell off); guard cells are appended outside the model instead of masking real cells at the axis and mid-plane; z < 0 is cropped by default; the temperature column is labelled `t_e`, which is how SIROCCO reads it. The keywords `guard_r_in`, `guard_r_out`, `guard_z_lo`, `guard_z_hi` and `use_symmetry` are replaced by `guard_layers`, `mask_axis`, `mask_midplane` and `symmetry`; `velocity_at = :center` and `symmetry = :mask` reproduce the old layout.
- **`export_to_dat`** writes N-dimensional grids and, with `leaf = true`, each AMR leaf cell once.

## 0.2

- The reader parses each plotfile once and reads only the requested variables (it used to read all components for every variable), and validates the format.
- `load_variables` loads several variables in one pass; `plot_frames` draws several panels from one read.
- SIROCCO export: fixed rows with j ≥ 1000 being written as one merged number, fixed the symmetry mask hiding the first row above z = 0, fixed coordinates when the grid is not divisible by `factor`; downsampling conserves momentum and He4 mass as well as mass.
- Heatmaps place cells between their true edges, labels with species and units are no longer garbled, and times print as "4 d" instead of "4.0 d".
- Plotting moved to a CairoMakie package extension, so `using CasPost` loads in under a second.
