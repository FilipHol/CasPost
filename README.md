# CasPost.jl

Post-processing for [Castro](https://github.com/AMReX-Astro/Castro) / AMReX plotfiles in Julia, in every Castro dimension and coordinate system, with adaptive mesh refinement:

- a **direct binary reader** that loads variables straight into Julia arrays, reading only the bytes of the variables and regions you ask for, tested bit for bit against reference arrays of real Castro output;
- **AMR support**: uniform grids at any level, native per-level data, and exact conserved totals over the finest data available;
- **derived variables** (velocity magnitude, mass fractions, radiation temperature, …) computed when they were not saved;
- **plots** with physical labels and units: heatmaps, spherical r–θ runs in the meridional plane, 3D slices, line plots, AMR grid outlines; as PNG, PDF, SVG, EPS, JPEG, TIFF or pgfplots for LaTeX, as bare cell-exact images, and as MP4/GIF movies of a run;
- **converters** to ASCII tables and to input models of the radiative-transfer codes [SIROCCO](https://github.com/sirocco-rt/sirocco) and [SEDONA](https://github.com/dnkasen/pubsed), with conservative downsampling.

It draws a whole run in one Julia process and uses all cores with `julia -t auto` ([speed and memory](docs/performance.md)).

| Dimension | Cartesian | Cylindrical | Spherical |
|---|---|---|---|
| 1D | x | r | r |
| 2D | (x, y) | (r, z) | (r, θ) |
| 3D | (x, y, z) | – | – |

## Installation

CasPost needs Julia 1.10 or newer ([installing Julia](docs/setup-guide.md#1-install-julia)).

```julia
import Pkg
Pkg.add(url = "https://github.com/FilipHol/CasPost")
Pkg.add("CairoMakie")     # for plots
Pkg.add("HDF5")           # only for SEDONA models
```

## Example

```julia
using CasPost, CairoMakie

h = read_header("plt00100")
d = load_variables(h, ["density", "Temp", "X(He4)"])     # Dict of Julia arrays
M = integrate(h, "density")                              # total mass [g]

# figures of three variables
plot_frames("plt00100", "figures", [
    (var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8),
    (var = "Temp",    scale_func = log10, cmin = 1e2,   cmax = 2e4),
    (var = "velocity_magnitude",          cmin = 0.0,   cmax = 8e8),
]; cmap = :inferno, time_unit = "d", mirror_r = true)

# every plotfile of a run, plus a movie per panel
files = filter(p -> isfile(joinpath(p, "Header")), joinpath.("run", readdir("run")))
plot_series(files, "frames", [(var = "density", scale_func = log10, cmin = 1e-16, cmax = 1e-8)];
            time_unit = "d", movie = :mp4)

# a SEDONA model
using HDF5
export_to_sedona("plt00100", "model.h5"; time_offset = 2.6e5, factor = 4)
```

## Documentation

- **[Manual](docs/README.md)**: [getting started](docs/getting-started.md), [reading](docs/reading.md), [plotting](docs/plotting.md), [exporting](docs/exporting.md), [speed and memory](docs/performance.md).
- **[Setup guide](docs/setup-guide.md)**: installing Julia and CasPost from scratch, and running CasPost on [MetaCentrum](https://docs.metacentrum.cz).
- **[Examples](examples)**: runnable scripts with demo data, and a MetaCentrum batch job.
- **[Changelog](CHANGELOG.md)**.
- In Julia: `?load_variables`, `?process_frame`, …

## License

[MIT](LICENSE).

CasPost is an independent project. It is not affiliated with or endorsed by the Castro/AMReX developers, Lawrence Berkeley National Laboratory, the University of California or the U.S. Department of Energy.
