# Exporting

[← Manual](README.md)

```julia
using CasPost

# Whitespace-separated table: coordinates (r z, x y z, r theta, …) then one column per variable
export_to_dat("plt00100", "plt00100.dat"; variables = ["density", "Temp", "magvel"])

# AMR: every leaf cell once at its own resolution, with level and cell-size columns
export_to_dat("plt_amr", "leaf.dat"; variables = ["density"], leaf = true)

# SIROCCO imported model (geometry follows the plotfile)
export_to_sirocco("plt00100", "model.txt"; factor = 2, he4_cutoff = 0.5)

# SEDONA input model (HDF5), needs HDF5.jl
using HDF5
export_to_sedona("plt00100", "model.h5"; time_offset = 2.6e5, factor = 4)
```

## ASCII table

`export_to_dat(plotfile, output; variables = nothing, level = :finest, region = nothing, leaf = false)`

One row per cell: the cell-centre coordinates (one column per dimension, named after the geometry) and one column per variable. `variables = nothing` exports every stored variable; derived variables (`magvel`, `X(He4)`, …) can be listed too. Variables that cannot be read are written as NaN columns with a warning. The file starts with `# npoints = N` and `#` lines with the plotfile, time, grid and geometry, then the column names.

With `leaf = true`, every leaf cell of every AMR level is written once at its own resolution, with extra columns `level` and the cell size along each axis (`dr`, `dz`, …): exact and compact, without repeated coarse data.

## Downsampling

The model exporters merge `factor` × `factor` cells (`factor = 2`, or one integer per axis, e.g. `(2, 4)`) and conserve the physical totals:

- density (and radiation energy) volume-weighted with exact cell volumes, which conserves mass;
- velocities, temperature and mass fractions mass-weighted, which conserves momentum, thermal content and the mass of each species.

The grid must be divisible by `factor`; `trim = true` drops the last cells otherwise. AMR plotfiles are first composited to a uniform grid at `level` (default `:finest`). `coarsen(field, factor, weight)` does the same for your own arrays.

## SIROCCO

`export_to_sirocco(plotfile, output; kwargs...)` writes an imported wind model for [SIROCCO](https://github.com/sirocco-rt/sirocco):

| Castro plotfile | SIROCCO `Wind.coord_system` | Columns |
|---|---|---|
| 2D cylindrical r–z | `cylindrical` | `i j inwind x z v_x v_y v_z rho t_e` |
| 2D spherical r–θ | `polar` | `i j inwind r theta v_x v_y v_z rho t_e` (θ in degrees) |
| 1D spherical | `spherical` | `i inwind r v_r rho t_e` |

The file follows the conventions of SIROCCO's import readers (`source/import_*.c`):

- **Positions and velocities at cell corners**, density and temperature at cell centres. Velocities are interpolated to the corners from the surrounding cells (volume-weighted) and, in polar geometry, projected onto Cartesian axes.
- **Guard cells outside the model:** `guard_layers = 2` rows and columns are appended beyond the outer edges (`inwind = -1`, zero density); no real cells are masked at the axis or the mid-plane. Spherical models get SIROCCO's one inner and two outer guard cells.
- **One hemisphere:** SIROCCO uses only z ≥ 0 (cylindrical) and θ ≤ 90° (polar), so by default (`symmetry = :crop`) the grid starts at the mid-plane. `:mask` keeps the other half with `inwind = -1`; `:none` keeps it in the wind.
- **Temperature:** the gas temperature is written as `t_e` (SIROCCO sets `t_r = 1.1 t_e`), floored at `T_floor = 10` K; `t_r = :rad` adds a `t_r` column from the radiation field.
- **Excluding cells:** `he4_cutoff` (with `cutoff_species = "He4"`) excludes cells whose mass fraction exceeds it, e.g. supernova ejecta; `mask_axis` and `mask_midplane` exclude that many real cells next to the axis or mid-plane.
- `velocity_at = :center` writes cell-centre velocities at the corner positions (the CasPost 0.2 layout).

The function logs a summary and the matching parameter-file (`.pf`) lines (`verbose = false` turns it off) and returns a named tuple describing the grid.

## SEDONA

`export_to_sedona(plotfile, output; time_offset, kwargs...)` writes an input model for the Monte Carlo radiative-transfer code [SEDONA](https://github.com/dnkasen/pubsed). It needs HDF5.jl (`import Pkg; Pkg.add("HDF5")` once, then `using HDF5`).

| Castro plotfile | SEDONA `grid_type` | Datasets |
|---|---|---|
| 1D spherical | `grid_1D_sphere` | `time r_min r_out rho temp v erad comp Z A` |
| 2D cylindrical r–z | `grid_2D_cyln` | `time dr rmin rho temp vx vz erad comp Z A` (`vx` = v_r) |
| 3D Cartesian | `grid_3D_cart` | `time dr rmin rho temp vx vy vz erad comp Z A` |

The layout follows SEDONA's grid readers (`src/grid/grid_*.cpp`); units are Castro's CGS. Other geometries (2D r–θ, 2D Cartesian) raise an error.

- **Time since explosion (`time_offset`, required).** SEDONA's model time drives radioactive decay and the homologous expansion. Castro's t = 0 need not be the explosion (for example it may be shock breakout), so you give the seconds from the explosion to the plotfile's t = 0; the model time is `plotfile time + time_offset`. SEDONA decays the composition from the explosion to that time itself, so the plotfile's undecayed Ni56 is what it expects.
- **Homology check.** The summary reports how far the velocities are from v = x/t (mass-weighted median and 90th percentile of |v − x/t| / (x/t)) and the homologous age, the mass-weighted median of |x| / |v|. With `hydro_module = "homologous"` SEDONA replaces the velocities by x/t, so these numbers show what that changes; the age suggests a `time_offset`.
- **Composition.** Every `rho_<El><A>` variable becomes an isotope with X = ρᵢ/ρ (`rho_p` is H1); `species = ["Ni56", "He4", …]` selects some. Free neutrons (`rho_n`) and unselected species are dropped and X is renormalised to 1; the largest dropped fractions are reported. If Ni56 is present, Co56 and Fe56 are added (X = 0 if absent), since SEDONA follows the decay chain only through species in the model (`decay_products = false` turns this off). `nuclide("rho_Ni56") == (28, 56)`.
- **Radiation energy density** `erad` is Castro's `rad` when present, otherwise a T⁴.
- **Mirroring.** A cylindrical domain starting at z = 0 is mirrored to z < 0 (v_z changes sign; `mirror_z = :auto`), since SEDONA has no reflecting mid-plane.
- **Downsampling** with `factor` and `trim` as [above](#downsampling).
- SEDONA reads a model as HDF5 only if its file name contains `.h5`; CasPost appends it if missing.

The summary ends with the lines for SEDONA's parameter file:

```lua
grid_type    = "grid_2D_cyln"
model_file   = "model.h5"
hydro_module = "homologous"
tstep_time_start = 0     -- 0 starts at the model time
```

`sedona_model(plotfile; time_offset, …)` returns the same model as Julia arrays without writing anything (no HDF5 needed). A 1024 × 2048 model with 20 species takes about 4 s to write (420 MB; 26 MB with `factor = 4`).

A test with SEDONA (pubsed, December 2026) read CasPost's 2D models with the total and per-isotope masses identical to CasPost's, and a radioactive luminosity matching the Ni56 → Co56 decay at the model time.
