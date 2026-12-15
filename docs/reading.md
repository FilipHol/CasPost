# Reading plotfiles

[← Manual](README.md)

A Castro plotfile is a directory (`plt00100/`) with a `Header` file and one `Level_<n>/` folder per AMR level holding the binary data. CasPost reads it directly: only the variables, levels and boxes you ask for are read from disk.

## Supported plotfiles

| Dimension | Cartesian (`coord_sys = 0`) | Cylindrical (`coord_sys = 1`) | Spherical (`coord_sys = 2`) |
|---|---|---|---|
| 1D | x | r | r |
| 2D | (x, y) | (r, z) | (r, θ), θ from the +z axis in radians |
| 3D | (x, y, z) | – | – |

- Any number of AMR levels, with any refinement ratio between levels (also different per direction).
- Cell-centred data, as Castro writes it; 64-bit or 32-bit floats, either byte order.
- Checkpoints (`chk*`), plotfiles with missing level data and truncated files raise a clear error.

The test suite checks every refinement level of real Castro plotfiles bit for bit against independently computed reference arrays.

## The header

```julia
using CasPost
h = read_header("plt00100")
```

`read_header` parses the plotfile's metadata once; every function below also accepts the header instead of the path, which saves parsing it again.

| Field / function | Meaning |
|---|---|
| `h.var_names` | stored variables |
| `h.ndim`, `h.coord_sys` | dimension; 0 Cartesian, 1 cylindrical, 2 spherical |
| `h.time` | simulation time [s] |
| `h.finest_level` | 0 for a plotfile without refinement |
| `h.prob_lo`, `h.prob_hi` | physical corners of the domain [cm] (θ in radians) |
| `h.levels[l+1]` | level `l`: cell size `dx`, boxes `fabs`, refinement `ratio` |
| `grid_size(h; level = 0)` | cells per direction of the whole domain at a level |
| `domain_limits(h)` | `((lo, hi), …)` per axis |
| `axis_names(h)` | e.g. `("r", "z")` or `("r", "θ")` |
| `list_variables(path; derived = true)` | stored variables plus those CasPost can compute |

## Loading variables

```julia
d = load_variables(h, ["density", "Temp", "velocity_magnitude", "X(He4)"])
ρ = d["density"]          # Array{Float64,N}, first index along the first axis (r in cylindrical)
```

`load_variables(path, names; kwargs...)` returns a `Dict` of arrays on a uniform grid, reading each stored component once even when several requested variables need it.

| Keyword | Default | Meaning |
|---|---|---|
| `level` | `:finest` | resolution of the result: `:finest` or a level number (see [AMR](#amr-plotfiles)) |
| `region` | `nothing` | physical bounds per axis, `((rlo, rhi), (zlo, zhi))`; `nothing` for a whole axis, e.g. `((0.0, 1e15), nothing)` |
| `slice` | `nothing` | a plane or line through the domain, `(axis, position)`, e.g. `(:z, 0.0)`; the result has one dimension fewer |
| `max_bytes` | 2 GiB | refuse requests that would need more memory, with a suggestion (coarser `level`, `region` or `slice`) |

`region` and `slice` read only the boxes that intersect them; a slice normal to the last axis reads only the planes it needs. The axis in `slice` is one of the plotfile's axis names (`axis_names(h)`, e.g. `:r`, `:z`, `:θ`), or `:x`, `:y`, `:z` for the first, second and third axis in any geometry.

For one variable, `load_variable_data` also returns the physical limits of each axis and the time:

```julia
data, (rmin, rmax), (zmin, zmax), t = load_variable_data("plt00100", "density")   # 2D
data, (rmin, rmax), t = load_variable_data("plt_1d", "density")                      # 1D
```

### Derived variables

Computed when they are not stored in the plotfile:

| Name | Computed from |
|---|---|
| `magvel`, `velocity_magnitude` | `x/y/z_velocity` |
| `x_velocity`, `y_velocity`, `z_velocity` | `xmom`, `ymom`, `zmom` divided by `density` |
| `kineng` | `density` and the velocities |
| `T_rad` | `rad`, as (E_r / a)^¼ |
| `X(spec)`, e.g. `X(He4)` | `rho_spec / density` |

Vector components follow the geometry: `x/y/z_velocity` are (v_r, v_z, v_φ) in cylindrical r–z and (v_r, v_θ, v_φ) in spherical r–θ.

## Coordinates and cell volumes

```julia
r, z = cell_centers(h)          # vectors, one per axis; also cell_edges(h)
V = cell_volumes(h)             # exact volumes [cm³], same shape as the data
M = sum(d["density"] .* V)      # total mass
```

All three take `level` (default 0; use the same level as the data). Volumes are exact for each geometry: π(r₊² − r₋²)Δz in cylindrical r–z, 2π/3 (r₊³ − r₋³)(cos θ₋ − cos θ₊) in spherical r–θ, 4π/3 (r₊³ − r₋³) in 1D spherical; Cartesian 2D volumes are per unit length of the missing dimension. `volume_factors(h)` gives the per-axis factors whose product they are.

## AMR plotfiles

Castro averages finer data down onto coarser levels before writing, so every level is a consistent, conservative picture of the whole domain at its own resolution. CasPost builds on that:

```julia
h = read_header("plt_amr")

d  = load_variables(h, ["density"])              # uniform grid at the finest level
d1 = load_variables(h, ["density"]; level = 1)   # … or at level 1
d0 = load_variables(h, ["density"]; level = 0)   # … or level 0 only (cheapest)

patches = load_patches(h, ["density", "Temp"]; level = 2)   # native boxes: (level, lo, hi, data)

M  = integrate(h, "density")                     # total mass [g], each region once at its finest level
E  = integrate(h, "rho_E")                       # total energy [erg]
mT = integrate(h, "Temp"; weight = :mass)        # ∫ρT dV; divide by M for the mass-weighted mean
leaf_mask(h, 1)                                  # level-1 cells not refined further
```

- On a uniform grid at a level, each cell takes its value from the finest level that covers it at or below that level; coarse cells are repeated over the finer cells they contain.
- A finest-level grid can be large: a 4096 × 8192 grid is 268 MB per variable. `load_variables` estimates the size first and stops above `max_bytes`.
- `integrate` with `weight = :volume` (default) accepts conserved densities only (`density`, `rho_*`, `rho_E`, `rho_e`, `rad`, momenta). Quantities such as `Temp` or `pressure` on coarse levels are not averages of the finer values, so they need `weight = :mass`.
- `load_patches(path, names; level, region)` gives the stored boxes of one level without resampling; `lo`/`hi` are 0-based cell indices in that level's index space.
- `allow_amr = true` from CasPost 0.2 still works and means `level = 0`; it is deprecated.

## Several plotfiles

Read the headers once and loop; for example the total mass against time for a run:

```julia
files = filter(p -> isfile(joinpath(p, "Header")), joinpath.("run", readdir("run")))
t = Float64[]; M = Float64[]
for f in files
    h = read_header(f)
    push!(t, h.time); push!(M, integrate(h, "density"))
end
```

With `julia -t auto`, each plotfile's data files are read in parallel.
