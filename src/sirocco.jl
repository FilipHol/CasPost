# ============================================================================
# SIROCCO imported-model export (cylindrical, polar r–θ, spherical)
#
# File conventions taken from SIROCCO's import readers
# (source/import_cylindrical.c, import_rtheta.c, import_spherical.c):
#   * positions and velocities are given at cell CORNERS (inner edges);
#     density and temperatures are cell-centred;
#   * one temperature column is read as t_e (t_r = 1.1 t_e); two are t_e, t_r;
#   * rows are i-outer, j-inner and the grid must be complete;
#   * 2D grids need corner points beyond the last wind cell, so guard layers are
#     appended OUTSIDE the domain (inwind = -1, zero density); no guard cells
#     are needed at the axis or the mid-plane;
#   * cylindrical lookups use |z|, polar cell centres are capped at 90°, so only
#     one hemisphere is used;
#   * spherical: `i inwind r v_r rho …`, SIROCCO itself treats the first cell
#     and the last two cells as guards (and ignores the inwind column).
# ============================================================================

"""
    export_to_sirocco(plotfile_path, output_file; kwargs...) -> NamedTuple

Write a SIROCCO imported wind model. The geometry follows the plotfile:

| Castro plotfile | SIROCCO `Wind.coord_system` | columns |
|---|---|---|
| 2D cylindrical r–z | `cylindrical` | `i j inwind x z v_x v_y v_z rho t_e [t_r]` |
| 2D spherical r–θ | `polar` | `i j inwind r theta v_x v_y v_z rho t_e [t_r]` (θ in degrees) |
| 1D spherical | `spherical` | `i inwind r v_r rho t_e [t_r]` |

Positions and velocities are written at cell corners (inner edges), as SIROCCO
expects; velocities are interpolated to the corners from the surrounding
cells (volume-weighted) and, in polar geometry, projected onto Cartesian
axes. Density and temperature are cell values. Gas temperature is written as
`t_e` (SIROCCO then sets `t_r = 1.1 t_e`), floored at `T_floor`.

Downsampling (`factor > 1`, an integer or one per dimension) conserves mass
(density volume-weighted with exact cell volumes) and momentum, thermal
content and species mass (velocities, temperature and mass fractions
mass-weighted).

Keyword arguments
* `factor = 2`, `trim = false` – coarsening; with `trim = true` a grid that is
  not divisible drops its last cells and the domain shrinks to match.
* `T_floor = 10.0` – floor for `t_e` [K].
* `he4_cutoff = 1e50`, `cutoff_species = "He4"` – cells whose mass fraction of
  `cutoff_species` exceeds the cutoff are excluded (`inwind = -1`), e.g.
  ejecta. X ∈ [0, 1], so the default disables the cut. (SIROCCO ignores
  `inwind` in spherical models.)
* `symmetry = :crop` – the hemisphere SIROCCO does not use (z < 0 in
  cylindrical, θ > 90° in polar): `:crop` omits it so the grid starts at the
  mid-plane / ends at 90°; `:mask` writes it with `inwind = -1`; `:none` keeps
  it in the wind.
* `guard_layers = 2` – guard rows/columns appended beyond the outer edges of
  2D grids (spherical always gets SIROCCO's 1 inner + 2 outer guard cells).
* `mask_axis = 0`, `mask_midplane = 0` – number of real cells next to the
  symmetry axis / mid-plane to exclude anyway.
* `velocity_at = :corner` – `:center` writes cell-centre velocities at the
  corner positions instead (the CasPost 0.2 behaviour).
* `t_r = nothing` – `:rad` adds a `t_r` column with the radiation temperature
  (E_r / a)^¼ from the `rad` variable.
* `level = :finest`, `max_bytes` – as in [`load_variables`](@ref); AMR
  plotfiles are composited at `level` before coarsening.
* `verbose = true` – log a summary and the matching `.pf` lines.

Returns a NamedTuple describing the written grid and the cell counts.
"""
function export_to_sirocco(plotfile_path, output_file::AbstractString;
                           factor = 2,
                           T_floor::Real = 10.0,
                           he4_cutoff::Real = 1e50,
                           cutoff_species::AbstractString = "He4",
                           symmetry::Symbol = :crop,
                           use_symmetry = nothing,
                           guard_layers::Integer = 2,
                           mask_axis::Integer = 0,
                           mask_midplane::Integer = 0,
                           velocity_at::Symbol = :corner,
                           t_r = nothing,
                           trim::Bool = false,
                           level = :finest,
                           max_bytes::Real = DEFAULT_MAX_BYTES,
                           allow_amr = nothing,
                           verbose::Bool = true)
    if !isnothing(use_symmetry)
        Base.depwarn("`use_symmetry` is deprecated; use `symmetry = :crop | :mask | :none`.", :export_to_sirocco)
        symmetry = use_symmetry ? :mask : :none
    end
    symmetry in (:crop, :mask, :none) ||
        throw(ArgumentError("symmetry must be :crop, :mask or :none, got :$symmetry"))
    velocity_at in (:corner, :center) ||
        throw(ArgumentError("velocity_at must be :corner or :center, got :$velocity_at"))
    t_r in (nothing, :rad) || throw(ArgumentError("t_r must be nothing or :rad"))
    guard_layers >= 1 || throw(ArgumentError("guard_layers must be ≥ 1 (SIROCCO reads the corner beyond each wind cell)"))

    h = read_header(plotfile_path)
    geom = h.ndim == 2 && h.coord_sys == 1 ? :cylindrical :
           h.ndim == 2 && h.coord_sys == 2 ? :polar :
           h.ndim == 1 && h.coord_sys == 2 ? :spherical :
           error("SIROCCO imports 2D cylindrical, 2D polar (r–θ) or 1D spherical models; " *
                 "\"$(basename(h.path))\" is $(h.ndim)D with coord_sys = $(h.coord_sys)")
    lev = _resolve_level(h, level, allow_amr)
    m = _sirocco_model(h, lev, factor, trim, max_bytes, cutoff_species, t_r)
    opts = (; T_floor, he4_cutoff, symmetry, guard_layers, mask_axis, mask_midplane, velocity_at, t_r)
    res = geom == :cylindrical ? _write_sirocco_2d(h, m, output_file, opts, :cylindrical) :
          geom == :polar       ? _write_sirocco_2d(h, m, output_file, opts, :polar) :
                                 _write_sirocco_1d(h, m, output_file, opts)
    if verbose
        @info """SIROCCO export ($(res.geometry)): $output_file
          source         : $(h.path)  (t = $(@sprintf("%.6e", h.time)) s, level $lev of $(h.finest_level))
          model cells    : $(join(res.cells, " x "))  (factor $(join(m.factor, "x")), symmetry = :$symmetry)
          file grid      : $(join(res.grid, " x ")) incl. guard cells
          in wind        : $(res.n_active)
          excluded       : $(res.n_masked) masked, $(res.n_ejecta) with X($cutoff_species) > $he4_cutoff
          .pf lines      :
            Wind.coord_system  $(res.geometry)
            Wind.model2import  $output_file"""
    end
    return res
end

# Load, composite, trim and coarsen everything the writers need.
function _sirocco_model(h, lev, factor, trim, max_bytes, species, t_r)
    N = h.ndim
    has(v) = _available(h.var_names, v)
    for v in ("density", "Temp", "x_velocity")
        has(v) || error("Required variable '$v' not found in $(h.path)")
    end
    vel = filter(has, ["x_velocity", "y_velocity", "z_velocity"])
    xname = "rho_" * species
    names = ["density", "Temp", vel...]
    has(xname) && push!(names, xname)
    t_r === :rad && (has("rad") ? push!(names, "rad") : error("t_r = :rad needs the 'rad' variable"))
    d = load_variables(h, names; level = lev, max_bytes)

    f = factor isa Integer ? ntuple(_ -> Int(factor), N) : NTuple{N,Int}(Tuple(factor))
    all(f .>= 1) || throw(ArgumentError("factor must be ≥ 1"))
    n0 = size(d["density"])
    edges = collect(cell_edges(h; level = lev))
    V = cell_volumes(h; level = lev)
    if any(n0 .% f .!= 0)
        trim || throw(ArgumentError("grid $(join(n0, " x ")) is not divisible by factor $(join(f, " x ")); " *
                                    "choose another factor or pass trim = true"))
        n1 = n0 .- n0 .% f
        rng = ntuple(dd -> 1:n1[dd], N)
        for k in keys(d)
            d[k] = d[k][rng...]
        end
        V = V[rng...]
        edges = [edges[dd][1:n1[dd]+1] for dd in 1:N]
        @warn "Trimmed grid to $(join(n1, " x ")); domain now ends at $(join((e[end] for e in edges), ", "))"
    end

    ρ = d["density"]
    Wm = ρ .* V
    ρc = coarsen(ρ, f, V)
    Vc = coarsen(V, f, ones(size(V))) .* prod(f)
    vc = Dict(v => coarsen(d[v], f, Wm) for v in vel)
    return (factor = f,
            edges = [e[1:f[dd]:end] for (dd, e) in enumerate(edges)],
            V = Vc, ρ = ρc, T = coarsen(d["Temp"], f, Wm),
            v = ntuple(k -> get(vc, ("x_velocity", "y_velocity", "z_velocity")[k], zeros(size(ρc))), 3),
            X = haskey(d, xname) ? coarsen(d[xname], f, V) ./ max.(ρc, 1e-300) : nothing,
            Tr = t_r === :rad ? (max.(coarsen(d["rad"], f, V), 0.0) ./ A_RAD) .^ 0.25 : nothing)
end

# Values at the n+1 corners per axis: volume-weighted mean of the adjacent cells.
function _to_corners(A::AbstractArray{<:Real,N}, W::AbstractArray{<:Real,N}) where {N}
    n = size(A)
    out = Array{Float64,N}(undef, n .+ 1)
    for K in CartesianIndices(out)
        num = 0.0; den = 0.0
        for J in CartesianIndices(ntuple(d -> max(K[d]-1, 1):min(K[d], n[d]), N))
            num += W[J] * A[J]; den += W[J]
        end
        out[K] = num / den
    end
    return out
end

const _SIROCCO_NDIM_MAX = 3000

function _write_sirocco_2d(h, m, file, o, geom)
    nr, nt = size(m.ρ)                     # second axis: z (cylindrical) or θ (polar)
    er, et = m.edges
    dr, dt = er[2] - er[1], et[2] - et[1]
    c2 = (et[1:end-1] .+ et[2:end]) ./ 2   # cell centres along the second axis
    mid = geom == :cylindrical ? 0.0 : π / 2
    upper(j) = geom == :cylindrical ? c2[j] > 0 : c2[j] < mid   # in the hemisphere SIROCCO uses

    # rows (second axis) to write
    rows = o.symmetry == :crop ? findall(upper, 1:nt) : collect(1:nt)
    isempty(rows) && error("symmetry = :crop leaves no cells (domain has no z > 0 / θ < 90°)")
    if o.symmetry == :crop
        edge = geom == :cylindrical ? et[rows[1]] : et[rows[end]+1]
        abs(edge - mid) > 1e-6 * abs(dt) &&
            @warn "the mid-plane is not a cell edge; the cropped grid ends at $edge"
    end
    if geom == :polar
        et[1] > 1e-12 && @warn "θ starts at $(rad2deg(et[1]))°, not at the pole; SIROCCO's grid will not cover θ < $(rad2deg(et[1]))°"
        o.symmetry == :none && any(!upper, 1:nt) &&
            @warn "symmetry = :none keeps θ > 90° in the wind, but SIROCCO caps polar cell centres at 90°"
    end
    # for polar + crop the kept rows are θ < 90° (lowest rows); for cylindrical + crop
    # they are z > 0. Rows are written in increasing coordinate order either way.
    G = o.guard_layers
    nrow = length(rows)
    ni, nj = nr + G, nrow + G
    (ni > _SIROCCO_NDIM_MAX || nj > _SIROCCO_NDIM_MAX) &&
        @warn "grid $ni x $nj exceeds SIROCCO's NDIM_MAX = $_SIROCCO_NDIM_MAX; use a larger factor"

    # corner velocities (on the full grid, so mid-plane corners see both sides)
    vcorner = o.velocity_at == :corner ? map(v -> _to_corners(v, m.V), m.v) : m.v
    # corner index along the second axis of written row jw (0-based), for corners and cells
    j0 = rows[1]                           # first written cell row (1-based)
    corner_j(jw) = min(j0 + jw, nt + 1)    # corner jw sits at edge index j0 + jw
    cell_j(jw) = min(j0 + jw, nt)

    nact = nmask = nej = 0
    open(file, "w") do io
        if geom == :cylindrical
            println(io, "    i     j inwind               x               z          v_x          v_y          v_z          rho          t_e", isnothing(o.t_r) ? "" : "          t_r")
        else
            println(io, "    i     j inwind               r           theta          v_x          v_y          v_z          rho          t_e", isnothing(o.t_r) ? "" : "          t_r")
        end
        for i in 0:ni-1, jw in 0:nj-1
            x1 = er[1] + i * dr                     # corner position (extends past the domain)
            x2 = et[j0] + jw * dt
            real = i < nr && jw < nrow
            ic, jc = min(i + 1, nr), (real ? rows[jw+1] : cell_j(jw))
            # velocity at this corner (or the cell value in :center mode)
            if o.velocity_at == :corner
                ki, kj = min(i + 1, nr + 1), corner_j(jw)
                vr, v2, vφ = vcorner[1][ki, kj], vcorner[2][ki, kj], vcorner[3][ki, kj]
                θv = x2
            else
                vr, v2, vφ = m.v[1][ic, jc], m.v[2][ic, jc], m.v[3][ic, jc]
                θv = c2[jc]
            end
            vx, vy, vz = geom == :cylindrical ? (vr, vφ, v2) : rtheta_velocity_to_cartesian(vr, v2, vφ, θv)

            inwind = -1
            if real
                # axis: smallest r (cylindrical) / smallest θ (polar);
                # mid-plane: smallest |z| (cylindrical, cropped) / largest θ (polar)
                near_axis = geom == :cylindrical ? i < o.mask_axis : jw < o.mask_axis
                near_mid  = geom == :cylindrical ? jw < o.mask_midplane : jw >= nrow - o.mask_midplane
                masked = near_axis || near_mid || (o.symmetry == :mask && !upper(rows[jw+1]))
                ejecta = !isnothing(m.X) && m.X[ic, jc] > o.he4_cutoff
                if masked
                    nmask += 1
                elseif ejecta
                    nej += 1
                else
                    inwind = 0; nact += 1
                end
            end
            ρw = inwind == 0 ? m.ρ[ic, jc] : 0.0
            Tw = inwind == 0 ? max(m.T[ic, jc], o.T_floor) : 0.0
            @printf(io, "%5d %5d %6d %15.6e %15.6e %12.4e %12.4e %12.4e %12.4e %12.4e",
                    i, jw, inwind, x1, geom == :polar ? rad2deg(x2) : x2, vx, vy, vz, ρw, Tw)
            isnothing(o.t_r) || @printf(io, " %12.4e", inwind == 0 ? m.Tr[ic, jc] : 0.0)
            write(io, '\n')
        end
    end
    return (geometry = geom, cells = (nr, nrow), grid = (ni, nj), n_active = nact,
            n_masked = nmask, n_ejecta = nej, factor = m.factor,
            r_max = er[end], second_max = geom == :polar ? rad2deg(et[rows[end]+1]) : et[rows[end]+1])
end

function _write_sirocco_1d(h, m, file, o)
    n = length(m.ρ)
    er = m.edges[1]
    dr = er[2] - er[1]
    vcorner = o.velocity_at == :corner ? _to_corners(m.v[1], m.V) : m.v[1]
    o.he4_cutoff < 1 && @warn "SIROCCO ignores inwind in spherical models; he4_cutoff has no effect there"
    o.guard_layers != 2 && @warn "SIROCCO treats exactly the last two cells of a spherical model as guards; guard_layers is ignored"

    # SIROCCO marks the first cell as a guard: prepend one below r_lo when possible,
    # otherwise the first real cell (around r = 0) plays that role.
    prepend = er[1] - dr >= 0
    rows = Tuple{Float64,Float64,Float64,Float64,Int}[]   # (r, v_r, rho, T, inwind)
    vat(k) = o.velocity_at == :corner ? vcorner[clamp(k, 1, n + 1)] : m.v[1][clamp(k, 1, n)]
    prepend && push!(rows, (er[1] - dr, vat(1), 0.0, 0.0, -1))
    for k in 1:n
        guard = !prepend && k == 1
        push!(rows, (er[k], vat(k), guard ? 0.0 : m.ρ[k], guard ? 0.0 : max(m.T[k], o.T_floor), guard ? -1 : 0))
    end
    push!(rows, (er[n+1], vat(n + 1), 0.0, 0.0, -1))
    push!(rows, (er[n+1] + dr, vat(n + 1), 0.0, 0.0, -1))

    open(file, "w") do io
        println(io, "    i inwind               r          v_r          rho          t_e", isnothing(o.t_r) ? "" : "          t_r")
        for (i, (r, v, ρw, Tw, iw)) in enumerate(rows)
            @printf(io, "%5d %6d %15.6e %12.4e %12.4e %12.4e", i - 1, iw, r, v, ρw, Tw)
            if !isnothing(o.t_r)
                k = clamp(i - prepend, 1, n)
                @printf(io, " %12.4e", iw == 0 ? m.Tr[k] : 0.0)
            end
            write(io, '\n')
        end
    end
    nact = count(r -> r[5] == 0, rows)
    return (geometry = :spherical, cells = (n,), grid = (length(rows),), n_active = nact,
            n_masked = 0, n_ejecta = 0, factor = m.factor, r_max = er[end], first_cell_is_guard = !prepend)
end
