# ============================================================================
# SEDONA model export (1D spherical, 2D cylindrical, 3D Cartesian)
#
# File conventions taken from SEDONA's grid readers (dnkasen/pubsed,
# src/grid/grid_1D_sphere.cpp, grid_2D_cyln.cpp, grid_3D_cart.cpp):
#   * HDF5, read as HDF5 only if the file name contains ".h5";
#   * dimensions in C (row-major) order with the first spatial axis first, the
#     species last: zone index = i·nz + j (2D), composition [zone][element];
#   * `time` is the time since explosion [s]; radioactive species are matched
#     by exact Z and A (Ni56 → Co56 → Fe56 needs all three in the list);
#   * 2D/3D grids from `dr` (cell sizes) and `rmin` (inner edges); 1D from
#     `r_min` and the outer edges `r_out`;
#   * `erad` is read without a fallback in 2D/3D, so it is always written.
# Assembly (this file) needs no HDF5; writing lives in ext/CasPostHDF5Ext.jl.
# ============================================================================

const _ELEMENTS = ("H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
                   "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
                   "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
                   "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
                   "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
                   "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
                   "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr")
const _ELEMENT_Z = Dict(lowercase(s) => z for (z, s) in enumerate(_ELEMENTS))

# Light particles that Castro networks name without a mass number.
const _SPECIAL_NUCLIDES = Dict("p" => (1, 1), "d" => (1, 2), "t" => (1, 3), "n" => (0, 1))

"""
    nuclide(name) -> (Z, A) or nothing

Charge and mass number of a Castro species name such as `"Ni56"`, `"rho_he4"`
or `"p"` (`"n"` gives `(0, 1)`). Returns `nothing` for names that are not a
nuclide (e.g. `"rho_e"`).
"""
function nuclide(name::AbstractString)
    s = startswith(name, "rho_") ? name[5:end] : String(name)
    haskey(_SPECIAL_NUCLIDES, s) && return _SPECIAL_NUCLIDES[s]
    m = match(r"^([A-Za-z]{1,2})-?(\d{1,3})$", s)
    isnothing(m) && return nothing
    z = get(_ELEMENT_Z, lowercase(m[1]), nothing)
    isnothing(z) && return nothing
    a = parse(Int, m[2])
    a >= z || return nothing
    return (z, a)
end

_nuclide_name(z, a) = z == 0 ? "n" : string(_ELEMENTS[z], a)

"""
    export_to_sedona(plotfile_path, output_file; time_offset, kwargs...) -> NamedTuple

Write a SEDONA input model (HDF5). Needs HDF5.jl: `using CasPost, HDF5`. The
geometry follows the plotfile:

| Castro plotfile | SEDONA `grid_type` | velocity datasets |
|---|---|---|
| 1D spherical | `grid_1D_sphere` | `v` (= v_r) |
| 2D cylindrical r–z | `grid_2D_cyln` | `vx` (= v_r), `vz` |
| 3D Cartesian | `grid_3D_cart` | `vx`, `vy`, `vz` |

Every model holds `time`, `rho`, `temp`, `erad`, `comp`, `Z`, `A` and the grid
(`r_min`/`r_out` in 1D, `dr`/`rmin` otherwise), in Castro's CGS units.
SEDONA only reads HDF5 when the file name contains `.h5`, so `.h5` is
appended if missing.

* `time_offset` (required, seconds) – time from the explosion to the plotfile's
  t = 0 (e.g. shock breakout). SEDONA's `time` is the time since explosion; it
  sets radioactive decay and, with `hydro_module = "homologous"`, the
  velocities v = r / t. The model time is `plotfile time + time_offset`.
* Composition: every `rho_<El><A>` variable (or only those in `species`, e.g.
  `["Ni56", "He4"]`) gives an isotope with X = ρᵢ / ρ; `rho_p` is H1. Free
  neutrons (`rho_n`) and unselected species are dropped and X is renormalised
  to 1 in every cell; the largest dropped fractions are reported.
  `decay_products = true` adds Co56 and Fe56 (with X = 0 if absent) when Ni56
  is present, since SEDONA follows the decay chain only through species in
  the model.
* `erad` is Castro's `rad` (erg cm⁻³) if present, otherwise a T⁴.
* `factor = 1`, `trim = false` – mass-conserving coarsening as in
  [`export_to_sirocco`](@ref): density and `erad` volume-weighted, velocities,
  temperature and mass fractions mass-weighted.
* `mirror_z = :auto` – a cylindrical domain that starts at z = 0 is mirrored
  to z < 0 (v_z changes sign), since SEDONA has no reflecting mid-plane.
  `true` requires such a domain, `false` keeps it as it is.
* `level = :finest`, `max_bytes` – as in [`load_variables`](@ref).
* `verbose = true` – log a summary with a homology check (mass-weighted median
  and 90th percentile of |v − x/t| / (|x|/t), and the homologous age, the
  mass-weighted median of |x| / |v|) and the parameter-file lines.

Returns a NamedTuple with the file, grid, time, species, total mass and the
check numbers. [`sedona_model`](@ref) gives the arrays without writing.
"""
function export_to_sedona(plotfile_path, output_file::AbstractString; time_offset = nothing,
                          verbose::Bool = true, kwargs...)
    Base.get_extension(@__MODULE__, :CasPostHDF5Ext) === nothing &&
        error("Writing SEDONA models needs HDF5.jl. Run `using HDF5` (install it once with " *
              "`import Pkg; Pkg.add(\"HDF5\")`) and call export_to_sedona again.")
    file = occursin(".h5", basename(output_file)) ? String(output_file) : output_file * ".h5"
    file != output_file && @warn "SEDONA reads a model as HDF5 only if its name contains \".h5\"; writing $file"
    m = sedona_model(plotfile_path; time_offset, kwargs...)
    _write_sedona_h5(file, m)
    res = (file = file, grid_type = m.grid_type, time = m.time, cells = size(m.rho),
           species = m.species, mass = m.mass, mirrored = m.mirrored, factor = m.factor,
           homology_median = m.homology_median, homology_p90 = m.homology_p90, homologous_age = m.homologous_age,
           max_neutron_fraction = m.max_neutron_fraction, max_dropped_fraction = m.max_dropped_fraction)
    verbose && _sedona_summary(res, m)
    return res
end

# Defined in ext/CasPostHDF5Ext.jl.
function _write_sedona_h5 end

"""
    sedona_model(plotfile_path; time_offset, kwargs...) -> NamedTuple

The model [`export_to_sedona`](@ref) writes, as Julia arrays in CasPost's
axis order (first spatial axis first, species last in `comp`), with the same
keywords. Needs no HDF5.
"""
function sedona_model(plotfile_path; time_offset = nothing, factor = 1, trim::Bool = false,
                      species = nothing, decay_products::Bool = true, mirror_z = :auto,
                      level = :finest, max_bytes::Real = DEFAULT_MAX_BYTES, allow_amr = nothing)
    isnothing(time_offset) &&
        throw(ArgumentError("time_offset is required: the time [s] from the explosion to the plotfile's " *
                            "t = 0 (e.g. shock breakout). SEDONA's model time is time since explosion; " *
                            "pass time_offset = 0 if the plotfile time already is."))
    mirror_z in (:auto, true, false) || throw(ArgumentError("mirror_z must be :auto, true or false"))
    h = read_header(plotfile_path)
    N = h.ndim
    grid_type = N == 1 && h.coord_sys == 2 ? "grid_1D_sphere" :
                N == 2 && h.coord_sys == 1 ? "grid_2D_cyln" :
                N == 3 && h.coord_sys == 0 ? "grid_3D_cart" :
                throw(ArgumentError("SEDONA models are 1D spherical, 2D cylindrical (r–z) or 3D Cartesian; " *
                                    "\"$(basename(h.path))\" is $(N)D with coord_sys = $(h.coord_sys)"))
    t = h.time + Float64(time_offset)
    t > 0 || throw(ArgumentError("model time plotfile t + time_offset = $t s must be positive"))
    lev = _resolve_level(h, level, allow_amr)

    # --- variables -----------------------------------------------------------
    has(v) = _available(h.var_names, v)
    for v in ("density", "Temp")
        has(v) || error("Required variable '$v' not found in $(h.path)")
    end
    velnames = ("x_velocity", "y_velocity", "z_velocity")[1:N]
    for v in velnames
        has(v) || error("Required variable '$v' not found in $(h.path)")
    end
    spvars = [(v, nuclide(v)) for v in h.var_names if startswith(v, "rho_") && !isnothing(nuclide(v))]
    isempty(spvars) && error("no species variables rho_<El><A> found in $(h.path)")
    if !isnothing(species)
        want = Set(nuclide(String(s)) for s in species)
        nothing in want && throw(ArgumentError("species: cannot parse $(filter(s -> isnothing(nuclide(String(s))), collect(species)))"))
        missing_sp = setdiff(want, Set(last.(spvars)))
        isempty(missing_sp) || throw(ArgumentError("species not in the plotfile: " *
                                                   join(sort([_nuclide_name(za...) for za in missing_sp]), ", ")))
    end
    keep(za) = za[1] > 0 && (isnothing(species) || za in want)
    rad = has("rad")
    names = ["density", "Temp", velnames..., first.(spvars)...]
    rad && push!(names, "rad")
    d = load_variables(h, names; level = lev, max_bytes)

    # --- grid, trimming --------------------------------------------------------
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

    # --- coarsening (mass-conserving) -----------------------------------------
    ρ = d["density"]
    Wm = ρ .* V
    ρc = coarsen(ρ, f, V)
    Vc = coarsen(V, f, ones(size(V))) .* prod(f)
    T = coarsen(d["Temp"], f, Wm)
    vel = [coarsen(d[v], f, Wm) for v in velnames]
    erad = rad ? coarsen(max.(d["rad"], 0.0), f, V) : coarsen(A_RAD .* d["Temp"] .^ 4, f, V)
    edges = [e[1:f[dd]:end] for (dd, e) in enumerate(edges)]
    nc = size(ρc)
    inv_ρ = 1 ./ max.(ρc, 1e-300)

    # --- composition -------------------------------------------------------------
    iso = sort(unique(filter(keep, last.(spvars))))
    nel0 = length(iso)
    if decay_products && (28, 56) in iso
        for za in ((27, 56), (26, 56))
            za in iso || push!(iso, za)
        end
        sort!(iso)
    end
    isempty(iso) && error("no species left after selection")
    col = Dict(za => k for (k, za) in enumerate(iso))
    comp = zeros(nc..., length(iso))
    Xn = zeros(nc)          # free neutrons
    Xd = zeros(nc)          # other dropped species
    for (v, za) in spvars
        X = coarsen(max.(d[v], 0.0), f, V) .* inv_ρ
        delete!(d, v)
        if za[1] == 0
            Xn .+= X
        elseif haskey(col, za)
            selectdim(comp, N + 1, col[za]) .+= X
        else
            Xd .+= X
        end
    end
    tot = dropdims(sum(comp; dims = N + 1); dims = N + 1)
    any(iszero, tot) && error("$(count(iszero, tot)) cells have no mass in the selected species; cannot renormalise")
    comp ./= tot

    # --- mirroring (cylindrical z ≥ 0 → full plane) -----------------------------
    mirrored = false
    if grid_type == "grid_2D_cyln"
        ez = edges[2]
        dz = ez[2] - ez[1]
        at_mid = abs(ez[1]) <= 1e-6 * dz
        mirror_z === true && !at_mid &&
            throw(ArgumentError("mirror_z = true needs a domain that starts at z = 0 (it starts at $(ez[1]))"))
        if mirror_z === true || (mirror_z === :auto && at_mid)
            mirrored = true
            m2(A) = cat(reverse(A; dims = 2), A; dims = 2)
            ρc, T, erad, Vc = m2(ρc), m2(T), m2(erad), m2(Vc)
            Xn, Xd = m2(Xn), m2(Xd)
            vel = [m2(vel[1]), cat(-reverse(vel[2]; dims = 2), vel[2]; dims = 2)]
            comp = cat(reverse(comp; dims = 2), comp; dims = 2)
            edges[2] = vcat(-reverse(ez[2:end]), [0.0], ez[2:end])
        end
        edges[1][1] > 1e-6 * (edges[1][2] - edges[1][1]) &&
            @warn "r starts at $(edges[1][1]), not at the axis; SEDONA's grid will have a hole around r = 0"
    end

    # --- checks -------------------------------------------------------------------
    centers = [0.5 .* (e[1:end-1] .+ e[2:end]) for e in edges]
    mass = sum(ρc .* Vc)
    hom = _homology(vel, centers, t, ρc .* Vc)
    return (grid_type = grid_type, time = t, plotfile_time = h.time, time_offset = Float64(time_offset),
            edges = edges, rho = ρc, temp = T, erad = erad,
            velocity = [n => v for (n, v) in zip(N == 1 ? ("v",) : N == 2 ? ("vx", "vz") : ("vx", "vy", "vz"), vel)],
            comp = comp, Z = first.(iso), A = last.(iso), species = [_nuclide_name(za...) for za in iso],
            n_source_species = nel0, volume = Vc, mass = mass, mirrored = mirrored, factor = f,
            level = lev, source = h.path,
            homology_median = hom[1], homology_p90 = hom[2], homologous_age = hom[3],
            max_neutron_fraction = maximum(Xn), max_dropped_fraction = maximum(Xd))
end

# Mass-weighted median and 90th percentile of |v − x/t| / (|x|/t), and the
# mass-weighted median of |x| / |v| (the age at which the model would be
# homologous), over cells away from the origin (|x| > 0).
function _homology(vel, centers, t, w)
    N = length(centers)
    n = size(w)
    rel = Float64[]; age = Float64[]; ws = Float64[]
    for a in (rel, age, ws); sizehint!(a, length(w)); end
    for I in CartesianIndices(n)
        x2 = 0.0; v2 = 0.0; dv2 = 0.0
        for k in 1:N
            x = centers[k][I[k]]
            v = vel[k][I]
            x2 += x^2
            v2 += v^2
            dv2 += (v - x / t)^2
        end
        x2 > 0 || continue
        push!(rel, sqrt(dv2) / (sqrt(x2) / t))
        push!(age, v2 > 0 ? sqrt(x2 / v2) : Inf)
        push!(ws, w[I])
    end
    isempty(rel) && return (NaN, NaN, NaN)
    return (_wquantile(rel, ws, 0.5), _wquantile(rel, ws, 0.9), _wquantile(age, ws, 0.5))
end

function _wquantile(x, w, q)
    p = sortperm(x)
    c = cumsum(w[p])
    return x[p[min(searchsortedfirst(c, q * c[end]), length(p))]]
end

function _sedona_summary(res, m)
    e = m.edges
    grid = m.grid_type == "grid_1D_sphere" ?
        @sprintf("r = %.4g – %.4g cm", e[1][1], e[1][end]) :
        join([@sprintf("%s = %.4g – %.4g cm (Δ %.4g)", a, x[1], x[end], (x[end] - x[1]) / (length(x) - 1))
              for (a, x) in zip(m.grid_type == "grid_2D_cyln" ? ("r", "z") : ("x", "y", "z"), e)], ", ")
    added = length(m.species) > m.n_source_species ? "  (Co56/Fe56 added for the Ni56 decay chain)" : ""
    @info """SEDONA export ($(m.grid_type)): $(res.file)
      source         : $(m.source)  (level $(m.level))
      time           : $(@sprintf("%.6e", m.time)) s = plotfile $(@sprintf("%.6e", m.plotfile_time)) s + offset $(@sprintf("%.6e", m.time_offset)) s  ($(@sprintf("%.3f", m.time / 86400)) d)
      cells          : $(join(size(m.rho), " x "))  (factor $(join(m.factor, "x"))$(m.mirrored ? ", mirrored to z < 0" : ""))
      grid           : $grid
      mass           : $(@sprintf("%.6e", m.mass)) g = $(@sprintf("%.4f", m.mass / 1.98847e33)) Msun
      $(rpad("species ($(length(m.species)))", 15)): $(join(m.species, " "))$added
      dropped        : max X(n) = $(@sprintf("%.3e", m.max_neutron_fraction)), max X(other) = $(@sprintf("%.3e", m.max_dropped_fraction)) (renormalised)
      homology       : |v − x/t| / (x/t) mass-weighted median $(@sprintf("%.3g", m.homology_median)), 90th percentile $(@sprintf("%.3g", m.homology_p90))
      homologous age : |x| / |v| mass-weighted median $(@sprintf("%.6e", m.homologous_age)) s (time_offset ≈ $(@sprintf("%.3e", m.homologous_age - m.plotfile_time)) s would make t = |x| / |v|)
      parameter file :
        grid_type    = "$(m.grid_type)"
        model_file   = "$(basename(res.file))"
        hydro_module = "homologous"   -- velocities become x / t
        tstep_time_start = 0          -- 0 starts at the model time; a later time expands the model homologously first"""
end
