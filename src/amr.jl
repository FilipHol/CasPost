# ============================================================================
# AMR: native per-level data, leaf cells and conservative integrals.
# (Uniform composites at any level are built by `read_components` /
#  `load_variables` in reader.jl.)
# ============================================================================

"""
    load_patches(path, names; level = 0, region = nothing)
        -> Vector{NamedTuple{(:level, :lo, :hi, :data)}}

Native data of one AMR level, box by box (no resampling): `lo`/`hi` are 0-based
cell indices in that level's index space and `data[name]` the array for each
requested variable (derived variables included). With `region`, only the boxes
that intersect it are read, clipped to it.
"""
function load_patches(path, names::AbstractVector{<:AbstractString}; level::Integer = 0,
                      region = nothing)
    h = read_header(path)
    lo, hi, _ = _index_box(h, level, region, nothing)
    native = String[]
    for n in names
        _collect_native!(native, h.var_names, n)
    end
    comps = [findfirst(==(n), h.var_names) for n in native]
    out = NamedTuple[]
    for p in read_patches(h, comps; level, lo, hi)
        cache = Dict{String,Array{Float64}}(zip(native, p.data))
        foreach(n -> _resolve!(cache, h.var_names, n), names)
        push!(out, (level = p.level, lo = p.lo, hi = p.hi,
                    data = Dict{String,Array{Float64}}(String(n) => cache[n] for n in names)))
    end
    return out
end

"""
    leaf_mask(h, level) -> BitArray{N}

Cells of `level` (whole domain) that hold the finest data available: covered by
a box of this level and not refined by the next level. Summing over the leaf
cells of every level visits each part of the domain exactly once.
"""
function leaf_mask(h::PlotfileHeader{N}, level::Integer) where {N}
    Lv = _level(h, level)
    n = grid_size(h; level)
    off = Lv.domain_lo .- 1
    m = falses(n...)
    for f in Lv.fabs
        m[ntuple(d -> (f.lo[d]-off[d]):(f.hi[d]-off[d]), N)...] .= true
    end
    if level < h.finest_level
        r = Lv.ratio
        for f in _level(h, level + 1).fabs
            clo = fld.(f.lo, r)
            chi = fld.(f.hi, r)
            m[ntuple(d -> (clo[d]-off[d]):(chi[d]-off[d]), N)...] .= false
        end
    end
    return m
end

# Stored variables that are conserved densities (per unit volume), whose coarse
# values Castro computes by volume-averaging the finer level
function _is_conserved_density(v::AbstractString)
    v in ("density", "rho_E", "rho_e", "rad", "xmom", "ymom", "zmom", "rho_enuc") && return true
    startswith(v, "rho_") && return true
    return occursin(r"^rad\d+$", v)
end

"""
    integrate(path, var; weight = :volume, level = :finest) -> Float64

Integral of `var` over the whole domain, summing each region once at the finest
level available (leaf cells) with exact cell volumes ([`cell_volumes`](@ref)).

* `weight = :volume` – ∫ var dV, e.g. total mass for `"density"` or total
  energy for `"rho_E"`. Only conserved densities are accepted (`density`,
  `rho_*`, `rad`, momenta): quantities like `Temp` or `pressure` on coarse
  levels are not averages of the finer values, so their volume integral over
  mixed levels has no physical meaning.
* `weight = :mass` – ∫ ρ·var dV, for specific quantities such as `Temp`,
  `x_velocity` or `X(He4)` (the mass-weighted total; divide by the total mass
  for the mass-weighted mean).

`level` limits the sum to levels up to and including it (leaf cells of that
level then include cells that finer levels refine).
"""
function integrate(path, var::AbstractString; weight::Symbol = :volume, level = :finest)
    h = read_header(path)
    weight in (:volume, :mass) || throw(ArgumentError("weight must be :volume or :mass"))
    if weight == :volume && !_is_conserved_density(var)
        throw(ArgumentError("'$var' is not a conserved density; use weight = :mass " *
                            "(∫ρ·$var dV) or integrate a density such as \"density\" or \"rho_E\""))
    end
    top = level === :finest ? h.finest_level : Int(level)
    names = weight == :mass ? unique([var, "density"]) : [var]
    total = 0.0
    for lev in 0:top
        fac = volume_factors(h; level = lev)
        m = lev == top ? _covered_mask(h, lev) : leaf_mask(h, lev)
        off = _level(h, lev).domain_lo .- 1
        for p in load_patches(h, names; level = lev)
            rng = ntuple(d -> (p.lo[d]-off[d]):(p.hi[d]-off[d]), h.ndim)
            q = p.data[var]
            w = weight == :mass ? p.data["density"] : nothing
            Vp = _outer(fac, rng)                 # volumes of this patch only
            mp = view(m, rng...)
            @inbounds for I in CartesianIndices(q)
                mp[I] || continue
                total += (w === nothing ? q[I] : w[I] * q[I]) * Vp[I]
            end
        end
    end
    return total
end

# Cells of `level` covered by its own boxes (ignoring finer levels)
function _covered_mask(h::PlotfileHeader{N}, level) where {N}
    Lv = _level(h, level)
    off = Lv.domain_lo .- 1
    m = falses(grid_size(h; level)...)
    for f in Lv.fabs
        m[ntuple(d -> (f.lo[d]-off[d]):(f.hi[d]-off[d]), N)...] .= true
    end
    return m
end
