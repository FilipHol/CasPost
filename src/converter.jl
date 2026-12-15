# ============================================================================
# Converters: generic ASCII (.dat) and SIROCCO imported-model grid
# ============================================================================

"""
    coarsen(field, factor, weight) -> Array{Float64,N}

Average `field` over non-overlapping blocks of `factor` cells per direction
(an integer, or one integer per dimension) using `weight`:

    out = Σ w·f / Σ w

* volume weights ([`cell_volumes`](@ref)) conserve the integral of a density,
  e.g. total mass for `ρ`;
* mass weights (`ρ · volume`) conserve the mass-weighted integral, e.g. total
  momentum for a velocity or total species mass for a mass fraction.

Blocks whose weights sum to zero fall back to the unweighted mean. Every
dimension must be divisible by its factor.
"""
function coarsen(field::AbstractArray{<:Real,N}, factor, weight::AbstractArray{<:Real,N}) where {N}
    size(field) == size(weight) || throw(DimensionMismatch("field and weight sizes differ"))
    f = factor isa Integer ? ntuple(_ -> Int(factor), N) : NTuple{N,Int}(Tuple(factor))
    n = size(field)
    all(n .% f .== 0) ||
        throw(ArgumentError("grid $(join(n, " x ")) is not divisible by factor $(join(f, " x "))"))
    all(==(1), f) && return Array{Float64,N}(field)
    out = Array{Float64,N}(undef, n .÷ f)
    nblock = prod(f)
    @inbounds for J in CartesianIndices(out)
        num = 0.0; den = 0.0; raw = 0.0
        for K in CartesianIndices(ntuple(d -> ((J[d]-1)*f[d]+1):(J[d]*f[d]), N))
            w = weight[K]
            v = field[K]
            num += w * v
            den += w
            raw += v
        end
        out[J] = den != 0 ? num / den : raw / nblock
    end
    return out
end

# ----------------------------------------------------------------------------
# Generic ASCII export
# ----------------------------------------------------------------------------

"""
    export_to_dat(file_path, output_path; variables = nothing, level = :finest,
                  region = nothing)

Write the grid as a whitespace-separated text table: one row per cell with the
cell-centre coordinates (one column per dimension, named after the geometry,
e.g. `r z` or `r theta`) followed by one column per variable. `variables =
nothing` exports every stored variable. Variables that cannot be read or
derived are written as NaN columns (with a warning). `level` and `region` are
as in [`load_variables`](@ref).

With `leaf = true` (useful for AMR plotfiles) every leaf cell of every level
up to `level` is written once at its own resolution, with two extra column
groups after the coordinates: `level` and the cell size along each axis
(`d<axis>`). No coarse data is repeated, so the file is exact and compact.

The file starts with `# npoints = N`, then `#` metadata lines (plotfile, time,
grid, cell size, geometry), then the column-name line.
"""
function export_to_dat(file_path, output_path::AbstractString; variables = nothing,
                       level = :finest, region = nothing, leaf::Bool = false,
                       max_bytes::Real = DEFAULT_MAX_BYTES, allow_amr = nothing)
    h = read_header(file_path)
    lev = _resolve_level(h, level, allow_amr)
    variables = isnothing(variables) ? copy(h.var_names) : collect(String, variables)
    @info "Exporting $(length(variables)) variables from $(basename(h.path))"

    readable = filter(v -> _available(h.var_names, v), variables)
    for v in setdiff(variables, readable)
        @warn "Variable '$v' not found in plotfile; writing a NaN column"
    end
    leaf && return _export_leaf_dat(h, output_path, variables, readable, lev, region)
    data = load_variables(h, readable; level = lev, region, max_bytes)

    lo, hi, _ = _index_box(h, lev, region, nothing)
    n = hi .- lo .+ 1
    N = h.ndim
    Lv = _level(h, lev)
    centers = ntuple(d -> [h.prob_lo[d] + (i - Lv.domain_lo[d] + 0.5) * Lv.dx[d] for i in lo[d]:hi[d]], N)
    cols = [haskey(data, v) ? data[v] : fill(NaN, n...) for v in variables]
    names = map(a -> a == "θ" ? "theta" : a, axis_names(h))
    units = axis_units(h)

    open(output_path, "w") do f
        println(f, "# npoints = $(prod(n))")
        println(f, "# plotfile = ", abspath(h.path))
        println(f, "# time = ", @sprintf("%.10e", h.time), " s   step = ", h.step,
                "   level = ", lev, " of ", h.finest_level)
        println(f, "# grid = ", join(n, " x "), "   ",
                join((@sprintf("d%s = %.10e %s", names[d], Lv.dx[d], units[d]) for d in 1:N), "   "),
                "   coord_sys = ", h.coord_sys)
        println(f, "# ", join((names[d] * "(" * units[d] * ")" for d in 1:N), " "), " ", join(variables, " "))
        buf = IOBuffer()
        for I in CartesianIndices(Tuple(n))       # same order as vec(): first index fastest
            for d in 1:N
                d > 1 && write(buf, ' ')
                @printf(buf, "%.10e", centers[d][I[d]])
            end
            for c in cols
                @printf(buf, " %.10e", c[I])
            end
            write(buf, '\n')
            if buf.size > 1 << 20
                write(f, take!(buf))
            end
        end
        write(f, take!(buf))
    end
    @info "Exported $(prod(n)) points to $output_path"
    return output_path
end

# One row per leaf cell of every level ≤ top, at its own resolution
function _export_leaf_dat(h, output_path, variables, readable, top, region)
    N = h.ndim
    names = map(a -> a == "θ" ? "theta" : a, axis_names(h))
    units = axis_units(h)
    npts = 0
    open(output_path, "w") do f
        # header is written after counting; reserve it by writing to a buffer first
        body = IOBuffer()
        for lev in 0:top
            Lv = _level(h, lev)
            m = lev == top ? _covered_mask(h, lev) : leaf_mask(h, lev)
            off = Lv.domain_lo .- 1
            for p in load_patches(h, readable; level = lev, region)
                for I in CartesianIndices(p.hi .- p.lo .+ 1)
                    g = p.lo .+ Tuple(I) .- 1                       # 0-based cell index on lev
                    m[(g .- off)...] || continue
                    for d in 1:N
                        d > 1 && write(body, ' ')
                        @printf(body, "%.10e", h.prob_lo[d] + (g[d] - Lv.domain_lo[d] + 0.5) * Lv.dx[d])
                    end
                    @printf(body, " %d", lev)
                    foreach(d -> @printf(body, " %.10e", Lv.dx[d]), 1:N)
                    for v in variables
                        @printf(body, " %.10e", haskey(p.data, v) ? p.data[v][I] : NaN)
                    end
                    write(body, '\n')
                    npts += 1
                end
            end
        end
        println(f, "# npoints = $npts")
        println(f, "# plotfile = ", abspath(h.path))
        println(f, "# time = ", @sprintf("%.10e", h.time), " s   step = ", h.step,
                "   leaf cells of levels 0..", top, " of ", h.finest_level)
        println(f, "# coord_sys = ", h.coord_sys)
        println(f, "# ", join((names[d] * "(" * units[d] * ")" for d in 1:N), " "), " level ",
                join(("d" * names[d] * "(" * units[d] * ")" for d in 1:N), " "), " ", join(variables, " "))
        write(f, take!(body))
    end
    @info "Exported $npts leaf cells to $output_path"
    return output_path
end
