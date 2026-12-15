# ============================================================================
# Geometry: coordinate names, cell coordinates and exact cell volumes for every
# Castro dimension / coordinate system.
#
#   coord_sys 0  Cartesian            1D x,  2D (x, y),  3D (x, y, z)
#   coord_sys 1  cylindrical          1D r,  2D (r, z)
#   coord_sys 2  spherical            1D r,  2D (r, θ)  with θ in radians from +z
# ============================================================================

"Names of the three vector components (and of the first `ndim` axes) for `coord_sys`."
_component_names(coord_sys) = coord_sys == 1 ? ("r", "z", "φ") :
                              coord_sys == 2 ? ("r", "θ", "φ") : ("x", "y", "z")

"""
    axis_names(h) -> NTuple{N,String}

Names of the plotfile's coordinate axes, e.g. `("r", "z")` for cylindrical r–z
or `("r", "θ")` for 2D spherical.
"""
axis_names(h) = ntuple(d -> _component_names(h.coord_sys)[d], h.ndim)

"Unit of each axis (`\"cm\"`, or `\"rad\"` for the spherical θ axis)."
axis_units(h) = ntuple(d -> (h.coord_sys == 2 && d == 2) ? "rad" : "cm", h.ndim)

"""
    cell_edges(h; level = 0) -> NTuple{N,Vector{Float64}}

Cell-edge coordinates (length `n+1` per axis) of the whole domain at `level`.
"""
function cell_edges(h; level::Integer = 0)
    n = grid_size(h; level)
    return ntuple(d -> collect(range(h.prob_lo[d], h.prob_hi[d]; length = n[d] + 1)), h.ndim)
end

"""
    cell_centers(h; level = 0) -> NTuple{N,Vector{Float64}}

Cell-centre coordinates (length `n` per axis) of the whole domain at `level`.
"""
function cell_centers(h; level::Integer = 0)
    return map(e -> 0.5 .* (e[1:end-1] .+ e[2:end]), cell_edges(h; level))
end

# Exact volume of one cell given its lower and upper edges along each axis.
# Cartesian volumes are per unit length/area of the missing dimensions.
@inline function _cell_volume(coord_sys::Integer, lo::NTuple{N,Float64}, hi::NTuple{N,Float64}) where {N}
    if coord_sys == 0
        v = 1.0
        for d in 1:N
            v *= hi[d] - lo[d]
        end
        return v
    elseif coord_sys == 1                       # cylindrical: r (, z)
        v = π * (hi[1]^2 - lo[1]^2)
        return N >= 2 ? v * (hi[2] - lo[2]) : v
    elseif coord_sys == 2                       # spherical: r (, θ)
        if N == 1
            return 4π / 3 * (hi[1]^3 - lo[1]^3)
        else
            return 2π / 3 * (hi[1]^3 - lo[1]^3) * (cos(lo[2]) - cos(hi[2]))
        end
    end
    throw(ArgumentError("unknown coord_sys $coord_sys"))
end

"""
    cell_volumes(h; level = 0) -> Array{Float64,N}

Exact cell volumes [cm³] of the whole domain at `level`:

| geometry | volume |
|---|---|
| Cartesian | ∏ Δx (per unit length of the missing dimensions) |
| 1D cylindrical | π (r₊² − r₋²) per unit length |
| 1D spherical | 4π/3 (r₊³ − r₋³) |
| 2D cylindrical r–z | π (r₊² − r₋²) Δz |
| 2D spherical r–θ | 2π/3 (r₊³ − r₋³)(cos θ₋ − cos θ₊) |
"""
function cell_volumes(h; level::Integer = 0)
    return _outer(volume_factors(h; level), ntuple(d -> Colon(), h.ndim))
end

"""
    volume_factors(h; level = 0) -> Vector{Vector{Float64}}

Cell volumes in every Castro geometry are a product of one factor per axis,
e.g. π(r₊² − r₋²) · Δz in cylindrical r–z or 2π/3 (r₊³ − r₋³) · (cos θ₋ − cos θ₊)
in spherical r–θ. Returns those per-axis factors (whole domain at `level`);
[`cell_volumes`](@ref) is their outer product.
"""
function volume_factors(h; level::Integer = 0)
    e = cell_edges(h; level)
    N, cs = h.ndim, h.coord_sys
    return [begin
        lo, hi = e[d][1:end-1], e[d][2:end]
        if cs == 1 && d == 1
            π .* (hi .^ 2 .- lo .^ 2)
        elseif cs == 2 && d == 1
            (N == 1 ? 4π / 3 : 2π / 3) .* (hi .^ 3 .- lo .^ 3)
        elseif cs == 2 && d == 2
            cos.(lo) .- cos.(hi)
        else
            hi .- lo
        end
    end for d in 1:N]
end

# Outer product of per-axis factors over index ranges `rng` (one per axis)
function _outer(f::Vector{Vector{Float64}}, rng)
    N = length(f)
    V = copy(f[1][rng[1]])
    for d in 2:N
        fd = f[d][rng[d]]
        V = V .* reshape(fd, ntuple(k -> k == d ? length(fd) : 1, d)...)
    end
    return V
end

"""
    volume_weights(h; level = 0) -> Array{Float64,N}

Relative cell volumes for averaging; the same as [`cell_volumes`](@ref).
"""
volume_weights(h; level::Integer = 0) = cell_volumes(h; level)

# ----------------------------------------------------------------------------
# 2D spherical (r, θ) ↔ Cartesian meridional plane (R, z), θ measured from +z
# ----------------------------------------------------------------------------

"Position in the meridional plane: `(R, z) = (r sin θ, r cos θ)`."
rtheta_to_cartesian(r, θ) = (r * sin(θ), r * cos(θ))

"Inverse of [`rtheta_to_cartesian`](@ref): `(r, θ)` with θ ∈ [0, π] from +z."
cartesian_to_rtheta(R, z) = (hypot(R, z), atan(R, z))

"""
    rtheta_velocity_to_cartesian(v_r, v_θ, v_φ, θ) -> (v_x, v_y, v_z)

Project spherical velocity components at polar angle θ onto Cartesian axes in
the x–z plane (y along φ).
"""
rtheta_velocity_to_cartesian(v_r, v_θ, v_φ, θ) =
    (v_r * sin(θ) + v_θ * cos(θ), v_φ, v_r * cos(θ) - v_θ * sin(θ))
