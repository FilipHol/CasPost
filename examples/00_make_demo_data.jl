# Write small demo plotfiles for the other examples, into examples/data/:
#
#   run/plt_00000 … plt_00005   2D cylindrical (r, z), 128 × 256 cells, days 10–20
#   plt_amr                     the same at day 15 with a refined level around the disk
#   plt_1d                      1D spherical ejecta profile at day 15
#
# The model is a toy, not a simulation: supernova ejecta expanding homologously
# (v = x / t) into a thin disk and a wind, with H, He, O and Ni56. Each 2D file
# has about 2 MB.
#
#   julia --project=examples examples/00_make_demo_data.jl

using CasPost

const DAY = 86400.0
const MSUN = 1.98847e33
const T_OFFSET = 2.6e5          # s from the explosion to t = 0 of the "simulation"
const VARS = ["density", "x_velocity", "y_velocity", "Temp",
              "rho_H1", "rho_He4", "rho_O16", "rho_Ni56"]

# All variables at position (r, z) [cm] and time t since t = 0 [s]
function demo_state(r, z, t)
    te = t + T_OFFSET                             # time since explosion
    x = hypot(r, z)
    v = x / te                                    # homologous velocity
    # ejecta: 3 Msun, exponential in velocity, cut at 1.2e9 cm/s
    ve = 3e8
    ρej = v < 1.2e9 ? 3MSUN / (8π * (ve * te)^3) * exp(-v / ve) : 0.0
    Xni = 0.4 * exp(-(v / 1.5e8)^2)
    Xo  = 0.3 * exp(-(v / 4e8)^2)
    Xhe = 0.25
    # disk in the equatorial plane plus a wind, both at rest apart from the wind's outflow
    rs = max(r, 1e14)
    ρdisk = 3e-14 * (rs / 1e15)^-2 * exp(-(z / 1e14)^2)
    ρwind = 1e-18 * (max(x, 1e14) / 1e15)^-2
    ρcsm = ρdisk + ρwind
    ρ = ρej + ρcsm
    # velocities: mass-weighted mix of ejecta (x / t) and wind (1e7 cm/s radially)
    vw = ρwind * 1e7 / max(x, 1.0)
    vr = (ρej * r / te + vw * r) / ρ
    vz = (ρej * z / te + vw * z) / ρ
    T = clamp(2e4 * (ρ / 1e-13)^0.15, 1e3, 1e5)
    return (ρ, vr, vz, T,
            ρej * (1 - Xni - Xo - Xhe) + 0.7ρcsm,   # H1
            ρej * Xhe + 0.3ρcsm,                     # He4
            ρej * Xo,                                # O16
            ρej * Xni)                               # Ni56
end

data = mkpath(joinpath(@__DIR__, "data"))
grid2d = (ncell = (128, 256), prob_lo = (0.0, -2e15), prob_hi = (2e15, 2e15), coord_sys = 1)

for (k, day) in enumerate(10:2:20)
    t = day * DAY
    dir = joinpath(data, "run", "plt_" * lpad(k - 1, 5, "0"))
    CasPost.write_synthetic_plotfile(dir; vars = VARS, time = t, grid2d...,
                                     field = (c, x) -> demo_state(x[1], x[2], t)[c])
    println("wrote ", dir)
end

# AMR: level 1 (2 × finer) over the disk, |z| < 2.5e14 cm
t = 15DAY
CasPost.write_synthetic_plotfile(joinpath(data, "plt_amr"); vars = VARS, time = t, grid2d...,
                                 levels = [(2, [((0, 224), (255, 287))])],
                                 field = (c, x) -> demo_state(x[1], x[2], t)[c])
println("wrote ", joinpath(data, "plt_amr"))

# 1D spherical: the ejecta along a radius away from the disk (z = r)
CasPost.write_synthetic_plotfile(joinpath(data, "plt_1d"); vars = VARS, time = t,
                                 ncell = (256,), prob_lo = (0.0,), prob_hi = (2e15,), coord_sys = 2,
                                 field = (c, x) -> demo_state(x[1] / √2, x[1] / √2, t)[c])
println("wrote ", joinpath(data, "plt_1d"))
