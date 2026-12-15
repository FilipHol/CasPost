# Reading plotfiles: header, variables, parts of the domain, AMR, totals.
#
#   julia --project=examples examples/01_reading.jl [plotfile]
#
# Without an argument it uses the demo data (run 00_make_demo_data.jl first).

using CasPost, Printf

pf = isempty(ARGS) ? joinpath(@__DIR__, "data", "run", "plt_00003") : ARGS[1]

# ---------------------------------------------------------------- the header
h = read_header(pf)                       # parsed once, reused below
println("plotfile   : ", h.path)
println("dimension  : ", h.ndim, "D, coord_sys = ", h.coord_sys, " (0 Cartesian, 1 cylindrical, 2 spherical)")
println("axes       : ", axis_names(h), ", cells ", grid_size(h; level = h.finest_level), " at the finest level")
println("domain     : ", domain_limits(h))
@printf("time       : %.4g s = %.3f d\n", h.time, h.time / 86400)
println("AMR levels : ", h.finest_level + 1)
println("stored     : ", join(h.var_names, ", "))
println("derivable  : ", join(setdiff(list_variables(pf; derived = true), h.var_names), ", "))

# ------------------------------------------------- variables as Julia arrays
# Several variables in one pass; derived ones (velocity magnitude, mass
# fractions) are computed when they are not stored.
d = load_variables(h, ["density", "Temp", "velocity_magnitude", "X(Ni56)"])
ρ = d["density"]                          # Array{Float64}: (r, z) for cylindrical files
println("\ndensity array: ", size(ρ), ", ", extrema(ρ), " g/cm³")

# coordinates and exact cell volumes, same shape as the data
r, z = cell_centers(h)
V = cell_volumes(h)
@printf("mass from the arrays : %.4e g = %.3f Msun\n", sum(ρ .* V), sum(ρ .* V) / 1.98847e33)

# ------------------------------------------------ only part of the domain
# physical bounds per axis (nothing = whole axis); only intersecting boxes are read
inner = load_variables(h, ["density"]; region = ((0.0, 5e14), (-5e14, 5e14)))["density"]
println("region r < 5e14, |z| < 5e14 cm: ", size(inner), " cells")

# a line through the domain (one dimension fewer): the mid-plane, z = 0
midplane = load_variables(h, ["density", "Temp"]; slice = (:z, 0.0))
println("mid-plane slice: ", length(midplane["density"]), " cells along r")

# one variable together with its axis limits and the time
data, (rmin, rmax), (zmin, zmax), t = load_variable_data(pf, "Temp")
@printf("Temp on r ∈ [%.3g, %.3g], z ∈ [%.3g, %.3g] cm at t = %.4g s\n", rmin, rmax, zmin, zmax, t)

# -------------------------------------------------------------------- totals
# integrate sums every part of the domain once at the finest level available
M = integrate(h, "density")
Mni = integrate(h, "rho_Ni56")
mT = integrate(h, "Temp"; weight = :mass)            # ∫ρT dV
@printf("\ntotal mass %.4e g = %.3f Msun, Ni56 %.4f Msun, mass-weighted T %.0f K\n",
        M, M / 1.98847e33, Mni / 1.98847e33, mT / M)

# ------------------------------------------------------------------------ AMR
amr = joinpath(dirname(pf), "..", "plt_amr")
if isempty(ARGS) && isdir(amr)
    ha = read_header(amr)
    println("\nAMR file: ", ha.finest_level + 1, " levels, grid ", grid_size(ha; level = 0),
            " → ", grid_size(ha; level = 1))
    fine = load_variables(ha, ["density"])["density"]                 # finest level (default)
    coarse = load_variables(ha, ["density"]; level = 0)["density"]
    println("uniform grids: finest ", size(fine), ", level 0 ", size(coarse))
    p = load_patches(ha, ["density"]; level = 1)                      # native boxes of level 1
    println("level 1 has ", length(p), " box(es), first covers cells ", p[1].lo, " – ", p[1].hi)
    @printf("mass: all levels %.6e g, level 0 only %.6e g (Castro averages down, so equal)\n",
            integrate(ha, "density"), integrate(ha, "density"; level = 0))
end
