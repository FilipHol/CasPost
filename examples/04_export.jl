# Exporting: an ASCII table, a SIROCCO wind model and a SEDONA input model.
#
#   julia --project=examples examples/04_export.jl [plotfile] [time_offset in s]
#
# Files go to examples/output/04_export/. Without arguments it uses the demo
# data (run 00_make_demo_data.jl first); its time offset is 2.6e5 s.

using CasPost, HDF5          # HDF5 is needed only for export_to_sedona

pf = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "data", "run", "plt_00003")
time_offset = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.6e5
out = mkpath(joinpath(@__DIR__, "output", "04_export"))

# Whitespace-separated table: r z density Temp magvel, one row per cell
export_to_dat(pf, joinpath(out, "table.dat"); variables = ["density", "Temp", "magvel"])

# SIROCCO imported model, 2 × 2 cells merged (mass, momentum and species mass
# are conserved); cells with more than 50 % He4 are left out of the wind
sir = export_to_sirocco(pf, joinpath(out, "sirocco_model.txt"); factor = 2, he4_cutoff = 0.5)

# SEDONA model (HDF5). time_offset = seconds from the explosion to the
# simulation's t = 0; SEDONA needs the time since the explosion.
sed = export_to_sedona(pf, joinpath(out, "sedona_model.h5"); time_offset, factor = 2)
println("SEDONA model: ", sed.cells, " cells, ", round(sed.mass / 1.98847e33; digits = 3),
        " Msun, homology median ", round(sed.homology_median; sigdigits = 2))

# The same model as Julia arrays, without writing a file
m = sedona_model(pf; time_offset, factor = 2)
println("species: ", join(m.species, " "), "; Z = ", m.Z, ", A = ", m.A)

println("\nfiles in ", out, ":")
foreach(f -> println("  ", f, "  ", round(filesize(joinpath(out, f)) / 1e6; digits = 2), " MB"), readdir(out))
