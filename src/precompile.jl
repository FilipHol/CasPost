# ============================================================================
# Precompile workload: run the reader, AMR compositing, derived variables and
# converters on tiny synthetic plotfiles (1D, 2D r–z, 2D r–θ, 3D, one- and
# two-level) while the package precompiles, so their compiled code is cached on
# disk and the first load in a new Julia session is fast.
#
# Drawing is deliberately not part of the workload. With Makie 0.24 /
# CairoMakie 0.15 the rendering code is compiled through Makie's
# ComputePipeline at runtime in every session, even when a workload has
# already exercised it, so including it only made precompilation slower
# (measured: first frame still ~15-20 s of compilation either way).
# ============================================================================

using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    vars = ["density", "Temp", "x_velocity", "y_velocity", "rho_e", "rad", "rho_He4"]
    # Smooth positive fields, like real data
    vals(c, i, j) = exp(-0.05 * c) * (1.0 + i + 0.5 * j) * 10.0^(-c)
    @compile_workload begin
        Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(stderr, Base.CoreLogging.Error)) do
            mktempdir() do dir
                # 2D r–z, single level: the common case
                pf = write_synthetic_plotfile(joinpath(dir, "pltf_00000"); vars, nx = 16, ny = 32,
                                              prob_lo = (0.0, -16.0), prob_hi = (16.0, 16.0),
                                              values = vals)
                h = read_header(pf)
                load_variables(h, ["density", "Temp", "velocity_magnitude", "magvel", "X(He4)", "rho_He4"])
                load_variable_data(pf, "density")
                load_variables(h, ["density"]; slice = (:z, 0.0))
                load_variables(h, ["density"]; region = ((0.0, 8.0), (-4.0, 4.0)))
                list_variables(pf; derived = true)
                cell_centers(h); cell_edges(h); cell_volumes(h)
                export_to_sirocco(pf, joinpath(dir, "sirocco.txt"); factor = 2, verbose = false)
                export_to_dat(pf, joinpath(dir, "out.dat"); variables = ["density", "magvel"])

                # 2D r–z with two levels
                pa = write_synthetic_plotfile(joinpath(dir, "amr"); vars, ncell = (8, 8),
                                              prob_lo = (0.0, -4.0), prob_hi = (4.0, 4.0),
                                              levels = [(2, [((2, 4), (9, 11))])])
                ha = read_header(pa)
                load_variables(ha, ["density", "magvel"]); load_variables(ha, ["density"]; level = 0)
                load_patches(ha, ["density"]; level = 1)
                integrate(ha, "density"); integrate(ha, "Temp"; weight = :mass)
                export_to_dat(pa, joinpath(dir, "leaf.dat"); variables = ["density"], leaf = true)
                auto_level(ha, 100); grid_outlines(ha, 1)

                # 1D spherical, 2D spherical r–θ, 3D Cartesian
                p1 = write_synthetic_plotfile(joinpath(dir, "sph1d"); vars, ncell = (16,), coord_sys = 2,
                                              prob_lo = (1.0,), prob_hi = (17.0,),
                                              levels = [(2, [((4,), (11,))])])
                load_variables(p1, ["density", "magvel"]); integrate(p1, "density")
                export_to_sirocco(p1, joinpath(dir, "sph.txt"); factor = 1, verbose = false)
                p2 = write_synthetic_plotfile(joinpath(dir, "rth"); vars, ncell = (8, 8), coord_sys = 2,
                                              prob_lo = (1.0, 0.0), prob_hi = (2.0, π))
                h2 = read_header(p2)
                d2 = load_variables(h2, ["density", "Temp"])
                pixelize_rtheta(d2["density"], cell_edges(h2)...; npixels = 32)
                export_to_sirocco(p2, joinpath(dir, "polar.txt"); factor = 1, verbose = false)
                p3 = write_synthetic_plotfile(joinpath(dir, "cart3d"); vars, ncell = (8, 8, 8), coord_sys = 0,
                                              prob_lo = (0.0, 0.0, 0.0), prob_hi = (1.0, 1.0, 1.0),
                                              levels = [(2, [((4, 4, 4), (11, 11, 11))])])
                load_variables(p3, ["density"]; slice = (:z, 0.5))
                load_variables(p3, ["density"]; slice = (:x, 0.5))
                load_variables(p3, ["density", "magvel"]; level = 0)
            end
        end
    end
end
