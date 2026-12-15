# Figures of single plotfiles: panels, formats, AMR outlines, line plots,
# bare cell images.
#
#   julia -t auto --project=examples examples/02_plotting.jl [plotfile]
#
# Images go to examples/output/02_plotting/. Without an argument it uses the
# demo data (run 00_make_demo_data.jl first).

using CasPost, CairoMakie

pf = isempty(ARGS) ? joinpath(@__DIR__, "data", "run", "plt_00003") : ARGS[1]
out = mkpath(joinpath(@__DIR__, "output", "02_plotting"))

# One panel. File name: <variable>_<time>_<name>.png, here density_day0016_single.png
process_frame(pf, "single", out, "density";
              scale_func = log10, cmin = 1e-17, cmax = 1e-11, time_unit = "d")

# Several panels from one read. Keywords after `;` apply to every panel; each
# panel can override them. With julia -t auto the panels are drawn in parallel.
plot_frames(pf, out, [
    (var = "density",            scale_func = log10, cmin = 1e-17, cmax = 1e-11),
    (var = "Temp",               scale_func = log10, cmin = 1e3,   cmax = 1e5, cmap = :plasma),
    (var = "velocity_magnitude",                     cmin = 0.0,   cmax = 1.2e9),
    (var = "X(Ni56)",                                cmin = 0.0,   cmax = 0.4, cmap = :viridis),
]; time_unit = "d", mirror_r = true, crop_z_zero = false, coord_unit = "au")

# The same figure as PNG and as PDF (vector axes and text) for a paper,
# and as pgfplots .tex for LaTeX (fonts follow the document)
process_frame(pf, "paper", out, "density"; scale_func = log10, cmin = 1e-17, cmax = 1e-11,
              time_unit = "d", format = [:png, :pdf, :pgf])

# The heatmap alone, one pixel per cell (here 2 × 2), empty cells transparent
process_frame(pf, "bare", out, "density"; scale_func = log10, cmin = 1e-17, cmax = 1e-11,
              raw_image = :cells, cell_px = 2, nan_color = :transparent)

# A line through the data: density along the mid-plane z = 0
process_frame(pf, "midplane", out, "density"; slice = (:z, 0.0), scale_func = log10, time_unit = "d")

demo = joinpath(@__DIR__, "data")
if isempty(ARGS) && isdir(joinpath(demo, "plt_amr"))
    # AMR: draw at the finest level and outline the refined boxes
    process_frame(joinpath(demo, "plt_amr"), "amr", out, "density"; scale_func = log10,
                  cmin = 1e-17, cmax = 1e-11, level = :finest, show_grids = true,
                  crop_z_zero = false, time_unit = "d")
    # 1D plotfile: a line plot
    process_frame(joinpath(demo, "plt_1d"), "1d", out, "density"; scale_func = log10, time_unit = "d")
end

println("images written to ", out)
foreach(println, readdir(out))
