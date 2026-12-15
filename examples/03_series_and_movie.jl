# A whole run: the same panels for every plotfile, plus a movie per panel.
#
#   julia -t auto --project=examples examples/03_series_and_movie.jl [run folder] [output folder]
#
# The run folder holds the plotfile directories (plt00000, plt00100, … – any
# names; they are drawn in alphabetical order, which is time order for Castro's
# zero-padded names). Without arguments it draws the demo run into
# examples/output/03_series/. This is also the script the MetaCentrum job
# example (metacentrum_job.sh) runs; there it is started with
# julia -t $PBS_NCPUS (the job's cores), not -t auto (every core of the node).

using CasPost, CairoMakie

run_dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "data", "run")
out     = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "output", "03_series")

# every subfolder with a Header file is a plotfile
files = filter(p -> isfile(joinpath(p, "Header")), joinpath.(run_dir, readdir(run_dir)))
isempty(files) && error("no plotfiles in $run_dir")
println(length(files), " plotfiles, ", Threads.nthreads(), " thread(s)")

# Fixed colour ranges keep the frames comparable (and let plot_series reuse
# each panel's figure, which is about twice as fast as drawing it anew).
specs = [
    (var = "density",            scale_func = log10, cmin = 1e-17, cmax = 1e-11),
    (var = "Temp",               scale_func = log10, cmin = 1e3,   cmax = 1e5, cmap = :plasma),
    (var = "velocity_magnitude",                     cmin = 0.0,   cmax = 1.2e9),
]

t0 = time()
written = plot_series(files, out, specs; cmap = :inferno, time_unit = "d",
                      mirror_r = true, crop_z_zero = false,
                      movie = :mp4, fps = 4)
println(sum(sum, written), " of ", length(files) * length(specs), " images written in ",
        round(time() - t0; digits = 1), " s to ", out)
