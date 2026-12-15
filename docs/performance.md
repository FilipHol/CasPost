# Speed, threads and memory

[← Manual](README.md)

## Use threads

Start Julia with threads: `julia -t auto` (all cores) or `julia -t 4`; or set the environment variable `JULIA_NUM_THREADS=auto` once. CasPost then

- reads a plotfile's data files in parallel;
- draws the panels of `plot_frames` and `plot_series` in parallel, with images identical to sequential drawing;
- in `plot_series`, lets each panel move on to the next plotfile as soon as its own image is done (at most two plotfiles are drawn at once).

Use one Julia process with threads, not several processes. Each Julia process with CairoMakie needs 1.6–2.3 GB of memory and loads CairoMakie again; on a laptop, four processes can run out of memory and page to disk (in one test each worker spent 22 s computing and 180 s waiting). One process loads CairoMakie once and shares the memory.

In a batch job, give Julia the cores the job reserved, e.g. `julia -t $PBS_NCPUS` on MetaCentrum ([setup guide](setup-guide.md#3-julia-the-metacentrum-module)). Don't use `-t auto` there: it starts one thread per core of the whole node, not of your job.

## Startup

- `using CasPost` takes about 0.2 s, so scripts that read or export data start almost instantly.
- `using CairoMakie` takes about 5 s, once per session (more when a large run has pushed it out of the file cache).
- The drawing code is precompiled when the package is installed, so the first frame of a session takes about 1 s rather than 11 s. This needs PrecompileTools 1.3 or newer on Julia 1.12; CasPost warns otherwise (`Pkg.update("PrecompileTools")`).
- Precompile in the environment you plot from (`import Pkg; Pkg.precompile()`), so that the first script run doesn't do it.

Draw a whole run in one Julia process (with `plot_series`, or a script that loops over plotfiles), or keep a REPL open and `include("my_script.jl")` repeatedly: CairoMakie's load is then paid once. For a single image from a fresh process, Julia's startup and CairoMakie's load take most of the time; a custom system image built with [PackageCompiler.jl](https://github.com/JuliaLang/PackageCompiler.jl) removes most of it if you need that.

## Measured speed

To give an idea what to expect: 40 plotfiles of 1024 × 2048 cells with 35 variables each (561 MB per plotfile, 23 GB in all, more than the laptop's 15 GB of RAM), 8 panels per plotfile, single-threaded on a laptop. Timings vary by up to 25 % between identical runs; ranges are from two full runs.

| | CasPost 0.4 |
|---|---|
| Load 8 variables into arrays | 0.42 s |
| Fresh process to 8 variables in memory | 0.8 s |
| Draw 8 panels, first plotfile of a session | 4.7–5.4 s |
| Draw 8 panels, later plotfiles (`process_frame`)¹ | 2.5–2.7 s |
| All 40 plotfiles from script start, `plot_series` | 101–107 s |
| Fresh process to one image | 7.9–12 s |

¹ Not counting garbage collection, which the benchmark runs between plotfiles outside the timing (about 1.5 s per plotfile for Julia); the whole-run row includes everything.

With `julia -t 4`, `plot_series` drew all 40 plotfiles in 36–42 s.

## Memory

- A variable on a 1024 × 2048 grid is 16 MB; on a 4096 × 8192 finest AMR level, 268 MB. `load_variables` refuses requests above 2 GB (`max_bytes`) and suggests a coarser `level`, a `region` or a `slice`.
- Plots use `level = :auto` by default: the coarsest level with about one cell per pixel, so a figure never builds a finer grid than it can show.
- `plot_series` keeps one figure per panel and at most two plotfiles in memory, so long series don't accumulate memory. A batch job with 8 threads runs comfortably in 16 GB.
