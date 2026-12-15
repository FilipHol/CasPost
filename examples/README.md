# Examples

Runnable scripts for each part of CasPost. This folder is a Julia environment with CasPost (from the folder above), CairoMakie and HDF5. Install it once (Julia 1.11 or newer; about 5 minutes, mostly CairoMakie):

```bash
julia --project=examples -e "import Pkg; Pkg.instantiate()"
```

then run the scripts from the repository folder:

| Script | Shows | Run |
|---|---|---|
| [`00_make_demo_data.jl`](00_make_demo_data.jl) | writes small demo plotfiles to `examples/data/` (a toy supernova expanding into a disk: a 2D run of 6 plotfiles, an AMR plotfile, a 1D plotfile; 16 MB) | `julia --project=examples examples/00_make_demo_data.jl` |
| [`01_reading.jl`](01_reading.jl) | header, variables, regions and slices, coordinates and volumes, totals, AMR levels | `julia --project=examples examples/01_reading.jl [plotfile]` |
| [`02_plotting.jl`](02_plotting.jl) | one panel, several panels, PDF and LaTeX output, bare images, a line plot, AMR outlines, a 1D plot | `julia -t auto --project=examples examples/02_plotting.jl [plotfile]` |
| [`03_series_and_movie.jl`](03_series_and_movie.jl) | the same panels for a whole run, and an MP4 per panel | `julia -t auto --project=examples examples/03_series_and_movie.jl [run folder] [output folder]` |
| [`04_export.jl`](04_export.jl) | ASCII table, SIROCCO model, SEDONA model | `julia --project=examples examples/04_export.jl [plotfile] [time offset in s]` |
| [`metacentrum_job.sh`](metacentrum_job.sh) | a MetaCentrum batch job running `03_series_and_movie.jl` | edit the paths, then `qsub metacentrum_job.sh` ([setup guide](../docs/setup-guide.md#6-plot-a-run-with-a-batch-job)) |

Output goes to `examples/output/`. Without arguments the scripts use the demo data; give a plotfile or a run folder to use your own. The colour ranges (`cmin`, `cmax`) fit the demo model: adjust them for your data.

Julia 1.10 ignores the `[sources]` entry in `Project.toml` that points to CasPost; there, start `julia --project=examples` in the repository folder and run `import Pkg; Pkg.develop(path = "."); Pkg.instantiate()` once instead.
