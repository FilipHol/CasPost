# Getting started

[← Manual](README.md)

This page assumes Julia is installed. If it isn't, or you want to run CasPost on MetaCentrum, start with the [setup guide](setup-guide.md).

## Install

CasPost needs Julia 1.10 or newer (the examples 1.11 or newer). It is not in Julia's general registry, so you install it from its repository:

```julia
import Pkg
Pkg.add(url = "https://github.com/FilipHol/CasPost")
Pkg.add("CairoMakie")     # for plots
Pkg.add("HDF5")           # only for SEDONA models
```

or from a local copy of the repository (for example on a cluster, or when you change CasPost itself):

```julia
Pkg.develop(path = "path/to/CasPost")
```

### Project environments

Julia keeps the packages of a project in a *project environment*: a folder with a `Project.toml` listing them. Give your analysis its own environment, so that package versions don't clash with other projects:

```bash
mkdir my_analysis && cd my_analysis
julia --project=. -e 'import Pkg; Pkg.add(url = "https://github.com/FilipHol/CasPost"); Pkg.add("CairoMakie")'
julia --project=. my_script.jl          # run scripts in that environment
```

`--project=.` tells Julia to use the environment in the current folder. Inside the REPL, `]` switches to package mode (`activate .`, `add CairoMakie`, `status`, `update`); backspace leaves it.

The repository's [`examples/`](../examples) folder is such an environment, already set up for CasPost, CairoMakie and HDF5:

```bash
cd CasPost
julia --project=examples -e 'import Pkg; Pkg.instantiate()'     # once: install and precompile (~5 min)
julia --project=examples examples/00_make_demo_data.jl          # small demo plotfiles
julia -t auto --project=examples examples/02_plotting.jl        # figures in examples/output/
```

## A first session

```julia
using CasPost

h = read_header("plt00100")                 # what is in the plotfile
h.var_names, h.time, grid_size(h)

d = load_variables(h, ["density", "Temp"])  # Julia arrays
ρ = d["density"]
maximum(ρ), integrate(h, "density")         # largest density, total mass [g]

using CairoMakie                            # plots
process_frame(h, "plt00100", "figures", "density"; scale_func = log10, time_unit = "d")
```

The image is `figures/density_day0037_plt00100.png` (the time is in the name).

## Help

- In the REPL, `?` followed by a name shows its documentation with all keywords: `?load_variables`, `?process_frame`, `?export_to_sedona`.
- `names(CasPost)` lists everything CasPost exports.
- The chapters of this manual: [reading](reading.md), [plotting](plotting.md), [exporting](exporting.md), [speed and memory](performance.md).

## Editors

Any editor works; [VS Code](https://code.visualstudio.com) with the Julia extension gives a REPL next to the code, runs a line or block with Shift+Enter, and shows plots in a pane. See the [setup guide](setup-guide.md#2-an-editor).
