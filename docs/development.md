# Development

[← Manual](README.md)

## Tests

```julia
import Pkg; Pkg.test("CasPost")
```

or, from the repository folder, `julia -t 4 --project=. -e "import Pkg; Pkg.test()"`. The tests write small synthetic plotfiles in every geometry, with and without AMR, so no simulation data is needed (about 2 minutes). Two environment variables add tests on real data:

- `CASPOST_TEST_DATA` – a folder of Castro plotfiles with reference arrays of their uniform grids, one NumPy file per level and field (`ref_level<L>_<field>.npy` inside each plotfile); every level is compared with them and checked for mass conservation.
- `CASPOST_TEST_PLOTFILE` – one plotfile, read in full.

Run the tests with one and with several threads (`-t 1`, `-t 4`) after changes to reading or drawing; drawing in parallel must give the same images as drawing sequentially.

## Code layout

| File | Contents |
|---|---|
| `src/CasPost.jl` | module, exports |
| `src/reader.jl` | plotfile header and binary data, `load_variables`, regions and slices, derived variables |
| `src/amr.jl` | `load_patches`, `leaf_mask`, `integrate` |
| `src/geometry.jl` | cell centres, edges and exact volumes per geometry |
| `src/labels.jl` | variable names → labels and units |
| `src/plotting.jl` | plotting docstrings and the Makie-free preparation (levels, r–θ pixelisation, grid outlines) |
| `src/png.jl` | the PNG writer |
| `src/converter.jl` | `coarsen` and the ASCII export |
| `src/sirocco.jl`, `src/sedona.jl` | SIROCCO and SEDONA export |
| `src/synthetic.jl` | `write_synthetic_plotfile`, used by the tests and the demo data |
| `src/precompile.jl` | precompile workload |
| `ext/CasPostMakieExt.jl` | all drawing (loaded with CairoMakie) |
| `ext/CasPostHDF5Ext.jl` | writing SEDONA's HDF5 files (loaded with HDF5) |

Plotting and HDF5 are [package extensions](https://pkgdocs.julialang.org/v1/creating-packages/#Conditional-loading-of-code-in-packages-(Extensions)): their code loads only when the user also loads CairoMakie or HDF5, which keeps `using CasPost` fast.

## Contributing

Report problems and ideas as issues in the repository, with the CasPost version (`Pkg.status("CasPost")`), the Julia version and, where possible, the plotfile's `Header` file. Changes come as pull requests with a test and a line in the [changelog](../CHANGELOG.md); default images must stay pixel-identical unless the change is meant to alter them.
